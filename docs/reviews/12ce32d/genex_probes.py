"""Run from Genex 12ce32d with PYTHONPATH=. python docs/reviews/12ce32d/genex_probes.py"""
import asyncio, json, os, sqlite3
from contextlib import closing
from unittest.mock import patch
from tests.test_review_ingest import IngestReview
import webapp, build_callable_regions
from mcp_server import config, tools, app, variant_lookup, genome_context, loci, genotypes, call_quality

t=IngestReview()
t.setUp()
try:
    def publish(name,stamp,gt):
        p=t._upload(name,stamp=stamp)
        with closing(sqlite3.connect(p)) as db,db:
            db.execute("insert into meta values ('subject_name',?)",(name,))
            db.execute("update variants set rsid='rs2',gt=?,filter='PASS',dp=30,gq=40",(gt,))
        return p
    a=publish('Alpha','1','0/1')
    opts=app.mcp._mcp_server.create_initialization_options()
    b=publish('Beta','2','1/1')
    print("Initialization",opts.instructions.split("belongs to")[-1][-30:], "next tool genotype",asyncio.run(tools.query_variant(rsid='rs2')).variants[0].gt)
    print("Active before corruption",webapp.current())
    b.write_bytes(b'broken database')
    print("After corruption",webapp.current(),config.genome_demographics())
    with closing(sqlite3.connect(a)) as db,db:
        db.execute("insert into meta values ('genome_summary_stats',?)",(json.dumps(dict(stats_version=3,row_count=1,chroms=[])),))
    print("One live row, cached total returned",asyncio.run(tools.genome_summary()).variants.total)
    with closing(sqlite3.connect(a)) as writer:
        writer.execute("PRAGMA journal_mode=WAL")
        writer.execute("CREATE TABLE prs_precomputed(score_id TEXT)")
        writer.commit()
        snapshot=t.root/'download.db'
        snapshot.write_bytes(open(webapp.download("Alpha","sqlite").path,"rb").read())
        with closing(sqlite3.connect(snapshot)) as reader:
            print("Committed table in live / downloaded file",*[db.execute("select count(*) from sqlite_master where name='prs_precomputed'").fetchone()[0] for db in (writer,reader)])
    try: asyncio.run(tools.query_variant(chrom='1',pos=10**20))
    except Exception as e: print("Oversized position escaped guard",type(e).__name__)
    track=t.root/'in.bed'
    track.write_text("1\t10\t20\t30\n2\t10\t20\t0\n")
    build_callable_regions.build(track,a)
    for placements in [[("1",15,"A","C"),("2",15,"A","C")],[("1",100,"G","A"),("1",15,"G","A")]]:
        for order in [placements,placements[::-1]]:
            with patch.object(variant_lookup,"_snpedia_loci",return_value=order):
                print("rs99",order,asyncio.run(tools.query_variant(rsid="rs99")).status)
    with closing(sqlite3.connect(a)) as db,db:
        db.row_factory=sqlite3.Row
        db.execute("insert into variants(chrom,pos,rsid,ref,alt,gt,dp,gq,filter) values('1',100,'rs2','G','T','0/0',30,40,'PASS')")
        rows=db.execute("select * from variants").fetchall()
        print("Contradictory calls, trait",genome_context.reduce_matching_rows(rows,'G','T')[1],"catalog",loci._one_call(rows,{('G','T')},genotypes.gt_alleles,call_quality.low_confidence))
    (a.parent/'pmids.tsv').write_text('partial')
    webapp._set('Alpha',state='done',phase_outcomes={webapp.Phase.PMIDS:('failed',1.)})
    print("Downloads after PMID failure",json.loads(webapp.status('Alpha').body)['downloads'])
    with patch.dict(os.environ,GENOSCOPE_KEEPAWAKE_URL='http://localhost',GENOSCOPE_KEEPAWAKE_INTERVAL='invalid'):
        webapp._set("stuck",state="queued")
        try: webapp.run_job("stuck",t.raw)
        except ValueError: print("Keep-awake setup failed, job state",webapp._get('stuck'))
finally:
    t.doCleanups()
