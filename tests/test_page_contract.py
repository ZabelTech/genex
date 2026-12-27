"""Synthetic traversal contracts. The expected rows come from the fixtures, never a tool.

A relevant change between calls requires a restart. During a call either finish on
the bound view or discard the result. Losing the session selection takes precedence.
"""

import asyncio
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from itertools import product
import json
import os
from pathlib import Path
import shutil
import sqlite3
import tempfile
from threading import Barrier, Event
import unittest
from unittest.mock import patch

import build_callable_regions
from mcp_server import clinical, config, discovery, findings, pgx, tools, trait_panel
from mcp_server.coverage import coverage_metadata
from mcp_server.errors import NotFound
from mcp_server.page_sources import CatalogVersion
from mcp_server.schemas import DiscoverOut, FindingsOut
from tests.interface_contract import next_args
from tests.test_claim_evidence import _CARCINOMA, _HEIGHT
from tests.test_discover import _PRS_MINI, budget, build_gwas_mirror, build_world, use


_GOOD = "rs1815739 rs101 rs105 rs107 rs201 gs1 rs104 rs108 gs2 rs109 rs110 rs111 rs106"
_RARE = "rs101 rs1815739 rs107 rs103 rs106"
# Public order and grades for build_world with _PRS_MINI. Missing panel calls
# remain visible in fun, but are omitted from decks.
_DECKS = {
    "surprising": (_RARE, "AAACA"),
    "risks": ("rs102 rs103 gs3", "BCB"),
    "good_news": (_GOOD, "AAAAABBCDDDDA"),
    "highlights": ("rs1815739 rs101 rs105 PGS030 rs107 rs201 PGS031 rs103 gs1 rs106 "
                   "rs104 rs108 gs2 rs109 rs110 rs111", "BAABAABCBABCDDDD"),
    "fun": ("rs1815739 abo_blood_group red_hair_mc1r lactase_persistence "
            "bitter_taste_ptc secretor_status_fut2", "BAAAAA"),
    "actionable": ("", ""),
    "polygenic_extremes": ("PGS030 PGS031", "BB"),
}


def _discover(**args):
    return asyncio.run(tools.discover(**args))


def _news(limit):
    return _discover(lens="good_news", min_evidence="D", limit=limit)


def _error(result):
    return getattr(result, "error_type", None)


def _ids(result):
    return [item.id for item in result.insights]


class World(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.dict(os.environ, PRS_PERF_DB=str(self.root / "absent")))
        self.enterContext(budget(100_000))

    def world(self, **kwargs):
        self.paths = build_world(self.root, **kwargs)
        self.enterContext(use(self.paths))
        self.gwas = Path(self.paths["gwas"])

    def replace_mirror(self, pairs, **kwargs):
        new = self.root / "new.db"
        build_gwas_mirror(new, pairs, **kwargs)
        new.replace(self.gwas)


class DiscoverySources(World):
    def test_lens_dependencies_order_and_grades(self):
        self.world(gwas=[_HEIGHT], prs=_PRS_MINI)
        for lens, (order, grades) in _DECKS.items():
            with (self.subTest(lens=lens),
                  patch.object(config, "connect_ro", wraps=config.connect_ro) as connect,
                  patch.object(discovery, "_acmg_genes", wraps=discovery._acmg_genes) as acmg,
                  patch.object(pgx, "load_bundle", wraps=pgx.load_bundle) as bundle,
                  patch.object(trait_panel, "load_panel", wraps=trait_panel.load_panel) as panel):
                page = _discover(lens=lens, limit=25)
                self.assertIsInstance(page, DiscoverOut)
                self.assertEqual(_ids(page), order.split())
                self.assertEqual([i.evidence.grade for i in page.insights], list(grades))
                self.assertIsNone(page.more_results)
                sources = {"genome", "snpedia"}
                if lens != "polygenic_extremes":
                    sources.add("pubmed")
                if lens in ("surprising", "risks", "good_news", "highlights"):
                    sources.add("gwas")
                if lens in ("polygenic_extremes", "highlights"):
                    sources.update(("prs", "prs_performance"))
                self.assertEqual({call.args[0] for call in connect.call_args_list}, sources)
                self.assertTrue(acmg.called)
                self.assertEqual(bundle.called, lens in ("actionable", "highlights"))
                self.assertEqual(panel.called, lens in ("fun", "actionable", "highlights"))
                self.assertEqual([i.id for i in page.insights if i.evidence.associations],
                                 ["rs101"] if lens in ("surprising", "good_news", "highlights") else [])

    def test_disputed_trait_note_is_preserved_once_in_both_score_lenses(self):
        self.world(prs=_PRS_MINI)
        scores = asyncio.run(tools.polygenic_scores()).model_copy(update={"disputed_traits": 2})
        with patch.object(discovery.prs_feature, "read_scores", return_value=scores):
            for lens in ("polygenic_extremes", "highlights"):
                with self.subTest(lens=lens):
                    page = _discover(lens=lens)
                    disputed = [n for n in page.notes if "disputed trait" in n]
                    self.assertEqual(len(disputed), 1)
                    self.assertIn("2 disputed trait(s)", disputed[0])
                    self.assertIn("polygenic_scores(best_per_trait=False)", disputed[0])

    def test_replacement_does_not_change_fun(self):
        self.world(gwas=[_HEIGHT])
        first = _discover(lens="fun", limit=3)
        replay = next_args(first)
        before = _discover(**replay)
        self.replace_mirror([_CARCINOMA])
        after = _discover(**replay)
        self.assertEqual(after.model_dump_json(), before.model_dump_json())
        self.assertEqual(_ids(first) + _ids(after), _DECKS["fun"][0].split())
        self.assertIsNone(after.more_results)

    def test_same_ids_changed_sensitivity(self):
        self.world(gwas=[_HEIGHT])
        old = _news(25)
        self.assertEqual(_ids(old), _GOOD.split())
        self.assertEqual(old.insights[3].sensitivity, "health")
        first = _news(3)
        replay = next_args(first)
        self.assertEqual(_ids(first), _GOOD.split()[:3])
        self.assertEqual(first.insights[1].evidence.associations[0].trait, "body height")
        self.assertEqual(_discover(**replay).insights[0].sensitivity, "health")
        self.replace_mirror([_CARCINOMA])
        fresh = _news(25)
        self.assertEqual(_ids(fresh), _GOOD.split())
        self.assertEqual(fresh.insights[3].sensitivity, "serious")
        self.assertEqual(fresh.insights[3].evidence.associations[0].trait, _CARCINOMA[2])
        result = _discover(**replay)
        self.assertEqual(_error(result), "invalid_continuation",
                         [(i.id, i.sensitivity) for i in getattr(result, "insights", [])])

    def test_acmg_change_with_the_same_ids(self):
        self.world(gwas=[_HEIGHT])
        path = self.root / "acmg.json"

        def publish(gene, stamp):
            record = dict(gene=gene, phenotype="example", inheritance="AD",
                          rule="any_plp", added="1.0")
            candidate = self.root / "new.json"
            candidate.write_text(json.dumps(dict(version="test", genes=[record],
                                                 citation=dict(text="synthetic"))))
            os.utime(candidate, (stamp, stamp))
            candidate.replace(path)

        publish("OTHER", 100)
        with (patch.object(clinical, "ACMG_PATH", str(path)),
              patch.object(config, "ACMG_PATH", str(path)),
              patch.object(discovery, "_ACMG_GENES_CACHE", None)):
            replay = next_args(_news(3))
            self.assertEqual(_discover(**replay).insights[0].sensitivity, "health")
            publish("GENG", 100)
            fresh = _news(25)
            self.assertEqual(_ids(fresh), _GOOD.split())
            self.assertEqual(fresh.insights[3].sensitivity, "serious")
            self.assertEqual(_error(_discover(**replay)), "invalid_continuation")

    def test_panel_cache_uses_the_bound_bytes(self):
        self.world(gwas=[_HEIGHT])
        for module, lens, read in ((trait_panel, "fun", trait_panel.load_panel),
                                   (pgx, "highlights", pgx.load_bundle)):
            with self.subTest(lens=lens):
                path = self.root / (lens + ".json")
                original = Path(module.PANEL_PATH).read_bytes()
                path.write_bytes(original)
                timestamp = path.stat().st_mtime_ns
                with patch.object(module, "PANEL_PATH", str(path)):
                    before = read()
                    replay = next_args(_discover(lens=lens, limit=1))
                    other = next_args(_news(1))
                    pinned = config.CatalogText.read(str(path))
                    path.write_text("{}")
                    os.utime(path, ns=(timestamp, timestamp))
                    with config.document_scope({str(path): pinned}):
                        self.assertIs(read(), before)
                    self.assertEqual(_error(_discover(**replay)), "invalid_continuation")
                    self.assertEqual(_ids(_discover(**other)), ["rs101"])
                    if module is pgx:
                        with self.assertRaises(pgx.PgxBundleUnavailable):
                            read()
                    else:
                        self.assertTrue(read().fatal)

    def test_mirror_consumers_and_score_only_control(self):
        self.world(gwas=[_HEIGHT], prs=_PRS_MINI)
        lenses = ("surprising", "good_news", "risks", "highlights", "polygenic_extremes")
        replays = {lens: next_args(_discover(lens=lens, limit=1)) for lens in lenses}
        self.replace_mirror([_CARCINOMA, ("rs103", *_HEIGHT[1:])])
        for lens in lenses:
            with self.subTest(lens=lens):
                result = _discover(**replays[lens])
                if lens == "polygenic_extremes":
                    self.assertEqual(_ids(result), ["PGS031"])
                    self.assertIsNone(result.more_results)
                else:
                    self.assertEqual(_error(result), "invalid_continuation")

    def test_missing_alias_table_then_direct_hit(self):
        self.world(gwas=[_HEIGHT])
        with closing(sqlite3.connect(self.gwas)) as db:
            db.execute("DROP TABLE gwas_rsid_alias")
        with patch.object(discovery._log, "exception"):
            first = _news(1)
        self.assertEqual(_ids(first), ["rs1815739"])
        self.assertTrue(any("mirror unreadable" in n for n in first.notes))
        direct = _discover(lens="surprising", limit=1)
        self.assertEqual(direct.insights[0].evidence.associations[0].trait, _HEIGHT[2])
        self.assertEqual(_error(_discover(**next_args(first))), "invalid_continuation")

    def test_skipped_pages_preserve_the_first_actual_lookup(self):
        self.world(gwas=[_HEIGHT])
        with closing(sqlite3.connect(self.paths["snpedia"])) as db, db:
            db.execute("INSERT INTO snpedia_references SELECT page_id,'1001' FROM "
                       "snpedia_pages WHERE title IN ('Gs1','Gs2')")
            db.execute("UPDATE genoset_attrs SET magnitude=2.05 WHERE genoset='gs2'")
        first = _news(1)
        self.assertEqual(_ids(first), ["gs1"])
        with (patch.object(discovery, "_gwas_select", side_effect=sqlite3.OperationalError),
              patch.object(discovery._log, "exception")):
            second = _discover(**next_args(first))
        self.assertEqual(_ids(second), ["rs1815739"])
        self.assertTrue(any("mirror unreadable" in n for n in second.notes))
        third = _discover(**next_args(second))
        self.assertEqual(_ids(third), ["gs2"])
        self.assertFalse(any("GWAS Catalog mirror" in n for n in third.notes))
        self.assertEqual(_error(_discover(**next_args(third))), "invalid_continuation")

    def test_mirror_appears(self):
        self.world()
        page = _news(3)
        self.assertTrue(any("mirror not built" in n for n in page.notes))
        replay = next_args(page)
        self.assertEqual(_discover(**replay).insights[0].sensitivity, "health")
        self.replace_mirror([_CARCINOMA])
        self.assertEqual(_error(_discover(**replay)), "invalid_continuation")

    def test_uncheckpointed_mirror_change(self):
        self.world(gwas=[_HEIGHT])
        with closing(sqlite3.connect(self.gwas)) as db:
            self.assertEqual(db.execute("PRAGMA journal_mode=WAL").fetchone()[0], "wal")
            db.execute("PRAGMA wal_autocheckpoint=0")
            replay = next_args(_news(3))
            self.assertEqual(_discover(**replay).insights[0].sensitivity, "health")
            main = config.catalog_sig(str(self.gwas))
            with db:
                db.execute("INSERT INTO gwas_assoc VALUES (?,?,?,?,?,?)", _CARCINOMA)
            self.assertGreater(Path(f"{self.gwas}-wal").stat().st_size, 0)
            self.assertEqual(config.catalog_sig(str(self.gwas)), main)
            # As root, SQLite resets the WAL's owner whenever a reader opens it.
            # Such a touch is no new data and must not make a fresh page stale.
            touched = CatalogVersion.capture(str(self.gwas))
            os.chmod(f"{self.gwas}-wal", 0o600)
            self.assertEqual(CatalogVersion.capture(str(self.gwas)), touched)
            self.assertEqual(_news(25).insights[3].sensitivity, "serious")
            self.assertEqual(_error(_discover(**replay)), "invalid_continuation")

    def test_selection_change_takes_precedence(self):
        self.world(gwas=[_HEIGHT])
        genome = Path(self.paths["genome"])
        with config.session_scope() as session:
            session.initialize()
            replay = next_args(_news(3))
            replacement = self.root / "copy.db"
            shutil.copyfile(genome, replacement)
            replacement.replace(genome)
            self.replace_mirror([_CARCINOMA])
            self.assertEqual(_error(_discover(**replay)), "reconnect_required")
        with config.session_scope() as session:
            session.initialize()
            self.assertEqual(_error(_discover(**replay)), "invalid_continuation")
            self.assertEqual(_news(25).insights[3].sensitivity, "serious")

    def test_readability_changes_without_replacement(self):
        self.world(gwas=[_HEIGHT])
        readable = next_args(_news(1))  # rs1815739, a readable zero-hit lookup
        stamp = config.catalog_sig(str(self.gwas))
        with (patch.object(discovery, "_gwas_select", side_effect=sqlite3.OperationalError),
              patch.object(discovery._log, "exception")):
            first = _news(1)
            degraded = next_args(first)
            second = _discover(**degraded)
            self.assertEqual(_ids(second), ["rs101"])
            for page in (first, second):
                self.assertTrue(any("mirror unreadable" in n for n in page.notes))
                self.assertEqual(page.insights[0].evidence.associations, [])
            changed = _discover(**readable)
        self.assertEqual(config.catalog_sig(str(self.gwas)), stamp)
        self.assertEqual(_discover(**readable).insights[0].evidence.associations[0].trait, _HEIGHT[2])
        for direction, result in (("loss", changed), ("recovery", _discover(**degraded))):
            with self.subTest(direction=direction):
                self.assertEqual(_error(result), "invalid_continuation")

    def test_genoset_page_skips_the_mirror(self):
        self.world(gwas=[_HEIGHT])
        page = _news(1)
        for expected in _GOOD.split()[1:7]:
            with patch.object(discovery, "_gwas_select", wraps=discovery._gwas_select) as lookup:
                page = _discover(**next_args(page))
                self.assertEqual(_ids(page), [expected])
                self.assertEqual([list(c.args[1]) for c in lookup.call_args_list],
                                 [] if expected == "gs1" else [[expected]])


class MirrorSchedules(World):
    """Use immutable targets so that A → B → A restores the original file stamp."""

    def setUp(self):
        super().setUp()
        self.world()
        bed = self.root / "coverage.bed"
        bed.write_text("chr1\t1\t10\t30\n")
        build_callable_regions.build(bed, self.paths["genome"])
        with closing(sqlite3.connect(self.paths["genome"])) as db:
            self.assertEqual(coverage_metadata(db)[0], "provided")
        # rs101 comes from surprising, rs105 only from good_news in highlights.
        for release in ("A", "B"):
            build_gwas_mirror(self.root / release, [_HEIGHT, ("rs105", *_HEIGHT[1:])],
                              release=release)

    def select(self, release):
        if release == "absent":
            self.gwas.unlink(missing_ok=True)
        else:
            link = self.root / "next"
            link.symlink_to(self.root / release)
            link.replace(self.gwas)

    def test_bind_lookup_and_return(self):
        for start, lookup, end in product(("A", "B", "absent"), repeat=3):
            with self.subTest(bind=start, lookup=lookup, end=end):
                self.select(start)
                replay = next_args(_news(1))
                page, opened = self.read_during_changes(replay, lookup, end)
                if _error(page):
                    self.assertEqual(_error(page), "invalid_continuation")
                    self.assertFalse(start == lookup == end)
                    continue
                self.assertEqual(_ids(page), ["rs101"])
                statements = page.insights[0].evidence.associations
                self.assertEqual([a.release for a in statements],
                                 [] if start == "absent" else [start], f"opened {opened}")
                self.assertEqual(set(opened), {start}, f"opened {opened}")
                self.assertEqual(any("mirror not built" in n for n in page.notes),
                                 start == "absent")

    def read_during_changes(self, replay, lookup, end):
        # The worker may open a snapshot at bind or later. Observe the actual
        # connection, independently of the link visible at either barrier.
        connect = config.connect_ro
        opened = []

        def observe(label):
            try:
                db = connect(label)
            except NotFound:
                if label == "gwas":
                    opened.append("absent")
                raise
            if label == "gwas":
                opened.append(db.execute("SELECT value FROM gwas_meta WHERE key='release'").fetchone()[0])
            return db

        gate = Barrier(2, timeout=10)
        read = discovery._discover_genotype_lenses

        def guarded(*args, **kwargs):
            gate.wait()
            gate.wait()
            try:
                return read(*args, **kwargs)
            finally:
                gate.wait()
                gate.wait()

        with (ThreadPoolExecutor(max_workers=1) as pool,
              patch.object(config, "connect_ro", side_effect=observe),
              patch.object(discovery, "_discover_genotype_lenses", side_effect=guarded)):
            result = pool.submit(_discover, **replay)
            for version in (lookup, end):
                gate.wait()
                self.select(version)
                gate.wait()
            return result.result(timeout=10), opened

    def test_lock_released_between_highlights_sources(self):
        self.select("A")
        connect = config.open_catalog
        rank = discovery._discover_genotype_lenses
        ranked = []
        with closing(sqlite3.connect(self.root / "A", check_same_thread=False)) as writer:
            writer.execute("BEGIN EXCLUSIVE")

            def immediate(label, path):
                db = connect(label, path)
                if label == "gwas":
                    db.execute("PRAGMA busy_timeout=0")
                return db

            def unlock(lens, *args, **kwargs):
                result = rank(lens, *args, **kwargs)
                ranked.append((lens, result.gwas_note))
                if lens == "surprising":
                    writer.rollback()
                return result

            with (patch.object(config, "open_catalog", side_effect=immediate),
                  patch.object(discovery, "_discover_genotype_lenses", side_effect=unlock),
                  patch.object(discovery._log, "exception")):
                page = _discover(lens="highlights", limit=3)
        self.assertEqual([lens for lens, _ in ranked], ["surprising", "good_news"])
        self.assertTrue(all(note and "mirror unreadable" in note for _, note in ranked))
        self.assertEqual(_ids(page), ["rs1815739", "rs101", "rs105"])
        self.assertFalse(any(i.evidence.associations for i in page.insights))
        self.assertEqual(_error(_discover(**next_args(page))), "invalid_continuation")
        fresh = _discover(lens="highlights", limit=3)
        self.assertEqual([i.id for i in fresh.insights if i.evidence.associations],
                         ["rs101", "rs105"])

    def test_failed_genotype_lens_keeps_sibling_evidence(self):
        self.select("A")
        rank = discovery._discover_genotype_lenses

        def fail_surprising(lens, *args, **kwargs):
            if lens == "surprising":
                raise sqlite3.DatabaseError("synthetic failing annotation query")
            return rank(lens, *args, **kwargs)

        with (patch.object(discovery, "_discover_genotype_lenses", side_effect=fail_surprising),
              patch.object(discovery._log, "exception")):
            page = _discover(lens="highlights", limit=25)
        self.assertTrue(any("surprising source unavailable" in n for n in page.notes))
        self.assertEqual([(i.id, a.release) for i in page.insights
                          for a in i.evidence.associations], [("rs101", "A"), ("rs105", "A")])

    def test_highlights_cannot_mix_source_reads(self):
        self.select("A")
        read = discovery._discover_genotype_lenses

        def advance(lens, *args, **kwargs):
            result = read(lens, *args, **kwargs)
            if lens == "surprising":
                self.select("B")
            return result

        with patch.object(discovery, "_discover_genotype_lenses", side_effect=advance):
            page = _discover(lens="highlights", limit=25)
        if _error(page):
            self.assertEqual(_error(page), "invalid_continuation")
        else:
            self.assertEqual([(i.id, a.release) for i in page.insights
                              for a in i.evidence.associations], [("rs101", "A"), ("rs105", "A")])


# Distinct positions, genes and magnitudes make every sort independently visible.
_SECOND = "café — " + "漢" * 395
_ORDERS = {"magnitude_desc": "cdab", "magnitude_asc": "abdc",
           "gene": "cabd", "chrom_pos": "abcd"}


def _row(number, summary, genotype, gene, mag, text, pmid):
    rsid = f"rs{number}"
    return dict(type="snpedia", id=rsid, variant_id=rsid, summary=summary, content=text,
                pmids=[pmid], gene=gene, chrom="1", pos=number, genotype=genotype,
                magnitude=mag, repute="Good", population=None, population_geno_freq=None,
                rarity_phrase=None, frequency_flag=None, year=None, journal=None, pub_types=None,
                evidence_tier=None, evidence_label=None, retracted=None, clump_id=None,
                clump_size=1, clump_members=None, clump_note=None,
                call=dict(dp=40, gq=99, filter="PASS", low_confidence=False))


_TRUTH = {
    "a": _row(1, "a", "(A;G)", "B", 1.0, "first", "11"),
    "b": _row(1, "b", "(G;A)", "B", 1.0, "first", "11"),
    "c": _row(2, "c", "(A;G)", "A", 3.0, _SECOND, "22"),
    "d": _row(3, "d", "(A;G)", "C", 2.0, "third", "33"),
}


def _seed_rows(paths):
    with closing(sqlite3.connect(paths["genome"])) as db, db:
        db.execute("DELETE FROM variants WHERE chrom='1'")
        db.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,dp,gq,filter) "
                       "VALUES ('1',?,?,'A','G','0/1',40,99,'PASS')",
                       [(1, "rs1"), (2, "rs2"), (3, "rs3")])
    with closing(sqlite3.connect(paths["snpedia"])) as db, db:
        db.executemany("INSERT INTO genotype_attrs VALUES (?,?,?,?,'Good',?,'plus')", [
            ("rs1", "A", "G", 1, "a"), ("rs1", "G", "A", 1, "b"),
            ("rs2", "A", "G", 3, "c"), ("rs3", "A", "G", 2, "d")])
        db.executemany("INSERT INTO gene_lookup VALUES (?,?)",
                       [("rs1", "B"), ("rs2", "A"), ("rs3", "C")])
        for n, text in enumerate(("first", _SECOND, "third"), start=1):
            db.execute("INSERT INTO snpedia_pages VALUES (?,?,NULL,?)",
                       (100 + n, f"Rs{n}", json.dumps({"revisions": [{"*": text}]})))
            db.execute("INSERT INTO snpedia_references VALUES (?,?)", (100 + n, str(n * 11)))


class VariantLock(World):
    def test_contention_after_validation_and_same_session_recovery(self):
        self.world()
        def lookup():
            return asyncio.run(tools.query_variant(chrom="1", pos=1010))

        with config.session_scope() as session:
            session.initialize()
            expected = lookup()
            self.assertEqual(expected.variants[0].rsid, "rs101")
            for sustained in (False, True):
                with self.subTest(sustained=sustained):
                    self.check_writer(lookup, expected, sustained)

    def check_writer(self, lookup, expected, sustained):
        original = config.connect_ro
        with ThreadPoolExecutor(1) as pool:
            verified, locked, release = Event(), Event(), Event()

            def writer():
                with closing(sqlite3.connect(self.paths["genome"])) as db:
                    self.assertTrue(verified.wait(5))
                    db.execute("BEGIN EXCLUSIVE")
                    locked.set()
                    self.assertTrue(release.wait(5))
                    db.rollback()

            def blocked(label):
                db = original(label)
                if label == "genome":
                    db.execute("PRAGMA busy_timeout=1000")
                    verified.set()
                    self.assertTrue(locked.wait(5))
                    if not sustained:
                        release.set()
                return db

            task = pool.submit(writer)
            try:
                with patch.object(config, "connect_ro", side_effect=blocked):
                    result = lookup()
                if sustained:
                    self.assertEqual(result.entity, "variant")
                    self.assertIn("busy", result.message)
                else:
                    self.assertEqual(result, expected)
            finally:
                release.set()
                task.result(timeout=5)
            self.assertEqual(lookup(), expected)


class FindingRows(World):
    def setUp(self):
        super().setUp()
        self.world()
        _seed_rows(self.paths)

    def check_rows(self, actual, order):
        # JSON spelling distinguishes true, 1 and 1.0 even though Python does not.
        expected = [_TRUTH[key] for key in order]
        self.assertEqual([r["summary"] for r in actual], list(order))
        self.assertEqual([(r["content"], r["pmids"]) for r in actual],
                         [(r["content"], r["pmids"]) for r in expected])
        self.assertEqual(json.dumps(actual, sort_keys=True), json.dumps(expected, sort_keys=True))

    def traverse(self, order_by, limit, cap, reverse):
        original = config.connect_ro
        page_no = 0

        def connect(label):
            db = original(label)
            if label == "snpedia" and reverse(page_no):
                db.execute("PRAGMA reverse_unordered_selects=ON")
            return db

        rows = []
        args = dict(chrom="1", order_by=order_by, limit=limit)
        shed = False
        with budget(cap), patch.object(config, "connect_ro", side_effect=connect):
            while len(rows) < 4:
                page = asyncio.run(tools.query_findings(**args))
                self.assertIsInstance(page, FindingsOut)
                self.assertEqual(page.total_matches, 4)
                self.assertLessEqual(len(page.model_dump_json()), cap)
                body = json.loads(page.model_dump_json())
                self.assertTrue(body["findings"])
                self.assertLessEqual(len(body["findings"]), limit)
                if not body["truncated"]:
                    self.assertEqual(len(body["findings"]), min(limit, 4 - len(rows)))
                shed |= body["truncated"]
                rows.extend(body["findings"])
                page_no += 1
                if len(rows) < 4:
                    self.assertTrue(page.more_results)
                    args = next_args(page)
                    self.assertEqual(args["offset"], len(rows))
                else:
                    self.assertIsNone(page.more_results)
        self.assertEqual(shed, cap < 100_000)
        self.check_rows(rows, _ORDERS[order_by])

    def test_annotation_prose_uses_bound_catalog_during_symlink_round_trip(self):
        mirror = Path(self.paths["snpedia"])
        first = self.root / "original"
        second = self.root / "replacement"
        mirror.rename(first)
        mirror.symlink_to(first)
        shutil.copyfile(first, second)
        with closing(sqlite3.connect(second)) as db, db:
            db.execute("UPDATE snpedia_pages SET raw_json=? WHERE title='Rs1'",
                       (json.dumps({"revisions": [{"*": "wrong prose"}]}),))
        attach = findings._attach_content_and_pmids

        def swap(rows):
            mirror.unlink()
            mirror.symlink_to(second)
            try:
                attach(rows)
            finally:
                mirror.unlink()
                mirror.symlink_to(first)

        with patch.object(findings, "_attach_content_and_pmids", side_effect=swap):
            page = asyncio.run(tools.query_findings(chrom="1", order_by="chrom_pos"))
        self.check_rows([row.model_dump() for row in page.findings], "abcd")

    def test_keyword_selects_own_summary_or_shared_page(self):
        from build_search_index import build_snpedia_fts

        path = self.paths["snpedia"]
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("UPDATE genotype_attrs SET summary='Needle amber' "
                       "WHERE rsid='rs1' AND allele1='A'")
            db.execute("INSERT INTO genotype_attrs VALUES "
                       "('rs1','A','A',1,'Good','ivory non-carried','plus')")
        truth = [_TRUTH["a"] | {"summary": "Needle amber"}, _TRUTH["b"]]
        for indexed in (False, True):
            if indexed:
                with closing(sqlite3.connect(path)) as db, db:
                    build_snpedia_fts(db)
            for keyword, expected in (("nEeDle", truth[:1]), ("N_ed%e", truth[:1]),
                                      ("ivory", []), ("first", truth),
                                      (["needle", "first"], truth)):
                with self.subTest(indexed=indexed, keyword=keyword):
                    args = dict(rsid="rs1", keyword=keyword, limit=1)
                    actual = []
                    while True:
                        page = asyncio.run(tools.query_findings(**args))
                        self.assertIsInstance(page, FindingsOut)
                        self.assertEqual(page.total_matches, len(expected))
                        actual.extend(f.model_dump() for f in page.findings)
                        if not page.more_results:
                            break
                        self.assertLess(len(actual), len(expected))
                        args = next_args(page)
                        self.assertEqual(args["offset"], len(actual))
                    self.assertEqual(json.dumps(actual, sort_keys=True),
                                     json.dumps(expected, sort_keys=True))

    def test_single_row_pages_without_perturbation(self):
        for sort in _ORDERS:
            with self.subTest(sort=sort):
                self.traverse(sort, 1, 100_000, lambda _: False)

    def test_unpaged(self):
        for sort, reversed_scan in product(_ORDERS, (False, True)):
            with self.subTest(sort=sort, reverse=reversed_scan):
                self.traverse(sort, 25, 100_000, lambda _, flag=reversed_scan: flag)

    def test_reverse_scan_between_pages(self):
        for sort, (limit, cap) in product(_ORDERS, ((1, 100_000), (3, 100_000), (3, 1900))):
            with self.subTest(sort=sort, limit=limit, cap=cap):
                self.traverse(sort, limit, cap, lambda n: n % 2 == 1)

    def test_oversize_and_exact_fetch(self):
        with budget(350):
            error = asyncio.run(tools.query_findings(chrom="1", limit=1))
            self.assertEqual(_error(error), "response_too_large")
            self.assertIn("query_findings(rsid='rs2')", error.suggestion)
            exact = asyncio.run(tools.query_findings(rsid="rs2"))
        self.assertGreater(len(exact.model_dump_json()), 350)
        self.assertIsNone(exact.more_results)
        self.check_rows(json.loads(exact.model_dump_json())["findings"], "c")

    def test_non_ascii_character_boundary(self):
        def query():
            return asyncio.run(tools.query_findings(chrom="1", min_magnitude=3))
        text = query().model_dump_json()
        self.assertGreater(len(text.encode()), len(text))
        with budget(len(text)):
            page = query()
            self.assertEqual(page.model_dump_json(), text)
            self.check_rows(json.loads(text)["findings"], "c")
        with budget(len(text) - 1):
            self.assertEqual(_error(query()), "response_too_large")
