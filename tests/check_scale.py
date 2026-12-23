"""Linux upload benchmark. Run with python -m tests.check_scale in a clean checkout."""

import argparse
import asyncio
from contextlib import closing, contextmanager
import gc
import gzip
import io
import json
import math
import os
from pathlib import Path
import resource
import secrets
import shutil
import sqlite3
from statistics import median
import subprocess
import sys
import tarfile
import tempfile
import time

if __package__:
    from . import bench_read_cost as oracle
else:
    import bench_read_cost as oracle

BASE = "7dda8acef33527ac997a03a8239eba7dea2f1887"
VARIANTS = 4_000_000
RUNS = 5
CHROMS = range(1, 23)
HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]


# Declared by the driver, never inferred from the response under test.
LEGACY = "legacy-9"
PREVIOUS = "previous-11"
CURRENT = "current-9"
HISTORICAL = {BASE, "12ce32d1d9d02051c576012bdd353cfd964ad151",
              "65d5c7f9f3b45e3678af89d946da6cb104056c70", "a55072c1d66e4bfdfee66df83fff086ae36ceb49"}
ROWS = (
    ("normalize", "Normalize"), ("annotate", "Annotate rsIDs"),
    ("build_db", "Build database"), ("callable", "Callable regions"),
    ("catalogs", "Prepare catalogs"), ("prs_precompute", "PRS precompute"),
    ("allele_freq", "Allele frequencies"), ("genome_summary", "Genome summary"),
    ("pmids", "Find PubMed IDs"),
)
# Uploads used to fetch articles in two more steps.
ARTICLES = (("metadata", "PubMed metadata"), ("fulltext", "Full text"))
LAYOUTS = {LEGACY: ROWS[:6] + ROWS[8:] + ARTICLES, PREVIOUS: ROWS + ARTICLES, CURRENT: ROWS}


def skipped(layout):
    """Steps without work in the fixture: genosets are ready and no articles are requested."""
    return {"catalogs"} if layout == CURRENT else {"catalogs", *dict(ARTICLES)}


def baseline_layout(revision, declared=None):
    if revision in HISTORICAL:
        expected = LEGACY
    elif revision in (oracle.R, oracle.B):
        expected = PREVIOUS
    else:
        oracle.current_version(revision, ROOT)
        steps = subprocess.check_output(["git", "show", f"{revision}:upload_jobs.py"], cwd=ROOT, text=True)
        expected = PREVIOUS if "    FULLTEXT = auto()\n" in steps else CURRENT
    if declared is not None and declared != expected:
        raise ValueError("contradictory baseline phase layout")
    return expected


def validate_projection(view, outcomes, layout, *, recovered=False):
    expected = LAYOUTS[layout]
    if recovered and layout == LEGACY:
        expected = ()
    rows = [(row["key"], row["label"], row["status"]) for row in view["phases"]]
    if (view["state"], view["phase"]) != ("done", "" if recovered else "done"):
        raise AssertionError("unexpected visible job state")
    if rows != [(key, label, outcomes[key]) for key, label in expected]:
        raise AssertionError(f"unexpected {layout} phase projection: {rows}")
    if recovered and (view["elapsed_total"] is not None or any(
            row["elapsed"] is not None or "progress" in row for row in view["phases"])):
        raise AssertionError("recovered phase timing")


def trial_order(roles, repeat, start):
    """Alternate starts without changing the meaning of either role."""
    order = list(roles)
    if len(order) == 2 and (repeat % 2 == 0) != (start == "candidate"):
        order.reverse()
    return order


@contextmanager
def observe_gc(enabled):
    result = {}
    if not enabled:
        yield result
        return
    collections = 0
    gc_s = 0.0
    began = time.monotonic()

    def record(phase, _info):
        nonlocal collections, gc_s, began
        if phase == "start":
            began = time.monotonic()
        else:
            collections += 1
            gc_s += time.monotonic() - began

    started = time.monotonic()
    gc.callbacks.append(record)
    try:
        yield result
    finally:
        gc.callbacks.remove(record)
        wall = time.monotonic() - started
        result.update(collections=collections, wall_s=wall, gc_s=gc_s, non_gc_s=wall - gc_s)


def sites(n, chrom):
    return n // 22 + int(chrom <= n % 22)


def fixture(root, n):
    """Fixed A>G SNVs, alternating het/hom-alt. Only the first on each contig has an rsID."""
    from tests.test_e2e_ingest import GRCH37_CHR1_LENGTH, _write_fasta

    ref = root / "ref"
    ref.mkdir()
    fasta = ref / "GRCh37_chr.fa"
    catalog = ref / "dbsnp_GRCh37_chr.vcf"
    header = "##fileformat=VCFv4.2\n" + "".join(
        f"##contig=<ID=chr{c},length={GRCH37_CHR1_LENGTH if c == 1 else 5 * sites(n, c)}>\n"
        for c in CHROMS)
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    _write_fasta(fasta, {f"chr{c}": "A" * (5 * sites(n, c)) for c in CHROMS},
                 chr1_length=GRCH37_CHR1_LENGTH)
    catalog.write_text(header
                       + '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
                       '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total alleles">\n'
                       '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
                       + columns + "\n" + "".join(
                           f"chr{c}\t5\trs{1000000+c}\tA\tG\t.\tPASS\tAC=2;AN=8;AF=0.25\n" for c in CHROMS))
    for path, index in ((fasta, ["samtools", "faidx"]), (catalog, ["tabix", "-p", "vcf"])):
        subprocess.run(["bgzip", str(path)], check=True)
        subprocess.run([*index, str(path) + ".gz"], check=True)
    for ext in (".gz", ".gz.tbi"):
        shutil.copy(str(catalog) + ext, ref / ("1000G_phase3_sites_GRCh37_chr.vcf" + ext))
    data = root / "data"
    data.mkdir()
    with closing(sqlite3.connect(data / "snpedia_rsid2pmid.sqlite")) as db:
        db.execute("CREATE TABLE rsid2pmid (rsid TEXT, pmid TEXT)")
    with gzip.GzipFile(root / "scale.vcf.gz", "wb", compresslevel=1, mtime=0) as out:
        out.write((header + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                   '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
                   '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
                   + columns + "\tFORMAT\tSAMPLE\n").encode())
        for c in CHROMS:
            for i in range(1, sites(n, c) + 1):
                out.write(f"chr{c}\t{i*5}\t.\tA\tG\t60\tPASS\t.\tGT:DP:GQ\t{1-i%2}/1:30:99\n".encode())


def expected_query_rows(n):
    for chrom in CHROMS:
        for index in (1, 2, sites(n, chrom)):
            yield [1, "variant", "GRCh37", f"chr{chrom}", 5 * index, "A", "G",
                   "0/1" if index % 2 else "1/1", 30, 99, 60.0, "PASS",
                   f"rs{1000000+chrom}" if index == 1 else None]


def query_median(samples, n):
    expected = list(expected_query_rows(n))
    if len(samples) != len(expected):
        raise ValueError("incomplete typed query series")
    durations = []
    for sample, row in zip(samples, expected, strict=True):
        if oracle.canonical(sample["row"]) != oracle.canonical(row):
            raise ValueError("incorrect typed query row or coordinate")
        elapsed = sample["elapsed_s"]
        if type(elapsed) not in (int, float) or not math.isfinite(elapsed) or elapsed <= 0:
            raise ValueError("invalid typed query duration")
        durations.append(elapsed)
    return median(durations)


async def queries(n):
    from mcp_server.schemas import VariantsOut
    from mcp_server.tools import query_variant
    samples = []
    for expected in expected_query_rows(n):
        chrom, pos = expected[3:5]
        start = time.perf_counter()
        result = await query_variant(chrom=chrom.removeprefix("chr"), pos=pos)
        elapsed = time.perf_counter() - start
        if not isinstance(result, VariantsOut):
            raise AssertionError(f"unexpected lookup result for {chrom}:{pos}: {result}")
        row, = result.variants
        observed = [result.total_matches, result.status, result.query_build,
                    row.chrom, row.pos, row.ref, row.alt, row.gt, row.dp,
                    row.gq, row.qual, row.filter, row.rsid]
        if oracle.canonical(observed) != oracle.canonical(expected):
            raise AssertionError((observed, expected))
        samples.append({"elapsed_s": elapsed, "row": observed})
    return samples


def measure(n, layout, gc_diagnostics=False):
    # Import the snapshot under test, never modules or data from the caller's checkout.
    repo = Path.cwd()
    if repo == ROOT or not Path("scale.vcf.gz").is_file() or Path("uploads").exists():
        raise RuntimeError("run the benchmark from the parent process")
    sys.path.insert(0, str(repo))
    from fastapi.testclient import TestClient
    import webapp
    from mcp_server import config

    if Path(webapp.__file__).resolve().parent != repo or config.SCRIPT_DIR != repo:
        raise RuntimeError("worker imported code outside the trial archive")
    with (observe_gc(gc_diagnostics) as timing,
          TestClient(webapp.app, follow_redirects=False) as client, open("scale.vcf.gz", "rb") as vcf):
        client.cookies.set("genoscope_session", webapp.mcp_auth_server.make_session("benchmark"))
        start = time.perf_counter()
        reply = client.post("/upload", files={"file": ("scale.vcf.gz", vcf, "application/gzip")})
        if reply.status_code != 202:
            raise AssertionError(f"upload returned {reply.status_code}")
        job = reply.json()["job_id"]
        while (status := webapp._get(job))["state"] in ("queued", "running"):
            time.sleep(0.05)
        elapsed = time.perf_counter() - start
        path = webapp._job_dir(job)
        if status["state"] != "done":
            raise AssertionError(f"publication failed: {status.get('message')}")
        stamp = webapp._publication(path, validate_schema=True)
        db_path = webapp._result_db(path)
        if not isinstance(stamp, int) or stamp <= 0 or config.genome_db_path() != str(db_path):
            raise AssertionError("the completed upload was not published and selected")
        outcomes = {key: value for key, (value, _) in sorted(status["phase_outcomes"].items())}
        required = {"normalize", "annotate", "build_db", "callable", "allele_freq", "genome_summary", "pmids"}
        idle = skipped(layout) | {"prs_precompute"}
        if outcomes != {**dict.fromkeys(required, "done"), **dict.fromkeys(idle, "skipped")}:
            raise AssertionError(f"unexpected pipeline outcomes: {outcomes}")
        view = client.get(f"/status/{job}").json()
        validate_projection(view, outcomes, layout)
        with closing(sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            counts = db.execute("SELECT COUNT(*), COUNT(rsid) FROM variants").fetchone()
            if counts != (n, 22):
                raise AssertionError(f"unexpected variant counts: {counts}")
        samples = asyncio.run(queries(n))
    # Linux ru_maxrss reports the largest process, including reaped children.
    peak = max(resource.getrusage(who).ru_maxrss for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    Path("measure.json").write_text(json.dumps(dict(
        upload_s=elapsed, peak_kib=peak, query_s=query_median(samples, n), published=True,
        variant_rows=counts[0], rsid_rows=counts[1], phases=outcomes, phase_layout=layout, typed_queries=len(samples),
        projection=[[row["key"], row["label"], row["status"]] for row in view["phases"]],
        query_samples=samples, genome=str(db_path.relative_to(repo)),
        **({"gc": timing} if gc_diagnostics else {}),
    )))


def trial(work, revision, n, layout, files, gc_diagnostics=False):
    from tests.check_prs_scale import file_hash
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        repo = Path(tmp)
        with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(
                ["git", "archive", revision], cwd=ROOT))) as archive:
            archive.extractall(repo, filter="data")
        shutil.copytree(work / "fixture", repo, dirs_exist_ok=True)
        env = dict(PATH=os.environ["PATH"], HOME=tmp, TMPDIR=tmp, LC_ALL="C.UTF-8",
                   PYTHONHASHSEED="37", PYTHONNOUSERSITE="1", PYTHONPATH=str(HERE.parent / "isolated"),
                   GENOSCOPE_REQUIRE_AUTH="1", GENOSCOPE_AS_SIGNING_KEY=secrets.token_hex(32),
                   GENOSCOPE_ALLOWED_SUBJECTS="benchmark", GENOSCOPE_USAGE_LOG="off")
        command = [sys.executable, HERE, "--worker", "--variants", str(n), "--phase-layout", layout]
        if gc_diagnostics:
            command.append("--gc-diagnostics")
        subprocess.run(command, cwd=repo, env=env, check=True, timeout=1500)
        metrics = json.loads((repo / "measure.json").read_text())
        metrics["files"] = {name: dict(bytes=(repo/name).stat().st_size, sha256=file_hash(repo/name))
                            for name in files}
        oracle.exact(metrics["files"], files, "copied light input files")
        metrics["verifier"] = oracle.verify_child(repo, repo/metrics.pop("genome"), n, revision)
        return metrics


LIGHT_FORMAT = "genoscope-light-scale-v2"


def summarize(results):
    medians = {role: {key: median(run[key] for run in runs)
                      for key in ("upload_s", "peak_kib", "query_s")}
               for role, runs in results.items()}
    warnings = sorted(key for key, base in medians["baseline"].items()
                      if medians["candidate"][key] / base - 1 > 0.20)
    return dict(values=medians, warnings=warnings)


def benchmark(n, baseline, declared, start="baseline", gc_diagnostics=False, runner_id="local", prepare=False):
    from tests import check_prs_scale as scored
    try:
        baseline = subprocess.check_output(
            ["git", "rev-parse", "--verify", "--end-of-options", f"{baseline}^{{commit}}"],
            cwd=ROOT, text=True, stderr=subprocess.PIPE,
        ).strip()
    except subprocess.CalledProcessError as exc:
        raise SystemExit(f"invalid local baseline revision: {baseline!r}") from exc
    oracle.require_isolation()
    cpus = sorted(os.sched_getaffinity(0))[:2]
    if len(cpus) != 2:
        raise RuntimeError("two CPUs required")
    os.sched_setaffinity(0, cpus)
    candidate = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    layouts = {"baseline": baseline_layout(baseline, declared), "candidate": baseline_layout(candidate)}
    roles = {"baseline": baseline, "candidate": candidate}
    if baseline == candidate:
        raise ValueError("paired revisions must be distinct")
    results = {"baseline": [], "candidate": []}
    truth = {role: oracle.expected(n, revision) for role, revision in roles.items()}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        source = work / "fixture"
        source.mkdir()
        fixture(source, n)
        conf = dict(format=LIGHT_FORMAT, variants=n, revisions=roles, pairs=RUNS, start=start,
                    hash_seed=37, gc_diagnostics=gc_diagnostics, layouts=layouts,
                    runner=scored.versions(cpus, runner_id, source), harness=scored.harness_fingerprints())
        inputs = dict(files=scored.fingerprints(source), work=truth)
        if prepare:
            print(json.dumps(dict(configuration=conf, fixture=inputs), sort_keys=True))
            return
        scored.emit("configuration", **conf)
        scored.emit("fixture", **inputs)
        for index in range(1, RUNS + 1):
            for name in trial_order(roles, index, start):
                revision = roles[name]
                try:
                    metrics = trial(work, revision, n, layouts[name], inputs["files"], gc_diagnostics)
                except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
                    raise RuntimeError(f"{name} trial {index} ({revision}): {exc}") from exc
                if (metrics["typed_queries"] != len(metrics["query_samples"])
                        or metrics["query_s"] != query_median(metrics["query_samples"], n)):
                    raise ValueError(f"{name} trial {index}: typed query measurements disagree")
                oracle.check_observation(metrics["verifier"], truth[name])
                metrics.update(role=name, repeat=index, revision=revision, run_id=secrets.token_hex(16))
                results[name].append(metrics)
                scored.emit("trial", **metrics)
    summary = summarize(results)
    scored.emit("medians", **summary)
    for key in summary["warnings"]:
        print(f"::warning::{key} exceeds 20%", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", type=int, default=VARIANTS, help="smaller counts for smoke runs")
    parser.add_argument("--baseline", default=BASE, help="local comparison revision (default: %(default)s)")
    parser.add_argument("--baseline-layout", choices=LAYOUTS, help="override baseline phase layout")
    parser.add_argument("--phase-layout", choices=LAYOUTS, default=CURRENT, help=argparse.SUPPRESS)
    parser.add_argument("--start", choices=("baseline", "candidate"), default="baseline",
                        help="role run first in the first pair")
    parser.add_argument("--gc-diagnostics", action="store_true", help="time in-process Python garbage collection")
    parser.add_argument("--prepare", action="store_true", help="write the independent fixture expectation")
    parser.add_argument("--runner-id", default="local")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not 66 <= args.variants <= VARIANTS:
        parser.error("expected 66 to 4000000 variants")
    if args.worker:
        measure(args.variants, args.phase_layout, args.gc_diagnostics)
    else:
        benchmark(args.variants, args.baseline, args.baseline_layout, args.start, args.gc_diagnostics,
                  args.runner_id, args.prepare)
