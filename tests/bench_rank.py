"""Experimental, mergeable binary score accumulator for the synthetic BUILD pilot.

The two totals are integer multiples of 2**-2148, the smallest exact product of
two finite binary64 values. The scaled integers grow with the log of the term
count and are rounded only when exporting a score. This implementation has no
production callers.

On a reserved, network-isolated Linux host run, for example:

    python -m tests.bench_rank --baseline BASE_SHA --candidate CANDIDATE_SHA \
        --scratch /absolute/on-disk/path --cases dyadic600 --pairs 5 --workers 2

The timed region covers the native panel reader, partitioned reduction, target,
lattice and rank. Both roles use the same conductor. The candidate accumulator
comes from its archive. A rejected baseline or candidate stops the block;
its receipt is diagnostic, never a successful matched timing.
"""


import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import closing
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import signal
import sqlite3
import subprocess
import sys
import tarfile
import tempfile
import time
from uuid import uuid4


class BinaryTotals:
    def __init__(self) -> None:
        self.raw = 0
        self.scale = 0

    def add(self, weight: float, dosage: float) -> None:
        w, wd = weight.as_integer_ratio()
        d, dd = dosage.as_integer_ratio()
        term = (w * d) << (2150 - wd.bit_length() - dd.bit_length())
        self.raw += term
        self.scale += abs(term)

    def merge(self, other: "BinaryTotals") -> None:
        self.raw += other.raw
        self.scale += other.scale

    def export(self) -> tuple[float, float]:
        return self.raw / (1 << 2148), self.scale / (1 << 2148)


def _panel_partition(args):
    import numpy as np
    import build_prs_distributions as builder

    terms, kind, n, sites = args
    totals = [BinaryTotals() for _ in range(n)]
    for term in terms:
        weight = math.log(term.weight) if kind in ("OR", "HR") else term.weight
        # The unit-weight contribution is the native harmonized, imputed dosage.
        doses = builder._accumulate([term._replace(weight=1.)], "beta", np.zeros(n), sites, {})
        for total, dosage in zip(totals, doses, strict=True):
            total.add(weight, float(dosage))
    return totals


def single_model_panel(prs_db, panel_path, workers):
    """Native VCF reader and dosage rules, exact reduction on one synthetic score."""
    import build_prs_distributions as builder

    model, = builder.load_models(prs_db, fill_eaf=True).values()
    terms = model["variants"]
    positions = {(builder.chrom_key(t.chrom), t.pos) for t in terms}
    samples, sites = builder.read_panel(panel_path, positions)
    chunks = [(terms[i::workers], model["weight_type"], len(samples), sites)
              for i in range(workers)]
    combined = [BinaryTotals() for _ in samples]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for future in as_completed([pool.submit(_panel_partition, chunk) for chunk in chunks]):
            for total, part in zip(combined, future.result(), strict=True):
                total.merge(part)
    return [total.export() for total in combined]


CASES = {
    "dyadic600": (.125,) * 600,
    "decimal120": (.1,) * 120,
    "decimal600": (.1,) * 600,
    "signed600": (.1, -.2, .001, -.001, 1e-17, .3, -.01, .2, .01, -.1, -1e-17, -.3) * 50,
}
MEMBERS = 503


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fingerprint(root):
    """Include filenames and bytes, including unexpected added files."""
    entries = {}
    for path in sorted(root.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"unbound symlink in trial inputs: {path}")
        if path.is_file():
            entries[str(path.relative_to(root))] = digest_file(path)
    return hashlib.sha256(encoded(entries)).hexdigest()


def schedule(cases, pairs):
    if (pairs < 1 or not cases or len(set(cases)) != len(cases)
            or not set(cases) <= CASES.keys()):
        raise ValueError("invalid pilot schedule")
    return [(case, pair, role) for case in cases for pair in range(1, pairs + 1)
            for role in (("baseline", "candidate") if pair % 2 else ("candidate", "baseline"))]


def make_corpus(root, weights):
    root.mkdir()
    with closing(sqlite3.connect(root / "model.db")) as db, db:
        db.execute("CREATE TABLE prs_scores(score_id,weight_type)")
        db.execute("INSERT INTO prs_scores VALUES ('P','beta')")
        db.execute("CREATE TABLE prs_models(score_id,chrom,pos,effect_allele,other_allele,"
                   "weight REAL,effect_allele_freq REAL,ref_allele)")
        db.executemany("INSERT INTO prs_models VALUES ('P','1',?,'G','A',?,0,'A')",
                       enumerate(weights, 1))
    with (root / "panel.vcf").open("w") as stream:
        names = "\t".join(f"s{i}" for i in range(MEMBERS))
        stream.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                     + names + "\n")
        genotypes = "\t".join(["0/0"]*3 + ["0/1"]*(MEMBERS-3))
        for pos in range(1, len(weights) + 1):
            stream.write(f"1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{genotypes}\n")
    (root / "target.json").write_bytes(encoded([[i, "0/1"] for i in range(1, len(weights)+1)]))


def projection(panel, lattice, target, used, rank):
    return dict(panel_sha256=hashlib.sha256(encoded(panel)).hexdigest(),
                lattice_sha256=hashlib.sha256(encoded(lattice)).hexdigest(),
                members=len(panel), used=used, raw=target[0], scale=target[1], rank=rank)


def expected(case):
    weights = list(map(Fraction, CASES[case]))
    exact = (float(sum(weights)), float(sum(map(abs, weights))))
    panel = [(0., 0.)]*3 + [exact]*(MEMBERS-3)
    lattice = sorted(x[0] for x in panel)
    tol = 8 * Fraction(math.ulp(exact[1]))
    delta = [Fraction(x) - Fraction(exact[0]) for x in lattice]
    below, tied = sum(d < -tol for d in delta), sum(abs(d) <= tol for d in delta)
    rank = max(1, min(999, round(Fraction(500*(2*below+tied), MEMBERS)))) / 10
    return projection(panel, lattice, exact, len(weights), rank)


def native_partition(args):
    import build_prs_distributions as builder
    import numpy as np

    terms, sites, n = args
    raw = builder._accumulate(terms, "beta", np.zeros(n), sites, {})
    positive = [term._replace(weight=abs(term.weight)) for term in terms]
    scale = builder._accumulate(positive, "beta", np.zeros(n), sites, {})
    return raw, scale


def native_panel(db, vcf, workers):
    import build_prs_distributions as builder
    import numpy as np

    model, = builder.load_models(db, fill_eaf=True).values()
    terms = model["variants"]
    names, sites = builder.read_panel(vcf, {(builder.chrom_key(t.chrom), t.pos) for t in terms})
    raw, scale = np.zeros(len(names)), np.zeros(len(names))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(native_partition, (terms[i::workers], sites, len(names)))
                   for i in range(workers)]
        for future in as_completed(futures):
            r, s = future.result()
            raw += r
            scale += s
    return list(zip(raw.tolist(), scale.tolist(), strict=True))


def trial(slot, corpus, workers):
    """One fresh child interpreter. Its import root is the selected Git archive."""
    import build_prs_distributions as builder
    import numpy as np
    from mcp_server import scoring

    source = Path.cwd()
    if not all(Path(mod.__file__).resolve().is_relative_to(source) for mod in (builder, scoring)):
        raise ValueError("trial imported source outside the requested revision")
    role = slot["role"]
    if role == "candidate":
        from tests import bench_rank as candidate
        if not Path(candidate.__file__).resolve().is_relative_to(source):
            raise ValueError("unbound candidate accumulator")
    started = time.monotonic_ns()
    model, vcf = str(corpus / "model.db"), str(corpus / "panel.vcf")
    panel = (native_panel(model, vcf, workers) if role == "baseline"
             else candidate.single_model_panel(model, vcf, workers))
    with closing(sqlite3.connect(Path(model).as_uri()+"?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        terms = list(db.execute("SELECT * FROM prs_models ORDER BY pos"))
    calls = {("1", i): [scoring.GenomeCall("A", "G", gt)] for i, gt in
             json.loads((corpus / "target.json").read_bytes())}
    if role == "baseline":
        score = scoring.score_evidence(terms, calls, "beta")
        raw, scale, used = score.raw, score.abs_sum, score.counts.used
    else:
        total = candidate.BinaryTotals()
        used = 0
        for term in terms:
            evidence = scoring.site_evidence(term, calls[("1", term["pos"])], None)
            used += evidence.source == "observed"
            total.add(term["weight"], evidence.dosage)
        raw, scale = total.export()
    lattice = builder._lattice(np.asarray([r for r, _ in panel]))
    rank = scoring.prs_percentile(raw, lattice, scale)
    elapsed = time.monotonic_ns() - started
    own, child = (resource.getrusage(k) for k in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    return dict(slot=slot, result=projection(panel, lattice, (raw, scale), used, rank),
                resources=dict(elapsed_ns=elapsed, self_maxrss_kib=own.ru_maxrss,
                               child_maxrss_kib=child.ru_maxrss, self_cpu_s=own.ru_utime+own.ru_stime,
                               child_cpu_s=child.ru_utime+child.ru_stime),
                pid=os.getpid(), numpy=np.__version__)


def validate_trial(slot, receipt, truth, before, after, max_rss_kib):
    if before != after:
        raise ValueError("source, harness or corpus identity changed")
    if receipt.get("slot") != slot:
        raise ValueError("missing or substituted trial")
    if encoded(receipt.get("result")) != encoded(truth):
        raise ValueError("incomplete or unsafe numerical result")
    usage = receipt.get("resources", {})
    for k in ("elapsed_ns", "self_maxrss_kib", "child_maxrss_kib"):
        if type(usage.get(k)) is not int or usage[k] <= 0:
            raise ValueError(f"missing resource witness: {k}")
    for k in ("self_cpu_s", "child_cpu_s"):
        if type(usage.get(k)) not in (int, float) or not math.isfinite(usage[k]) or usage[k] < 0:
            raise ValueError(f"invalid CPU witness: {k}")
    if max(usage["self_maxrss_kib"], usage["child_maxrss_kib"]) > max_rss_kib:
        raise ValueError("per-process RSS ceiling exceeded")


def validate_block(planned, attempts, truth, identity, max_rss_kib):
    if len(attempts) != len(planned) or len({s["event"] for s in planned}) != len(planned):
        raise ValueError("incomplete or repeated trial events")
    for slot, attempt in zip(planned, attempts, strict=True):
        if attempt.get("slot") != slot or "error" in attempt:
            raise ValueError("rejected or missing trial")
        validate_trial(slot, attempt.get("observed", {}), truth[slot["case"]],
                       identity, attempt.get("verified_inputs"), max_rss_kib)


def run_child(command, cwd, timeout):
    with subprocess.Popen(command, cwd=cwd, start_new_session=True, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as process:
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except BaseException:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.communicate()
            raise
        if process.returncode:
            raise subprocess.CalledProcessError(process.returncode, command, stdout, stderr)
        return json.loads(stdout)


def cgroup_readings():
    # These are enclosing-cgroup counters; peak can include earlier work.
    # A dedicated per-trial cgroup is needed for exclusive peak attribution.
    lines = Path("/proc/self/cgroup").read_text().splitlines()
    for line in lines:
        if line.startswith("0::"):
            path = Path("/sys/fs/cgroup") / line[3:].lstrip("/")
            try:
                events = dict(line.split() for line in (path / "memory.events").read_text().splitlines())
                return dict(path=str(path), memory_peak_bytes=int((path / "memory.peak").read_text()),
                            events={name: int(value) for name, value in events.items()})
            except OSError:
                break
    return None


def bound_harness(driver):
    repo = driver.parents[1]
    revision = subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True).strip()
    committed = subprocess.check_output(["git", "-C", repo, "show", revision + ":tests/bench_rank.py"])
    if committed != driver.read_bytes():
        raise ValueError("commit the pilot harness before collecting trials")
    return revision


def archive(repo, revision, dest):
    commit = subprocess.check_output(
        ["git", "-C", repo, "rev-parse", "--verify", "--end-of-options", revision+"^{commit}"],
        text=True).strip()
    dest.mkdir()
    packed = dest.with_suffix(".tar")
    subprocess.run(["git", "-C", repo, "archive", "-o", packed, commit], check=True)
    with tarfile.open(packed) as tar:
        tar.extractall(dest, filter="data")
    packed.unlink()
    return commit


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--baseline", required=True, help="local Git revision")
    parser.add_argument("--candidate", required=True, help="local Git revision with exact pilot")
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--cases", nargs="+", choices=list(CASES), required=True)
    parser.add_argument("--pairs", type=int, required=True)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=2)
    parser.add_argument("--max-rss-kib", type=int, default=6*1024**2,
                        help="ceiling on individual process RSS (Linux KiB)")
    parser.add_argument("--timeout", type=int, default=300, help="seconds per child invocation")
    args = parser.parse_args()
    slots = schedule(args.cases, args.pairs)
    if not sys.platform.startswith("linux") or args.timeout < 1 or args.max_rss_kib < 1:
        parser.error("Linux and positive resource limits required")
    if not args.scratch.is_absolute():
        parser.error("--scratch requires an absolute path")
    args.scratch.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="rank-pilot-", dir=args.scratch))
    print(run, flush=True)
    driver = Path(__file__).resolve()
    repo = driver.parents[1]
    harness_revision = bound_harness(driver)
    revisions = {role: archive(repo, getattr(args, role), run / role) for role in ("baseline", "candidate")}
    corpus = run / "inputs"
    corpus.mkdir()
    for case in args.cases:
        make_corpus(corpus / case, CASES[case])

    def identities():
        return dict(driver=digest_file(driver), baseline=fingerprint(run / "baseline"),
                    candidate=fingerprint(run / "candidate"), inputs=fingerprint(corpus))

    original = identities()
    planned = [dict(case=c, pair=p, role=r, workers=args.workers, event=uuid4().hex)
               for c, p, r in slots]
    manifest = dict(revisions=revisions, harness_revision=harness_revision, fingerprints=original, schedule=planned,
                    python=sys.version, executable=str(Path(sys.executable).resolve()), os=platform.platform(),
                    affinity=sorted(os.sched_getaffinity(0)), max_rss_kib=args.max_rss_kib,
                    timeout_seconds=args.timeout, oracle={c: expected(c) for c in args.cases})
    (run / "manifest.json").write_bytes(encoded(manifest))
    manifest_digest = digest_file(run / "manifest.json")
    with (run / "receipts.jsonl").open("xb") as receipts:
        for slot in planned:
            if identities() != original:
                raise ValueError("input drift before trial")
            role, case = slot["role"], slot["case"]
            command = [sys.executable, "-I", "-B", str(driver), "_trial", json.dumps(slot), str(corpus / case)]
            attempt = dict(slot=slot, command=command, cwd=str(run / role))
            try:
                attempt["cgroup_before"] = cgroup_readings()
                observed = run_child(command, run / role, args.timeout)
                attempt["cgroup_after"] = cgroup_readings()
                before, after = attempt["cgroup_before"], attempt["cgroup_after"]
                if before != after and (before is None or after is None or before["path"] != after["path"]
                                        or before["events"] != after["events"]):
                    raise ValueError("cgroup identity or memory pressure events changed")
                attempt["scratch_bytes_after"] = sum(p.stat().st_blocks * 512 for p in run.rglob("*")
                                                     if p.is_file())
                attempt["observed"] = observed
                verified = identities()
                attempt["verified_inputs"] = verified
                validate_trial(slot, observed, manifest["oracle"][case], original, verified,
                               args.max_rss_kib)
            except Exception as error:
                attempt["error"] = str(error)
                if isinstance(error, subprocess.CalledProcessError):
                    attempt["stderr"] = error.stderr
                receipts.write(encoded(attempt)+b"\n")
                raise
            receipts.write(encoded(attempt)+b"\n")
            receipts.flush()
    if digest_file(run / "manifest.json") != manifest_digest or identities() != original:
        raise ValueError("manifest or input identity changed")
    attempts = [json.loads(line) for line in (run / "receipts.jsonl").read_bytes().splitlines()]
    validate_block(planned, attempts, manifest["oracle"], original, args.max_rss_kib)
    (run / "complete.json").write_bytes(encoded(dict(trials=len(planned),
        manifest=digest_file(run / "manifest.json"), receipts=digest_file(run / "receipts.jsonl"))))


if __name__ == "__main__":
    if sys.argv[1:2] == ["_trial"]:
        sys.path.insert(0, str(Path.cwd()))
        request = json.loads(sys.argv[2])
        print(encoded(trial(request, Path(sys.argv[3]), request["workers"])).decode())
    else:
        main()
