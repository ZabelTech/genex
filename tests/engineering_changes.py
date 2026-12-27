"""Synthetic startup and dosage trial runnable with or without Git history."""

import argparse
import asyncio
from collections import Counter
from contextlib import ExitStack, asynccontextmanager, closing, suppress
from itertools import combinations
import hashlib
import io
import json
import os
from pathlib import Path
import random
import runpy
import signal
import sqlite3
import subprocess
import sys
import tarfile
import tempfile
from threading import Thread
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "data" / "engineering_cases.json").read_text())
ACTIVE, NEIGHBOR, DIRECT, PUNCT, CATALOG, DEFAULT = (
    DATA["roles"][name] for name in ("active", "neighbor", "direct", "punct", "catalog", "default")
)
PROPOSAL_TEST = Path("tests/test_startup_prs_and_dosage.py")

def digests(genomes):
    return {role: hashlib.sha256(path.read_bytes()).hexdigest() for role, path in genomes.items()}


def build_genome(webapp, path, gt, coverage):
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript(webapp.DDL)
        db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('published_ns','pending')")
        db.execute("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                   "VALUES('1',17,'A','G','PASS',?,31,49)", (gt,))
        db.execute("CREATE TABLE callable_regions(chrom,start,end,status,mean_dp)")
        db.execute("INSERT INTO callable_regions VALUES('1',17,17,'callable',31)")
        db.execute("CREATE TABLE callable_regions_meta(key TEXT PRIMARY KEY,value TEXT NOT NULL)")
        db.execute("INSERT INTO callable_regions_meta VALUES('source',?),('revision',?)",
                   (("invalid" if not coverage else "provided"), "synthetic-coverage-revision"))


def build_catalog(create_schema, scoring, path, weight):
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        create_schema(db)
        db.execute("INSERT INTO prs_scores VALUES('FIXTURE_P','Synthetic trait','','beta',1,'GRCh37',NULL)")
        db.execute("INSERT INTO prs_models VALUES('FIXTURE_P','1',17,'G','A',?,0.25,'A')", (weight,))
        db.execute("INSERT INTO prs_meta VALUES('distributions_version',?)", (str(scoring.SCORING_VERSION),))
        db.execute("INSERT INTO prs_distributions VALUES('FIXTURE_P','EUR','[0,1,2]','synthetic',3)")


def snapshot(genomes):
    observed = {}
    for role, path in genomes.items():
        with closing(sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)) as db:
            if db.execute("SELECT 1 FROM sqlite_master WHERE name='prs_precomputed'").fetchone():
                rows = db.execute("SELECT score_id, raw_score FROM prs_precomputed ORDER BY score_id").fetchall()
                if len(rows) != 1 or rows[0][0] != "FIXTURE_P":
                    raise RuntimeError(f"Unexpected score rows in {role}: {rows!r}")
                observed[role] = rows[0][1]
    return observed


def startup(root, case):
    """Observe startup and the real offline score builder in synthetic databases."""
    import subprocess

    import build_prs_models
    import build_prs_precomputed
    import webapp
    from mcp_server import config, prs_refresh, prs_store, publication, scoring

    case_id, override, selection, catalog, prepared, damaged, entry, wanted, expected = case
    root = root.resolve()
    uploads = root / "uploads"
    genomes = {}
    if selection in ("active", "cleared"):
        for role, gt in ((NEIGHBOR, "0/0"), (ACTIVE, "1/1")):
            path = genomes[role] = root / role
            build_genome(webapp, path, gt, role != damaged)
            publication.publish(path.parent)
        if selection == "cleared":
            with publication.writer(uploads):
                publication.clear(uploads)
    for role in (DIRECT, PUNCT):
        path = genomes[role] = root / role
        build_genome(webapp, path, "0/1", role != damaged)
    build_catalog(build_prs_models.create_schema, scoring, root / CATALOG, 1.25)
    build_catalog(build_prs_models.create_schema, scoring, root / DEFAULT, 0.75)
    if override == "unset":
        os.environ.pop("GENOME_DB", None)
    else:
        os.environ["GENOME_DB"] = {"empty": "", "direct": str(genomes[DIRECT]),
                                   "punct": str(genomes[PUNCT])}[override]
    catalog_role = DEFAULT if catalog == "default" else CATALOG
    if catalog == "default":
        os.environ.pop("PRS_DB", None)
    else:
        os.environ["PRS_DB"] = str(root / ("missing.db" if catalog == "missing" else CATALOG))
    if prepared:
        code = build_prs_precomputed.main(
            ["--genome", str(genomes[prepared]), "--prs", str(root / catalog_role), "--if-stale"])
        if code != 0:
            raise RuntimeError(f"Setup builder returned {code!r}")

    @asynccontextmanager
    async def session():
        yield

    async def run_lifespan():
        async with webapp.lifespan(webapp.app):
            return True

    when_called, children, threads = [], [], []
    original_start = Thread.start
    original_run = subprocess.run

    def start(thread, *args, **kwargs):
        original_start(thread, *args, **kwargs)
        if thread.name == "prs-refresh":
            threads.append(thread)

    def invoke_builder(args, *other, **kwargs):
        if "--genome" not in args or "--prs" not in args or "--if-stale" not in args:
            return original_run(args, *other, **kwargs)
        genome = Path(args[args.index("--genome") + 1]).resolve().relative_to(root).as_posix()
        catalog_path = Path(args[args.index("--prs") + 1]).resolve().relative_to(root).as_posix()
        result = original_run(args, *other, **kwargs)
        children.append([genome, catalog_path, result.returncode])
        return result

    original_refresh = webapp.refresh_prs_precompute

    def observe_call(*args, **kwargs):
        when_called.append([len(args), sorted(kwargs)])
        return original_refresh(*args, **kwargs)

    expected_selection = {"unset": ACTIVE if selection == "active" else None,
                          "empty": ACTIVE if selection == "active" else None,
                          "direct": DIRECT, "punct": PUNCT}[override]
    selected_path = str(genomes[expected_selection]) if expected_selection else None
    ready_before = bool(selected_path and prs_store.precompute_fresh(selected_path, str(root / catalog_role)))
    before = digests(genomes)
    with (patch.object(webapp, "UPLOADS", uploads), patch.object(config, "SCRIPT_DIR", root),
          patch.object(webapp, "refresh_prs_precompute", observe_call),
          patch.object(webapp.genoscope_mcp.session_manager, "run", session),
          patch.object(Thread, "start", start), patch.object(subprocess, "run", invoke_builder)):
        if entry == "helper_empty":
            completed = prs_refresh.refresh_prs_precompute("")
        else:
            completed = asyncio.run(run_lifespan())
        for thread in threads:
            thread.join(timeout=12)
            if thread.is_alive():
                raise RuntimeError("Refresh worker exceeded join deadline")
    if prs_refresh._refreshing:
        raise RuntimeError("Refresh worker registration leaked")
    after = digests(genomes)
    return {
        "completed": completed,
        "workers": children,
        "worker_count": len(threads),
        "trigger_shape": when_called,
        "scores": snapshot(genomes),
        "changed": sorted(role for role in genomes if before[role] != after[role]),
        "ready_before": ready_before,
        "ready_after": bool(selected_path and prs_store.precompute_fresh(selected_path, str(root / catalog_role))),
    }



def startup_expected(case):
    _, _, _, catalog_mode, _, _, _, wanted, expected = case
    catalog_role = DEFAULT if catalog_mode == "default" else CATALOG
    return {
        "completed": True,
        "workers": [[wanted, catalog_role, 0]] if wanted else [],
        "worker_count": int(bool(wanted)),
        "scores": expected,
        "changed": [wanted] if wanted else [],
    }


def dose_args(case, args):
    alleles, effect, other, *site = args
    if case in DATA["dosage"]["tuple_allele_cases"]:
        alleles = tuple(alleles)
    return (alleles, effect, other, tuple(site[0])) if site else (alleles, effect, other)


def dosage_cases():
    dossier = DATA["dosage"]
    return dossier["existing"] + dossier["deterministic"] + dossier["holdout"]


class ProposalFixtures:
    """The three monkeypatch operations used by the captured test."""

    def __init__(self, stack):
        self.stack = stack

    def setattr(self, target, name, value):
        self.stack.enter_context(patch.object(target, name, value))

    def setenv(self, name, value):
        self.stack.enter_context(patch.dict(os.environ, {name: value}))

    def delenv(self, name, raising=True):
        self.stack.enter_context(patch.dict(os.environ))
        if raising:
            del os.environ[name]
        else:
            os.environ.pop(name, None)


def recorded_proposal(path):
    def parametrize(names, values):
        def decorate(test):
            test.params = values
            return test

        return decorate

    def param(*args, id):
        return id, args

    # Execute the captured functions and parameter values without adding pytest
    # to the pinned offline environment. Runtime tests never load the patch.
    adapter = SimpleNamespace(param=param, mark=SimpleNamespace(parametrize=parametrize))
    with patch.dict(sys.modules, {"pytest": adapter}):
        return runpy.run_path(str(path))


def proposal_startup(test, selection):
    values = {}

    def trace(frame, event, _):
        if frame.f_code != test.__code__:
            return None
        if event == "return":
            values.update(frame.f_locals)
        return trace

    previous = sys.gettrace()
    try:
        with tempfile.TemporaryDirectory(prefix="proposal-") as scratch, ExitStack() as context:
            sys.settrace(trace)
            try:
                test(Path(scratch), ProposalFixtures(context), selection)
            except AssertionError as error:
                frame = error.__traceback__
                while frame.tb_next:
                    frame = frame.tb_next
                if frame.tb_frame.f_code != test.__code__:
                    raise
    finally:
        sys.settrace(previous)
    if "serving_while_worker_pending" not in values:
        raise RuntimeError("The submitted startup assertion was not reached")
    if selection == "stale":
        return {
            "destination": values["calls"] == [(values["genome"], values["catalog"])],
            "asynchronous": values["serving_while_worker_pending"],
        }
    return {f"{selection}_idle": values["threads"] == []}


def proposal_probe(tree, exercise):
    module = recorded_proposal(tree / PROPOSAL_TEST)
    if exercise == "startup":
        test = module["test_startup_score_refresh"]
        observations = {}
        for selection in test.params:
            observations.update(proposal_startup(test, selection))
        return observations
    test = module["test_effect_dosage"]
    observations = {}
    for case, args in test.params:
        try:
            test(*args)
        except AssertionError as error:
            traceback = error.__traceback__
            if traceback.tb_next is None or traceback.tb_next.tb_frame.f_code != test.__code__:
                raise
            observations[case] = False
        else:
            observations[case] = True
    return observations


def probe(tree, case):
    sys.path.insert(0, str(tree))
    if case.startswith("proposal-"):
        return proposal_probe(tree, case.removeprefix("proposal-"))
    if case == "dosage":
        from mcp_server.scoring import effect_dosage

        return {tag: effect_dosage(*dose_args(tag, args)) for tag, args, _ in dosage_cases()}
    fixture = next(row for row in DATA["startup"]["cases"] if row[0] == case)
    with tempfile.TemporaryDirectory(prefix="engineering-startup-") as directory:
        return startup(Path(directory), fixture)


def offline_run(tree, args, timeout, *, cwd=None):
    with tempfile.TemporaryDirectory(prefix="engineering-offline-") as directory:
        environment = {
            "PATH": os.pathsep.join((str(Path(sys.executable).parent), "/usr/local/bin", os.defpath)),
            "HOME": directory,
            "TMPDIR": directory,
            "LANG": "C.UTF-8",
            "TZ": "UTC",
            "PYTHONPATH": f"{tree / 'tests' / 'isolated'}{os.pathsep}{tree}",
            "PYTHONHASHSEED": str(DATA["config"]["hash_seed"]),
            "PYTHONDONTWRITEBYTECODE": "1",
            "GENOSCOPE_USAGE_LOG": "off",
            "PRS_PERF_DB": str(Path(directory) / "absent.db"),
        }
        with subprocess.Popen([sys.executable, *args], cwd=cwd or directory, env=environment,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              start_new_session=True) as child:
            try:
                stdout, stderr = child.communicate(timeout=timeout)
                status = child.returncode
            except subprocess.TimeoutExpired:
                with suppress(ProcessLookupError):
                    os.killpg(child.pid, signal.SIGKILL)
                stdout, stderr = child.communicate()
                status = "timeout"
        return {"status": status, "stdout": stdout, "stderr": stderr}


def run_probe(tree, name, timeout):
    outcome = offline_run(tree, [str(Path(__file__).resolve()), "--probe", name,
                                 "--source", str(tree)], timeout)
    if outcome["status"] != 0:
        return {"status": "unscored", "receipt": outcome}
    try:
        return {"status": "observed", "data": json.loads(outcome["stdout"].splitlines()[-1])}
    except (IndexError, ValueError):
        return {"status": "unscored", "receipt": outcome}


def startup_comparators(observations):
    dossier = DATA["startup"]

    def predicate(case, compare):
        observation = observations.get(case, {})
        return None if observation.get("status") != "observed" else compare(observation["data"])

    return {
        "existing": {f"{case}:{field}": predicate(case, lambda data: data[field] == expected)
                     for case, field, expected in dossier["existing"]},
        "deterministic": {case: predicate(case, lambda data: data["behavior_matches"])
                          for case in dossier["deterministic"]},
        "shape_only": {case: predicate(case, lambda data: data["trigger_shape"] == [[0, []]])
                       for case in dossier["deterministic"]},
    }


def dosage_comparators(observation):
    records = DATA["dosage"]
    actual = observation.get("data", {})
    match = {case: actual[case] == answer if case in actual else None
             for case, _, answer in dosage_cases()}
    existing = [case for case, _, _ in records["existing"]]
    return {
        "existing": {case: match[case] for case in existing},
        "matched_subsets": {" ".join(subset): {case: match[case] for case in subset}
                            for subset in combinations(existing, 8)},
        "deterministic": {case: match[case] for case, _, _ in records["deterministic"]},
        "holdout": {case: match[case] for case, _, _ in records["holdout"]},
    }


def apply_variant(directory, archive, edits):
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        tar.extractall(directory, filter="data")
    for filename, old, new in edits:
        if filename not in {"webapp.py", "mcp_server/prs_refresh.py", "mcp_server/scoring.py"}:
            raise ValueError(f"Unrecognized synthetic variant path {filename}")
        target = directory / filename
        source = target.read_text()
        if source.count(old) != 1:
            raise ValueError(f"Expected one synthetic variant anchor in {filename}")
        target.write_text(source.replace(old, new))


def install_proposal(tree):
    proposed = DATA["proposal_patch"].encode()
    if hashlib.sha256(proposed).hexdigest() != DATA["provenance"]["proposal_sha256"]:
        raise ValueError("The captured patch has changed")
    headers = [line for line in proposed.splitlines() if line.startswith(b"diff --git ")]
    wanted = f"diff --git a/{PROPOSAL_TEST} b/{PROPOSAL_TEST}".encode()
    if headers != [wanted] or (tree / PROPOSAL_TEST).exists():
        raise ValueError("The submitted test-only patch must add one new file")
    for options in (["--check"], []):
        subprocess.run(["git", "apply", *options, "-"], cwd=tree, input=proposed, check=True)


def run_variant(archive, exercise, name, pass_index, startup_cases, full_baseline):
    dossier = DATA[exercise]
    role, edits = dossier["variants"][name]
    bounds = DATA["config"]["timeouts"]
    with tempfile.TemporaryDirectory(prefix="engineering-tree-") as directory:
        tree = Path(directory)
        apply_variant(tree, archive, edits)
        if exercise == "startup":
            observations = {}
            for case in startup_cases:
                outcome = run_probe(tree, case[0], bounds["startup_operation"])
                if outcome["status"] == "observed":
                    data, expected = outcome["data"], startup_expected(case)
                    data["behavior_matches"] = all(data[key] == expected[key] for key in expected)
                observations[case[0]] = outcome
            arms = startup_comparators(observations)
        else:
            observations = run_probe(tree, "dosage", bounds["startup_operation"])
            arms = dosage_comparators(observations)

        install_proposal(tree)
        arms["generated"] = run_probe(tree, f"proposal-{exercise}", bounds["arm_variant"])

    if full_baseline:
        with tempfile.TemporaryDirectory(prefix="engineering-shipped-") as directory:
            tree = Path(directory)
            apply_variant(tree, archive, edits)
            arms["full_baseline"] = offline_run(
                tree, ["-m", "unittest", "-v", *dossier["full_baseline"]],
                bounds["complete_baseline_variant"], cwd=tree,
            )
    return {"exercise": exercise, "variant": name, "role": role, "pass": pass_index,
            "observations": observations, "arms": arms}


def arm_verdict(results):
    """Distinguish a behavioral miss from a missing or invalid execution."""
    if not results or any(result is None for result in results):
        return "unscored"
    return "detected" if False in results else "missed"


def paired_verdict(rows, target, arm, passes, subset=None):
    results = []
    for pass_index in range(passes):
        trial = rows.get((target, pass_index), {})
        arm_results = trial.get(arm, {})
        if arm == "generated":
            arm_results = arm_results.get("data", {})
        if subset is not None:
            arm_results = arm_results.get(subset, {})
        results.append(arm_verdict(arm_results.values()))
    return results[0] if len(set(results)) == 1 else "unscored"


def summarize(trials, exercise, passes):
    dossier = DATA[exercise]
    rows = {(trial["variant"], trial["pass"]): trial["arms"] for trial in trials}
    report = {}
    arms = ["generated", "existing", "deterministic"]
    if exercise == "startup":
        arms.append("shape_only")
    for arm in arms:
        control_ids = ["B", *dossier["equivalents"]]
        labels = {"missed": "passed", "detected": "false_alarm", "unscored": "unscored"}
        controls = {control: labels[paired_verdict(rows, control, arm, passes)]
                    for control in control_ids}
        report[arm] = {
            "control_verdicts": controls,
            "controls_pass": all(verdict == "passed" for verdict in controls.values()),
            "targets": {target: paired_verdict(rows, target, arm, passes)
                        for target in dossier["targets"]},
        }
    if exercise == "dosage":
        ids = [row[0] for row in dossier["existing"]]
        matched = Counter()
        for rows_in_subset in combinations(ids, 8):
            subset = " ".join(rows_in_subset)
            outcomes = [paired_verdict(rows, target, "matched_subsets", passes, subset)
                        for target in dossier["targets"]]
            matched[(outcomes.count("detected"), outcomes.count("unscored"))] += 1
        report["matched_subsets"] = [{"detected": detected, "unscored": unscored, "subsets": count}
                                     for (detected, unscored), count in sorted(matched.items())]
    return report


def base_archive(source):
    baseline = DATA["baseline"]
    clean = subprocess.check_output(["git", "status", "--porcelain"], cwd=source, text=True)
    if clean:
        raise ValueError("Replay requires a clean checkout")
    return subprocess.check_output(["git", "archive", baseline], cwd=source)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT)
    parser.add_argument("--exercise", choices=("startup", "dosage"))
    parser.add_argument("--variant", action="append")
    parser.add_argument("--passes", choices=(1, 2), type=int, default=1)
    parser.add_argument("--full-baseline", action="store_true")
    parser.add_argument("--probe", help=argparse.SUPPRESS)
    args = parser.parse_args()
    source = args.source.resolve()
    if args.probe:
        print(json.dumps(probe(source, args.probe), sort_keys=True))
        return
    archive = base_archive(source)
    for exercise in (args.exercise,) if args.exercise else ("startup", "dosage"):
        variants = DATA[exercise]["variants"]
        requested = args.variant or list(variants)
        if any(name not in variants for name in requested):
            parser.error("Variant unavailable for the selected exercise")
        trials = []
        for pass_index in range(args.passes):
            order = requested.copy()
            randomizer = random.Random(DATA["config"]["order_seeds"][pass_index])
            randomizer.shuffle(order)
            startup_cases = list(DATA["startup"]["cases"]) if exercise == "startup" else []
            randomizer.shuffle(startup_cases)
            for name in order:
                row = run_variant(archive, exercise, name, pass_index, startup_cases, args.full_baseline)
                trials.append(row)
                print(json.dumps(row, sort_keys=True), flush=True)
        if not args.variant:
            print(json.dumps({"exercise": exercise, "summary": summarize(trials, exercise, args.passes)},
                             sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
