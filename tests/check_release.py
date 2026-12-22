"""Offline DRILL + LOAD binding only. No provider access or promotion path.

The release owner supplies an independently retained digest of the *collection*
receipts. Hashing an incoming bundle to establish its own pins defeats this check.
"""
from __future__ import annotations

import argparse
import hashlib
from itertools import pairwise
import json
import math
from pathlib import Path
import re
import subprocess

from tests import check_prs_scale as scored
from tests import check_scale_gate as gate
from tests.check_image import git
from tests.check_scale_gate import digest, equal, parse_json, require

LAYOUTS = {
    "pre-registry": "12ce32d1d9d02051c576012bdd353cfd964ad151",
    "registry": "9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5",
}
PROFILES = {
    "historical-4m": ("4m", scored.SAFE),
    "fragmented-4m": ("4m-fragmented", scored.PLANNING),
    "model-mix-4m": ("4m-model-mix", scored.PLANNING),
}
FILES = {"build.json", "deps.json", "image.json", *(name + ".json" for name in LAYOUTS),
         *(name + ext for name in PROFILES for ext in (".expected.json", ".jsonl"))}
PROBES = ("tests/__init__.py", "tests/test_e2e_ingest.py", "tests/service_client.py", "tests/image_service.py")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_bundle(root, pins, pins_sha256):
    require(sha(pins) == pins_sha256, "untrusted receipt list")
    expected = {}
    for line in pins.decode("ascii").splitlines():
        value, name = line.split("  ")
        require(digest(value) and name in FILES and name not in expected, "invalid receipt entry")
        expected[name] = value
    require(expected.keys() == FILES, "incomplete receipt list")
    data = {}
    for name in FILES:
        path = root / name
        require(not path.is_symlink() and path.is_file(), "missing or linked input")
        raw = path.read_bytes()
        require(sha(raw) == expected[name], "receipt mismatch for " + name)
        data[name] = raw if name.endswith(".jsonl") else parse_json(raw)
    return data, expected


def image_digest(value):
    return isinstance(value, str) and re.fullmatch("sha256:[a-f0-9]{64}", value)


def image_ids(image, commit):
    require(image["commit"] == commit and image["platform"] == "linux/amd64", "wrong revision or platform")
    ids = {image["local_id"], image["manifest"], image["config"]}
    require(len(ids) == 3 and all(map(image_digest, ids)), "distinct index, platform manifest and config")
    layers = image["layers"]
    require(isinstance(layers, list) and layers and all(map(image_digest, layers)), "verified layers")
    return ids


def check_build(data, candidate, local_id, run):
    build, deps, probe = (data[key + ".json"] for key in ("build", "deps", "image"))
    equal(probe["version"], 1, "image receipt version")
    require(probe["run"] == run, "wrong drill run")
    image = probe["image"]
    ids = image_ids(image, candidate)
    require(image["local_id"] == build["local_id"] == local_id, "substituted local image")
    equal(probe["checks"], ["private-empty", "private-active", "restart", "interrupted", "broken-schema"],
          "required image checks")
    require(build["commit"] == candidate, "build revision")
    require(build["input_sha256"] == probe["inputs"] == sha(git("archive", candidate)), "tracked input")
    require(probe["settings"] == sha(git("show", candidate + ":fly.toml")), "wrong deployment settings")
    require(probe["probes"] == sha(git("archive", candidate, *PROBES)), "image probe archive")
    recipe = git("show", candidate + ":Dockerfile")
    _, marker, app = recipe.partition(b"COPY . .")
    local = ("FROM " + deps["tag"] + "\n").encode() + marker + app
    require(marker and build["recipe_sha256"] == sha(recipe)
            and build["offline_recipe_sha256"] == sha(local), "build recipes")
    require(image_digest(build["dependencies"]) and build["dependencies"] == deps["deps"]["digest"]
            and digest(deps["source_material"]["digest"]["sha256"]), "resolved dependency and base digests")
    require(len(deps["layers"]) == 8 and len(image["layers"]) > 8
            and image["layers"][:8] == deps["layers"], "offline dependency layers")
    for versions, names in ((probe["native"], ("bcftools", "samtools", "tabix", "gosu")),
                            (probe["packages"], scored.RUNNER_PACKAGES)):
        require(isinstance(versions, dict)
                and all(isinstance(value, str) and value for value in versions.values())
                and set(names) <= versions.keys(), "missing runtime inventory")
    return ids


def check_restores(data, candidate, local_id, run, ids, *, layouts=LAYOUTS):
    volumes = set()
    scripts = sha(git("archive", candidate, *PROBES, "tests/rehearse_migration.py"))
    for name, previous in layouts.items():
        record = data[name + ".json"]
        equal(record["version"], 1, "migration receipt version")
        require(record["run"] == run and record["candidate"] == candidate and record["local_id"] == local_id
                and record["probes"] == scripts, "migration candidate, run or probe mismatch")
        old = record["previous"]
        previous_ids = image_ids(old, previous)
        require(not (ids & previous_ids), "duplicated rollback image")
        ids.update(previous_ids)
        require(digest(record["before"]) and record["before"] == record["after"], "rollback source changed")
        source = record["source"]
        require(digest(source) and source not in volumes, "distinct source volume required")
        volumes.add(source)
        steps = [("forward", local_id), ("forward", local_id), ("restore", old["local_id"])]
        for copy, (step, image) in zip(record["copies"], steps, strict=True):
            require(copy["step"] == step and copy["image"] == image, "wrong recovery image or step")
            volume, elapsed = copy["volume"], copy["seconds"]
            require(digest(volume) and volume not in volumes, "reused clone")
            volumes.add(volume)
            require(type(elapsed) in (float, int) and math.isfinite(elapsed) and elapsed > 0, "missing duration")


def check_reports(data, pins, candidate, runner_id):
    warnings = {}
    reservation = None
    for name, (case, baseline) in PROFILES.items():
        expected = data[name + ".expected.json"]
        conf = expected["configuration"]
        equal(conf["cases"], [case], "wrong workload")
        equal(conf["revisions"], dict(baseline=baseline, candidate=candidate), "wrong scored revisions")
        equal(conf["pairs"], 5, "five pairs required")
        require(conf["start"] == "baseline" and conf["gc_diagnostics"] is False, "primary measurements required")
        runner = conf["runner"]
        require(runner["id"] == runner_id, "wrong measurement runner")
        if reservation is None:
            reservation = runner
        equal(runner, reservation, "changed measurement environment")
        for package in scored.RUNNER_PACKAGES:
            equal(runner["dependencies"][package], data["image.json"]["packages"][package],
                  "measured runtime differs from image")
        filename = name + ".jsonl"
        result = gate.validate_report(data[filename], expected, pins[filename])
        require(result.keys() == {case}, "missing scored profile")
        if result[case]:
            warnings[case] = result[case]
    return warnings


def supplemental_matrix(candidate):
    """Minimum independent COST receipts, separate from the eleven primary files."""
    matrix = {}
    for name, (case, baseline) in PROFILES.items():
        for phase in ("reverse", "gc", "followup"):
            matrix[name+"-"+phase] = (case, baseline, candidate, phase)
        for phase in ("primary", "reverse"):
            matrix["B-"+case+"-"+phase] = (case, scored.oracle.B, candidate, phase)
    for name, baseline in (("old", scored.projections.BASE), ("pre-registry", LAYOUTS["pre-registry"]),
                           ("B", scored.oracle.B)):
        for phase in (("primary", "reverse") if name == "B" else ("primary", "reverse", "gc")):
            matrix[name+"-light-"+phase] = ("light", baseline, candidate, phase)
    for name, baseline in (LAYOUTS | {"B": scored.oracle.B}).items():
        matrix[name+"-restore-repeat"] = ("restore", baseline, candidate, "repeat")
    matrix["B-restore"] = ("restore", scored.oracle.B, candidate, "primary")
    return matrix


def trial_ids(raw):
    result = []
    for line in raw.splitlines():
        event = parse_json(line)
        if event["event"] in ("trial", "trial_inputs"):
            result.append(event["run_id"])
    return result


def checked_bytes(root, name, pin):
    path = root/name
    require(digest(pin) and path.is_file() and not path.is_symlink(), "missing or linked supplemental file")
    raw = path.read_bytes()
    require(sha(raw) == pin, "supplemental byte mismatch")
    return raw


def check_block(root, name, item, spec, runner, used_ids):
    case, baseline, candidate, phase = spec
    require(phase in ("primary", "reverse", "gc", "followup"), "invalid phase")
    raw = checked_bytes(root, name+".jsonl", item["report_sha256"])
    expected = parse_json(checked_bytes(root, name+".expected.json", item["expected_sha256"]))
    conf = expected["configuration"]
    equal(conf["runner"], runner, "changed supplemental runner")
    equal(conf["revisions"], dict(baseline=baseline, candidate=candidate), "wrong supplemental revisions")
    equal([conf["pairs"], conf["start"], conf["gc_diagnostics"]],
          [5, "candidate" if phase in ("reverse", "gc") else "baseline", phase == "gc"],
          "wrong supplemental order")
    equal(item["prepare_exit"], 0, "preparation failed")
    argv = item["argv"]
    flags = ["--start", "candidate"] if phase in ("reverse", "gc") else []
    if phase == "gc":
        flags.append("--gc-diagnostics")
    if case == "light":
        equal(argv, ["-m", "tests.check_scale", "--baseline", baseline,
                     "--runner-id", runner["id"], *flags], "light command")
        equal(conf["variants"], 4_000_000, "light workload")
        warnings = gate.validate_light_report(raw, expected, item["report_sha256"])
    else:
        require(Path(item["scratch"]).is_absolute(), "absolute on-disk scratch")
        equal(argv, ["-m", "tests.check_prs_scale", "--scratch", item["scratch"],
                     "--cpus", ",".join(map(str, runner["cpu_set"])), "--runner-id", runner["id"],
                     "--baseline", baseline, "--candidate", candidate, "--case", case, "--pairs", "5",
                     *flags], "scored command")
        equal(conf["cases"], [case], "wrong supplemental case")
        warnings = gate.validate_report(raw, expected, item["report_sha256"])
    equal(item["prepare_argv"], [*argv, "--prepare"], "preparation command")
    ids = trial_ids(raw)
    require(len(ids) == len(set(ids)) == 10 and not used_ids.intersection(ids), "reused trials")
    equal([item["first_trial"], item["last_trial"]], [ids[0], ids[-1]], "trial boundaries")
    equal(item["gate_status"], int(bool(warnings[case])), "invalid gate status")
    used_ids.update(ids)
    return warnings[case]


def validate_supplements(root, pins, pins_sha256, primary, *, candidate, local_id, run, runner_id,
                         extra_blocks=None):
    """Check separately trusted records, including pilot/follow-up additions declared by the caller.

    Each key names a fixed matrix entry and its own .jsonl and .expected.json, or
    one .json for a restore. Pin the JSON mapping at source, outside the inbox.
    The caller must first validate the primary bundle. An optional extra_blocks
    mapping is independently declared as name -> (case, baseline, candidate, phase).
    For each measured report record argv from -m onward following the collection
    template. Add --runner-id ID after --baseline SHA for light reports. Prepare
    with the same arguments plus a final --prepare. Retain the outer launcher
    and reservation log independently. See test_release for a complete example.
    """
    require(digest(pins_sha256) and sha(pins) == pins_sha256, "untrusted supplemental inventory")
    records = parse_json(pins)
    matrix = supplemental_matrix(candidate)
    if extra_blocks:
        require(not matrix.keys() & extra_blocks.keys(), "overridden required comparison")
        matrix.update(extra_blocks)
    require(isinstance(records, dict) and records.keys() == matrix.keys(), "supplemental matrix mismatch")
    require(all(re.fullmatch(r"[a-zA-Z0-9_-]+", name) for name in matrix), "invalid receipt name")
    files = {name+suffix for name, spec in matrix.items()
             for suffix in ((".json",) if spec[0] == "restore" else (".jsonl", ".expected.json"))}
    require({path.name for path in root.iterdir()} == files, "supplemental files mismatch")
    try:
        runner = primary["historical-4m.expected.json"]["configuration"]["runner"]
        equal(runner["id"], runner_id, "supplemental runner")
        used_ids, hashes = set(), set()
        for profile in PROFILES:
            raw = primary[profile+".jsonl"]
            ids = trial_ids(raw)
            require(len(set(ids)) == 10 and not used_ids.intersection(ids), "reused primary trial")
            used_ids.update(ids)
            hashes.add(sha(raw))
        images = {rev: primary[name+".json"]["previous"] for name, rev in LAYOUTS.items()}
        volumes = {copy["volume"] for name in LAYOUTS for copy in primary[name+".json"]["copies"]}
        sources = {rev: primary[name+".json"]["source"] for name, rev in LAYOUTS.items()}
        image_set = image_ids(primary["image.json"]["image"], candidate)
        for previous, image in images.items():
            image_set.update(image_ids(image, previous))
        attempts, blocks, warnings = set(), set(), {}
        intervals = []
        for name, spec in matrix.items():
            item = records[name]
            case, baseline, target, phase = spec
            equal([item[k] for k in ("case", "baseline", "candidate", "phase", "runner_id", "run", "exit_code")],
                  [case, baseline, target, phase, runner_id, run, 0], "supplemental reservation or exit")
            for key, seen in (("block_id", blocks), ("attempt_id", attempts), ("report_sha256", hashes)):
                value = item[key]
                require(isinstance(value, str) and value.strip() and value not in seen, "repeated receipt")
                seen.add(value)
            for field in ("started_ns", "finished_ns", "pid"):
                gate.integer(item[field], field, 1)
            require(item["started_ns"] < item["finished_ns"], "invalid receipt interval")
            if case != "restore":
                intervals.append((item["started_ns"], item["finished_ns"]))
                flags = check_block(root, name, item, spec, runner, used_ids)
                if flags:
                    warnings[name] = flags
                continue
            record = parse_json(checked_bytes(root, name+".json", item["report_sha256"]))
            if baseline not in images:
                ids = image_ids(record["previous"], baseline)
                require(not image_set.intersection(ids), "duplicated predecessor image")
                image_set.update(ids)
            expected = images.setdefault(baseline, record["previous"])
            equal(record["previous"], expected, "changed predecessor image")
            require(record["previous"]["local_id"] != local_id, "same image for restore")
            check_restores({name+".json": record}, target, local_id, run, set(), layouts={name: baseline})
            source = record["source"]
            require(source not in volumes and all(source != value for rev, value in sources.items()
                                                 if rev != baseline), "reused predecessor source")
            sources[baseline] = source
            for copy in record["copies"]:
                require(copy["volume"] not in volumes and copy["volume"] not in sources.values(), "reused supplemental clone")
                volumes.add(copy["volume"])
        intervals.sort()
        require(all(a[1] <= b[0] for a, b in pairwise(intervals)), "overlapping measurements")
        return warnings
    except (AttributeError, IndexError, KeyError, TypeError, OverflowError) as error:
        raise ValueError("malformed supplemental evidence") from error


def validate(root, pins, *, pins_sha256, candidate, local_id, run, runner_id):
    """Match immutable local evidence. Return all scored warnings for separate review."""
    try:
        require(digest(candidate, commit=True) and git("rev-parse", "HEAD").decode().strip() == candidate
                and not git("status", "--porcelain"), "require a clean candidate checkout")
        require(run.strip() and runner_id.strip(), "missing reservation")
        data, hashes = read_bundle(root, pins, pins_sha256)
        ids = check_build(data, candidate, local_id, run)
        check_restores(data, candidate, local_id, run, ids)
        return check_reports(data, hashes, candidate, runner_id)
    except (AttributeError, IndexError, KeyError, TypeError, OverflowError, RecursionError) as error:
        raise ValueError("malformed evidence") from error


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--pins", type=Path, required=True)
    for field in ("pins-sha256", "candidate", "image-id", "run-id", "runner-id"):
        parser.add_argument("--" + field, required=True)
    parser.add_argument("--supplements", type=Path)
    parser.add_argument("--supplement-pins", type=Path)
    parser.add_argument("--supplement-pins-sha256")
    args = parser.parse_args(argv)
    options = (args.supplements, args.supplement_pins, args.supplement_pins_sha256)
    if any(value is not None for value in options) and not all(options):
        parser.error("all three supplemental options are required together")
    supplemental = "unchecked"
    try:
        warnings = validate(args.evidence, args.pins.read_bytes(), pins_sha256=args.pins_sha256,
                            candidate=args.candidate, local_id=args.image_id, run=args.run_id, runner_id=args.runner_id)
        if args.supplements:
            primary, _ = read_bundle(args.evidence, args.pins.read_bytes(), args.pins_sha256)
            warnings.update(validate_supplements(
                args.supplements, args.supplement_pins.read_bytes(), args.supplement_pins_sha256,
                primary, candidate=args.candidate, local_id=args.image_id, run=args.run_id, runner_id=args.runner_id))
            supplemental = "matched"
    except (OSError, ValueError, subprocess.SubprocessError):
        parser.exit(1, "Local evidence invalid or incomplete. Promotion held.\n")
    print(json.dumps(dict(local_binding="matched", candidate=args.candidate, pins_sha256=args.pins_sha256,
                          scored_timing_holds=warnings, supplemental=supplemental, promotion="held"), sort_keys=True))
    if warnings:
        parser.exit(2, "Timing review required. Retain reverse and GC evidence. Promotion held.\n")


if __name__ == "__main__":
    main()
