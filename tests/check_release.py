"""Offline DRILL + LOAD binding only. No provider access or promotion path.

The release owner supplies an independently retained digest of the *collection*
receipts. Hashing an incoming bundle to establish its own pins defeats this check.
"""
from __future__ import annotations

import argparse
import hashlib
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


def check_restores(data, candidate, local_id, run, ids):
    volumes = set()
    scripts = sha(git("archive", candidate, *PROBES, "tests/rehearse_migration.py"))
    for name, previous in LAYOUTS.items():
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
    args = parser.parse_args(argv)
    try:
        warnings = validate(args.evidence, args.pins.read_bytes(), pins_sha256=args.pins_sha256,
                            candidate=args.candidate, local_id=args.image_id, run=args.run_id, runner_id=args.runner_id)
    except (OSError, ValueError, subprocess.SubprocessError):
        parser.exit(1, "Local evidence invalid or incomplete. Promotion held.\n")
    print(json.dumps(dict(local_binding="matched", candidate=args.candidate, pins_sha256=args.pins_sha256,
                          scored_timing_holds=warnings, promotion="held"), sort_keys=True))
    if warnings:
        parser.exit(2, "Timing review required. Retain reverse and GC evidence. Promotion held.\n")


if __name__ == "__main__":
    main()
