"""Validate trusted raw scored-scale report bytes against independently prepared inputs.

The caller supplies the report digest from its trusted run receipt and inputs
from the reservation, harness, runner and fixture preparation. A successful
parse does not establish trusted provenance for either supplied input.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

from . import check_prs_scale as scored
from . import check_scale as projections


def require(condition, label):
    if not condition:
        raise ValueError(label)


def equal(actual, expected, label):
    # JSON's distinct data types matter for assertion and counter fields.
    require(json.dumps(actual, sort_keys=True) == json.dumps(expected, sort_keys=True), label)


def integer(value, label, minimum=0):
    require(type(value) is int and value >= minimum, label)


def seconds(value, label, limit, *, allow_zero=False):
    require(type(value) in (float, int) and math.isfinite(value)
            and (0 <= value if allow_zero else 0 < value) and value <= limit, label)


def unique_pairs(items):
    result = {}
    for key, value in items:
        require(key not in result, f"duplicate JSON key {key}")
        result[key] = value
    return result


def nonfinite(value):
    raise ValueError(f"nonfinite JSON value {value}")


def parse_json(raw):
    return json.loads(raw, object_pairs_hook=unique_pairs, parse_constant=nonfinite)


def digest(value, *, commit=False):
    return isinstance(value, str) and re.fullmatch(r"[a-f0-9]{40}" if commit else r"[a-f0-9]{64}", value)


def trial_identity(case, repeat, role, revisions):
    return dict(case=case, repeat=repeat, revision=revisions[role], label=role)


def check_distribution(summary, label, limit):
    if summary is None:
        return 0
    values = summary["samples"]
    require(isinstance(values, list) and bool(values), f"{label} samples")
    for value in values:
        seconds(value, label, limit)
    equal(summary, scored.distribution(values), f"{label} distribution")
    return len(values)


def check_resources(resources, conf):
    events = resources["memory_events"]
    require({"low", "high", "max", "oom", "oom_kill"} <= events.keys(), "missing memory event counter")
    for name, count in events.items():
        integer(count, f"memory event {name}")
    equal(resources["memory_limit_bytes"], scored.CAP, "memory hard cap")
    equal(resources["swap_limit_bytes"], 0, "swap hard cap")
    equal(resources["swap_current_bytes"], 0, "swap usage")
    equal(resources["cpu_set"], sorted(conf["runner"]["cpu_set"]), "trial CPU affinity")
    equal(resources["disk_sample_s"], 0.25, "disk sample interval")
    for field in ("memory_peak_bytes", "allocated_disk_start_bytes", "allocated_disk_final_bytes",
                  "allocated_disk_peak_sampled_bytes", "disk_available_start_bytes",
                  "disk_available_min_sampled_bytes"):
        integer(resources[field], field, 1)
    require(scored.safe_resources(resources), "trial resource budget or pressure")
    require(max(resources["allocated_disk_start_bytes"], resources["allocated_disk_final_bytes"])
            <= resources["allocated_disk_peak_sampled_bytes"], "disk peak consistency")
    require(resources["disk_available_min_sampled_bytes"] <= resources["disk_available_start_bytes"]
            <= conf["runner"]["scratch_capacity_bytes"], "disk free consistency")
    seconds(resources["elapsed_s"], "whole trial elapsed", conf["timeout_s"])


def check_gc(event, limit):
    integer(event["collections"], "GC collection count")
    for key in ("wall_s", "gc_s", "non_gc_s"):
        seconds(event[key], key, limit, allow_zero=key == "gc_s")
    require(bool(event["collections"]) == bool(event["gc_s"]), "GC collection timing")
    require(math.isclose(event["gc_s"] + event["non_gc_s"], event["wall_s"], rel_tol=1e-12),
            "GC/non-GC time sum")


def check_ready_requests(refresh, count, case):
    ids = refresh["ready_request_ids"]
    warm = refresh["warm_request_id"]
    integer(warm, "warm request id", 2)
    require(isinstance(ids, list) and len(ids) == count, "ready request count")
    for value in ids:
        integer(value, "ready request id", 2)
    require(sorted(set(ids)) == ids and all(value < warm for value in ids),
            "ready and warm request order")
    require(bool(count) or not case.startswith("4m"), "missing ready score during polling")


def check_trial(trial, fixture, case, conf, role):
    n = scored.CASES[case]
    contract = conf["contracts"][role]
    artifact = fixture["artifacts"][role]
    equal(trial["trial_inputs"]["files"], fixture["files"] | artifact["files"], "copied trial inputs")
    runtime = trial["runtime"]
    equal({k: v for k, v in runtime.items() if k != "event"},
          {key: contract[key] for key in ("scoring_version", "coverage_version", "distribution_version")},
          "runtime scoring, cache and distribution versions")
    resources = trial["resources"]
    check_resources(resources, conf)
    scored.oracle.check_observation(resources["verifier"], artifact["work"])
    peak = resources["including_verifier_peak_bytes"]
    integer(peak, "combined memory peak", 1)
    require(resources["memory_peak_bytes"] <= peak <= scored.BUDGET, "combined verifier budget")
    elapsed = resources["elapsed_s"]
    initial, held, refresh, restart = (trial[event] for event in
                                       ("initial", "refresh_started", "refresh", "restart"))
    for event, fields in ((initial, ("upload_s", "precompute_s", "score_s")),
                          (held, ("held_lookup_s", "held_score_s")),
                          (refresh, ("refresh_s", "rebuild_s", "post_refresh_lookup_s",
                                     "post_refresh_score_s", "warm_score_s")),
                          (restart, ("startup_s", "restart_s", "score_s", "lookup_s"))):
        for name in fields:
            seconds(event[name], name, elapsed)
    require(initial["precompute_s"] <= initial["upload_s"]
            and refresh["rebuild_s"] <= refresh["refresh_s"]
            and restart["startup_s"] + restart["score_s"] + restart["lookup_s"] <= restart["restart_s"]
            and initial["upload_s"] + initial["score_s"] + refresh["refresh_s"] + restart["restart_s"] <= elapsed,
            "inconsistent stage elapsed timings")
    equal(check_distribution(initial["lookup_s"], "initial lookup", elapsed),
          70 if fixture["shape"]["fragmented"] else 68, "initial lookup count")
    concurrent = check_distribution(refresh["concurrent_lookup_s"], "refresh concurrent lookup", elapsed)
    stale, ready, page_restarts = (
        check_distribution(refresh[name], name, elapsed)
        for name in ("stale_score_s", "ready_score_s", "page_restart_score_s"))
    require(concurrent > 0 and concurrent == stale + ready + page_restarts, "concurrent refresh probes")
    check_ready_requests(refresh, ready, case)
    equal(refresh["first_score_during_poll"], bool(ready), "first score source")
    first = refresh["ready_score_s"]["samples"][0] if ready else refresh["warm_score_s"]
    equal(refresh["post_refresh_score_s"], first, "first score timing")
    if conf["gc_diagnostics"]:
        check_gc(trial["gc_serve"], elapsed)
        check_gc(trial["gc_restart"], elapsed)
        require(trial["gc_serve"]["wall_s"] + trial["gc_restart"]["wall_s"] <= elapsed, "GC stage durations")
    outcomes = {**dict.fromkeys(scored.REQUIRED, "done"), **dict.fromkeys(scored.SKIPPED, "skipped")}
    expected_rows = [[key, label, outcomes[key]]
                     for key, label in projections.LAYOUTS[contract["phase_layout"]]]
    equal(initial["phases"], outcomes, "scored phase outcomes")
    equal(initial["projection"], expected_rows, "initial phase projection")
    equal(restart["projection"], [] if contract["phase_layout"] == projections.LEGACY else expected_rows,
          "restart projection")
    equal([initial["variant_rows"], initial["rsid_rows"]], [n, 22], "uploaded rows")
    equal(restart["rebuilds"], 0, "warm restart rebuilds")
    equal(refresh["continuation_error"], scored.PAGE_RESTART, "stale continuation result")
    equal(refresh["page_order"], [scored.LARGE, scored.SMALL, scored.SMALL, scored.LARGE],
          "both generations' page order")
    for event, refreshed in ((initial, False), (refresh, True), (restart, True)):
        equal(event["scores"], scored.score_truth(n, refreshed, contract), "public scores and support")
        equal(event["cache_sha256"], scored.cache_truth(n, refreshed, case), "cache truth digest")
        equal(event["cache_columns"], contract["cache_columns"], "observed cache schema")
        intervals = fixture["shape"]["coverage_intervals"]
        equal(event["coverage_intervals"], intervals, "stored coverage interval count")
        equal(event["explicit_origins"], intervals if contract["origins"] else 0, "coverage origins")
    panels = []
    if case.endswith("-model-mix"):
        previous = None
        for sid, _, width in scored.models(n, case):
            if width != previous:
                panels.extend([sid, width, 0.75 * width, population, 50.0] for population in ("EUR", "AFR"))
            previous = width
    equal(initial["model_mix_panels"], panels, "model mix panels")


FIXTURE_FILES = {"scale.vcf.gz", "coverage.bed", "data/prs.db", "refresh.db",
                 "data/snpedia_rsid2pmid.sqlite", "ref/GRCh37_chr.fa.gz", "ref/GRCh37_chr.fa.gz.fai",
                 "ref/GRCh37_chr.fa.gz.gzi", "ref/dbsnp_GRCh37_chr.vcf.gz", "ref/dbsnp_GRCh37_chr.vcf.gz.tbi",
                 "ref/1000G_phase3_sites_GRCh37_chr.vcf.gz", "ref/1000G_phase3_sites_GRCh37_chr.vcf.gz.tbi"}


def check_runner(runner):
    require(all(isinstance(runner[key], str) and bool(runner[key])
                for key in ("id", "cpu_model", "platform", "python", "sqlite", "scratch_filesystem")),
            "runner identity")
    require(runner["scratch_filesystem"] not in ("tmpfs", "ramfs", "devtmpfs"), "on-disk scratch")
    integer(runner["scratch_capacity_bytes"], "scratch filesystem capacity", scored.DISK_HEADROOM)
    cpus = runner["cpu_set"]
    require(isinstance(cpus, list) and len(cpus) == 2 and cpus[0] != cpus[1], "runner CPUs")
    for cpu in cpus:
        integer(cpu, "runner CPU")
    require(digest(runner["python_sha256"]), "runner Python digest")
    for key, names in (("tools", scored.RUNNER_TOOLS), ("dependencies", scored.RUNNER_PACKAGES)):
        require(runner[key].keys() == set(names)
                and all(isinstance(value, str) and bool(value) for value in runner[key].values()),
                f"runner {key} versions")


def check_expected(conf, fixtures):
    equal(conf["format"], scored.REPORT_FORMAT, "scored report version")
    equal(conf["fixture_revision"], scored.SAFE, "fixture source commit")
    equal(conf["budget_bytes"], scored.BUDGET, "peak budget")
    equal(conf["disk_headroom_bytes"], scored.DISK_HEADROOM, "disk headroom")
    equal(conf["hash_seed"], 37, "hash seed")
    equal(conf["harness"], scored.harness_fingerprints(), "local harness fingerprints")
    integer(conf["pairs"], "pair count", 1)
    integer(conf["timeout_s"], "trial timeout", 1)
    require(type(conf["gc_diagnostics"]) is bool, "GC diagnostics mode")
    require(conf["start"] in ("baseline", "candidate"), "starting role")
    require(isinstance(conf["cases"], list) and len(conf["cases"]) == len(fixtures) > 0
            and set(conf["cases"]) == fixtures.keys(), "required cases")
    revisions = conf["revisions"]
    require(revisions.keys() in ({"baseline"}, {"baseline", "candidate"}), "trial roles")
    require(all(digest(revision, commit=True) for revision in revisions.values()), "exact revision")
    if "candidate" in revisions:
        require(revisions["baseline"] != revisions["candidate"]
                and scored.contract(revisions["candidate"]) in (scored.CURRENT, scored.MODERN), "candidate revision contract")
    else:
        require(conf["start"] == "baseline", "unpaired starting role")
    equal(conf["contracts"], {role: scored.contract(sha) for role, sha in revisions.items()}, "revision contracts")
    check_runner(conf["runner"])
    for case, fixture in fixtures.items():
        equal(fixture["shape"], scored.workload(case), "predeclared workload shape")
        catalogs = {"data/prs.db", "refresh.db"}
        require(fixture["files"].keys() == FIXTURE_FILES - catalogs, "fixture file set")
        artifacts = fixture["artifacts"]
        equal(sorted(artifacts), sorted(revisions), "role artifact set")
        fingerprints = list(fixture["files"].values())
        for role, artifact in artifacts.items():
            equal(artifact["revision"], revisions[role], "artifact producer")
            require(artifact["files"].keys() == catalogs, "catalog set")
            fingerprints.extend(artifact["files"].values())
            require(artifact["files"]["refresh.db"]["sha256"] != artifact["files"]["data/prs.db"]["sha256"],
                    "stale refresh catalog")
            logical = artifact["logical"]
            equal(logical, artifacts["baseline"]["logical"], "logical model or panel mismatch")
            require(digest(logical["panel"]) and isinstance(logical["generations"], list)
                    and len(logical["generations"]) == len(set(logical["generations"])) == 2
                    and all(map(digest, logical["generations"])), "model generations")
            work = artifact["work"]
            equal(work, artifacts["baseline"]["work"], "output truth mismatch")
            require(digest(work["variants_sha256"]), "normalized records digest")
            equal(work, scored.oracle.expected(scored.CASES[case], revisions[role], work["variants_sha256"]),
                  "independent summary truth")
        if len(artifacts) == 2 and len({c["scoring_version"] for c in conf["contracts"].values()}) > 1:
            for name in catalogs:
                require(artifacts["baseline"]["files"][name]["sha256"] !=
                        artifacts["candidate"]["files"][name]["sha256"], "relabelled catalog")
        for fingerprint in fingerprints:
            integer(fingerprint["bytes"], "fixture file size", 1)
            require(digest(fingerprint["sha256"]), "fixture file digest")


def validate_light_report(raw, expected, sha256):
    """Validate a complete paired lightweight block including its unsampled output."""
    require(digest(sha256) and hashlib.sha256(raw).hexdigest() == sha256, "light report byte digest")
    require(raw.endswith(b"\n"), "truncated light report")
    try:
        records = iter(raw.splitlines())
        conf, fixture = expected["configuration"], expected["fixture"]
        equal(parse_json(next(records)), dict(event="configuration", **conf), "light configuration")
        equal(parse_json(next(records)), dict(event="fixture", **fixture), "light fixture")
        check_runner(conf["runner"])
        equal(conf["format"], projections.LIGHT_FORMAT, "light format")
        equal(conf["pairs"], 5, "light pairs")
        equal(conf["hash_seed"], 37, "light seed")
        equal(conf["harness"], scored.harness_fingerprints(), "light harness")
        require(conf["start"] in ("baseline", "candidate") and type(conf["gc_diagnostics"]) is bool,
                "light trial order or diagnostic mode")
        n = conf["variants"]
        require(type(n) is int and 66 <= n <= projections.VARIANTS, "light variant count")
        roles = ["baseline", "candidate"]
        revisions = conf["revisions"]
        require(set(revisions) == set(roles) and len(set(revisions.values())) == 2, "light revisions")
        equal(conf["layouts"], {role: projections.baseline_layout(revisions[role]) for role in roles},
              "light projection layouts")
        equal(conf["layouts"]["candidate"], projections.CURRENT, "light candidate layout")
        equal(sorted(fixture["work"]), roles, "light work roles")
        equal(sorted(fixture["files"]), sorted(FIXTURE_FILES - {"data/prs.db", "refresh.db", "coverage.bed"}),
              "light fixture files")
        for value in fixture["files"].values():
            integer(value["bytes"], "light input size", 1)
            require(digest(value["sha256"]), "light fixture digest")
        results = {role: [] for role in roles}
        outcomes = dict.fromkeys(scored.REQUIRED - {"prs_precompute"}, "done")
        outcomes.update(dict.fromkeys(scored.SKIPPED | {"prs_precompute"}, "skipped"))
        seen = set()
        for repeat in range(1, 6):
            for role in projections.trial_order(roles, repeat, conf["start"]):
                trial = parse_json(next(records))
                equal([trial[k] for k in ("event", "role", "repeat", "revision", "phase_layout")],
                      ["trial", role, repeat, revisions[role], conf["layouts"][role]], "light trial identity")
                run = trial["run_id"]
                require(isinstance(run, str) and re.fullmatch("[a-f0-9]{32}", run) and run not in seen,
                        "light trial replay")
                seen.add(run)
                equal([trial[k] for k in ("variant_rows", "rsid_rows", "published", "phases", "typed_queries")],
                      [n, 22, True, outcomes, 66], "light work or publication")
                equal(trial["files"], fixture["files"], "copied light input files")
                projection = projections.LAYOUTS[conf["layouts"][role]]
                equal(trial["projection"], [[key, title, outcomes[key]] for key, title in projection],
                      "light phase projection")
                equal(trial["query_s"], projections.query_median(trial["query_samples"], n), "query median")
                seconds(trial["upload_s"], "light upload", 1500)
                integer(trial["peak_kib"], "light peak", 1)
                equal("gc" in trial, conf["gc_diagnostics"], "light GC mode")
                if conf["gc_diagnostics"]:
                    check_gc(trial["gc"], 1500)
                work = fixture["work"][role]
                require(digest(work["variants_sha256"]), "light normalized record digest")
                equal(work, scored.oracle.expected(n, revisions[role], work["variants_sha256"]), "light work truth")
                scored.oracle.check_observation(trial["verifier"], work)
                results[role].append(trial)
        summary = projections.summarize(results)
        equal(parse_json(next(records)), dict(event="medians", **summary), "light medians and warnings")
        require(next(records, None) is None, "trailing light trial")
        return {"light": summary["warnings"]}
    except (AttributeError, IndexError, KeyError, OverflowError, TypeError, StopIteration) as error:
        raise ValueError("incomplete or malformed light report") from error


def validate_report(report_bytes, expected, sha256):
    """Return {case: [over-20%-median metrics]} after validating every scored trial.

    A promotion gate must require empty warnings or separate owner evidence
    for an accepted performance decision. Resource breaches always fail.
    """
    require(digest(sha256) and hashlib.sha256(report_bytes).hexdigest() == sha256, "report byte digest")
    try:
        require(report_bytes.endswith(b"\n"), "report must contain complete JSON lines")
        events = iter(report_bytes.splitlines())
        conf, fixtures = expected["configuration"], expected["fixtures"]
        check_expected(conf, fixtures)

        def take(event):
            parsed = parse_json(next(events))
            require(isinstance(parsed, dict) and parsed.get("event") == event, f"expected event {event}")
            return {key: value for key, value in parsed.items() if key != "event"}

        equal(take("configuration"), conf, "scored configuration differs from independent inputs")
        revisions = conf["revisions"]
        roles = [role for role in ("baseline", "candidate") if role in revisions]
        warnings = {}
        seen = set()
        for case in conf["cases"]:
            fixture = fixtures[case]
            equal(take("fixture"), dict(case=case, **fixture), "fixture differs from independent inputs")
            samples = {role: [] for role in roles}
            for repeat in range(1, conf["pairs"] + 1):
                for role in projections.trial_order(roles, repeat, conf["start"]):
                    identity = trial_identity(case, repeat, role, revisions)
                    equal(take("trial_start"), identity, "trial order or revision")
                    trial = {event: take(event) for event in scored.event_order(conf["gc_diagnostics"])}
                    equal(take("trial_end"), dict(**identity, exit_code=0), "trial completion")
                    inputs = trial["trial_inputs"]
                    run_id = inputs["run_id"]
                    require(isinstance(run_id, str) and re.fullmatch("[0-9a-f]{32}", run_id)
                            and run_id not in seen, "missing or repeated trial ID")
                    seen.add(run_id)
                    equal([inputs["label"], inputs["repeat"], inputs["revision"], trial["resources"]["run_id"]],
                          [role, repeat, revisions[role], run_id], "trial workload binding")
                    check_trial(trial, fixture, case, conf, role)
                    samples[role].append(trial)
            summary = scored.summarize(samples)
            equal(take("medians"), dict(case=case, **summary), "recomputed medians and warnings")
            warnings[case] = summary["warnings"]
        require(next(events, None) is None, "unexpected trailing report events")
        return warnings
    except (AttributeError, IndexError, KeyError, OverflowError, TypeError, StopIteration) as error:
        raise ValueError(f"incomplete or malformed scored report ({type(error).__name__})") from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--expect", type=Path, required=True, help="independently prepared and trusted JSON")
    parser.add_argument("--sha256", required=True, help="trusted SHA-256 of exact report bytes")
    args = parser.parse_args()
    try:
        expected = parse_json(args.expect.read_bytes())
        validator = validate_light_report if (isinstance(expected, dict) and
                                              "fixture" in expected) else validate_report
        warnings = validator(args.report.read_bytes(), expected, args.sha256)
        if any(warnings.values()):
            raise ValueError(f"performance decision required for {warnings}")
    except (ValueError, OSError) as exc:
        parser.exit(status=1, message=f"scored scale evidence rejected: {exc}\n")
    print(json.dumps({"report_sha256": args.sha256, "warnings": warnings}, sort_keys=True))


if __name__ == "__main__":
    main()
