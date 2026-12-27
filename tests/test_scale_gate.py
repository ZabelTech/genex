"""Small offline negative controls for the release evidence gate."""

import hashlib
import json
import unittest

from tests import check_prs_scale as scored
from tests import check_scale, check_scale_gate


class ScaleGateTests(unittest.TestCase):
    def test_reverse_preserves_roles(self):
        roles = {"baseline": "old", "candidate": "new"}
        self.assertEqual([check_scale.trial_order(roles, i, "baseline") for i in (1, 2, 3)],
                         [["baseline", "candidate"], ["candidate", "baseline"], ["baseline", "candidate"]])
        self.assertEqual([check_scale.trial_order(roles, i, "candidate") for i in (1, 2, 3)],
                         [["candidate", "baseline"], ["baseline", "candidate"], ["candidate", "baseline"]])

    def test_empty_report_rejected(self):
        with self.assertRaises(ValueError):
            check_scale_gate.validate_report(b"", {}, "0" * 64)

    def test_full_size_needs_separate_observed_ready_and_warm_requests(self):
        for ready, warm in (([], 3), ([3, 3], 4), ([4, 3], 5), ([4], 4), ([5], 4)):
            with self.subTest(ready=ready, warm=warm), self.assertRaises(ValueError):
                check_scale_gate.check_ready_requests(
                    {"ready_request_ids": ready, "warm_request_id": warm}, len(ready), "4m-fragmented")
        check_scale_gate.check_ready_requests(
            {"ready_request_ids": [3, 5], "warm_request_id": 6}, 2, "4m-fragmented")

    def test_lightweight_median_requires_every_correct_query_row(self):
        samples = [{"row": row, "elapsed_s": i + 1}
                   for i, row in enumerate(check_scale.expected_query_rows(2200))]
        self.assertEqual(len(samples), 66)
        self.assertEqual(check_scale.query_median(samples, 2200), 33.5)
        forged = dict(samples[0], row=[True, *samples[0]["row"][1:]])
        for changed in (samples[:-1], samples[:-1] + samples[:1], [forged, *samples[1:]],
                        [dict(samples[0], elapsed_s=float("nan")), *samples[1:]]):
            with self.assertRaises(ValueError):
                check_scale.query_median(changed, 2200)

    def test_typed_queries_reject_boolean_match_count_at_collection(self):
        import asyncio
        from types import SimpleNamespace
        from unittest.mock import AsyncMock, patch
        from mcp_server.schemas import VariantsOut

        # Bypass coercion to exercise the collector's own contract on a malformed result.
        row = SimpleNamespace(chrom="chr1", pos=5, ref="A", alt="G", gt="0/1", dp=30, gq=99,
                              qual=60.0, filter="PASS", rsid="rs1000001")
        payload = VariantsOut.model_construct(total_matches=True, status="variant",
                                              query_build="GRCh37", variants=[row])
        with (patch("mcp_server.tools.query_variant", AsyncMock(return_value=payload)),
              self.assertRaises(AssertionError)):
            asyncio.run(check_scale.queries(132))


def example():
    baseline = scored.PLANNING
    candidate = scored.oracle.B
    fixture_files = {name: {"bytes": i, "sha256": f"{i:064x}"}
                     for i, name in enumerate(sorted(check_scale_gate.FIXTURE_FILES), 1)}
    conf = {
        "format": scored.REPORT_FORMAT, "fixture_revision": scored.SAFE, "hash_seed": 37,
        "cases": ["smoke"], "pairs": 2, "start": "candidate", "gc_diagnostics": True, "timeout_s": 90,
        "revisions": {"baseline": baseline, "candidate": candidate},
        "contracts": {"baseline": scored.ARCHIVED, "candidate": scored.CURRENT},
        "harness": scored.harness_fingerprints(), "budget_bytes": 6 * 2**30, "disk_headroom_bytes": 2**30,
        "runner": {"id": "test-runner", "cpu_model": "amd64", "cpu_set": [2, 4], "platform": "test-linux",
                   "python": "3.12.3", "python_sha256": "d" * 64, "sqlite": "3.45",
                   "scratch_filesystem": "ext2/ext3", "scratch_capacity_bytes": 100 * 2**30,
                   "tools": dict.fromkeys(scored.RUNNER_TOOLS, "tool-v1"),
                   "dependencies": dict.fromkeys(scored.RUNNER_PACKAGES, "package-v1")},
    }
    catalogs = {name: fixture_files[name] for name in ("data/prs.db", "refresh.db")}
    logical = {"panel": "a"*64, "generations": ["b"*64, "c"*64]}
    work = scored.oracle.expected(2200, candidate, "e"*64)
    fixture = {"shape": scored.workload("smoke"),
               "files": {k: v for k, v in fixture_files.items() if k not in catalogs},
               "artifacts": {role: dict(revision=rev, files=catalogs, logical=logical, work=work)
                             for role, rev in conf["revisions"].items()}}
    expected = {"configuration": conf, "fixtures": {"smoke": fixture}}
    events = [dict(event="configuration", **conf), dict(event="fixture", case="smoke", **fixture)]
    outcomes = dict.fromkeys(("normalize", "annotate", "build_db", "callable", "prs_precompute",
                              "allele_freq", "genome_summary", "pmids"), "done")
    outcomes.update(dict.fromkeys(("catalogs", "metadata", "fulltext"), "skipped"))
    trials = {"baseline": [], "candidate": []}
    gc = {"collections": 1, "wall_s": 9.0, "gc_s": 1.0, "non_gc_s": 8.0}
    for repeat, labels in enumerate((("candidate", "baseline"), ("baseline", "candidate")), 1):
        for label in labels:
            identity = dict(case="smoke", repeat=repeat, revision=conf["revisions"][label], label=label)
            schema = conf["contracts"][label]
            rows = [[key, name, outcomes[key]] for key, name in check_scale.LAYOUTS[schema["phase_layout"]]]
            cache = {"cache_columns": schema["cache_columns"], "coverage_intervals": 22,
                     "explicit_origins": 22 if schema["origins"] else 0}
            fresh = {"scores": scored.score_truth(2200, True, schema),
                     "cache_sha256": scored.cache_truth(2200, True), **cache}
            run_id = f"{len(events):032x}"
            trial = dict(
                trial_inputs=dict(files=fixture_files, label=label, repeat=repeat, revision=conf["revisions"][label],
                                  run_id=run_id),
                runtime={"scoring_version": 4, "coverage_version": 2 if label == "baseline" else 5,
                         "distribution_version": 4},
                initial={"upload_s": 2.0, "precompute_s": 1.0, "score_s": 0.1, "variant_rows": 2200,
                         "rsid_rows": 22, "model_mix_panels": [], "projection": rows, "phases": outcomes,
                         "lookup_s": scored.distribution([0.05] * 68),
                         "scores": scored.score_truth(2200, False, schema),
                         "cache_sha256": scored.cache_truth(2200, False), **cache},
                refresh_started={"held_lookup_s": 0.1, "held_score_s": 0.2},
                refresh=dict(refresh_s=1.0, rebuild_s=0.5,
                             concurrent_lookup_s=scored.distribution([0.1]),
                             stale_score_s=scored.distribution([0.2]), ready_score_s=None,
                             page_restart_score_s=None, post_refresh_lookup_s=0.1,
                             post_refresh_score_s=0.2, warm_score_s=0.2, first_score_during_poll=False,
                             ready_request_ids=[], warm_request_id=4,
                             continuation_error=scored.PAGE_RESTART,
                             page_order=[scored.LARGE, scored.SMALL, scored.SMALL, scored.LARGE], **fresh),
                gc_serve=gc,
                restart=dict(startup_s=0.2, restart_s=1.0, score_s=0.2, lookup_s=0.1, rebuilds=0,
                             projection=rows if label == "candidate" else [], **fresh),
                gc_restart=gc,
                resources={"elapsed_s": 20.0, "verifier": dict(work=work, peak_kib=100, elapsed_s=0.01),
                           "including_verifier_peak_bytes": 1000, "run_id": run_id, "memory_limit_bytes": 8 * 2**30, "memory_peak_bytes": 123,
                           "memory_events": dict.fromkeys(("low", "high", "max", "oom", "oom_kill"), 0),
                           "swap_current_bytes": 0, "swap_limit_bytes": 0, "cpu_set": [2, 4],
                           "allocated_disk_start_bytes": 100, "allocated_disk_final_bytes": 200,
                           "allocated_disk_peak_sampled_bytes": 210, "disk_sample_s": 0.25,
                           "disk_available_start_bytes": 2**31, "disk_available_min_sampled_bytes": 2**30},
            )
            trials[label].append(trial)
            events.append(dict(event="trial_start", **identity))
            events.extend(dict(event=name, **fields) for name, fields in trial.items())
            events.append(dict(event="trial_end", **identity, exit_code=0))
    events.append(dict(event="medians", case="smoke", **scored.summarize(trials)))
    # Deserialize to avoid shared refs across the supposedly independent inputs.
    return json.loads(json.dumps(events)), json.loads(json.dumps(expected))


def report_bytes(events):
    return "".join(json.dumps(event) + "\n" for event in events).encode()


class ReportTests(unittest.TestCase):
    def validate(self, events, expected):
        report = report_bytes(events)
        return check_scale_gate.validate_report(report, expected, hashlib.sha256(report).hexdigest())

    def test_scored_complete_and_bound_to_independent_bytes(self):
        events, expected = example()
        self.assertEqual(self.validate(events, expected), {"smoke": []})
        report = report_bytes(events)
        with self.assertRaisesRegex(ValueError, "byte digest"):
            check_scale_gate.validate_report(report + b"\n", expected, hashlib.sha256(report).hexdigest())

    def test_rejects_recomputed_digest_on_invalid_content(self):
        def changed(event, **fields):
            return lambda line: line.update(fields) if line["event"] == event else None

        def bad_score(line):
            if line["event"] == "initial":
                line["scores"][0]["raw_score"] += 0.5

        def bad_phase(line):
            if line["event"] == "initial":
                line["projection"].pop(6)

        def pressure(line):
            if line["event"] == "resources":
                line["memory_events"]["max"] = 1

        def fixture(line):
            if line["event"] == "trial_inputs":
                line["files"]["refresh.db"]["sha256"] = "0" * 64

        cases = (
            ("configuration", changed("configuration", pairs=1)),
            ("configuration", changed("configuration", runner={"id": "other"})),
            ("trial order", changed("trial_start", label="baseline")),
            ("trial order", changed("trial_start", revision="2" * 40)),
            ("runtime scoring", changed("runtime", coverage_version=2)),
            ("runtime scoring", changed("runtime", distribution_version=3)),
            ("public scores", bad_score),
            ("cache truth", changed("initial", cache_sha256="0" * 64)),
            ("observed cache schema", changed("initial", cache_columns=scored.ARCHIVED["cache_columns"])),
            ("initial phase projection", bad_phase),
            ("scored phase", changed("initial", phases={"prs_precompute": "skipped"})),
            ("precompute_s", changed("initial", precompute_s=-1)),
            ("score_s", changed("initial", score_s=float("inf"))),
            ("inconsistent stage", changed("initial", precompute_s=3)),
            ("first score timing", changed("refresh", post_refresh_score_s=0.1)),
            ("GC/non-GC time sum", changed("gc_restart", non_gc_s=3)),
            ("resource budget", pressure),
            ("resource budget", changed("resources", memory_peak_bytes=6 * 2**30 + 1)),
            ("resource budget", changed("resources", disk_available_min_sampled_bytes=2**30 - 1)),
            ("swap hard cap", changed("resources", swap_limit_bytes=500)),
            ("copied trial inputs", fixture),
            ("trial completion", changed("trial_end", exit_code=9)),
            ("recomputed medians", changed("medians", warnings=["fake"])),
        )
        for error, fault in cases:
            with self.subTest(error=error, fault=fault.__name__):
                events, expected = example()
                for line in events:
                    fault(line)
                with self.assertRaisesRegex(ValueError, error if error != "score_s" else "nonfinite"):
                    self.validate(events, expected)

    def test_missing_trial_scores_and_lightweight_report_fail(self):
        events, expected = example()
        with self.assertRaisesRegex(ValueError, "trial_start"):
            self.validate(events[:13] + events[-1:], expected)
        with self.assertRaisesRegex(ValueError, "malformed"):
            del events[5]["scores"]
            self.validate(events, expected)
        with self.assertRaisesRegex(ValueError, "configuration"):
            self.validate([{"event": "lightweight"}], expected)

    def test_unresolved_slowdown_is_visible_even_with_honest_medians(self):
        events, expected = example()
        events[5]["upload_s"] = 4.0
        events[5 + 3 * 11]["upload_s"] = 4.0
        trial_chunks = [events[i:i + 11] for i in range(2, len(events) - 1, 11)]
        samples = {"baseline": [], "candidate": []}
        for chunk in trial_chunks:
            samples[chunk[0]["label"]].append({row["event"]: row for row in chunk[1:-1]})
        events[-1].update(scored.summarize(samples))
        self.assertEqual(self.validate(events, expected), {"smoke": ["upload_s"]})

    def test_modern_role_requires_both_native_catalogs(self):
        from unittest.mock import patch

        events, expected = example()
        conf = expected["configuration"]
        artifact = expected["fixtures"]["smoke"]["artifacts"]["candidate"]
        revision = "5"*40
        artifact["revision"] = conf["revisions"]["candidate"] = revision
        conf["contracts"]["candidate"] = scored.MODERN
        events[0].update(conf)
        events[1]["artifacts"]["candidate"] = artifact
        for index, row in enumerate(events):
            if row.get("label") == "candidate":
                row["revision"] = revision
                if row["event"] == "trial_inputs":
                    row["files"].update(artifact["files"])
                    events[index+1].update(scoring_version=5, distribution_version=5)
        with (patch.object(scored.oracle, "current_version", return_value=(5, 5)),
              patch.object(check_scale, "baseline_layout", return_value=scored.MODERN["phase_layout"])):
            for filename in ("data/prs.db", "refresh.db"):
                with self.assertRaisesRegex(ValueError, "relabelled catalog"):
                    self.validate(events, expected)
                artifact["files"][filename]["sha256"] = hashlib.sha256(filename.encode()).hexdigest()
            self.assertEqual(self.validate(events, expected), {"smoke": []})
            artifact["logical"]["panel"] = "0"*64
            with self.assertRaisesRegex(ValueError, "logical model or panel mismatch"):
                self.validate(events, expected)

    def test_work_proof_required_and_bound_per_trial(self):
        for field in ("verifier", "run_id", "including_verifier_peak_bytes"):
            events, expected = example()
            resources = next(row for row in events if row["event"] == "resources")
            del resources[field]
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.validate(events, expected)
        events, expected = example()
        trials = [row for row in events if row["event"] == "resources"]
        trials[1]["run_id"] = trials[0]["run_id"]
        with self.assertRaisesRegex(ValueError, "binding"):
            self.validate(events, expected)
        events, expected = example()
        fixture = expected["fixtures"]["smoke"]
        for role in fixture["artifacts"].values():
            role["files"]["refresh.db"] = role["files"]["data/prs.db"]
        events[1].update(fixture)
        with self.assertRaisesRegex(ValueError, "stale refresh"):
            self.validate(events, expected)

    def test_light_paired_control_rejects_fast_incomplete_results(self):
        # Invent fixed costs. No upload, query, timing or runner invocation.
        n = 132
        _, template = example()
        runner = template["configuration"]["runner"]
        roles = dict(baseline=check_scale.BASE, candidate=scored.oracle.B)
        layouts = {role: check_scale.baseline_layout(revision) for role, revision in roles.items()}
        conf = dict(format=check_scale.LIGHT_FORMAT, variants=n, revisions=roles, layouts=layouts,
                    pairs=5, start="candidate", gc_diagnostics=False, runner=runner, hash_seed=37,
                    harness=scored.harness_fingerprints())
        files = template["fixtures"]["smoke"]["files"]
        files.pop("coverage.bed")
        work = {role: scored.oracle.expected(n, rev) for role, rev in roles.items()}
        fixture = dict(files=files, work=work)
        expected = dict(configuration=conf, fixture=fixture)
        events = [dict(event="configuration", **conf), dict(event="fixture", **fixture)]
        results = {role: [] for role in roles}
        outcomes = scored.phase_outcomes(check_scale.PREVIOUS) | {"prs_precompute": "skipped"}
        for repeat in range(1, 6):
            for role in check_scale.trial_order(roles, repeat, conf["start"]):
                queries = [dict(row=row, elapsed_s=i/1000)
                           for i, row in enumerate(check_scale.expected_query_rows(n), 1)]
                row = dict(event="trial", role=role, revision=roles[role], repeat=repeat,
                           run_id=f"{len(events):032x}", variant_rows=n, rsid_rows=22,
                           published=True, phases=outcomes, phase_layout=layouts[role], files=files,
                           projection=[[k, label, outcomes[k]] for k, label in check_scale.LAYOUTS[layouts[role]]],
                           query_samples=queries, typed_queries=66, query_s=0.0335, peak_kib=100,
                           upload_s=1 if role == "candidate" else 2,
                           verifier=dict(work=work[role], elapsed_s=0.02, peak_kib=80))
                results[role].append(row)
                events.append(row)
        events.append(dict(event="medians", **check_scale.summarize(results)))

        def validate(rows):
            raw = report_bytes(rows)
            return check_scale_gate.validate_light_report(raw, expected, hashlib.sha256(raw).hexdigest())

        self.assertEqual(validate(events), {"light": []})
        for fault in (
            lambda rows: rows.pop(4), lambda rows: rows.append(rows[2]),
            lambda rows: rows[2].update(run_id=rows[3]["run_id"]),
            lambda rows: rows[2]["verifier"]["work"].update(variants_sha256="1"*64),
            lambda rows: rows[2]["projection"].pop(), lambda rows: rows[2]["files"].pop("scale.vcf.gz"),
            lambda rows: rows[2].pop("verifier"), lambda rows: rows[2].update(typed_queries=65),
            lambda rows: rows[2]["query_samples"][0]["row"].__setitem__(0, True),
            lambda rows: rows[2]["query_samples"].pop(), lambda rows: rows[2].update(query_s=1),
            lambda rows: rows[2].update(role="baseline"), lambda rows: rows[2].update(phase_layout="legacy-9"),
        ):
            with self.subTest(fault=fault), self.assertRaises(ValueError):
                rows = json.loads(json.dumps(events))
                fault(rows)
                validate(rows)
