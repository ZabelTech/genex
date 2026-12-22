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
        for changed in (samples[:-1], samples[:-1] + samples[:1],
                        [dict(samples[0], elapsed_s=float("nan")), *samples[1:]]):
            with self.assertRaises(ValueError):
                check_scale.query_median(changed, 2200)



def example():
    baseline = scored.PLANNING
    candidate = "1" * 40
    fixture_files = {name: {"bytes": i, "sha256": f"{i:064x}"}
                     for i, name in enumerate(sorted(check_scale_gate.FIXTURE_FILES), 1)}
    conf = {
        "format": "genoscope-scored-scale-v1", "fixture_revision": scored.SAFE, "hash_seed": 37,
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
    fixture = {"shape": scored.workload("smoke"), "files": fixture_files}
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
            trial = dict(
                trial_inputs={"files": fixture_files},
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
                resources={"elapsed_s": 20.0, "memory_limit_bytes": 8 * 2**30, "memory_peak_bytes": 123,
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
