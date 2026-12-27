"""Negative controls for the score-enabled benchmark's checks."""

import copy
from contextlib import closing
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from build_prs_precomputed import META_SCHEMA, SCHEMA
from mcp_server import prs_store, scoring
from mcp_server.score_stability import Completions
from tests import check_prs_scale as scale, check_scale


class PrsScaleChecks(unittest.TestCase):
    def score_payload(self):
        factors = []
        for sid, raw, used, mapped, percentile, support in (
            (scale.LARGE, 3311.0, 2222, 2244, 50.0, (2200, 22, 0, 22, 0, 0, 0, 22, 0, 0)),
            (scale.SMALL, 3.0, 3, 3, 30.0, (2, 1, 0, 0, 0, 0, 0, 0, 0, 0)),
            (scale.GAP, 1.5, 1, 2, None, (1, 0, 0, 1, 0, 0, 0, 1, 0, 0)),
        ):
            factors.append(dict(score_id=sid, raw_score=raw, variants_used=used,
                                variants_mapped=mapped, variants_total=mapped,
                                coverage=round(used / mapped, 4), percentile=percentile,
                                reference_population="EUR" if percentile is not None else None,
                                rank_withheld_reason=None if percentile is not None else "insufficient_support",
                                evidence=dict(zip(scale.COUNTS, support, strict=True)),
                                selection_eligible=sid != scale.GAP,
                                selection_excluded_reason="rank_withheld" if sid == scale.GAP else None))
        return {"total_matches": 3, "factors": factors}

    def test_archive_and_head_have_distinct_exact_runtime_contracts(self):
        for revision in (scale.SAFE, "a55072c1d66e4bfdfee66df83fff086ae36ceb49"):
            self.assertEqual(scale.contract(revision), scale.ARCHIVED)
        self.assertEqual(scale.contract(scale.oracle.B), scale.CURRENT)
        self.assertEqual(scale.ARCHIVED["distribution_version"], scale.CURRENT["distribution_version"])
        self.assertNotEqual(scale.ARCHIVED["cache_columns"], scale.CURRENT["cache_columns"])
        archived = self.score_payload()
        for factor in archived["factors"]:
            factor.pop("selection_eligible")
            factor.pop("selection_excluded_reason")
        scale.validate_scores(archived, 2200, False, schema=scale.ARCHIVED)
        archived["factors"][0]["selection_eligible"] = True
        with self.assertRaisesRegex(AssertionError, "selection"):
            scale.validate_scores(archived, 2200, False, schema=scale.ARCHIVED)

    def test_native_reference_generations_and_layout(self):
        from mcp_server.scoring import SCORING_VERSION

        version = SCORING_VERSION
        with (tempfile.TemporaryDirectory() as tmp, patch.dict(scale.CASES, unit=132),
              patch.object(scale, "model_widths", return_value={})):
            source = Path(tmp)
            (source / "data").mkdir()
            logical = scale.build_references(source, "unit", version)
            self.assertEqual(logical, dict(
                panel="ececac4cc0b7bc2b884f2d8bcfaa045ad55fa8bc4448ab35227511674caae7db",
                generations=["49ac2964e3695134d3caaf8c220c1d8428c208ae1fb7959781bb4e30f5a8c918",
                             "9924d7a130324299228a1695641d5310baa3c5bbc2c94c9012b948f995fa33b4"]))
            truth = scale.reference_truth("unit", True)
            with self.assertRaises(AssertionError):
                scale.validate_reference(source/"data/prs.db", "unit", True, version, *truth)
            other = 5 if version == 4 else 4
            with self.assertRaises(AssertionError):
                scale.build_references(source, "unit", other)
            with closing(sqlite3.connect(source/"refresh.db")) as db, db:
                db.execute("UPDATE prs_meta SET value=? WHERE key='distributions_version'", (str(other),))
            with self.assertRaisesRegex(AssertionError, "layout"):
                scale.validate_reference(source/"refresh.db", "unit", True, other, *truth)

    def test_signed_native_model_mix(self):
        from mcp_server.scoring import SCORING_VERSION

        profile = "unit-model-mix"
        with (tempfile.TemporaryDirectory() as tmp, patch.dict(scale.CASES, {profile: 880}),
              patch.object(scale, "model_widths", return_value={16: 2, 32: 3})):
            source = Path(tmp)
            (source/"data").mkdir()
            scale.build_references(source, profile, SCORING_VERSION)
            with closing(sqlite3.connect(source/"refresh.db")) as db, db:
                db.execute("DELETE FROM prs_distributions WHERE reference_population='AFR'")
            with self.assertRaisesRegex(AssertionError, "missing panels"):
                scale.validate_reference(source/"refresh.db", profile, True, SCORING_VERSION,
                                         *scale.reference_truth(profile, True))

    def test_unknown_or_contradictory_layout(self):
        for rev in ("v5", "f"*40, check_scale.BASE):
            with self.assertRaises(ValueError):
                scale.contract(rev)
        with self.assertRaises(ValueError):
            check_scale.baseline_layout(scale.oracle.B, check_scale.LEGACY)

    def test_fragmentation_changes_intervals_and_preserves_site_truth(self):
        plain = scale.workload("smoke")
        fragmented = scale.workload("smoke-fragmented")
        self.assertEqual((plain["variants"], plain["model_rows"]), (2200, 2249))
        self.assertEqual((fragmented["variants"], fragmented["model_rows"]), (2200, 2249))
        self.assertEqual((plain["coverage_intervals"], fragmented["coverage_intervals"]), (22, 154))
        bed = list(scale.coverage_rows(2200, fragmented=True))
        self.assertEqual(bed[:3], [(1, 0, 6), (1, 14, 39), (1, 94, 119)])
        self.assertEqual(len(bed), 154)
        self.assertEqual(scale.expected_rows(2200, False, profile="smoke-fragmented"),
                         scale.expected_rows(2200, False))

    def test_model_mix_predeclares_ranges_and_signed_sum(self):
        self.assertEqual(scale.workload("4m-model-mix")["model_widths"],
                         {"32": 1796, "256": 770, "4096": 128})
        rows = scale.expected_rows(2200, False, profile="smoke-model-mix")
        self.assertEqual(rows["PGS_SYNTH_0000"], (12.0, 16, 16, scale.evidence(16, 0, 0)))
        self.assertEqual(rows["PGS_SYNTH_0004"], (48.0, 64, 64, scale.evidence(64, 0, 0)))

    def test_exact_oracle_detects_raw_count_rank_evidence_and_order_changes(self):
        original = self.score_payload()
        scale.validate_scores(original, 2200, updated=False)
        faults = {"raw_score": 3311.5, "variants_used": 2244, "variants_total": 2245,
                  "coverage": 0.99, "percentile": None, "reference_population": "AFR"}
        for field, value in faults.items():
            with self.subTest(field=field):
                payload = copy.deepcopy(original)
                payload["factors"][0][field] = value
                with self.assertRaisesRegex(AssertionError, "public score"):
                    scale.validate_scores(payload, 2200, updated=False)
        payload = copy.deepcopy(original)
        payload["factors"][0]["evidence"]["supplied_reference"] -= 1
        with self.assertRaisesRegex(AssertionError, "public evidence"):
            scale.validate_scores(payload, 2200, updated=False)
        payload = copy.deepcopy(original)
        payload["factors"].reverse()
        with self.assertRaisesRegex(AssertionError, "public score order"):
            scale.validate_scores(payload, 2200, updated=False)

    def test_initial_generation_is_rejected_after_invalidation(self):
        payload = self.score_payload()
        payload["factors"].insert(0, payload["factors"].pop(1))
        with self.assertRaisesRegex(AssertionError, "PGS_SYNTH_SMALL public score"):
            scale.validate_scores(payload, 2200, updated=True)
        payload["factors"][0].update(raw_score=5, percentile=70)
        scale.validate_scores(payload, 2200, updated=True)

    def test_generic_tool_failure_cannot_pass_as_a_stale_score(self):
        payload = dict(error=True, error_type="error", entity="prs_precomputed",
                       message="matched PRS scores are not "
                       "precomputed for the current catalog")
        with patch.object(scale, "request", return_value=(payload, 0.01)):
            self.assertEqual(scale.score_request(None, 2200, True, refreshing=True), ("stale", 0.01))
            payload["message"] = "database is locked"
            with self.assertRaisesRegex(AssertionError, "refresh rejection"):
                scale.score_request(None, 2200, True, refreshing=True)

    def test_refresh_retries_exact_continuation_error_from_first_page(self):
        changed = dict(
            error=True, error_type="invalid_continuation", entity="continuation",
            message="Missing, stale or mismatched page continuation.",
            suggestion="Discard previous pages. Restart from the first page and follow more_results exactly.",
        )
        fresh = self.score_payload()
        fresh["factors"].insert(0, fresh["factors"].pop(1))
        fresh["factors"][0].update(raw_score=5, percentile=70)
        with patch.object(scale, "request", side_effect=[(changed, 0.1), (fresh, 0.05)]) as call, \
                patch.object(scale, "print", create=True) as logged:
            self.assertEqual(scale.score_request(None, 2200, True, refreshing=True), ("page_restart", 0.1))
            self.assertEqual(scale.score_request(None, 2200, True), ("scored", 0.05))
        self.assertEqual(call.call_args_list[0], call.call_args_list[1])
        self.assertNotIn("offset", call.call_args.kwargs)
        self.assertNotIn("continuation", call.call_args.kwargs)
        logged.assert_called_once()
        with patch.object(scale, "request", return_value=(changed, 0.1)):
            with self.assertRaisesRegex(AssertionError, "score tool"):
                scale.score_request(None, 2200, True)
            changed["suggestion"] = "unexpected"
            with self.assertRaisesRegex(AssertionError, "score tool"):
                scale.score_request(None, 2200, True, refreshing=True)

    def test_done_upload_with_skipped_or_failed_prs_is_rejected(self):
        outcomes = dict.fromkeys(("normalize", "annotate", "build_db", "callable", "prs_precompute",
                                  "allele_freq", "genome_summary", "pmids"), ("done", 4))
        outcomes["catalogs"] = ("skipped", 4)
        visible = dict(state="done", phase="done",
                       phases=[dict(key=key, label=label, status=outcomes[key][0])
                               for key, label in check_scale.ROWS])
        status = dict(phase_outcomes=outcomes, phase_log=[("prs_precompute", 2)])
        self.assertEqual(scale.validate_phases(status, visible), 2)
        for failure in ("skipped", "failed"):
            with self.subTest(failure=failure):
                outcomes["prs_precompute"] = (failure, 4)
                with self.assertRaisesRegex(AssertionError, "upload phases"):
                    scale.validate_phases(status, visible)

    def test_declared_status_layouts_are_exact_in_both_drivers(self):
        for baseline in (scale.SAFE, check_scale.BASE, "a55072c1d66e4bfdfee66df83fff086ae36ceb49"):
            self.assertEqual(check_scale.baseline_layout(baseline), "legacy-9")
            with self.assertRaisesRegex(ValueError, "contradictory"):
                check_scale.baseline_layout(baseline, "current-9")
        self.assertEqual(check_scale.baseline_layout(scale.oracle.B), "previous-11")
        with self.assertRaises(ValueError):
            check_scale.baseline_layout("other", "legacy-9")
        with self.assertRaises(ValueError):
            check_scale.baseline_layout("other", "permissive")
        keys = "normalize annotate build_db callable catalogs prs_precompute allele_freq genome_summary pmids metadata fulltext".split()
        layouts = {"current-9": keys[:9], "previous-11": keys, "legacy-9": keys[:6] + keys[8:]}
        self.assertEqual(check_scale.LAYOUTS.keys(), layouts.keys())
        for layout, names in layouts.items():
            values = scale.phase_outcomes(layout)
            status = dict(phase_outcomes={k: (v, 3) for k, v in values.items()},
                          phase_log=[("prs_precompute", 1)])
            self.assertEqual([k for k, _ in check_scale.LAYOUTS[layout]], names)
            rows = [dict(key=k, label=label, status=values[k], elapsed=None)
                    for k, label in check_scale.LAYOUTS[layout]]
            visible = dict(state="done", phase="done", phases=rows, elapsed_total=1)
            self.assertEqual(scale.validate_phases(status, visible, layout), 2)
            recovered = dict(state="done", phase="", elapsed_total=None,
                             phases=[] if layout == "legacy-9" else rows)
            check_scale.validate_projection(recovered, values, layout, recovered=True)
            for other in layouts.keys() - {layout}:
                with self.assertRaisesRegex(AssertionError, "phase projection"):
                    check_scale.validate_projection(recovered, scale.phase_outcomes(other), other,
                                                    recovered=True)
            for wrong in (rows[:6] + rows[7:], rows + rows[-1:], rows[::-1],
                          [dict(rows[0], status="failed"), *rows[1:]]):
                changed = dict(visible, phases=wrong)
                with self.assertRaisesRegex(AssertionError, "phase projection"):
                    scale.validate_phases(status, changed, layout)
                with self.assertRaisesRegex(AssertionError, "phase projection"):
                    check_scale.validate_projection(changed, values, layout)
            if layout != "current-9":
                with self.assertRaisesRegex(AssertionError, "upload phases"):
                    scale.validate_phases(status, visible)  # candidate always defaults to nine

    def test_complete_metadata_cannot_hide_missing_or_corrupt_scores(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        genome = root / "score.db"
        payload = self.score_payload()
        schema = dict(scale.CURRENT, scoring_version=scoring.SCORING_VERSION,
                      coverage_version=prs_store.COVERAGE_VERSION)
        sig = "sig:v{scoring_version}:coverage{coverage_version}".format(**schema)
        with closing(sqlite3.connect(genome)) as db, db:
            db.executescript(SCHEMA + META_SCHEMA)
            db.execute("INSERT INTO prs_precompute_meta VALUES ('r', ?, 'provided', 'coverage', 3)", (sig,))
            for f in payload["factors"]:
                fields = (f["score_id"], f["raw_score"], f["variants_used"], f["variants_mapped"],
                          0, 0.0, f["raw_score"], sig, "r", *f["evidence"].values())
                # Fixed observed contribution plus 0.5 per unit-weight gap.
                proof = Completions(f["variants_mapped"])
                gaps = f["evidence"]["imputed"]
                for i in range(f["variants_used"]):
                    proof.add(0 if i else f["raw_score"] - 0.5 * gaps, 1.0, True, 0.25)
                for _ in range(gaps):
                    proof.add(0.5, 1.0, False, 0.25)
                fields += (prs_store.stability_payload(fields, proof.finish()),)
                db.execute("INSERT INTO prs_precomputed VALUES (" + ",".join("?" * len(fields)) + ")",
                           fields)
        # Exercise the benchmark comparison independently of publication freshness.
        with patch("mcp_server.prs_store.precompute_fresh", return_value=True), \
                patch("mcp_server.prs_store.precompute_sig", return_value=sig):
            self.assertEqual(scale.validate_cache(genome, 2200, False, schema=schema),
                             ("r", {"cache_sha256": scale.cache_truth(2200, False),
                                    "cache_columns": scale.CURRENT["cache_columns"]}))
            with self.assertRaisesRegex(AssertionError, "cache schema"):
                scale.validate_cache(genome, 2200, False, schema=scale.ARCHIVED)
            with closing(sqlite3.connect(genome)) as db, db:
                db.execute("UPDATE prs_precomputed SET raw_score=10 WHERE score_id=?", (scale.SMALL,))
            with self.assertRaisesRegex(AssertionError, "PGS_SYNTH_SMALL cache row"):
                scale.validate_cache(genome, 2200, False, schema=schema)
            with closing(sqlite3.connect(genome)) as db, db:
                db.execute("DELETE FROM prs_precomputed WHERE score_id=?", (scale.SMALL,))
            with self.assertRaisesRegex(AssertionError, "missing cache rows"):
                scale.validate_cache(genome, 2200, False, schema=schema)

    def test_fingerprints_detect_same_size_change(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        (root / "fixture").write_bytes(b"score")
        expected = scale.fingerprints(root)
        (root / "fixture").write_bytes(b"stale")
        self.assertEqual(scale.fingerprints(root)["fixture"]["bytes"], expected["fixture"]["bytes"])
        self.assertNotEqual(scale.fingerprints(root), expected)


if __name__ == "__main__":
    unittest.main()
