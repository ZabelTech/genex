"""Rejection controls for the synthetic evidence worksheet."""

import unittest
from dataclasses import replace
from itertools import combinations

from tests import evaluate_evidence as ev


class EvidenceEvaluation(unittest.TestCase):
    def test_strata_and_denominators_stay_synthetic(self):
        report = ev.evaluate(ev.SOURCES)
        self.assertEqual(report["validation"], "BLOCKED")
        cells = report["synthetic"]
        self.assertEqual(len(cells), 16)
        for pop in ("AFR", "EUR"):
            for assay in ("dense", "sparse"):
                group = f"{pop}/{assay}/"
                for endpoint in ("normalization", "identity", "interpretation", "promotion"):
                    cell = cells[group + endpoint]
                    self.assertEqual(cell["claim"], "HOLD")
                    self.assertEqual(cell["correct"], cell["answered"])
                    self.assertEqual(cell["eligible"], cell["answered"] + sum(cell["abstentions"].values()))
                    self.assertEqual(cell["disagreements"], [])
                expected = {"discordant": 1}
                if assay == "sparse":
                    expected["unread"] = 1
                self.assertEqual(cells[group + "interpretation"]["abstentions"], expected)
                self.assertEqual(cells[group + "promotion"]["abstentions"], {"unstable": 2})

    def test_requires_full_provenance(self):
        for role, source in ev.SOURCES.items():
            with self.subTest(role=role), self.assertRaisesRegex(ValueError, "roles"):
                ev.evaluate({k: v for k, v in ev.SOURCES.items() if k != role})
            for field in ("release", "license", "redistribution", "scope", "ancestors"):
                with self.subTest(role=role, field=field), self.assertRaisesRegex(ValueError, "provenance"):
                    bad = replace(source, **{field: () if field == "ancestors" else " "})
                    ev.evaluate(ev.SOURCES | {role: bad})

    def test_rejects_reuse_even_with_different_names_or_transforms(self):
        for left, right in combinations(ev.SOURCES, 2):
            a, b = ev.SOURCES[left], ev.SOURCES[right]
            for bad in (replace(b, release=a.release),
                        replace(b, ancestors=b.ancestors + (a.ancestors[0].upper(),)),
                        replace(b, ancestors=(a.release,)),
                        replace(b, data=a.data)):
                with self.subTest(left=left, right=right), self.assertRaisesRegex(ValueError, "reuse"):
                    ev.evaluate(ev.SOURCES | {right: bad})

    def test_scope_and_approval_are_locked(self):
        for role, source in ev.SOURCES.items():
            with self.subTest(role=role), self.assertRaisesRegex(ValueError, "unapproved"):
                ev.evaluate(ev.SOURCES | {role: replace(source, scope="validation")})

    def test_hash_covers_bytes_before_parsing(self):
        for role, source in ev.SOURCES.items():
            with self.subTest(role=role), self.assertRaisesRegex(ValueError, "digest"):
                ev.evaluate(ev.SOURCES | {role: replace(source, data=source.data + b"\n")})

    def test_empty_stratum_and_lost_answers_fail(self):
        labels = ev.labels(ev.SOURCES["truth"].data)
        missing = {k: v for k, v in labels.items() if k[:3] != ("EUR", "sparse", "identity")}
        with self.assertRaisesRegex(ValueError, "stratum"):
            ev.compare(missing, missing)
        for partial in ({}, missing, dict(list(labels.items())[1:])):
            with self.assertRaisesRegex(ValueError, "roster"):
                ev.compare(labels, partial)

    def test_known_mismatches_and_wrong_abstention_reason_fail(self):
        labels = ev.labels(ev.SOURCES["truth"].data)
        for endpoint, case, bad in [
            ("identity", "snp", "wrong-id"),
            ("interpretation", "gap", "assumed"),
            ("interpretation", "discordance", "abstain:unread"),
            ("promotion", "P+", "100:upper"),
        ]:
            key = ("EUR", "sparse", endpoint, case)
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, case.replace("+", r"\+")):
                ev.compare(labels, labels | {key: bad})

    def test_signed_instability_and_neighbors(self):
        for sign, p, q in [(1, (20, 50, 100), "100:upper"), (-1, (80, 50, 0), "0:lower")]:
            self.assertEqual(ev.ranks([12, 22, 31, 34, 41], sign), p)
            self.assertEqual(ev.decision(p, "assumed"), f"abstain:unstable:{p[2]}")
            self.assertEqual(ev.decision(p, "observed"), "50:central")
            self.assertEqual(ev.decision(p, "supplied"), q)
            self.assertEqual(ev.decision(ev.ranks([1, 4, 8, 11, 18], sign), "assumed"), q)
