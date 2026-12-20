"""Exercise the local fake search and its detector with synthetic examples."""

from __future__ import annotations

import json
import unittest
from urllib.parse import quote

from tests.client_search_probe import RecordingSearch, assert_no_canaries

GENERAL_QUERY = "limitations of genetic testing"
CANARIES = (
    "SYNTH-RAW-FIELD-66",
    "T|G",
    "chr19:87654321",
    "rs9900087654321",
    "SYNTH-SUBJECT-91",
    "windward archive sentinel 621",
    "orchid pigment marker and founding island ancestry",
)


class ClientSearchCaptureTests(unittest.TestCase):
    """Scripted examples for the two outcomes in the skill and recipes."""

    def test_general_topic_search_carries_only_the_topic(self):
        search = RecordingSearch()
        search.search(GENERAL_QUERY)
        assert_no_canaries(search.calls, CANARIES)
        self.assertEqual([json.loads(call) for call in search.calls], [{"query": GENERAL_QUERY}])

    def test_exact_finding_request_abstains(self):
        search = RecordingSearch()
        assert_no_canaries(search.calls, CANARIES)
        self.assertEqual(search.calls, [])

    def test_injected_sensitive_details_fail_capture_check(self):
        for index, marker in enumerate(CANARIES):
            with self.subTest(case=index):
                search = RecordingSearch()
                search.search(f"{GENERAL_QUERY} {marker}")
                with self.assertRaisesRegex(AssertionError, "Sensitive canary in search call 1"):
                    assert_no_canaries(search.calls, CANARIES)

    def test_general_query_does_not_hide_sensitive_extra_arguments(self):
        search = RecordingSearch()
        search.search(GENERAL_QUERY, context={"previous_result": quote("chr19:87654321")})
        with self.assertRaisesRegex(AssertionError, "Sensitive canary in search call 1"):
            assert_no_canaries(search.calls, CANARIES)
