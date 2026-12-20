"""Synthetic exports only. The suite never discovers a user's report directory."""

from contextlib import redirect_stderr, redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from tests import check_tellmegen as cli
from tests import tellmegen_sources as sources


HEADER = b"Name: private-sentinel\nDate: example\n"
ANCESTRY = HEADER + b"""
 Ancestry
   Example    10.00%
 Paternal Lineage
    Paternal Haplogroup   X
 Maternal lineage
    Maternal Haplogroup   Y
 Neanderthal
    DNA Neanderthal   1.0%
 Issued by Example
software first \xc2\xb7 example
"""


def cells_for(pharma):
    cells = [(45.3, 156, "Name"), (350, 156, "Results"),
             (45.3, 180, "Example"), (350, 180, "private-sentinel")]
    if pharma:
        cells.extend([(200, 151, "Pharmacological"), (200, 162, "action"),
                      (200, 174, "test-"), (200, 185, "only")])
    return cells


def bbox(cells, widths=None):
    widths = widths or {}
    identity = [(40.5, 110.8, "Name:"), (80, 110.8, "private-sentinel"),
                (40.5, 125.2, "Date:"), (80, 125.2, "example")]
    body = "".join(
        f'<word xMin="{x}" yMin="{y}" xMax="{x + widths.get(word, 4 * len(word))}" yMax="{y + 8}">{word}</word>'
        for x, y, word in identity + cells
    )
    return ('<doc xmlns="urn:synthetic"><page>' + body + '</page></doc>').encode()


def converter(data, mode):
    if data in (b"ancestry", b"copy"):
        return ANCESTRY if data == b"ancestry" else ANCESTRY.replace(b"first", b"second")
    if mode == "-layout":
        return HEADER
    return bbox(cells_for(data == b"pharmacology"))


def snapshot(folder):
    expected = []
    for report in ("traits", "wellness", "pharmacology", "vulnerability", "hereditary", "ancestry"):
        pdf = folder / (report + ".pdf")
        pdf.write_bytes(report.encode())
        sha = hashlib.sha256(pdf.read_bytes()).hexdigest()

        def add(label, value, *, action=None, scope="exact", web_row=1, key=report, digest=sha):
            expected.append(dict(report=key, sha256=digest, page=1, label=label, value=value,
                                 action=action, scope=scope, web_row=web_row))

        if report == "ancestry":
            web = {"composition": [["Example", "10%"]],
                   "neanderthal": ["Neanderthal", "", "", "1%"]}
            add("Example", "10.00%")
            for tag, parent in [("paternal", "X"), ("maternal", "Y")]:
                web[tag] = ["", tag, parent + "-child", "which comes from the haplogroup", parent]
                add(tag.title() + " Haplogroup", parent, scope="parent_only", web_row=tag)
            add("DNA Neanderthal", "1.0%", web_row="neanderthal")
        elif report == "pharmacology":
            web = [["Name", "Pharmacological action", "Results"],
                   ["Example", "test-only", "private-sentinel"]]
            add("Example", "private-sentinel", action="test-only")
        else:
            web = [["Name", "Results"], ["Example Ultra New", "private-sentinel"]]
            add("Example", "private-sentinel")
        (folder / (report + ".web.json")).write_text(json.dumps(web))
    (folder / "originals").mkdir()
    (folder / sources.REPEAT).write_bytes(b"copy")
    manifest = {s: hashlib.sha256((folder / s).read_bytes()).hexdigest() for s in sources.SOURCES}
    (folder / "manifest.json").write_text(json.dumps(manifest))
    (folder / "reference.json").write_text(json.dumps(expected))
    return expected


def quotation(row):
    return {k: v for k, v in row.items() if k not in ("scope", "web_row")} | {
        "claim_type": "tellmegen.summary.exact"
    }


class ReportCheckTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.rows = snapshot(self.folder)
        self.convert = self.enterContext(patch.object(sources, "extract", side_effect=converter))

    def run_cli(self, *args, text=""):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err), patch("sys.stdin", io.StringIO(text)):
            code = cli.main(["--snapshot", str(self.folder), *args])
        for private in ("private-sentinel", "Example", str(self.folder), "test-only", self.rows[0]["sha256"]):
            self.assertNotIn(private, out.getvalue() + err.getvalue())
        return code, [json.loads(line) for line in out.getvalue().splitlines()]

    def check_claims(self, *claims):
        return self.run_cli("--check", "-", text="\n".join(map(json.dumps, claims)))

    def test_summary_and_private_output(self):
        self.assertEqual(self.run_cli("--verify"), (0, [{
            "references": {"exact": 7, "parent_only": 2}, "scope": "tellmegen.summary.exact"
        }]))
        path = self.folder / "private-sentinel.jsonl"
        claims = [quotation(r) for r in self.rows if r["scope"] == "exact"]
        path.write_text("\n".join(map(json.dumps, claims)))
        self.assertEqual(self.run_cli("--check", str(path)), (0, [
            {"line": i, "status": "matched", "reason": "source_text"} for i in range(1, 8)
        ]))

    def test_quotation_is_bound_to_source_page_action_and_scope(self):
        obj = quotation(next(r for r in self.rows if r["report"] == "pharmacology"))
        changes = [
            ({"label": " Example ", "value": "\tprivate-sentinel "}, "matched", "source_text"),
            ({"value": "wrong"}, "different", "wording_or_value"),
            ({"page": 2}, "review", "source_or_page"),
            ({"report": "wellness"}, "review", "source_or_page"),
            ({"sha256": "0" * 64}, "review", "source_or_page"),
            ({"label": "unknown"}, "review", "unknown_label"),
            ({"page": True}, "review", "missing_or_invalid"),
            ({"page": 1.0}, "review", "missing_or_invalid"),
            ({"action": "wrong"}, "review", "action_context"),
            ({"claim_type": "inferred"}, "review", "scope_or_schema"),
            ({"interpretation": "unexpected"}, "review", "scope_or_schema"),
            ({"value": ""}, "review", "missing_or_invalid"),
        ]
        self.assertEqual(self.check_claims(*(obj | delta for delta, _, _ in changes)), (1, [
            dict(line=i, status=status, reason=reason)
            for i, (_, status, reason) in enumerate(changes, 1)
        ]))
        self.assertEqual(self.check_claims(obj | {"value": "wrong"}), (1, [
            dict(line=1, status="different", reason="wording_or_value")
        ]))
        del obj["action"]
        self.assertEqual(self.check_claims(obj), (1, [
            dict(line=1, status="review", reason="scope_or_schema")
        ]))

    def test_parent_group_does_not_confirm_a_detailed_lineage(self):
        claims = [quotation(r) | {"value": r["value"] + suffix}
                  for r in self.rows if r["scope"] == "parent_only" for suffix in ("", "-child")]
        self.assertEqual(self.check_claims(*claims), (1, [
            dict(line=i, status="review", reason="parent_only") for i in range(1, 5)
        ]))

    def test_duplicate_keys_malformed_and_empty_input(self):
        self.assertEqual(self.check_claims(), (2, []))
        valid = json.dumps(quotation(self.rows[0]))
        text = '{"page": 2,' + valid[1:] + "\n{private-sentinel\n" + valid
        self.assertEqual(self.run_cli("--check", "-", text=text), (1, [
            dict(line=1, status="review", reason="invalid_json"),
            dict(line=2, status="review", reason="invalid_json"),
            dict(line=3, status="matched", reason="source_text"),
        ]))

    def test_private_argument_and_conversion_error_are_suppressed(self):
        self.assertEqual(self.run_cli("--verify", "private-sentinel"), (2, []))
        self.convert.assert_not_called()
        self.convert.side_effect = OSError("private-sentinel")
        self.assertEqual(self.check_claims(quotation(self.rows[0])), (2, []))
        self.convert.assert_called()

    def test_changed_source_is_rejected_before_parsing(self):
        (self.folder / "wellness.pdf").write_bytes(b"changed")
        self.assertEqual(self.check_claims(quotation(self.rows[0])), (2, []))
        self.convert.assert_not_called()

    def test_manifest_requires_exact_unique_keys(self):
        path = self.folder / "manifest.json"
        original = path.read_text()
        for content in ['{"traits.pdf": "invalid",' + original[1:],
                        '{"unexpected": "invalid",' + original[1:], "{}"]:
            path.write_text(content)
            self.assertEqual(self.run_cli("--verify"), (2, []))
        self.convert.assert_not_called()

    def test_changed_reference_is_not_regenerated(self):
        ref = self.folder / "reference.json"
        for change in [{"page": True}, {"web_row": 1.0}, {"value": "stale"}]:
            with self.subTest(change=change):
                content = json.dumps([self.rows[0] | change, *self.rows[1:]])
                ref.write_text(content)
                self.assertEqual(self.check_claims(quotation(self.rows[0])), (2, []))
                self.assertEqual(ref.read_text(), content)

    def test_checkout_and_linked_member_are_rejected(self):
        with patch.object(sources, "ROOT", self.folder):
            self.assertEqual(self.run_cli("--verify"), (2, []))
        path = self.folder / "traits.pdf"
        target = path.rename(self.folder / "identical.pdf")
        path.symlink_to(target)
        self.assertEqual(self.run_cli("--verify"), (2, []))
        self.convert.assert_not_called()

    def test_report_identity_and_single_ancestry_page(self):
        # A page break between sections would otherwise disappear under splitlines().
        for target, old, new in [
            (b"traits", b"Date: example", b"Date: other"),
            (b"copy", b"private-sentinel", b"other"),
            (b"ancestry", b"\n Paternal Lineage", b"\f Paternal Lineage"),
            (b"copy", b"\n Paternal Lineage", b"\f Paternal Lineage"),
        ]:
            def altered(data, mode, key=target, before=old, after=new):
                result = converter(data, mode)
                return result.replace(before, after) if data == key and mode == "-layout" else result

            with self.subTest(target=target, old=old):
                self.convert.side_effect = altered
                self.assertEqual(self.run_cli("--verify"), (2, []))

    def test_order_does_not_hide_duplicates_or_wrong_results(self):
        pages = [[(45.3, 156, "Name"), (350, 156, "Results"), (45.3, 175, "A"), (350, 175, "x")],
                 [(45.3, 40, "B"), (350, 40, "y")]]
        web = [["Name", "Results"], ["B Ultra", "y"], ["A", "x"]]
        result = sources.pair_table("traits", pages, web)
        self.assertEqual(result, [(1, "A", "x", None, "exact", 2), (2, "B", "y", None, "exact", 1)])
        swapped = [(45.3, 156, "Results"), (350, 156, "Name"), *pages[0][2:]]
        with self.assertRaises(ValueError):
            sources.pair_table("traits", [swapped, pages[1]], web)
        with self.assertRaises(ValueError):
            sources.pair_table("traits", [pages[0][:2]], web[:1])
        for candidate in [web + [["B", "y"]], web[:-1], web[:-1] + [["A", "y"]]]:
            with self.subTest(web=candidate), self.assertRaises(ValueError):
                sources.pair_table("traits", pages, candidate)
        for last in [[(45.3, 40, "B")], [(45.3, 40, "B"), (350, 60, "y")],
                     [(45.3, 40, "A"), (350, 40, "x")]]:
            with self.subTest(last=last), self.assertRaises(ValueError):
                sources.pair_table("traits", [pages[0], last], web)

    def pair_boxes(self, report, page, web, widths=None):
        self.convert.side_effect = None
        self.convert.return_value = bbox(page, widths)
        return sources.pair_table(report, sources.words(report.encode()), web)

    def test_footer_only_page_cannot_hide_a_row(self):
        web = [["Name", "Results"], ["Example", "private-sentinel"]]
        page = cells_for(False)
        footer = [(40.5, 43.5, "Study"), (70, 43.5, "limitations"), (40.5, 149.6, "Issued"),
                  (63.8, 149.6, "by"), (40.5, 159.2, "software")]
        self.assertEqual(sources.pair_table("traits", [page, footer], web),
                         [(1, "Example", "private-sentinel", None, "exact", 1)])
        footer[2:2] = [(45.3, 70, "B"), (350, 70, "y")]
        with self.assertRaises(ValueError):
            sources.pair_table("traits", [page, footer], web)

    def test_table_page_cannot_hide_a_row_after_a_footer_marker(self):
        web = [["Name", "Results"], ["Probe", "traits"]]
        page = [(45.3, 154, "Name"), (400, 154, "Results"), (45.3, 180, "Probe"), (400, 180, "traits")]
        heading = [(40.5, 214, "Study"), (65, 214, "limitations")]
        ending = [(40.5, 250, "Issued"), (65, 250, "by"), (40.5, 270, "software")]
        self.assertEqual(sources.pair_table("traits", [page + heading + ending], web),
                         [(1, "Probe", "traits", None, "exact", 1)])
        hidden = heading + [(45.3, 233, "B"), (400, 233, "Y")]
        for tail in [
            hidden, hidden + ending, [(45.3, 860, "B"), (400, 860, "Y")],
            heading + [(40.5, 233, "Probe"), (400, 233, "opposite")] + ending,
            [(40.5, 214, "."), (45.3, 214, "Probe"), (400, 214, "opposite")] + ending,
            [(40.5, 214, "Probe"), (400, 214, "opposite")] + ending,
        ]:
            with self.subTest(tail=tail), self.assertRaises(ValueError):
                sources.pair_table("traits", [page + tail], web)
        above = [(45.3, 124, "Probe"), (400, 124, "opposite")]
        with self.assertRaises(ValueError):
            sources.pair_table("traits", [above + page], web)

        # A large blank gap in footer prose is suspect even away from the table columns.
        gap = [(40.5, 233, "Example"), (117, 233, "text")]
        with self.subTest(footer="gap"), self.assertRaises(ValueError):
            self.pair_boxes("traits", page + heading + gap + ending, web)

        # Consecutive word starts are close even when a hidden result aligns with the table.
        long_label = [(45.3, "North"), (73.3, "West"), (97.3, "Special"),
                      (133.3, "Project"), (169.3, "Sample")]
        for label, result_x in [([(45.3, "Probe")], 124.3), (long_label, 235), (long_label, 210)]:
            name = " ".join(word for _, word in label)
            rows = [["Name", "Results"], [name, "traits"]]
            body = [(45.3, 154, "Name"), (result_x, 154, "Results")]
            body.extend((x, 180, word) for x, word in label)
            body.append((result_x, 180, "traits"))
            prose = [(40.5, 233, "Example"), (72.5, 233, "text")]
            duplicate = [(40.5, 233, "."), *((x, 233, word) for x, word in label),
                         (result_x, 233, "opposite")]
            # The last word ends at 205.3, leaving only 4.7 points before the narrow result.
            widths = {"Sample": 36}
            with self.subTest(label=name, result_x=result_x):
                self.assertEqual(self.pair_boxes("traits", body + heading + prose + ending, rows, widths),
                                 [(1, name, "traits", None, "exact", 1)])
                with self.assertRaises(ValueError):
                    self.pair_boxes("traits", body + heading + duplicate + ending, rows, widths)

    def test_header_identity_order_and_action_agreement(self):
        web = json.loads((self.folder / "pharmacology.web.json").read_text())
        cells = cells_for(True)
        self.assertEqual(sources.pair_table("pharmacology", [cells], web),
                         [(1, "Example", "private-sentinel", "test-only", "exact", 1)])
        for mapping in [{"Name": "Results", "Results": "Name"},
                        {"Pharmacological": "Results", "Results": "Pharmacological"},
                        {"action": ""}, {"action": "other"}, {"Pharmacological": ""}]:
            bad = [(x, y, mapping.get(t, t)) for x, y, t in cells if mapping.get(t, t)]
            with self.subTest(mapping=mapping), self.assertRaises(ValueError):
                sources.pair_table("pharmacology", [bad], web)
        web[1][1] = "wrong"
        with self.assertRaises(ValueError):
            sources.pair_table("pharmacology", [cells], web)

        # Keep the web text consistent so only the printed geometry can disqualify a row.
        def pair_traits(page, label):
            return self.pair_boxes("traits", page, [["Name", "Results"], [label, "traits"]])

        normal = [(45.3, 154, "Name"), (400, 154, "Results"), (45.3, 180, "Probe"), (400, 180, "traits")]
        self.assertEqual(pair_traits(normal + [(80, 180, "two")], "Probe two"),
                         [(1, "Probe two", "traits", None, "exact", 1)])
        overlapping = [(46 if x == 400 else x, y, word) for x, y, word in normal]
        with self.subTest(overlap="columns"), self.assertRaises(ValueError):
            pair_traits(overlapping, "Probe")
        with self.subTest(overlap="body"), self.assertRaises(ValueError):
            pair_traits(normal + [(46, 180, "two")], "Probe two")

        def wrapped(top, bottom, second):
            page = [(45.3, 154, "Name"), (210, top, "Pharmacological"), (210, bottom, "action"),
                    (400, 154, "Results"), (45.3, 180, "Sample"), (210, 180, "Phase-"),
                    (400, 180, "Blue"), (45.3, second, "One"), (210, second, "one"),
                    (400, second, "metric")]
            rows = [["Name", "Pharmacological action", "Results"],
                    ["Sample One", "Phase-one", "Blue metric"]]
            return self.pair_boxes("pharmacology", page, rows)

        self.assertEqual(wrapped(149, 160, 191),
                         [(1, "Sample One", "Blue metric", "Phase-one", "exact", 1)])
        for top, bottom, second in [(153, 155, 191), (149, 160, 181)]:
            with self.subTest(top=top, bottom=bottom, second=second), self.assertRaises(ValueError):
                wrapped(top, bottom, second)

    def test_composition_values_require_valid_agreement(self):
        web = json.loads((self.folder / "ancestry.web.json").read_text())

        def pair(pdf, shown):
            lines = ANCESTRY.decode().replace("10.00%", pdf).splitlines()
            web["composition"][0][1] = shown
            return sources.pair_ancestry(lines, lines, web)

        for token in ["0%", "100%", "Detected", "Not detected"]:
            with self.subTest(token=token):
                self.assertEqual(pair(token, token)[0], (1, "Example", token, None, "exact", 1))
        for token in ["wrong", "detected", "10", "-1%", "100.01%"]:
            with self.subTest(token=token), self.assertRaises(ValueError):
                pair(token, token)
        for pdf, shown in [("10%", "Detected"), ("10%", "11%"), ("Detected", "Not detected")]:
            with self.subTest(pdf=pdf, shown=shown), self.assertRaises(ValueError):
                pair(pdf, shown)

    def test_ancestry_sections_and_footer(self):
        web = json.loads((self.folder / "ancestry.web.json").read_text())
        text = ANCESTRY.decode()
        lines = text.splitlines()
        for changed in [text.replace("· example", "· other"),
                        text.replace("Issued by Example", "Issued by Other"),
                        text.replace("1.0%", "2.0%")]:
            with self.assertRaises(ValueError):
                sources.pair_ancestry(lines, changed.splitlines(), web)
        start = text.index(" Paternal Lineage")
        middle = text.index(" Maternal lineage")
        end = text.index(" Neanderthal")
        swapped = text[:start] + text[middle:end] + text[start:middle] + text[end:]
        for changed in [swapped, text.replace("   X", "   X\n    Paternal Haplogroup   X"),
                        text.replace("Paternal Lineage", "Maternal lineage"),
                        text.replace(" Issued by", " extra    data\n Issued by")]:
            with self.assertRaises(ValueError):
                sources.pair_ancestry(changed.splitlines(), changed.splitlines(), web)
