"""Reconcile private English tellmeGen exports with a separately retained reference."""

from collections import defaultdict
from decimal import Decimal
import hashlib
from itertools import pairwise
import json
import math
from pathlib import Path
import re
import subprocess
from typing import NamedTuple
import unicodedata
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ("traits", "wellness", "pharmacology", "vulnerability", "hereditary", "ancestry")
REPEAT = "originals/ancestry-browser-check.pdf"
SOURCES = {f"{report}.{ext}" for report in REPORTS for ext in ("pdf", "web.json")} | {REPEAT}


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def norm(text):
    require(isinstance(text, str), "Expected text")
    return " ".join(unicodedata.normalize("NFC", text).split())


def nonduplicate(pairs):
    result = dict(pairs)
    require(len(pairs) == len(result), "Repeated key")
    return result


def invalid_constant(_):
    raise ValueError("Invalid JSON number")


def parse(text):
    return json.loads(text, object_pairs_hook=nonduplicate, parse_constant=invalid_constant)


def external(path):
    resolved = path.resolve(strict=True)
    require(not resolved.is_relative_to(ROOT), "Use private inputs outside the checkout")
    return resolved


def read_private(folder, relative):
    # The folder is already canonical and relative names come only from this module.
    file = folder / relative
    require(file.resolve(strict=True) == file and file.is_file(), "Unexpected source path")
    return file.read_bytes()


def extract(data, mode):
    # Keep private filenames and Poppler diagnostics out of the command and its output.
    return subprocess.run(
        ["pdftotext", mode, "-", "-"], input=data, stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL, check=True, timeout=25,
    ).stdout


def layout(data, *, single_page=False):
    # Poppler terminates each page with a form feed. splitlines() alone loses page boundaries.
    pages = extract(data, "-layout").decode("utf-8").removesuffix("\f").split("\f")
    require(not single_page or len(pages) == 1, "Unsupported ancestry pagination")
    return pages[0].splitlines()


def identity(lines):
    header = lines[:2]
    require(len(header) == 2 and header[0].startswith("Name:") and header[1].startswith("Date:")
            and all(line.split(":", 1)[1].strip() for line in header), "Missing header")
    return header


class Word(NamedTuple):
    x: float
    y: float
    text: str
    right: float
    bottom: float | None


def word_box(element):
    x, y, right, bottom = (float(element.get(attr, "nan"))
                           for attr in ("xMin", "yMin", "xMax", "yMax"))
    require(0 <= x < right and 0 <= y < bottom and math.isfinite(right) and math.isfinite(bottom)
            and norm(element.text), "Invalid PDF word bounds")
    return Word(x, y, element.text, right, bottom)


def page_words(page):
    # Check unrounded boxes before assigning lines. A word can obscure text
    # on a different baseline or in another region of the page.
    boxes = [word_box(w) for w in page.findall(".//{*}word")]
    active = []
    for word in sorted(boxes, key=lambda w: w.y):
        active = [a for a in active if a.bottom > word.y]
        require(all(a.right <= word.x or word.right <= a.x for a in active),
                "Overlapping PDF word boxes")
        active.append(word)
    return [w._replace(x=round(w.x, 1), y=round(w.y, 1)) for w in boxes]


def words(data):
    tree = ET.fromstring(extract(data, "-bbox"))
    return [page_words(p) for p in tree.findall(".//{*}page")]


def horizontal_lines(page):
    lines = defaultdict(list)
    for word in page:
        lines[word.y].append(word)
    for _, line in sorted(lines.items()):
        line.sort()
        require(all(a.right < b.x for a, b in pairwise(line)), "Overlapping PDF words")
        yield line


def check_preamble(page, expected):
    # The only text above the titles is the same two-line identity seen in -layout.
    lines = list(horizontal_lines(w for w in page if w.y <= 140))
    if not lines and expected is None:
        return
    require(len(lines) == 2 and lines[0][0].x == lines[1][0].x, "Unexpected PDF preamble")
    actual = identity([" ".join(w.text for w in line) for line in lines])
    if expected is not None:
        require(list(map(norm, actual)) == list(map(norm, expected)), "PDF identity mismatch")


def column_for(word, starts):
    require(word.x >= starts[0] - .15, "Unexpected table text")
    column = max(i for i, start in enumerate(starts) if word.x >= start - .15)
    if column + 1 < len(starts):
        require(word.right < starts[column + 1] - .15, "Word crosses PDF columns")
    return column


def column_starts(page, pharma):
    # Sort by position *with* the title so reversed headings cannot silently swap cells.
    titles = sorted(w for w in page if 140 < w.y < 165)
    expected = ["Name", "Pharmacological", "action", "Results"] if pharma else ["Name", "Results"]
    require([w.text for w in titles] == expected, "Unknown PDF header")
    first, last = titles[0], titles[-1]
    require(first.x == 45.3 and first.y == last.y, "Misaligned PDF header")
    starts = [first.x, last.x]
    if pharma:
        top, bottom = titles[1:3]
        require(top.x == bottom.x and top.y < first.y < bottom.y, "Unknown action heading")
        starts.insert(1, top.x)
    # Adjacent column starts in the supported layouts are more than 78 points apart.
    require(all(b - a > 78 for a, b in pairwise(starts)),
            "Overlapping PDF headings")
    for title in titles:
        column_for(title, starts)
    return starts


def page_cells(body, starts):
    lines = defaultdict(list)
    for line in horizontal_lines(body):
        for word in line:
            lines[column_for(word, starts), word.y].append(word)

    columns = [[] for _ in starts]
    for (col, y), items in sorted(lines.items()):
        require(abs(items[0].x - starts[col]) <= .15, "Shifted cell")
        line = " ".join(w.text for w in items)
        cells = columns[col]
        if cells and y - cells[-1][1] < 15:
            # Only the middle action column can wrap immediately after a hyphen.
            first, _, previous = cells[-1]
            joiner = "" if len(starts) == 3 and col == 1 and previous.endswith("-") else " "
            cells[-1] = first, y, previous + joiner + line
        else:
            cells.append((y, y, line))
    return columns


def looks_like_row(line, starts, labels):
    # Even tightly set text can place a label and its value in the same
    # columns as the table. Also check for a label shifted to the left margin.
    at_label = any(abs(w.x - starts[0]) <= .15 for w in line)
    for i, word in enumerate(line):
        if any(abs(word.x - start) <= .15 for start in starts[1:]):
            if at_label or norm(" ".join(w.text for w in line[:i])) in labels:
                return True
    return False


def valid_footer(page, starts, labels):
    ordered = []
    for line in horizontal_lines(page):
        if line[0].x != 40.5 or looks_like_row(line, starts, labels):
            return False
        # The footer is continuous prose. Allow up to eight points of blank
        # space. Point-only controls can check only the distance between starts.
        for a, b in pairwise(line):
            if b.x - a.right > (80 if a.bottom is None else 8):
                return False
        ordered.append([w.text for w in line])
    return (len(ordered) >= 3 and ordered[0] == ["Study", "limitations"]
            and ordered[-2][:2] == ["Issued", "by"] and ordered[-1][0] == "software")


def table_body(page, number, final, starts, labels):
    # Only the first page has identity text and headings above the table.
    require(all(0 <= w.y < 850 and (number > 1 or not 165 <= w.y < 168)
                for w in page), "Unexpected table coordinates")
    body = [w for w in page if number > 1 or w.y >= 168]
    require(body, "Empty table page")
    marker = min((w.y for w in body if w.x == 40.5), default=None)
    if marker is None:
        return body
    footer = [word for word in body if word.y >= marker]
    require(final and valid_footer(footer, starts, labels), "Unexpected table footer")
    if len(footer) == len(body):
        require(number > 1 and marker == 43.5 and max(w.y for w in footer) <= 160,
                "Unexpected footer-only page")
    return [word for word in body if word.y < marker]


def table(pages, pharma, expected_identity, labels):
    require(pages, "Missing PDF pages")
    for number, raw in enumerate(pages, 1):
        # Direct synthetic controls supply only point positions. Poppler words
        # always have validated extents and a first-page identity.
        page = [w if isinstance(w, Word) else Word(*w, w[0], None) for w in raw]
        require(all(math.isfinite(w.x) and norm(w.text) for w in page), "Invalid PDF word")
        if number == 1:
            check_preamble(page, expected_identity)
            starts = column_starts(page, pharma)
        body = table_body(page, number, number == len(pages), starts, labels)
        columns = page_cells(body, starts)
        for cells in zip(*columns, strict=True):
            centres = [(a + b) / 2 for a, b, _ in cells]
            require(max(centres) - min(centres) <= 6, "Unclear PDF alignment")
            yield number, [norm(text) for _, _, text in cells]


def pair_table(report, pages, web, *, expected_identity=None):
    require(report in REPORTS[:-1], "Unknown table")
    pharma = report == "pharmacology"
    header = ["Name", "Pharmacological action", "Results"] if pharma else ["Name", "Results"]
    require(isinstance(web, list) and web and web[0] == header, "Unexpected table header")
    visible = {}
    for number, row in enumerate(web[1:], 1):
        require(isinstance(row, list) and len(row) == len(header) and all(map(norm, row)), "Missing field")
        label = re.sub(r" Ultra( New)?$", "", norm(row[0]))
        require(label and label not in visible, "Duplicate web label")
        visible[label] = (number, [norm(t) for t in row[1:]])

    rows = []
    for page, row in table(pages, pharma, expected_identity, frozenset(visible)):
        require(row[0] in visible, "No unique web match")
        number, expected = visible.pop(row[0])
        require(row[1:] == expected, "Web/PDF disagreement")
        rows.append((page, row[0], row[-1], row[1] if pharma else None, "exact", number))
    require(rows and not visible, "Incomplete table")
    return rows


def percent(text):
    require(isinstance(text, str) and re.fullmatch(r"[0-9]+(?:\.[0-9]+)?%", text),
            "Unexpected percentage")
    value = Decimal(text[:-1])
    require(0 <= value <= 100, "Percentage out of range")
    return value


def ancestry_export(lines):
    identity(lines)
    require(not any("\f" in line for line in lines), "Unexpected page break")
    # Locate the two final nonempty lines before allowing any token to vary.
    positions = [i for i, line in enumerate(lines) if line.strip()]
    require(len(positions) >= 4, "Missing footer")
    issued, software = positions[-2:]
    require(lines[issued].strip().startswith("Issued by "), "Missing issuer")
    token = re.fullmatch(r"software (\S+) · .+", lines[software])
    require(token, "Missing software footer")
    comparable = list(lines)
    comparable[software] = lines[software][:token.start(1)] + lines[software][token.end(1):]
    return comparable, lines[2:issued]


def ancestry_sections(body):
    titles = ["ancestry", "paternal lineage", "maternal lineage", "neanderthal"]
    sections = {}
    for line in body:
        stripped = line.strip()
        if not stripped:
            continue
        require(not stripped.startswith(("Issued by ", "software ")), "Unexpected footer")
        if stripped.lower() in titles:
            section = stripped.lower()
            require(section not in sections, "Repeated heading")
            sections[section] = []
        else:
            require(sections, "Missing section")
            key, value = re.split(r"\s{2,}", stripped)
            sections[section].append((key, value))
    require(list(sections) == titles, "Unknown ancestry layout")
    return sections


def composition(regions, web):
    require(regions and isinstance(web, list), "Missing composition")
    rows = []
    for pos, ((key, value), row) in enumerate(zip(regions, web, strict=True), 1):
        require(isinstance(row, list) and len(row) == 2 and row[0] == key, "Region mismatch")
        if value in ("Detected", "Not detected"):
            require(row[1] == value, "Category mismatch")
        else:
            require(percent(value) == percent(row[1]), "Percentage mismatch")
        rows.append((1, key, value, None, "exact", pos))
    return rows


def pair_ancestry(lines, repeat, web):
    original, body = ancestry_export(lines)
    other, _ = ancestry_export(repeat)
    require(original == other, "Ancestry exports disagree")
    require(isinstance(web, dict) and set(web) == {"composition", "paternal", "maternal", "neanderthal"},
            "Unexpected ancestry capture")
    sections = ancestry_sections(body)
    rows = composition(sections["ancestry"], web["composition"])
    for title in ("paternal lineage", "maternal lineage", "neanderthal"):
        tag = title.split()[0]
        (key, value), = sections[title]
        data = web[tag]
        require(isinstance(data, list) and len(data) >= (4 if tag == "neanderthal" else 5),
                "Missing ancestry context")
        heading = norm(data[0 if tag == "neanderthal" else 1]).lower()
        require(set(re.findall(r"\b(?:neanderthal|paternal|maternal)\b", heading)) == {tag},
                "Wrong ancestry heading")
        if tag == "neanderthal":
            require(key == "DNA Neanderthal" and percent(data[3]) == percent(value),
                    "Neanderthal mismatch")
            status = "exact"
        else:
            require(key.lower() == tag + " haplogroup" and data[3] == "which comes from the haplogroup"
                    and data[4] == value and norm(data[2]) and norm(data[2]) != norm(value),
                    "Lineage scope uncertain")
            status = "parent_only"
        rows.append((1, key, value, None, status, tag))
    require(len({norm(row[1]) for row in rows}) == len(rows), "Duplicate ancestry label")
    return rows


def verify(folder):
    folder = external(folder)
    require(folder.is_dir(), "Expected a snapshot directory")
    baseline = parse(read_private(folder, "manifest.json"))
    require(isinstance(baseline, dict) and set(baseline) == SOURCES, "Changed manifest")
    sources = {}
    for name in SOURCES:
        data = read_private(folder, name)
        require(hashlib.sha256(data).hexdigest() == baseline[name], "Source changed")
        sources[name] = data

    index = {}
    header = None
    for report in REPORTS:
        pdf = report + ".pdf"
        lines = layout(sources[pdf], single_page=report == "ancestry")
        current = identity(lines)
        if header is None:
            header = current
        require(current == header, "Snapshot header mismatch")
        web = parse(sources[report + ".web.json"])
        if report == "ancestry":
            paired = pair_ancestry(lines, layout(sources[REPEAT], single_page=True), web)
        else:
            paired = pair_table(report, words(sources[pdf]), web, expected_identity=current)
        for page, label, value, action, scope, source_row in paired:
            key = report, norm(label)
            require(key not in index, "Duplicate label")
            index[key] = dict(report=report, sha256=baseline[pdf], page=page,
                              label=label, value=value, action=action,
                              scope=scope, web_row=source_row)

    # Serialized comparison preserves row order and distinguishes integers, floats and booleans.
    saved = parse(read_private(folder, "reference.json"))
    require(json.dumps(saved, sort_keys=True) == json.dumps(list(index.values()), sort_keys=True),
            "Reference differs")
    return index
