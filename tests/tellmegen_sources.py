"""Reconcile private English tellmeGen exports with a separately retained reference."""

from collections import defaultdict
from decimal import Decimal
import hashlib
from itertools import pairwise
import json
from pathlib import Path
import re
import subprocess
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


def words(data):
    tree = ET.fromstring(extract(data, "-bbox"))
    return [[(round(float(w.get("xMin")), 1), round(float(w.get("yMin")), 1), w.text)
             for w in p.findall(".//{*}word")] for p in tree.findall(".//{*}page")]


def column_starts(page, pharma):
    # Sort by position *with* the title so reversed headings cannot silently swap cells.
    titles = sorted((x, y, text) for x, y, text in page if 140 < y < 165)
    expected = ["Name", "Pharmacological", "action", "Results"] if pharma else ["Name", "Results"]
    require([title for _, _, title in titles] == expected, "Unknown PDF header")
    first, last = titles[0], titles[-1]
    require(first[0] == 45.3 and first[1] == last[1], "Misaligned PDF header")
    starts = [first[0], last[0]]
    if pharma:
        top, bottom = titles[1:3]
        require(top[0] == bottom[0] and top[1] < first[1] < bottom[1], "Unknown action heading")
        starts.insert(1, top[0])
    require(all(b - a > .3 for a, b in pairwise(starts)),
            "Overlapping PDF headings")
    return starts


def page_cells(body, starts):
    lines = defaultdict(list)
    for x, y, text in body:
        require(x >= starts[0] - .15 and norm(text), "Unexpected table text")
        col = max(i for i, start in enumerate(starts) if x >= start - .15)
        lines[col, y].append((x, text))

    columns = [[] for _ in starts]
    for (col, y), items in sorted(lines.items()):
        items.sort()
        require(abs(items[0][0] - starts[col]) <= .15, "Shifted cell")
        require(len({x for x, _ in items}) == len(items), "Overlapping words")
        line = " ".join(text for _, text in items)
        cells = columns[col]
        if cells and y - cells[-1][1] < 15:
            # Only the middle action column can wrap immediately after a hyphen.
            first, _, previous = cells[-1]
            joiner = "" if len(starts) == 3 and col == 1 and previous.endswith("-") else " "
            cells[-1] = first, y, previous + joiner + line
        else:
            cells.append((y, y, line))
    return columns


def valid_footer(page):
    # Check every line so the first footer marker cannot hide a table row.
    lines = defaultdict(list)
    for x, y, text in page:
        lines[y].append((x, text))
    if len(lines) < 2:
        return False
    ordered = []
    for _, words in sorted(lines.items()):
        words.sort()
        if words[0][0] != 40.5:
            return False
        ordered.append([text for _, text in words])
    return ordered[-2][:2] == ["Issued", "by"] and ordered[-1][0] == "software"


def table_body(page, number, final):
    # Only the first page has identity text and headings above the table.
    require(all(0 <= y < 850 and (number > 1 or not 165 <= y < 168)
                for _, y, _ in page), "Unexpected table coordinates")
    body = [(x, y, text) for x, y, text in page if number > 1 or y >= 168]
    require(body, "Empty table page")
    marker = min((y for x, y, _ in body if x == 40.5), default=None)
    if marker is None:
        return body
    footer = [word for word in body if word[1] >= marker]
    require(final and valid_footer(footer), "Unexpected table footer")
    if len(footer) == len(body):
        require(number > 1 and marker == 43.5 and max(y for _, y, _ in footer) <= 160,
                "Unexpected footer-only page")
    return [word for word in body if word[1] < marker]


def table(pages, pharma):
    require(pages, "Missing PDF pages")
    starts = column_starts(pages[0], pharma)
    for number, page in enumerate(pages, 1):
        body = table_body(page, number, number == len(pages))
        columns = page_cells(body, starts)
        for cells in zip(*columns, strict=True):
            centres = [(a + b) / 2 for a, b, _ in cells]
            require(max(centres) - min(centres) <= 6, "Unclear PDF alignment")
            yield number, [norm(text) for _, _, text in cells]


def pair_table(report, pages, web):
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
    for page, row in table(pages, pharma):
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
            paired = pair_table(report, words(sources[pdf]), web)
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
