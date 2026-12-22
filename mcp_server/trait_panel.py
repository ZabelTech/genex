"""Validate the bundled trait and multi-site model definitions once per process."""

from __future__ import annotations

import json
import logging
import os
import re
from dataclasses import dataclass, field
from itertools import pairwise
from typing import TypeGuard

from . import config

_Validation = tuple[dict | None, str | None]
panel_log = logging.getLogger('genoscope.panel')
PANEL_PATH = os.path.join(os.path.dirname(__file__), "traits_panel.json")
_PANEL_CACHE: tuple[config.CatalogText, Panel] | None = None             # the cached Panel; tests reset it
FUN_CATEGORIES = ("taste_food", "senses", "sleep", "sport", "appearance", "metabolism",
                   "immunity", "blood_group")
FUN_POPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
FUN_CLASSES = ("hom_ref", "het", "hom_alt")
_FUN_TRAIT_KEYS = {"id", "title", "category", "gene", "snp", "outcomes", "self_check",
                   "evidence", "populations", "caveats", "curator_note"}
_FUN_REQUIRED_KEYS = ("id", "title", "category", "snp", "outcomes", "self_check",
                      "evidence", "populations", "caveats")
_FUN_SNP_KEYS = ("rsid", "chrom", "pos", "ref", "alt", "strand")
_FUN_EVIDENCE_KEYS = ("grade", "basis", "pmids")
_FUN_OUTCOME_KEYS = ("label", "sentence")
_FUN_ID = re.compile(r"[a-z][a-z0-9_]{2,40}")
_FUN_RSID = re.compile(r"rs[0-9]+")
_FUN_CHROMS = {str(i) for i in range(1, 23)}
_FUN_MODEL_KEYS = {"id", "title", "category", "gene", "sites", "counters", "rule",
                   "pre_checks", "outcomes", "self_check", "evidence", "populations",
                   "caveats", "curator_note"}
_FUN_MODEL_REQUIRED = ("id", "title", "category", "sites", "counters", "rule", "outcomes",
                       "self_check", "evidence", "populations", "caveats")
_FUN_MODEL_SITE_KEYS = ("rsid", "chrom", "pos", "ref", "alt", "strand", "role")
_FUN_RULE_KEYS = {"lookup": {"type", "counters", "rows", "default"},
                  "thresholds": {"type", "counter", "bands"},
                  "any_allele": {"type", "counter", "present", "absent"}}
_FUN_ROW_KEYS = {"when", "outcome", "outcome_if_ancestry", "note"}
_FUN_MODEL_OUTCOME_KEYS = {"label", "sentence", "indeterminate"}
_FUN_MAX_POS = 2 ** 31          # site positions must stay far below SQLite's integer range
_FUN_COUNTER_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,15}")
_FUN_OUTCOME_KEY = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,30}")


@dataclass
class Panel:
    traits: list[dict]      # validated trait dicts in file order, each with `file_index`
    skipped: list[tuple[str, str | None]]     # [(id_or_#index, reason)]
    fatal: str | None
    models: list[dict] = field(default_factory=list)   # validated model dicts, `file_index` after traits


def _nonblank(s: object, maxlen: int | None = None) -> TypeGuard[str]:
    """String rule: non-empty after strip, length measured on the stripped string."""
    return (isinstance(s, str) and bool(s.strip())
            and (maxlen is None or len(s.strip()) <= maxlen))


def _validate_common_header(entry: dict) -> str | None:
    if not (isinstance(entry["id"], str) and _FUN_ID.fullmatch(entry["id"])):
        return "bad_id"
    if not _nonblank(entry["title"], 80):
        return "bad_title"
    if entry["category"] not in FUN_CATEGORIES or not isinstance(entry["category"], str):
        return "bad_category"
    if "gene" in entry and not _nonblank(entry["gene"]):
        return "bad_gene"
    return None


def _validate_common_tail(entry: dict) -> str | None:
    """Checks shared by traits and models, in order -> first failing token | None."""
    sc = entry["self_check"]
    if not (_nonblank(sc, 160) and sc.strip().endswith("?")):
        return "bad_self_check"
    ev = entry["evidence"] if isinstance(entry["evidence"], dict) else {}
    if ev.get("grade") not in ("A", "B") or not isinstance(ev.get("grade"), str):
        return "bad_grade"
    if not _nonblank(ev.get("basis")):
        return "bad_basis"
    pm = ev.get("pmids")
    if not (isinstance(pm, list) and pm and len(set(map(str, pm))) == len(pm)
            and all(isinstance(p, str) and re.fullmatch(r"[0-9]+", p) for p in pm)):
        return "bad_pmids"
    pops = entry["populations"]
    if not (isinstance(pops, list) and pops and len(set(map(str, pops))) == len(pops)
            and all(isinstance(p, str) and p in FUN_POPS for p in pops)):
        return "bad_populations"
    cv = entry["caveats"]
    if not (isinstance(cv, list) and cv and all(_nonblank(c) for c in cv)):
        return "bad_caveats"
    if "curator_note" in entry and not _nonblank(entry["curator_note"]):
        return "bad_curator_note"
    return None


def _validate_trait(entry: object, file_index: int) -> _Validation:
    """-> (trait dict | None, reason | None); reason is the first failing rule."""
    if not isinstance(entry, dict):
        return None, "not_object"
    nested = [(entry.get("snp"), _FUN_SNP_KEYS), (entry.get("evidence"), _FUN_EVIDENCE_KEYS)]
    outs = entry.get("outcomes")
    if isinstance(outs, dict):
        nested.append((outs, FUN_CLASSES))
        nested += [(o, _FUN_OUTCOME_KEYS) for o in outs.values()]
    if (set(entry) - _FUN_TRAIT_KEYS
            or any(isinstance(o, dict) and set(o) - set(keys) for o, keys in nested)):
        return None, "unknown_key"
    if any(k not in entry for k in _FUN_REQUIRED_KEYS):
        return None, "missing_key"
    reason = _validate_common_header(entry)
    if reason:
        return None, reason
    snp = entry["snp"] if isinstance(entry["snp"], dict) else {}
    if not (isinstance(snp.get("rsid"), str) and _FUN_RSID.fullmatch(snp["rsid"])):
        return None, "bad_snp.rsid"
    if not (isinstance(snp.get("chrom"), str) and snp["chrom"] in _FUN_CHROMS):
        return None, "bad_snp.chrom"
    if not (type(snp.get("pos")) is int and 0 < snp["pos"] < _FUN_MAX_POS):
        return None, "bad_snp.pos"
    if not (isinstance(snp.get("ref"), str) and snp["ref"] in ("A", "C", "G", "T")):
        return None, "bad_snp.ref"
    if (not (isinstance(snp.get("alt"), str) and snp["alt"] in ("A", "C", "G", "T"))
            or snp["alt"] == snp["ref"]):
        return None, "bad_snp.alt"
    if snp.get("strand") != "+":
        return None, "bad_snp.strand"
    outcomes = entry["outcomes"] if isinstance(entry["outcomes"], dict) else {}
    for cls in FUN_CLASSES:
        o = outcomes.get(cls)
        if not (isinstance(o, dict) and _nonblank(o.get("label"), 40)
                and _nonblank(o.get("sentence"), 220)
                and o["sentence"].strip().endswith(".")):
            return None, f"bad_outcomes.{cls}"
    reason = _validate_common_tail(entry)
    if reason:
        return None, reason
    return {**entry, "file_index": file_index}, None


def _is_int(v: object) -> bool:
    return type(v) is int


def _validate_model_site(site: dict) -> str | None:
    """-> token | None for one model site (keys already checked for unknowns)."""
    if not (isinstance(site.get("rsid"), str) and _FUN_RSID.fullmatch(site["rsid"])):
        return "bad_site.rsid"
    if not (isinstance(site.get("chrom"), str) and site["chrom"] in _FUN_CHROMS):
        return "bad_site.chrom"
    if not (_is_int(site.get("pos")) and 0 < site["pos"] < _FUN_MAX_POS):
        return "bad_site.pos"
    ref, alt = site.get("ref"), site.get("alt")

    def bases(a: object) -> TypeGuard[str]:
        return isinstance(a, str) and 1 <= len(a) <= 50 and set(a) <= set("ACGT")

    if not bases(ref):
        return "bad_site.ref"
    if not bases(alt) or alt == ref:
        return "bad_site.alt"
    if len(ref) > 1 or len(alt) > 1:                  # indel site: anchored, unequal length
        if ref[0] != alt[0] or len(ref) == len(alt):
            return "bad_site.alt"
    if site.get("strand") != "+":
        return "bad_site.strand"
    if "role" in site and not _nonblank(site["role"]):
        return "bad_site.role"
    return None


def _validate_model_counters(counters: object, rsids: set[str]) -> str | None:
    if not (isinstance(counters, list) and counters):
        return "bad_counters"
    names, covered = set(), set()
    for c in counters:
        if not (isinstance(c, dict) and isinstance(c.get("name"), str)
                and _FUN_COUNTER_NAME.fullmatch(c["name"]) and c["name"] not in names
                and isinstance(c.get("terms"), list) and c["terms"]):
            return "bad_counters"
        names.add(c["name"])
        in_counter = set()
        for t in c["terms"]:
            if not (isinstance(t, dict) and isinstance(t.get("site"), str)
                    and t["site"] in rsids and t["site"] not in in_counter
                    and t.get("allele") in ("alt", "ref")):
                return "bad_counters"
            in_counter.add(t["site"])
        covered |= in_counter
    return None if covered == rsids else "bad_counters"


def _lookup_references(rule: dict, counters: dict[str, int]) -> list[str] | str:
    """Collect all outcomes, including ancestry overrides, or the first invalid token."""
    refs: list[str] = []
    names = rule.get("counters")
    if not (isinstance(names, list) and names and len(set(map(str, names))) == len(names)
            and all(isinstance(n, str) and n in counters for n in names)):
        return "bad_rule.counters"
    rows = rule.get("rows")
    if not isinstance(rows, list):
        return "bad_rule.rows"
    seen = set()
    for r in rows:
        if not isinstance(r, dict):
            return "bad_rule.rows"
        when = r.get("when")
        if not (isinstance(when, list) and len(when) == len(names)
                and all(_is_int(v) and 0 <= v <= counters[n]
                        for v, n in zip(when, names, strict=True))
                and tuple(when) not in seen):
            return "bad_rule.rows"
        seen.add(tuple(when))
        if not isinstance(r.get("outcome"), str):
            return "bad_rule.rows"
        refs.append(r["outcome"])
        if "note" in r and not _nonblank(r["note"]):
            return "bad_rule.rows"
        if "outcome_if_ancestry" in r:
            oa = r["outcome_if_ancestry"]
            if not (isinstance(oa, dict) and oa
                    and all(k in FUN_POPS or k == "unknown" for k in oa)
                    and all(isinstance(v, str) for v in oa.values())):
                return "bad_rule.rows"
            refs += list(oa.values())
    if not isinstance(rule.get("default"), str):
        return "bad_rule.default"
    refs.append(rule["default"])
    return refs


def _threshold_references(rule: dict, maximum: int) -> list[str] | str:
    """Return labels for strictly increasing bands starting at zero, or an error token."""
    bands = rule.get("bands")
    if not (isinstance(bands, list) and bands
            and all(isinstance(b, dict) and _is_int(b.get("min"))
                    and isinstance(b.get("outcome"), str) for b in bands)):
        return "bad_rule.bands"
    mins = [b["min"] for b in bands]
    if (mins[0] != 0 or any(a >= b for a, b in pairwise(mins))
            or mins[-1] > maximum):
        return "bad_rule.bands"
    return [b["outcome"] for b in bands]


def _validate_model_rule(rule: object, model: dict) -> str | None:
    """Rule structure and outcome references; first failing token wins."""
    counters = {c["name"]: 2 * len(c["terms"]) for c in model["counters"]}
    outcomes = model["outcomes"] if isinstance(model["outcomes"], dict) else {}
    if not isinstance(rule, dict):
        return "bad_rule.type"
    rtype = rule.get("type")
    if not isinstance(rtype, str) or rtype not in _FUN_RULE_KEYS:
        return "bad_rule.type"
    if rtype == "lookup":
        refs = _lookup_references(rule, counters)
    elif not (isinstance(rule.get("counter"), str) and rule["counter"] in counters):
        return "bad_rule.counter"
    elif rtype == "thresholds":
        refs = _threshold_references(rule, counters[rule["counter"]])
    else:
        if not all(isinstance(rule.get(k), str) for k in ("present", "absent")):
            return "bad_rule.outcome"
        refs = [rule["present"], rule["absent"]]
    if isinstance(refs, str):
        return refs
    if any(r not in outcomes for r in refs):
        return "bad_rule.outcome"
    if set(outcomes) - set(refs):
        return "bad_rule.unused_outcome"
    return None


def _items(raw: object) -> list:
    """Inspect keys of nested list entries before reporting value errors."""
    return raw if isinstance(raw, list) else []


def _unknown_model_key(entry: dict) -> bool:
    """Report unknown keys before missing or invalid values, even in nested rules."""
    nested = [(entry.get("evidence"), set(_FUN_EVIDENCE_KEYS))]
    for s in _items(entry.get("sites")):
        nested.append((s, set(_FUN_MODEL_SITE_KEYS)))
    for c in _items(entry.get("counters")):
        nested.append((c, {"name", "terms"}))
        for t in (_items(c.get("terms")) if isinstance(c, dict) else []):
            nested.append((t, {"site", "allele"}))
    rule = entry.get("rule")
    if isinstance(rule, dict):
        rt = rule.get("type")
        nested.append((rule, _FUN_RULE_KEYS.get(rt, set().union(*_FUN_RULE_KEYS.values()))
                       if isinstance(rt, str) else set().union(*_FUN_RULE_KEYS.values())))
        for r in _items(rule.get("rows")):
            nested.append((r, _FUN_ROW_KEYS))
        for b in _items(rule.get("bands")):
            nested.append((b, {"min", "outcome"}))
    for p in _items(entry.get("pre_checks")):
        nested.append((p, {"type"}))
    outs = entry.get("outcomes")
    if isinstance(outs, dict):
        nested += [(o, _FUN_MODEL_OUTCOME_KEYS) for o in outs.values()]
    return bool(set(entry) - _FUN_MODEL_KEYS or any(
        isinstance(o, dict) and set(o) - keys for o, keys in nested))


def _validate_model_sites(sites: object) -> str | None:
    if not (isinstance(sites, list) and 2 <= len(sites) <= 8
            and all(isinstance(s, dict) for s in sites)):
        return "bad_sites"
    ids = [s["rsid"] for s in sites if isinstance(s.get("rsid"), str)]
    if len(set(ids)) != len(ids):
        return "bad_sites"
    for s in sites:
        for k in _FUN_MODEL_SITE_KEYS[:-1]:
            if k not in s:
                return f"bad_site.{k}"
        reason = _validate_model_site(s)
        if reason:
            return reason
    spans = [(s["chrom"], s["pos"], s["pos"] + len(s["ref"]) - 1) for s in sites]
    if any(a[0] == b[0] and a[1] <= b[2] and b[1] <= a[2]
           for i, a in enumerate(spans) for b in spans[i + 1:]):
        return "overlapping_sites"
    return None


def _validate_model(entry: object, file_index: int) -> _Validation:
    """-> (model dict | None, reason | None); same contract as `_validate_trait`."""
    if not isinstance(entry, dict):
        return None, "not_object"
    if _unknown_model_key(entry):
        return None, "unknown_key"
    if any(k not in entry for k in _FUN_MODEL_REQUIRED):
        return None, "missing_key"
    reason = _validate_common_header(entry)
    if reason:
        return None, reason
    sites = entry["sites"]
    reason = _validate_model_sites(sites)
    if reason:
        return None, reason
    reason = _validate_model_counters(entry["counters"], {s["rsid"] for s in sites})
    if reason:
        return None, reason
    reason = _validate_model_rule(entry["rule"], entry)
    if reason:
        return None, reason
    if "pre_checks" in entry:
        pc = entry["pre_checks"]
        if not (isinstance(pc, list)
                and all(isinstance(p, dict) and p.get("type") == "not_all_assumed"
                        for p in pc)):
            return None, "bad_pre_checks"
    outcomes = entry["outcomes"]
    for k, o in outcomes.items():
        if not (_FUN_OUTCOME_KEY.fullmatch(k) and isinstance(o, dict)
                and _nonblank(o.get("label"), 40) and _nonblank(o.get("sentence"), 220)
                and o["sentence"].strip().endswith(".")
                and ("indeterminate" not in o or o["indeterminate"] is True)):
            return None, f"bad_outcomes.{k}"
    if all(o.get("indeterminate") for o in outcomes.values()):
        return None, "bad_outcomes"
    reason = _validate_common_tail(entry)
    if reason:
        return None, reason
    return {**entry, "file_index": file_index}, None


def load_panel() -> Panel:
    """Reuse the validated panel for the same source contents. Never raises; never run at import."""
    global _PANEL_CACHE
    source = config.catalog_text(PANEL_PATH)
    cached = _PANEL_CACHE
    if cached is not None and cached[0] == source:
        return cached[1]
    panel = _read_panel(source)
    if panel.fatal or panel.skipped:
        panel_log.error("fun panel problems: fatal=%s skipped=%s", panel.fatal,
                         ", ".join(f"{i}: {r}" for i, r in panel.skipped) or None)
    _PANEL_CACHE = source, panel
    return panel


def _read_panel(source: config.CatalogText) -> Panel:
    if source.error == "FileNotFoundError":
        return _fatal("traits_panel.json not found")
    if source.error:
        return _fatal("traits_panel.json could not be read")
    try:
        data = json.loads(source.text)
    except (ValueError, RecursionError):
        return _fatal("traits_panel.json is not valid JSON")
    return _validate_panel(data)


def _fatal(msg: str) -> Panel:
    return Panel([], [], msg)


@dataclass
class _PanelIndex:
    """Reserve every site together. A skipped model must not hide a later entry."""

    ids: set[str] = field(default_factory=set)
    rsids: set[str] = field(default_factory=set)
    positions: set[tuple[str, int]] = field(default_factory=set)

    def reserve(self, entry_id: str, sites: list[dict]) -> str | None:
        if entry_id in self.ids:
            return "duplicate_id"
        rsids = {s["rsid"] for s in sites}
        if self.rsids & rsids:
            return "duplicate_rsid"
        positions = {(s["chrom"], s["pos"]) for s in sites}
        if self.positions & positions:
            return "duplicate_site"
        self.ids.add(entry_id)
        self.rsids.update(rsids)
        self.positions.update(positions)
        return None


def _validate_panel(data: object) -> Panel:
    """Validate the envelope before processing traits and then models in file order."""
    if not isinstance(data, dict) or not isinstance(data.get("traits"), list):
        return _fatal("traits_panel.json has the wrong shape (expected an object with a "
                     "traits list)")
    if type(data.get("schema_version")) is not int or data["schema_version"] != 2:
        return _fatal("unsupported schema_version (expected 2)")
    if data.get("build") != "GRCh37":
        return _fatal("unsupported build (expected GRCh37)")
    raw_models = data.get("models", [])
    if not isinstance(raw_models, list):
        return _fatal("traits_panel.json has the wrong shape (expected an object with a "
                     "traits list)")
    if not data["traits"] and not raw_models:
        return _fatal("traits_panel.json has no traits")
    traits, models = [], []
    skipped: list[tuple[str, str | None]] = []
    index = _PanelIndex()
    for i, entry in enumerate(data["traits"]):
        trait, reason = _validate_trait(entry, i)
        if trait is not None:
            reason = index.reserve(trait["id"], [trait["snp"]])
            if not reason:
                traits.append(trait)
                continue
        tid = entry.get("id") if isinstance(entry, dict) else None
        skipped.append((tid if _nonblank(tid) else f"#{i}", reason))
    for i, entry in enumerate(raw_models):
        model, reason = _validate_model(entry, len(data["traits"]) + i)
        if model is not None:
            reason = index.reserve(model["id"], model["sites"])
            if not reason:
                models.append(model)
                continue
        mid = entry.get("id") if isinstance(entry, dict) else None
        skipped.append((mid if _nonblank(mid) else f"#m{i}", reason))
    return Panel(traits, skipped, None, models)
