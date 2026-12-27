"""Offline score-enabled upload benchmark. Requires Linux and a systemd user bus.

Example: python -m tests.check_prs_scale --scratch /path/on/disk --case smoke
Add --candidate REF --pairs 5 --case 4m to compare commits on identical inputs.
JSON Lines on stdout contains per-trial results and comparison warnings.
Use --prepare before timing with the same options to record expected inputs.
Each transient unit runs tests/offline.sh. The runner needs its sudo/unshare support.
The v1 control used five hand-written values per panel and retained stale values on refresh.
Version 2 prepares ten complete samples per population and rebuilds both generations
natively. Timings across these fixture versions require separate comparisons.
Pair order alternates from --start without changing roles or revision contracts.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager
import hashlib
from importlib.metadata import version
from itertools import groupby
import json
import logging
import math
import os
from pathlib import Path
import platform
import secrets
import signal
import shutil
import sqlite3
from statistics import median
import subprocess
import sys
import tarfile
import tempfile
import threading
import time

# Bind the validator from the driver's checkout before sys.path is pointed
# at a historical service archive. Fixture generation still uses that archive.
if __package__:
    from . import bench_read_cost as oracle
    from . import check_scale as projections
else:
    import bench_read_cost as oracle
    import check_scale as projections

SAFE = "65d5c7f9f3b45e3678af89d946da6cb104056c70"
DRIVER = Path(__file__).resolve()
ROOT = DRIVER.parents[1]
PLANNING = "a55072c1d66e4bfdfee66df83fff086ae36ceb49"
CASES = {"smoke": 2_200, "250k": 250_000, "1m": 1_000_000, "4m": 4_000_000,
         "smoke-fragmented": 2_200, "smoke-model-mix": 2_200,
         "4m-fragmented": 4_000_000, "4m-model-mix": 4_000_000}
DEFAULT_CASES = ("smoke", "250k", "1m", "4m")
CAP = 8 * 2**30
BUDGET = 6 * 2**30
CHROMS = range(1, 23)
LARGE, SMALL, GAP = ("PGS_SYNTH_DENSE", "PGS_SYNTH_SMALL", "PGS_SYNTH_UNCOVERED")
TRAIT = "Synthetic probe"
COUNTS = ("observed", "supplied_reference", "assumed", "imputed", "unusable",
          "estimated", "filtered", "no_coverage", "unresolved_split", "unknown_filter")
CACHE_BASE = ("score_id", "raw_score", "variants_used", "variants_mapped", "palindromic",
              "ref_frac", "abs_sum", "catalog_sig", "refresh_revision", *COUNTS)
ARCHIVED = dict(phase_layout=projections.LEGACY, scoring_version=4, distribution_version=4,
                coverage_version=2, cache_columns=list(CACHE_BASE), origins=False)
CURRENT = dict(phase_layout=projections.PREVIOUS, scoring_version=4, distribution_version=4,
               coverage_version=5, cache_columns=[*CACHE_BASE, "stability"], origins=True)
MODERN = dict(CURRENT, scoring_version=5, distribution_version=5)
REQUIRED = {"normalize", "annotate", "build_db", "callable", "prs_precompute",
            "allele_freq", "genome_summary", "pmids"}
RUNNER_PACKAGES = ("fastapi", "starlette", "httpx", "mcp", "numpy", "pydantic", "mcp-oauth")
RUNNER_TOOLS = ("bcftools", "samtools", "bgzip", "tabix", "systemd", "taskset")
PAGE_RESTART = {
    "error": True, "error_type": "invalid_continuation", "entity": "continuation",
    "message": "Missing, stale or mismatched page continuation.",
    "suggestion": "Discard previous pages. Restart from the first page and follow more_results exactly.",
}


def emit(event, **fields):
    print(json.dumps({"event": event, **fields}, sort_keys=True), flush=True)


def require(actual, expected, label):
    if actual != expected:
        raise AssertionError(f"{label}: expected {expected!r}, got {actual!r}")


def sites(n, chrom):
    return n // len(CHROMS) + int(chrom <= n % len(CHROMS))


def contract(revision):
    if revision in (SAFE, PLANNING):
        return ARCHIVED
    scoring, coverage = oracle.current_version(revision, ROOT)
    return dict(CURRENT, phase_layout=projections.baseline_layout(revision), scoring_version=scoring,
                distribution_version=scoring, coverage_version=coverage)


def phase_outcomes(layout):
    return {**dict.fromkeys(REQUIRED, "done"), **dict.fromkeys(projections.skipped(layout), "skipped")}


def model_widths(n, profile=None):
    if profile == "smoke-model-mix":
        return {16: 2, 32: 2, 64: 2}
    if profile == "4m-model-mix":
        return {32: 1796, 256: 770, 4096: 128}
    return {} if n == CASES["smoke"] else {32: 2694}


def models(n, profile=None):
    index = 0
    for width, count in model_widths(n, profile).items():
        for _ in range(count):
            yield f"PGS_SYNTH_{index:04d}", index % len(CHROMS) + 1, width
            index += 1


def coverage_rows(n, *, fragmented):
    for chrom in CHROMS:
        yield chrom, 0, 6
        if fragmented:
            for i in range(3, sites(n, chrom) - 3, 16):
                yield chrom, 5 * i - 1, 5 * i + 24


def workload(case):
    n = CASES[case]
    widths = model_widths(n, case)
    fragments = case.endswith("-fragmented")
    interval_count = len(CHROMS)
    covered_bases = 6 * len(CHROMS)
    if fragments:
        added = sum(len(range(3, sites(n, chrom) - 3, 16)) for chrom in CHROMS)
        interval_count += added
        covered_bases += 25 * added
    return dict(variants=n, annotated_variants=22, scores=3 + sum(widths.values()),
                dense_model_rows=n + 44, small_model_rows=[3, 2],
                model_widths={str(width): count for width, count in widths.items()},
                model_rows=n + 49 + sum(width * count for width, count in widths.items()),
                coverage_intervals=interval_count, covered_bases=covered_bases, contigs=22,
                variant_stride_bp=5, fragmented=fragments,
                panels=["EUR", "AFR"] if case.endswith("-model-mix") else ["EUR"])


def model_rows(n, profile):
    for chrom in CHROMS:
        for i in range(1, sites(n, chrom) + 1):
            yield LARGE, str(chrom), 5 * i, "G", "A", 1, 0.25, "A"
        for pos in (6, 7):
            yield LARGE, str(chrom), pos, "G", "A", 1, 0.25, "A"
    for sid, positions in ((SMALL, (5, 6, 10)), (GAP, (5, 7))):
        for pos in positions:
            yield sid, "1", pos, "G", "A", 1, 0.25, "A"
    mixed = profile.endswith("-model-mix")
    for sid, chrom, width in models(n, profile):
        for j in range(1, width + 1):
            weight = -0.5 if mixed and j % 2 else 1
            yield sid, str(chrom), 5 * j, "G", "A", weight, 0.25, "A"


def raw_dense(n):
    return n + sum(sites(n, chrom) // 2 for chrom in CHROMS) + len(CHROMS) / 2


# The synthetic population is complete, including the two uncalled sites per contig.
# Four samples have score 4 regardless of the changed weight. The query moves
# from 3 to 5, so its independent midrank moves from 30 to 70.
PANEL = "complete-synthetic-v2"


def dosages(chrom, pos, mixed_width):
    if chrom == 1 and pos in (5, 6, 10):
        return (0,)*7 + (2,)*3 if pos == 5 else (0,)*3 + (2,)*7
    index = pos // 5
    high = 2
    if pos % 5 == 0 and index <= mixed_width and index % 2:
        high = 0 if index <= 5 else 1
    return (0,)*5 + (high,)*5


def write_panel(directory, profile):
    n = CASES[profile]
    pops = workload(profile)["panels"]
    width = max(model_widths(n, profile)) if len(pops) == 2 else 0
    samples = [(f"{pop}{i}", pop) for pop in pops for i in range(10)]
    mapping = directory / "samples.tsv"
    mapping.write_text("sample\tsuper_pop\n" + "".join(f"{sid}\t{pop}\n" for sid, pop in samples))
    vcf = directory / "panel.vcf"
    with vcf.open("w") as out:
        out.write("##fileformat=VCFv4.2\n")
        for c in CHROMS:
            out.write(f"##contig=<ID={c},length={5*sites(n,c)}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  + "\t".join(sid for sid, _ in samples) + "\n")
        for c in CHROMS:
            for index in range(1, sites(n, c)+1):
                for pos in ((5, 6, 7) if index == 1 else (index*5,)):
                    calls = dosages(c, pos, width) * len(pops)
                    out.write(f"{c}\t{pos}\t.\tA\tG\t60\tPASS\t.\tGT\t"
                              + "\t".join(("0/0", "0/1", "1/1")[g] for g in calls) + "\n")
    logical = digest_json([file_hash(vcf), file_hash(mapping)])
    if n > 2200:
        subprocess.run(["bgzip", str(vcf)], check=True)
        vcf = vcf.with_suffix(".vcf.gz")
        subprocess.run(["tabix", "-p", "vcf", str(vcf)], check=True)
    return vcf, mapping, logical


def source_terms(profile, updated):
    for sid, chrom, pos, ea, oa, weight, eaf, _ in model_rows(CASES[profile], profile):
        if updated and sid == SMALL and pos == 5:
            weight = 3
        yield sid, chrom, pos, ea, oa, float(weight), eaf, "A"


def score_header(sid, mapped):
    trait = TRAIT if sid in (LARGE, SMALL, GAP) else "Synthetic catalog"
    return (f"#pgs_id={sid}\n#trait_reported={trait}\n#weight_type=beta\n"
            f"#variants_number={mapped}\n#genome_build=GRCh37\n"
            "hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect\n").encode()


def score_line(row):
    _, chrom, pos, ea, oa, weight, eaf, _ = row
    return f"{chrom}\t{pos}\t{ea}\t{oa}\t{weight}\t{eaf}\n".encode()


def import_sources(db, directory, profile, updated, sources, version):
    """Feed each archive's native importer the original UTF-8 bytes, one score at a time."""
    import build_prs_models as importer

    truth = expected_rows(CASES[profile], updated, profile=profile)
    for sid, terms in groupby(source_terms(profile, updated), key=lambda row: row[0]):
        path = directory / (sid + ".txt")
        with path.open("wb") as stream:
            stream.write(score_header(sid, truth[sid][2]))
            stream.writelines(map(score_line, terms))
        require(file_hash(path), sources[sid], "score source bytes")
        meta, variants = importer.parse_scorefile(str(path))
        require(len(variants), truth[sid][2], "mapped source rows")
        if version >= 5:
            require(meta["_source_sha256"], sources[sid], "imported source identity")
        importer.insert_score(db, sid, meta, variants, {}, "beta")
        del variants
        path.unlink()


def reference_truth(profile, updated):
    """Integer half-units, independent of production dosage, reduction and ranking."""
    n = CASES[profile]
    mixed = profile.endswith("-model-mix")
    width = max(model_widths(n, profile)) if mixed else 0
    total = {}
    hashes = {}
    scores = expected_rows(n, updated, profile=profile)
    for row in source_terms(profile, updated):
        sid, chrom, pos, _, _, weight, _, _ = row
        if sid not in total:
            total[sid] = [0]*10
            hashes[sid] = hashlib.sha256(score_header(sid, scores[sid][2]))
        hashes[sid].update(score_line(row))
        counts = total[sid]
        signed = int(2*weight)
        for i, count in enumerate(dosages(int(chrom), pos, width)):
            counts[i] += count*signed
    values = {sid: sorted(v/2 for v in vector) for sid, vector in total.items()}
    for sid, (raw, *_) in expected_rows(n, updated, profile=profile).items():
        if sid != GAP:
            pct = sum(10 if v < raw else 5 if v == raw else 0 for v in values[sid])
            require(pct, (70 if updated else 30) if sid == SMALL else 50, "reference rank")
    return values, {sid: h.hexdigest() for sid, h in hashes.items()}


def reference_payload(version, values):
    """Native encoding of ten fully observed samples in each supported panel version."""
    if version not in (4, 5, 6):
        raise ValueError("unsupported reference version")
    require(len(values), 10, "full reference sample")
    return {"lattice": values, "complete": True} if version >= 5 else values


def validate_reference(path, profile, updated, version, values, sources):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        meta = dict(db.execute("SELECT key,value FROM prs_meta"))
        require(meta.get("distributions_version"), str(version), "native distribution version")
        require(meta.get("distributions_panel"), PANEL, "native distribution panel")
        modern = db.execute("SELECT COUNT(*) FROM pragma_table_info('prs_models') WHERE pk").fetchone()[0] == 0
        require(modern, version >= 5, "native model layout")
        if modern:
            guards = {"panel_prs_models_insert", "panel_prs_models_update", "panel_prs_models_delete",
                      "panel_prs_scores_update", "panel_prs_scores_delete"}
            present = {t for t, in db.execute("SELECT name FROM sqlite_master WHERE type='trigger'")}
            require(guards <= present, True, "reference mutation guards")
            require(db.execute("SELECT COUNT(*) FROM prs_changed_models").fetchone(), (0,), "changed models")
            require({key.removeprefix("source_sha256:"): value for key, value in meta.items()
                     if key.startswith("source_sha256:")}, sources, "model source identities")
        observed = db.execute("SELECT score_id,chrom,pos,effect_allele,other_allele,weight,"
                              "effect_allele_freq,ref_allele FROM prs_models ORDER BY rowid")
        for row, expected in zip(observed, source_terms(profile, updated), strict=True):
            require(row, expected, "native model term")
        require(db.execute("SELECT score_id,trait_reported,weight_type,variants_number,genome_build "
                           "FROM prs_scores ORDER BY rowid").fetchall(),
                [(sid, TRAIT if sid in (LARGE, SMALL, GAP) else "Synthetic catalog", "beta", mapped, "GRCh37")
                 for sid, (_, _, mapped, _) in expected_rows(CASES[profile], updated, profile=profile).items()],
                "model metadata")
        keys = {(sid, pop) for sid in values for pop in workload(profile)["panels"]}
        for sid, pop, stats, panel, n in db.execute("SELECT * FROM prs_distributions"):
            require((sid, pop) in keys, True, "panel key")
            keys.remove((sid, pop))
            observed_panel = json.loads(stats, object_pairs_hook=oracle.unique)
            oracle.exact([panel, n, observed_panel], [PANEL, 10, reference_payload(version, values[sid])],
                         "complete reference")
        require(keys, set(), "missing panels")


def build_references(source, profile, version):
    """Run each role's actual producer twice. Never change a version label or reuse old ranks."""
    import build_prs_distributions as producer
    import build_prs_models
    from mcp_server.scoring import SCORING_VERSION

    require(SCORING_VERSION, version, "declared producer version")
    n = CASES[profile]
    with tempfile.TemporaryDirectory(dir=source.parent) as tmp:
        vcf, mapping, panel = write_panel(Path(tmp), profile)
        generations = []
        for updated, path in enumerate((source/"data/prs.db", source/"refresh.db")):
            values, sources = reference_truth(profile, bool(updated))
            with closing(sqlite3.connect(path)) as db, db:
                build_prs_models.create_schema(db)
                import_sources(db, Path(tmp), profile, bool(updated), sources, version)
                db.executescript(build_prs_models._INDEXES)
            # One region worker bounds memory and fixes insertion order during preparation.
            args = (str(path), str(vcf), str(mapping), PANEL, 10, True)
            if n > 2200:
                producer.build_parallel(*args, jobs=1, worker_mb=32, fill_eaf=True)
            else:
                producer.build(*args, fill_eaf=True)
            validate_reference(path, profile, bool(updated), version, values, sources)
            generations.append(digest_json([sources, values]))
    return dict(panel=panel, generations=generations)


def build_legacy_inputs(source, profile):
    """Frozen v4 control only. Never used to supply a new comparison."""
    # This runs against the fixed fixture-source archive, including its catalog DDL.
    import build_prs_models
    from mcp_server.scoring import SCORING_VERSION
    from tests.check_scale import fixture

    n = CASES[profile]
    source.mkdir()
    fixture(source, n)
    (source / "coverage.bed").write_text("".join(
        f"chr{chrom}\t{start}\t{end}\tcallable\t30\n"
        for chrom, start, end in coverage_rows(n, fragmented=profile.endswith("-fragmented"))))
    catalog = source / "data" / "prs.db"
    with closing(sqlite3.connect(catalog)) as db, db:
        build_prs_models.create_schema(db)
        scores = [(LARGE, TRAIT, n + 44), (SMALL, TRAIT, 3), (GAP, TRAIT, 2)]
        scores.extend((sid, "Synthetic catalog", width) for sid, _, width in models(n, profile))
        db.executemany("INSERT INTO prs_scores VALUES (?, ?, NULL, 'beta', ?, 'GRCh37', NULL)", scores)
        db.executemany("INSERT INTO prs_models VALUES (?, ?, ?, ?, ?, ?, ?, ?)", model_rows(n, profile))
        db.executescript(build_prs_models._INDEXES)
        raw = raw_dense(n)
        db.executemany("INSERT INTO prs_distributions VALUES (?, 'EUR', ?, 'synthetic', 200)", [
            (LARGE, json.dumps([0, raw - 1, raw, raw + 1, 2 * raw])),
            (SMALL, "[0,3,4,5,12]"), (GAP, "[0,1,1.5,2,4]"),
        ])
        if profile.endswith("-model-mix"):
            panels = []
            for sid, _, width in models(n, profile):
                raw = 0.75 * width
                lattice = json.dumps([0, raw - 1, raw, raw + 1, 2 * raw])
                panels.extend((sid, population, lattice) for population in ("EUR", "AFR"))
            db.executemany("INSERT INTO prs_distributions VALUES (?, ?, ?, 'synthetic', 200)", panels)
        require(SCORING_VERSION, 4, "fixture-source distribution version")
        db.execute("INSERT INTO prs_meta VALUES ('distributions_version', ?)", (str(SCORING_VERSION),))
    updated = source / "refresh.db"
    shutil.copyfile(catalog, updated)
    with closing(sqlite3.connect(updated)) as db, db:
        changed = db.execute("UPDATE prs_models SET weight=3 WHERE score_id=? AND pos=5", (SMALL,))
        require(changed.rowcount, 1, "changed model weights")
    validate_inputs(source, profile)


def evidence(observed, supplied, gaps):
    return (observed, supplied, 0, gaps, 0, 0, 0, gaps, 0, 0)


def expected_rows(n, updated, *, include_supplements=True, profile=None):
    mixed = bool(profile and profile.endswith("-model-mix"))
    extra = models(n, profile) if include_supplements else ()
    return {
        LARGE: (raw_dense(n), n + 22, n + 44, evidence(n, 22, 22)),
        SMALL: (5.0 if updated else 3.0, 3, 3, evidence(2, 1, 0)),
        GAP: (1.5, 1, 2, evidence(1, 0, 1)),
        **{sid: ((0.75 if mixed else 1.5) * width, width, width, evidence(width, 0, 0))
           for sid, _, width in extra},
    }


def validate_inputs(source, profile):
    """Check fixture workloads and panel stamp before any timed trial."""
    shape = workload(profile)
    n = shape["variants"]
    with (source / "coverage.bed").open() as bed:
        expected = (f"chr{chrom}\t{start}\t{end}\tcallable\t30\n"
                    for chrom, start, end in coverage_rows(n, fragmented=shape["fragmented"]))
        for supplied, row in zip(bed, expected, strict=True):
            require(supplied, row, "BED interval")
    for updated, path in enumerate((source / "data/prs.db", source / "refresh.db")):
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
            require(db.execute("SELECT value FROM prs_meta WHERE key='distributions_version'").fetchall(),
                    [("4",)], "fixture distribution stamp")
            require(db.execute("SELECT COUNT(*) FROM prs_scores").fetchone()[0], shape["scores"], "models")
            require(db.execute("SELECT COUNT(*) FROM prs_models").fetchone()[0], shape["model_rows"], "terms")
            require(db.execute("SELECT weight FROM prs_models WHERE score_id=? AND pos=5", (SMALL,)).fetchall(),
                    [(3.0 if updated else 1.0,)], "refresh control weight")
            expected = expected_rows(n, bool(updated), profile=profile)
            panels = [(sid, "EUR") for sid in (LARGE, SMALL, GAP)]
            if profile.endswith("-model-mix"):
                panels.extend((sid, population) for sid, _, _ in models(n, profile)
                              for population in ("EUR", "AFR"))
            observed = set()
            for sid, population, scores in db.execute(
                    "SELECT score_id, reference_population, stats_json FROM prs_distributions"):
                raw = expected[sid][0]
                values = {SMALL: [0, 3, 4, 5, 12], GAP: [0, 1, 1.5, 2, 4]}.get(
                    sid, [0, raw - 1, raw, raw + 1, 2 * raw])
                require(json.loads(scores), values, f"{sid} {population} panel")
                observed.add((sid, population))
            require(observed, set(panels), "panel keys")


def abs_score(sid, raw, mapped, profile):
    if profile and profile.endswith("-model-mix") and sid.removeprefix("PGS_SYNTH_").isdigit():
        return 1.25 * mapped
    return raw


def bounds(sid, n, raw, scale, version):
    likely = None
    if sid == GAP:
        proof = [1.0, 3.0, 1.0, 3.0, [[i, i] for i in (1.0, 2.0, 3.0)]]
    elif sid == LARGE:
        fixed = raw_dense(n) - 11.0
        proof = [fixed, fixed + 44.0, fixed, fixed + 44.0, []]
        # 22 of n+44 equal weights are unread, each with frequency 1/4.
        likely = [raw, math.sqrt(22 * 0.375), math.sqrt(22 / (n + 44)), 1.0]
    else:
        proof = [raw, raw, scale, scale, []]
    return [*proof, likely] if version >= 6 else proof


def digest_json(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
                          .encode()).hexdigest()


def cache_truth(n, updated, profile=None):
    return digest_json(expected_rows(n, updated, profile=profile))


def validate_cache(genome, n, updated, *, schema=CURRENT, profile=None):
    from mcp_server import config, prs_store

    path = config.prs_db_path()
    with closing(sqlite3.connect(genome.as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("BEGIN")
        columns = [row[1] for row in db.execute("PRAGMA table_info(prs_precomputed)")]
        require(columns, schema["cache_columns"], "cache schema columns")
        revision, sig, source, coverage_revision, count = db.execute(
            "SELECT revision, catalog_sig, coverage_source, coverage_revision, score_count "
            "FROM prs_precompute_meta").fetchone()
        require((source, bool(coverage_revision)), ("provided", True), "coverage provenance")
        require(sig.endswith(f":v{schema['scoring_version']}:coverage{schema['coverage_version']}"),
                True, "cache version")
        require(sig, prs_store.precompute_sig(path), "cache catalog signature")
        expected = expected_rows(n, updated, profile=profile)
        require(count, len(expected), "score metadata count")
        actual = {}
        for row in db.execute("SELECT " + ", ".join(columns) + " FROM prs_precomputed"):
            sid, raw, used, mapped, pal, fraction, abs_sum, stamp, build, *tail = row
            counts = tuple(tail[:len(COUNTS)])
            actual[sid] = (float(raw), used, mapped, counts)
            require(actual[sid], expected.pop(sid, None), f"{sid} cache row")
            scale = abs_score(sid, raw, mapped, profile)
            require((pal, fraction, abs_sum, stamp, build), (0, 0.0, scale, sig, revision),
                    f"{sid} cache invariants")
            if schema["origins"]:
                proof = str(tail[-1]).partition(":")[2]
                require(json.loads(proof), bounds(sid, n, raw, scale, schema["scoring_version"]),
                        f"{sid} stability bounds")
        require(list(expected), [], "missing cache rows")
        proof = dict(cache_sha256=digest_json(actual), cache_columns=columns)
        if profile:
            intervals = workload(profile)["coverage_intervals"]
            stored, = db.execute("SELECT COUNT(*) FROM callable_regions").fetchone()
            require(stored, intervals, "stored coverage interval count")
            proof["coverage_intervals"] = stored
            proof["explicit_origins"] = 0
            if schema["origins"]:
                origins = db.execute("SELECT origin, COUNT(*) FROM coverage_origins GROUP BY origin").fetchall()
                require(dict(origins), {"explicit": intervals, coverage_revision: 1}, "stored coverage origins")
                proof["explicit_origins"] = dict(origins)["explicit"]
            else:
                require(db.execute("SELECT 1 FROM sqlite_master WHERE name='coverage_origins'").fetchone(),
                        None, "historical coverage schema")
    require(prs_store.precompute_fresh(str(genome), path), True, "cache freshness and integrity")
    return revision, proof


SCORE_FIELDS = ("score_id", "raw_score", "variants_used", "variants_mapped", "variants_total",
                "coverage", "percentile", "reference_population", "rank_withheld_reason", "evidence")


def score_truth(n, updated, schema):
    order = [SMALL, LARGE, GAP] if updated else [LARGE, SMALL, GAP]
    rows = expected_rows(n, updated, include_supplements=False)
    percentiles = {LARGE: 50.0, SMALL: 70.0 if updated else 30.0, GAP: None}
    factors = []
    for sid in order:
        raw, used, mapped, counts = rows[sid]
        pct = percentiles[sid]
        factor = dict(zip(SCORE_FIELDS, (sid, float(raw), used, mapped, mapped, round(used / mapped, 4),
                                       pct, "EUR" if pct is not None else None,
                                       "insufficient_support" if sid == GAP else None,
                                       dict(zip(COUNTS, counts, strict=True))), strict=True))
        if schema["origins"]:
            factor.update(selection_eligible=sid != GAP,
                          selection_excluded_reason="rank_withheld" if sid == GAP else None)
        factors.append(factor)
    return factors


def validate_scores(payload, n, updated, *, schema=CURRENT):
    expected = score_truth(n, updated, schema)
    require(type(payload["total_matches"]), int, "score count type")
    require(payload["total_matches"], len(expected), "public score count")
    require([f["score_id"] for f in payload["factors"]], [f["score_id"] for f in expected],
            "public score order")
    checked = []
    for factor, truth in zip(payload["factors"], expected, strict=True):
        sid = truth["score_id"]
        observed = {key: factor[key] for key in SCORE_FIELDS}
        require(observed["evidence"], truth["evidence"], f"{sid} public evidence")
        require(observed, {key: truth[key] for key in SCORE_FIELDS}, f"{sid} public score")
        selection = {key: factor[key] for key in ("selection_eligible", "selection_excluded_reason")
                     if key in factor}
        require(selection, {key: truth[key] for key in truth.keys() - set(SCORE_FIELDS)},
                f"{sid} selection")
        require(oracle.canonical(selection),
                oracle.canonical({key: truth[key] for key in selection}), f"{sid} selection types")
        observed.update(selection)
        checked.append(observed)
    return checked


def validate_phases(status, visible, layout=projections.CURRENT):
    outcomes = {key: value for key, (value, _) in status["phase_outcomes"].items()}
    require(outcomes, phase_outcomes(layout), "upload phases")
    projections.validate_projection(visible, outcomes, layout)
    began, = [when for phase, when in status["phase_log"] if phase == "prs_precompute"]
    return status["phase_outcomes"]["prs_precompute"][1] - began


def request(session, name, **arguments):
    start = time.monotonic()
    result = session.request("tools/call", {"name": name, "arguments": arguments})
    elapsed = time.monotonic() - start
    require(result["isError"], False, f"{name} transport result")
    return result["structuredContent"]["result"], elapsed


def lookup(session, chrom, pos, *, missing=None):
    out, elapsed = request(session, "query_variant", chrom=str(chrom), pos=pos)
    if missing == "untracked":
        require((out.get("error"), out.get("entity"), out.get("message")),
                (True, "variant", f"variant {chrom}:{pos} not found in this genome"),
                f"uncovered lookup chr{chrom}:{pos}")
        return elapsed
    require(out.get("error", False), False, f"lookup chr{chrom}:{pos}, response {out}")
    require(out["query_build"], "GRCh37", "lookup build")
    require(type(out["total_matches"]), int, "lookup count type")
    if missing:
        require((out["status"], out["total_matches"], out["variants"]), (missing, 0, []),
                f"lookup chr{chrom}:{pos}")
    else:
        row, = out["variants"]
        index = pos // 5
        require((out["status"], out["total_matches"]), ("variant", 1), f"lookup chr{chrom}:{pos}")
        require(tuple(row[key] for key in ("chrom", "pos", "ref", "alt", "gt", "dp", "gq",
                                         "qual", "filter", "rsid")),
                (f"chr{chrom}", pos, "A", "G", "0/1" if index % 2 else "1/1", 30, 99, 60.0,
                 "PASS", f"rs{1000000+chrom}" if index == 1 else None), "lookup variant")
    return elapsed


def score_request(session, n, updated, *, refreshing=False, schema=CURRENT, proof=None):
    # Every request starts from page one, including the first after
    # InvalidContinuation and the required retry after publication.
    payload, elapsed = request(session, "polygenic_scores", trait=TRAIT, population="EUR")
    if refreshing and payload.get("entity") == "prs_precomputed":
        require((payload.get("error"), payload.get("error_type"), payload.get("message")),
                (True, "error", "matched PRS scores are not precomputed for the current catalog"),
                f"refresh rejection, response {payload}")
        return "stale", elapsed
    if refreshing and payload == PAGE_RESTART:
        print(f"refresh page restart after {elapsed:.6f}s", file=sys.stderr, flush=True)
        return "page_restart", elapsed
    require(payload.get("error", False), False, f"score tool, response {payload}")
    checked = validate_scores(payload, n, updated, schema=schema)
    if proof is not None:
        proof.append(checked)
    return "scored", elapsed


def distribution(timings):
    values = sorted(timings)
    if not values:
        return None
    return {"count": len(values), "median": median(values),
            "p95": values[(95 * len(values) + 99) // 100 - 1], "samples": timings}


def initial(client, profile, repo, schema):
    import webapp
    from mcp_server import config
    from tests.service_client import Session

    n = CASES[profile]
    start = time.monotonic()
    with (repo / "scale.vcf.gz").open("rb") as vcf, (repo / "coverage.bed").open("rb") as bed:
        response = client.post("/upload", files={
            "file": ("scale.vcf.gz", vcf, "application/gzip"),
            "coverage": ("coverage.bed", bed, "text/plain"),
        })
    require(response.status_code, 202, "upload HTTP status")
    job = response.json()["job_id"]
    home = webapp._job_dir(job)
    try:
        reported = None
        while (status := webapp._get(job))["state"] in ("queued", "running"):
            phase = status.get("phase")
            if phase and phase != reported:
                print(f"upload phase: {phase}", file=sys.stderr, flush=True)
                reported = phase
            time.sleep(0.05)
        elapsed = time.monotonic() - start
        require(status["state"], "done", "job state")
        view = client.get(f"/status/{job}")
        require(view.status_code, 200, "status HTTP result")
        precompute_s = validate_phases(status, view.json(), schema["phase_layout"])
        genome = webapp._result_db(home)
        stamp = webapp._publication(home, validate_schema=True)
        require(isinstance(stamp, int) and stamp > 0, True, "publication stamp")
        require(config.genome_db_path(), str(genome), "active publication")
        with closing(sqlite3.connect(genome.as_uri() + "?mode=ro", uri=True)) as db:
            require(db.execute("SELECT COUNT(*), COUNT(rsid) FROM variants").fetchone(), (n, 22),
                    "variant and annotated counts")
        revision, cache_proof = validate_cache(genome, n, updated=False, schema=schema, profile=profile)
        session = Session(client)
        score_proof = []
        _, score_s = score_request(session, n, updated=False, schema=schema, proof=score_proof)
        samples = [lookup(session, chrom, 5 * i) for chrom in CHROMS for i in (1, 2, sites(n, chrom))]
        samples.extend((lookup(session, 1, 6, missing="homozygous_reference"),
                        lookup(session, 1, 7, missing="untracked")))
        if profile.endswith("-fragmented"):
            samples.extend((lookup(session, 1, 16, missing="homozygous_reference"),
                            lookup(session, 1, 41, missing="untracked")))
        panel_samples = []
        if profile.endswith("-model-mix"):
            by_width = {}
            for sid, _, width in models(n, profile):
                by_width.setdefault(width, sid)
            for width, sid in by_width.items():
                for population in ("EUR", "AFR"):
                    result, _ = request(session, "polygenic_scores", score_id=sid, population=population)
                    require(result["total_matches"], 1, "model mix panel count")
                    factor, = result["factors"]
                    observed = [factor[field] for field in ("score_id", "variants_used", "raw_score",
                                                           "reference_population", "percentile")]
                    require(observed, [sid, width, 0.75 * width, population, 50.0], "model mix panels")
                    panel_samples.append(observed)
        emit("initial", upload_s=elapsed, precompute_s=precompute_s, lookup_s=distribution(samples),
             score_s=score_s, scores=score_proof[0], **cache_proof,
             variant_rows=n, rsid_rows=22, model_mix_panels=panel_samples,
             phases={key: outcome[0] for key, outcome in status["phase_outcomes"].items()},
             projection=projection_rows(view.json()))
    except Exception:
        if (home / "run.log").is_file():
            print((home / "run.log").read_text(), file=sys.stderr, flush=True)
        raise
    return genome, revision


def projection_rows(view):
    return [[row["key"], row["label"], row["status"]] for row in view["phases"]]


def refresh(client, genome, profile, old_revision, schema):
    from mcp_server import config, prs_lock, prs_refresh, prs_store
    from tests.interface_contract import next_args
    from tests.service_client import Session

    n = CASES[profile]
    page_session = Session(client)
    first, _ = request(page_session, "polygenic_scores", trait=TRAIT, population="EUR", limit=1)
    require([f["score_id"] for f in first["factors"]], [LARGE], "original first page")
    continuation = next_args(first)
    second, _ = request(page_session, "polygenic_scores", **continuation)
    require([f["score_id"] for f in second["factors"]], [SMALL], "original next page")
    log = genome.parent / "prs_refresh.log"
    catalog = Path(config.prs_db_path())
    started = time.monotonic()
    (catalog.parent.parent / "refresh.db").replace(catalog)
    require(prs_store.precompute_fresh(str(genome), str(catalog)), False, "swapped catalog is stale")
    lookup_session, score_session = Session(client), Session(client)
    samples, score_times = [], {"stale": [], "scored": [], "page_restart": []}
    ready_request_ids = []
    score_proof = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        def read_pair():
            probe = pool.submit(lookup, lookup_session, 1, 5)
            state, duration = pool.submit(score_request, score_session, n, True, refreshing=True,
                                          schema=schema, proof=score_proof).result()
            if state == "scored":
                ready_request_ids.append(score_session.request_id)
            score_times[state].append(duration)
            samples.append(probe.result())

        # Force one observable stale read while the genuine background child
        # can start but cannot publish. The production lock also protects the
        # baseline and candidate from racing two writers on very small cases.
        with prs_lock.prs_writer_lock(genome) as locked:
            require(locked, True, "refresh gate acquired")
            require(prs_refresh.refresh_prs_precompute(), True, "background refresh requested")
            with prs_refresh._refresh_lock:
                worker = prs_refresh._refreshing[str(genome)]
            read_pair()
            require({key: len(value) for key, value in score_times.items()},
                    {"stale": 1, "scored": 0, "page_restart": 0}, "reads with publication held")
            emit("refresh_started", held_lookup_s=samples.pop(), held_score_s=score_times["stale"].pop())
            released = time.monotonic()
        while worker.is_alive():
            read_pair()
            worker.join(timeout=0.1)
        completed = time.monotonic()
        require(log.read_text().count("PRS refresh started"), 1, "refresh attempts")
        require(log.read_text().count("PRS refresh succeeded"), 1, "refresh success")
        require(bool(samples), True, "lookup requests overlapped the rebuild")
        if profile.startswith("4m"):
            require(bool(ready_request_ids), True, "observed ready score during refresh polling")
        _, warm_s = score_request(score_session, n, updated=True, schema=schema, proof=score_proof)
        first_score_s = score_times["scored"][0] if score_times["scored"] else warm_s
        fresh_lookup_s = lookup(lookup_session, 1, 5)
    obsolete, _ = request(page_session, "polygenic_scores", **continuation)
    require(obsolete, PAGE_RESTART, "refresh invalidates old continuation")
    fresh, _ = request(page_session, "polygenic_scores", trait=TRAIT, population="EUR", limit=1)
    require([f["score_id"] for f in fresh["factors"]], [SMALL], "refreshed first page")
    next_page, _ = request(page_session, "polygenic_scores", **next_args(fresh))
    require([f["score_id"] for f in next_page["factors"]], [LARGE], "refreshed next page")
    revision, cache_proof = validate_cache(genome, n, updated=True, schema=schema, profile=profile)
    require(revision != old_revision, True, "refresh cache changed")
    emit("refresh", refresh_s=completed - started, rebuild_s=completed - released,
         concurrent_lookup_s=distribution(samples), stale_score_s=distribution(score_times["stale"]),
         ready_score_s=distribution(score_times["scored"]),
         page_restart_score_s=distribution(score_times["page_restart"]), post_refresh_lookup_s=fresh_lookup_s,
         post_refresh_score_s=first_score_s, first_score_during_poll=bool(score_times["scored"]),
         ready_request_ids=ready_request_ids, warm_request_id=score_session.request_id,
         warm_score_s=warm_s, scores=score_proof[0], **cache_proof,
         continuation_error=obsolete, page_order=[LARGE, SMALL, SMALL, LARGE])
    return revision


@contextmanager
def gc_observer(enabled, stage):
    with projections.observe_gc(enabled) as timing:
        yield
    if enabled:
        emit("gc_" + stage, **timing)


def boot(repo, profile, stage, state, revision, gc_diagnostics):
    schema = contract(revision)
    started = time.monotonic()
    sys.path.insert(0, str(repo))
    from fastapi.testclient import TestClient
    import webapp
    from mcp_server import config, prs_store, scoring
    from tests.service_client import Session

    for name in ("httpx", "mcp", "mcp_server.prs_refresh"):
        logging.getLogger(name).setLevel(logging.WARNING)
    require(Path(webapp.__file__).resolve().parent, repo, "webapp archive")
    require(config.SCRIPT_DIR, repo, "config archive")
    n = CASES[profile]
    with gc_observer(gc_diagnostics, stage), TestClient(
            webapp.app, base_url="http://127.0.0.1:8000", follow_redirects=False) as client:
        boot_s = time.monotonic() - started
        if stage == "serve":
            with closing(sqlite3.connect(Path(config.prs_db_path()).as_uri() + "?mode=ro", uri=True)) as db:
                stamp, = db.execute("SELECT value FROM prs_meta WHERE key='distributions_version'").fetchone()
            observed = dict(scoring_version=scoring.SCORING_VERSION,
                            coverage_version=prs_store.COVERAGE_VERSION, distribution_version=int(stamp))
            require(observed, {key: schema[key] for key in observed}, "declared score schema versions")
            emit("runtime", **observed)
            genome, initial_revision = initial(client, profile, repo, schema)
            refreshed = refresh(client, genome, profile, initial_revision, schema)
            state.write_text(json.dumps({"genome": str(genome), "revision": refreshed}))
        else:
            previous = json.loads(state.read_text())
            genome = Path(previous["genome"])
            require(config.genome_db_path(), str(genome), "restart publication")
            view = client.get("/status/" + genome.parent.name)
            require(view.status_code, 200, "restart status HTTP result")
            layout = schema["phase_layout"]
            projections.validate_projection(view.json(), phase_outcomes(layout), layout, recovered=True)
            session = Session(client)
            score_proof = []
            _, score_s = score_request(session, n, updated=True, schema=schema, proof=score_proof)
            lookup_s = lookup(session, 1, 5)
            refreshed, cache_proof = validate_cache(genome, n, updated=True, schema=schema, profile=profile)
            require(refreshed, previous["revision"], "restart reused rows")
            from mcp_server import prs_refresh

            with prs_refresh._refresh_lock:
                require(list(prs_refresh._refreshing), [], "restart has no rebuild in flight")
            log = genome.parent / "prs_refresh.log"
            require(log.read_text().count("PRS refresh started"), 1, "restart rebuilt zero scores")
            emit("restart", startup_s=boot_s, restart_s=time.monotonic() - started, score_s=score_s,
                 lookup_s=lookup_s, rebuilds=0, scores=score_proof[0], **cache_proof,
                 projection=projection_rows(view.json()))


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fingerprints(path):
    return {str(file.relative_to(path)): {"bytes": file.stat().st_size, "sha256": file_hash(file)}
            for file in sorted(path.rglob("*")) if file.is_file()}


def cgroup():
    line, = [line for line in Path("/proc/self/cgroup").read_text().splitlines() if line.startswith("0::")]
    return Path("/sys/fs/cgroup") / line[3:].lstrip("/")


def memory_events(group):
    return {key: int(count) for key, count in
            (line.split() for line in (group / "memory.events").read_text().splitlines())}


def disk_bytes(root, group):
    # Include open temporary files that were unlinked (e.g. spooled uploads).
    seen = set()
    total = 0

    def add(path):
        nonlocal total
        try:
            stat = path.stat()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            return
        key = stat.st_dev, stat.st_ino
        if key not in seen:
            seen.add(key)
            total += stat.st_blocks * 512

    for directory, _, filenames in os.walk(root):
        for name in filenames:
            add(Path(directory, name))
    for pid in (group / "cgroup.procs").read_text().splitlines():
        for fd in Path(f"/proc/{pid}/fd").glob("*"):
            try:
                target = os.readlink(fd)
            except (FileNotFoundError, ProcessLookupError, PermissionError):
                continue
            if target.startswith(str(root) + "/") and target.endswith(" (deleted)"):
                add(fd)
    return total


@contextmanager
def observe_trial(work):
    group = cgroup()
    require(int((group / "memory.max").read_text()), CAP, "dedicated cgroup memory.max")
    swap_limit = int((group / "memory.swap.max").read_text())
    require(swap_limit, 0, "dedicated cgroup swap limit")
    require((group / "memory.swap.current").read_text().strip(), "0", "dedicated cgroup current swap")
    start = time.monotonic()
    before = memory_events(group)
    stop = threading.Event()
    initial_disk = disk_bytes(work, group)
    disk_available = shutil.disk_usage(work).free
    disk_min_available = disk_available
    peak = initial_disk

    def sample():
        nonlocal peak, disk_min_available
        while not stop.wait(0.25):
            peak = max(peak, disk_bytes(work, group))
            disk_min_available = min(disk_min_available, shutil.disk_usage(work).free)

    def terminated(signum, _frame):
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, terminated)
    watcher = threading.Thread(target=sample, daemon=True)
    watcher.start()
    result = {}
    try:
        yield result
    finally:
        signal.signal(signal.SIGTERM, previous)
        stop.set()
        watcher.join()
        after = memory_events(group)
        end = disk_bytes(work, group)
        result.update(elapsed_s=time.monotonic() - start, memory_limit_bytes=CAP,
             memory_peak_bytes=int((group / "memory.peak").read_text()), swap_limit_bytes=swap_limit,
             swap_current_bytes=int((group / "memory.swap.current").read_text()),
             memory_events={key: value - before[key] for key, value in after.items()},
             allocated_disk_peak_sampled_bytes=max(peak, end), allocated_disk_start_bytes=initial_disk,
             allocated_disk_final_bytes=end, disk_sample_s=0.25,
             disk_available_start_bytes=disk_available,
             disk_available_min_sampled_bytes=min(disk_min_available, shutil.disk_usage(work).free),
             cpu_set=sorted(os.sched_getaffinity(0)))
        if sys.exc_info()[0] is not None:
            emit("resources", **result)


def child(*args, cwd, tmp):
    env = {**os.environ, "HOME": str(tmp), "TMPDIR": str(tmp)}
    subprocess.run([sys.executable, DRIVER, *map(str, args)], cwd=cwd, env=env, check=True)


def trial_in_unit(repo, source, profile, revision, gc_diagnostics, role, repeat):
    tmp = repo.parent / "tmp"
    tmp.mkdir()
    with observe_trial(repo.parent) as resources:
        # Copy under the same memory cap as the service. This includes setup
        # and page cache in the conservative whole-trial peak.
        shutil.copytree(source, repo, dirs_exist_ok=True)
        expected = fingerprints(source)
        copied = {name: {"bytes": (repo / name).stat().st_size, "sha256": file_hash(repo / name)}
                  for name in expected}
        require(copied, expected, "trial fixture identity")
        run_id = secrets.token_hex(16)
        emit("trial_inputs", files=copied, run_id=run_id, label=role, repeat=repeat, revision=revision)
        state = repo.parent / "warm.json"
        child("_serve", profile, state, revision, gc_diagnostics, cwd=repo, tmp=tmp)
        child("_restart", profile, state, revision, gc_diagnostics, cwd=repo, tmp=tmp)
    # The verifier cannot inflate or mask the observed service peak. Record its resources separately.
    genome = Path(json.loads(state.read_text())["genome"])
    group = cgroup()
    before = memory_events(group)
    verifier = None
    try:
        verifier = oracle.verify_child(repo, genome, CASES[profile], revision)
        require(memory_events(group), before, "verifier memory pressure")
    finally:
        combined_peak = int((group / "memory.peak").read_text())
        emit("resources", **resources, verifier=verifier, run_id=run_id,
             including_verifier_peak_bytes=combined_peak)
    require(combined_peak <= BUDGET, True, "including verifier peak")


def archive(revision, repo):
    repo.mkdir()
    with subprocess.Popen(["git", "archive", revision], cwd=ROOT, stdout=subprocess.PIPE) as git:
        with tarfile.open(fileobj=git.stdout, mode="r|") as files:
            files.extractall(repo, filter="data")
        require(git.wait(), 0, "git archive exit status")


def resolve(ref):
    return subprocess.check_output(
        ["git", "rev-parse", "--verify", "--end-of-options", ref + "^{commit}"],
        cwd=ROOT, text=True).strip()


def unit(action, *args, cpus, repo, timeout):
    cmd = ["systemd-run", "--user", "--pipe", "--collect", "--wait", "-p", "MemoryAccounting=yes",
           "-p", f"MemoryMax={CAP}", "-p", "MemorySwapMax=0", "-p", "OOMPolicy=continue",
           "-p", f"RuntimeMaxSec={timeout}", "-p", "TimeoutStopSec=5",
           ROOT / "tests" / "offline.sh", "/usr/bin/env", "-i", f"PATH={os.environ['PATH']}", "LC_ALL=C.UTF-8",
           f"PYTHONPATH={repo / 'tests' / 'isolated'}", "PYTHONDONTWRITEBYTECODE=1",
           "PYTHONNOUSERSITE=1", "PYTHONHASHSEED=37", "GENOSCOPE_USAGE_LOG=off",
           "GENOSCOPE_REQUIRE_AUTH=0", "GENOSCOPE_AS_SIGNING_KEY=" + secrets.token_hex(32),
           f"HOME={repo.parent}", f"TMPDIR={repo.parent}",
           "taskset", "-c", ",".join(map(str, cpus)), sys.executable, "-u", DRIVER, action,
           *map(str, args)]
    events = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        for line in proc.stdout:
            try:
                payload = json.loads(line)
            except json.JSONDecodeError:
                print(line, file=sys.stderr, end="", flush=True)
                continue
            event = payload["event"]
            if event in events:
                raise ValueError(f"duplicate worker event: {event}")
            events[event] = payload
            print(line, end="", flush=True)
        return proc.wait(), events


def summarize(results):
    paths = {
        "upload_s": ("initial", "upload_s"),
        "initial_precompute_s": ("initial", "precompute_s"),
        "initial_lookup_median_s": ("initial", "lookup_s", "median"),
        "initial_lookup_p95_s": ("initial", "lookup_s", "p95"),
        "initial_score_s": ("initial", "score_s"),
        "refresh_s": ("refresh", "refresh_s"),
        "refresh_lookup_median_s": ("refresh", "concurrent_lookup_s", "median"),
        "refresh_lookup_p95_s": ("refresh", "concurrent_lookup_s", "p95"),
        "restart_s": ("restart", "restart_s"),
        "restart_lookup_s": ("restart", "lookup_s"),
        "restart_score_s": ("restart", "score_s"),
        "post_refresh_lookup_s": ("refresh", "post_refresh_lookup_s"),
        "post_refresh_score_s": ("refresh", "post_refresh_score_s"),
        "warm_score_s": ("refresh", "warm_score_s"),
        "memory_peak_bytes": ("resources", "memory_peak_bytes"),
        "disk_peak_sampled_bytes": ("resources", "allocated_disk_peak_sampled_bytes"),
    }
    medians = {}
    for label, trials in results.items():
        data = {}
        for metric, path in paths.items():
            samples = []
            for trial in trials:
                value = trial
                for field in path:
                    value = value[field]
                samples.append(value)
            data[metric] = median(samples)
        medians[label] = data
    changes = {}
    if "candidate" in medians:
        changes = {metric: medians["candidate"][metric] / baseline - 1
                   for metric, baseline in medians["baseline"].items() if baseline}
    return dict(values=medians, candidate_change=changes,
                warnings=sorted(name for name, change in changes.items() if change > 0.20))


def versions(cpus, runner_id, scratch):
    cpu_model = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                     if line.startswith("model name"))
    filesystem = subprocess.check_output(["stat", "--file-system", "--format=%T", scratch], text=True).strip()
    require(filesystem in ("tmpfs", "ramfs", "devtmpfs"), False, "scratch is backed by disk")
    return dict(id=runner_id, cpu_model=cpu_model, cpu_set=list(cpus), platform=platform.platform(),
                scratch_filesystem=filesystem, scratch_capacity_bytes=shutil.disk_usage(scratch).total,
                python_sha256=file_hash(Path(sys.executable)),
                python=platform.python_version(), sqlite=sqlite3.sqlite_version,
                dependencies={name: version(name) for name in RUNNER_PACKAGES},
                tools={name: subprocess.check_output([name, "--version"], text=True, errors="replace").splitlines()[0]
                       for name in RUNNER_TOOLS})


MEMORY_PRESSURE = ("low", "high", "max", "oom", "oom_kill", "oom_group_kill")
DISK_HEADROOM = 2**30
REPORT_FORMAT = "genoscope-scored-scale-v2"


def safe_resources(resources):
    events = resources["memory_events"]
    return (0 < resources["memory_peak_bytes"] <= BUDGET
            and not any(events.get(key, 0) for key in MEMORY_PRESSURE)
            and resources["swap_current_bytes"] == 0
            and resources["disk_available_min_sampled_bytes"] >= DISK_HEADROOM)


def event_order(gc_diagnostics):
    return ["trial_inputs", "runtime", "initial", "refresh_started", "refresh",
            *(["gc_serve"] if gc_diagnostics else []), "restart",
            *(["gc_restart"] if gc_diagnostics else []), "resources"]


def harness_fingerprints():
    return {path.name: file_hash(path)
            for path in (DRIVER, Path(projections.__file__), DRIVER.with_name("check_scale_gate.py"),
                         Path(oracle.__file__), ROOT / "tests" / "offline.sh",
                         ROOT / "tests" / "isolated" / "sitecustomize.py")}


def generate(source, profile, revision):
    if revision == "shared":
        from tests.check_scale import fixture

        source.mkdir()
        n = CASES[profile]
        fixture(source, n)
        (source / "coverage.bed").write_text("".join(
            f"chr{chrom}\t{start}\t{end}\tcallable\t30\n"
            for chrom, start, end in coverage_rows(n, fragmented=profile.endswith("-fragmented"))))
        return
    shutil.copytree(source.parent/"shared", source)
    logical = build_references(source, profile, contract(revision)["distribution_version"])
    work = oracle.expected(CASES[profile], revision)
    source.with_suffix(".json").write_text(json.dumps(dict(logical=logical, work=work)))


def prepare_case(root, profile, refs, cpus, timeout):
    root.mkdir()
    artifacts = {}
    common = {}
    for role, revision in {"shared": SAFE, **refs}.items():
        repo = root/("archive-"+role)
        archive(revision, repo)
        path = root/role
        rc, _ = unit("_generate", repo, path, profile, "shared" if role == "shared" else revision,
                     cpus=cpus, repo=repo, timeout=timeout)
        if rc:
            raise RuntimeError(f"{role} fixture generation failed (exit {rc})")
        files = fingerprints(path)
        if role == "shared":
            common = files
            continue
        require({name: files.pop(name) for name in common}, common, "shared fixture inputs")
        result = json.loads(path.with_suffix(".json").read_text())
        artifacts[role] = dict(revision=revision, files=files, **result)
    baseline = artifacts["baseline"]
    for entry in artifacts.values():
        require(entry["logical"], baseline["logical"], "logical panel and model generations")
        require(entry["work"], baseline["work"], "comparable genome truth")
    return dict(shape=workload(profile), files=common, artifacts=artifacts)


def benchmark(args):
    available = os.sched_getaffinity(0)
    cpus = tuple(map(int, args.cpus.split(","))) if args.cpus else tuple(sorted(available)[:2])
    if len(set(cpus)) != 2 or not set(cpus) <= available:
        raise ValueError("specify two distinct available CPUs")
    refs = {"baseline": resolve(args.baseline)}
    if args.candidate:
        refs["candidate"] = resolve(args.candidate)
        if refs["candidate"] == refs["baseline"]:
            raise ValueError("paired revisions must be distinct")
        if contract(refs["candidate"]) == ARCHIVED:
            raise ValueError("candidate must use the current runtime contract")
    cases = args.case or DEFAULT_CASES
    schemas = {role: contract(revision) for role, revision in refs.items()}
    if args.baseline_layout and args.baseline_layout != schemas["baseline"]["phase_layout"]:
        raise ValueError("contradictory baseline phase layout")
    args.scratch = args.scratch.resolve()
    args.scratch.mkdir(parents=True, exist_ok=True)
    configuration = dict(format=REPORT_FORMAT, runner=versions(cpus, args.runner_id, args.scratch), revisions=refs,
                         contracts=schemas, fixture_revision=SAFE, harness=harness_fingerprints(),
                         budget_bytes=BUDGET, disk_headroom_bytes=DISK_HEADROOM, pairs=args.pairs,
                         cases=list(cases), timeout_s=args.timeout, hash_seed=37, start=args.start,
                         gc_diagnostics=args.gc_diagnostics)
    if not args.prepare:
        emit("configuration", **configuration)
    all_passed = True
    prepared = {}
    with tempfile.TemporaryDirectory(prefix="prs-scale-", dir=args.scratch) as root:
        work = Path(root)
        for case in cases:
            source = work / case
            fixture = prepare_case(source, case, refs, cpus, args.timeout)
            if args.prepare:
                prepared[case] = fixture
                shutil.rmtree(source)
                continue
            emit("fixture", case=case, **fixture)
            results = {label: [] for label in refs}
            for repeat in range(1, args.pairs + 1):
                for label in projections.trial_order(refs, repeat, args.start):
                    revision = refs[label]
                    identity = dict(case=case, repeat=repeat, revision=revision, label=label)
                    with tempfile.TemporaryDirectory(prefix="trial-", dir=work) as trial:
                        repo = Path(trial) / "repo"
                        archive(revision, repo)
                        emit("trial_start", **identity)
                        rc, events = unit("_trial", repo, source/label, case, revision, int(args.gc_diagnostics), label, repeat,
                                          cpus=cpus, repo=repo, timeout=args.timeout)
                        complete = not rc and list(events) == event_order(args.gc_diagnostics)
                        emit("trial_end", **identity, exit_code=rc)
                        all_passed &= complete and safe_resources(events["resources"])
                        if complete:
                            results[label].append(events)
            if all(len(samples) == args.pairs for samples in results.values()):
                emit("medians", case=case, **summarize(results))
            else:
                emit("incomplete", case=case, completed={k: len(v) for k, v in results.items()})
            shutil.rmtree(source)
    if args.prepare and all_passed:
        print(json.dumps(dict(configuration=configuration, fixtures=prepared), sort_keys=True))
    return 0 if all_passed else 1


def main():
    args = sys.argv[1:]
    if args and args[0] in ("_generate", "_trial"):
        oracle.require_isolation()
    if args and args[0] == "_generate":
        repo, source, profile, revision = args[1:]
        sys.path.insert(0, repo)
        generate(Path(source), profile, revision)
    elif args and args[0] == "_trial":
        repo, source, profile, revision, gc_diagnostics, role, repeat = args[1:]
        trial_in_unit(Path(repo), Path(source), profile, revision, gc_diagnostics, role, int(repeat))
    elif args and args[0] in ("_serve", "_restart"):
        stage, profile, state, revision, gc_diagnostics = args
        boot(Path.cwd(), profile, stage[1:], Path(state), revision, gc_diagnostics == "1")
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--scratch", type=Path, required=True, help="directory on disk for synthetic trials")
        parser.add_argument("--case", choices=CASES, action="append", help="repeat for multiple cases")
        parser.add_argument("--baseline", default=SAFE, help="local commit reference (default: SAFE)")
        parser.add_argument("--baseline-layout", choices=projections.LAYOUTS)
        parser.add_argument("--candidate", help="local commit reference for paired comparisons")
        parser.add_argument("--pairs", type=int, default=1, help="trials per revision and case")
        parser.add_argument("--cpus", help="two comma-separated CPU numbers (default: first two available)")
        parser.add_argument("--runner-id", default="local", help="identifier from the runner reservation")
        parser.add_argument("--timeout", type=int, default=3600, help="per-unit wall timeout in seconds")
        parser.add_argument("--start", choices=("baseline", "candidate"), default="baseline",
                            help="role run first in the first pair")
        parser.add_argument("--gc-diagnostics", action="store_true", help="time in-process Python garbage collection")
        parser.add_argument("--prepare", action="store_true", help="print independent inputs without timed trials")
        parsed = parser.parse_args()
        if parsed.pairs < 1 or parsed.timeout < 1:
            parser.error("--pairs and --timeout must be positive")
        if parsed.case and len(set(parsed.case)) != len(parsed.case):
            parser.error("duplicate --case")
        if not parsed.candidate and parsed.start == "candidate":
            parser.error("candidate start requires a paired run")
        raise SystemExit(benchmark(parsed))


if __name__ == "__main__":
    main()
