"""Offline scale workload oracle. No application imports, writers or timing gate.

Offline replay with invented costs and a deliberately incomplete fast candidate:
tests/offline.sh python -m unittest -v tests.test_read_cost \
    tests.test_scale_gate.ReportTests.test_light_paired_control_rejects_fast_incomplete_results
The CLI is a read-only subprocess, launched after the measured peak is captured.
"""
from contextlib import closing
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import sqlite3
import subprocess
import sys
import time

OLD = {"7dda8acef33527ac997a03a8239eba7dea2f1887", "12ce32d1d9d02051c576012bdd353cfd964ad151"}
R = "f5965a158ba26d79456e8c2bd7b02ff368899c2b"
B = "381e361ec917d344ef596d3d1e3cf63cc741a610"
CHROMS = range(1, 23)
POPULATIONS = ("overall", "AFR", "AMR", "EAS", "EUR", "SAS")
SITES = "1000G_phase3_sites_GRCh37_chr.vcf.gz"


def require_isolation():
    interfaces = json.loads(subprocess.check_output(["ip", "-j", "link"]))
    exact([entry["ifname"] for entry in interfaces], ["lo"], "loopback isolation")
    if "UP" not in interfaces[0]["flags"] or os.geteuid() == 0:
        raise ValueError("unprivileged loopback isolation required")
    for family in ("-4", "-6"):
        exact(json.loads(subprocess.check_output(["ip", "-j", family, "route", "show", "default"])),
              [], "loopback routes")
    print(f"isolated pid={os.getpid()} namespace={os.readlink('/proc/self/ns/net')} "
          f"uid={os.geteuid()} ipv4/ipv6-default=none interfaces=lo", file=sys.stderr)


def canonical(value):
    return json.dumps(value, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()


def digest_rows(rows):
    digest = hashlib.sha256()
    for row in rows:
        digest.update(canonical(row) + b"\n")
    return digest.hexdigest()


def exact(actual, expected, label):
    if canonical(actual) != canonical(expected):
        raise ValueError(f"incorrect {label}")


def unique(pairs):
    values = dict(pairs)
    if len(values) != len(pairs):
        raise ValueError("duplicate key")
    return values


def size(n, chrom):
    return n // 22 + int(chrom <= n % 22)


def variants(n, modern):
    for chrom in CHROMS:
        for index in range(1, size(n, chrom) + 1):
            rsid = f"rs{1000000+chrom}" if index == 1 else None
            yield (f"chr{chrom}", index*5, rsid, "A", "G", 60.0, "PASS",
                   "0/1" if index % 2 else "1/1", 30, 99, ".",
                   *((None, "matched" if rsid else "unmatched") if modern else ()))


def summary(n, modern):
    chroms = []
    for chrom in CHROMS:
        count = size(n, chrom)
        chroms.append(dict(chrom=f"chr{chrom}", n=count, snv=count, ti=count, het=(count+1)//2,
                           homalt=count//2, homref=0, hap=0, norsid=count-1, dp_sum=30*count,
                           dp_n=count, gq_sum=99*count, gq_n=count, par=None))
    bands = dict(common=0, low_frequency=0, rare=0, very_rare=0, not_seen=0, no_reference=0, ac_zero=0)
    frequency = {pop: dict(snv=dict(bands, not_seen=n-22, common=22 if pop == "overall" else 0,
                                    no_reference=0 if pop == "overall" else 22),
                           indel_other=bands) for pop in POPULATIONS}
    return dict(stats_version=4 if modern else 3, row_count=n,
                chroms=sorted(chroms, key=lambda row: row["chrom"]), frequency=frequency)


def frequency_meta(n):
    return dict(variant_freq_source="1000 Genomes phase 3", variant_freq_sites=SITES,
                variant_freq_samples="2504", variant_freq_contigs=[f"chr{c}" for c in CHROMS],
                variant_freq_counts=dict(rows=n, seen=22, ac_zero=0, not_seen=n-22, no_reference=0,
                                         duplicate_keys=0, skipped_unsplit=0, skipped_bad=0))


def expected(n, revision, records=None):
    modern = revision not in OLD
    return dict(variants_sha256=records or digest_rows(variants(n, modern)), rows=n,
                summary_sha256=digest_rows([summary(n, modern), frequency_meta(n)]),
                identity="dbSNP" if modern else "unsupported", stats_version=4 if modern else 3)


def bundle_version(ref):
    # Reconstruct annotate_vcf.sh's dynamic identity on the actual trial files.
    raw = subprocess.check_output(["stat", "-Lc", "%d:%i:%s:%y:%z", ref/"GRCh37_chr.fa.gz",
                                   ref/"dbsnp_GRCh37_chr.vcf.gz"])
    return hashlib.sha256(raw).hexdigest()


def verify_database(path, n, revision, ref):
    """Use one snapshot. Compare stamps by relationship, independently of stable digests."""
    modern = revision not in OLD
    with closing(sqlite3.connect(path.resolve(strict=True).as_uri()+"?mode=ro", uri=True)) as db:
        db.execute("BEGIN")
        meta = unique(db.execute("SELECT key,value FROM meta").fetchall())
        exact(meta["build"], "GRCh37", "build")
        exact([meta["total_variants"], meta["variants_with_rsid"]], [str(n), "22"], "upload counters")
        columns = {row[1] for row in db.execute("PRAGMA table_info(variants)")}
        exact(sorted(columns & {"submitted_id", "rsid_status"}),
              ["rsid_status", "submitted_id"] if modern else [], "identity columns")
        if modern:
            exact([meta["rsid_source"], meta["rsid_bundle"]], ["dbSNP", bundle_version(ref)], "ID provenance")
            aliases = sorted(row[1] for row in db.execute("PRAGMA table_info(variant_aliases)"))
            exact(aliases, ["rsid", "variant_id"], "alias schema")
            exact(db.execute("SELECT COUNT(*) FROM variant_aliases").fetchone()[0], 0, "aliases")
        fields = "chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq,info"
        if modern:
            fields += ",submitted_id,rsid_status"
        # Numeric chromosome order is fixed by the input fixture. Do not rely on rowids.
        actual = (row for c in CHROMS for row in db.execute(
            f"SELECT {fields} FROM variants WHERE chrom=? ORDER BY pos,id", (f"chr{c}",)))
        exact(db.execute("SELECT COUNT(*) FROM variants").fetchone()[0], n, "variant count")

        def checked():
            for observed, truth in zip(actual, variants(n, modern), strict=True):
                if observed != truth:
                    raise ValueError("incorrect normalized variant")
                yield observed

        records = digest_rows(checked())
        observed = json.loads(meta["genome_summary_stats"], object_pairs_hook=unique)
        stamp = meta["variant_freq_built_at"]
        pattern = "%Y-%m-%dT%H:%M:%S.%fZ"
        exact(datetime.strptime(stamp, pattern).strftime(pattern), stamp, "UTC frequency stamp")
        exact(observed.pop("freq_built_at"), stamp, "frequency build stamp")
        observed["chroms"].sort(key=lambda row: row["chrom"])
        exact(observed, summary(n, modern), "persisted summary")
        for key, value in frequency_meta(n).items():
            supplied = meta[key] if isinstance(value, str) else json.loads(meta[key], object_pairs_hook=unique)
            exact(supplied, value, key)
        frequencies = db.execute(
            "SELECT v.chrom,v.pos,f.ac,f.an,f.af,f.afr_af,f.amr_af,f.eas_af,f.eur_af,f.sas_af "
            "FROM variant_freq f LEFT JOIN variants v ON v.id=f.variant_id ORDER BY v.chrom,v.pos").fetchall()
        exact(frequencies, sorted((f"chr{c}", 5, 2, 8, 0.25, None, None, None, None, None)
                                  for c in CHROMS), "frequency rows")
        if db.execute("PRAGMA table_info(variant_freq_rejected)").fetchone():
            exact(db.execute("SELECT COUNT(*) FROM variant_freq_rejected").fetchone()[0], 0, "rejections")
    return expected(n, revision, records)


def verify_child(repo, genome, n, revision):
    if genome.is_symlink() or genome.resolve().parent.parent != (repo/"uploads").resolve():
        raise ValueError("unexpected verifier target")
    raw = subprocess.check_output([sys.executable, "-I", str(Path(__file__).resolve()),
                                   str(genome), str(n), revision, str(repo/"ref")], cwd=repo)
    return json.loads(raw, object_pairs_hook=unique)


def check_observation(observation, truth):
    exact(observation["work"], truth, "whole-genome work")
    if (type(observation["peak_kib"]) is not int or observation["peak_kib"] <= 0
            or type(observation["elapsed_s"]) not in (int, float)
            or not 0 < observation["elapsed_s"] < float("inf")):
        raise ValueError("verifier resources")


def current_version(revision, root):
    """-> (scoring, coverage) of a committed descendant, never taken from its report."""
    if revision in (R, B):
        return 4, 5
    if not re.fullmatch("[a-f0-9]{40}", revision):
        raise ValueError("unrecognized revision")
    try:
        subprocess.run(["git", "merge-base", "--is-ancestor", B, revision], cwd=root,
                       check=True, stderr=subprocess.PIPE)

        def constant(module, name):
            raw = subprocess.check_output(["git", "show", f"{revision}:mcp_server/{module}.py"],
                                          cwd=root, text=True, stderr=subprocess.PIPE)
            value, = re.findall(rf"^{name}(?:: int)? = (\d+)\b", raw, re.MULTILINE)
            return int(value)

        version = constant("scoring", "SCORING_VERSION")
        coverage = constant("prs_store", "COVERAGE_VERSION")
        stats = constant("variant_stats", "STATS_VERSION")
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise ValueError("unrecognized revision or layout") from error
    if version not in (4, 5, 6) or coverage not in (5, 6) or stats != 4:
        raise ValueError("unsupported runtime layout")
    return version, coverage


if __name__ == "__main__":
    start = time.monotonic()
    work = verify_database(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
    print(json.dumps(dict(work=work, elapsed_s=time.monotonic()-start,
                          peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))
