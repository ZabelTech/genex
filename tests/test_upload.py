"""Verification for content-based VCF upload acceptance + gzip integrity preflight.

Covers the gzipped-vcf-upload spec:
  - acceptance/routing keys off gzip magic bytes, never the filename extension;
  - plain `gzip` and `bgzip` are read identically (the "non-gap" — must stay true);
  - a corrupt/truncated gzip yields a distinct error, not the generic
    "not a readable VCF".

pytest is not installed in this env, so this also runs standalone:
    GENOSCOPE_REQUIRE_AUTH=0 .venv/bin/python tests/test_upload.py
"""
import gzip
import re
import shutil
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import webapp  # noqa: E402
from fastapi.testclient import TestClient  # noqa: E402

# Minimal valid one-sample GRCh37 VCF.
VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=249250621>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
    "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
).encode()


def _bgzip(data: bytes) -> bytes:
    return subprocess.run(["bgzip", "-c"], input=data,
                          capture_output=True, check=True).stdout


def _job_files(job_id: str) -> list[str]:
    d = webapp.UPLOADS / job_id
    return sorted(p.name for p in d.iterdir()) if d.is_dir() else []


def test_routing_by_content():
    """The on-disk input name follows the bytes, not the filename."""
    client = TestClient(webapp.app)
    orig_run = webapp.run_job
    webapp.run_job = lambda *a, **k: None  # don't launch the real pipeline

    cases = [
        # (filename, body, expected on-disk input file)
        ("sample.txt", gzip.compress(VCF), "input.vcf.gz"),   # gz, wrong ext
        ("sample", gzip.compress(VCF), "input.vcf.gz"),       # gz, no ext
        ("sample.vcf.gz", _bgzip(VCF), "input.vcf.gz"),       # bgzip, right ext
        ("sample.vcf.gz", VCF, "input.vcf"),                  # plain, misnamed .gz
        ("sample.vcf", VCF, "input.vcf"),                     # plain, right ext
    ]
    created = []
    try:
        for filename, body, expected in cases:
            r = client.post("/upload",
                            files={"file": (filename, body, "application/octet-stream")})
            assert r.status_code == 202, (filename, r.status_code, r.text)
            job_id = r.json()["job_id"]
            created.append(job_id)
            files = _job_files(job_id)
            assert expected in files, f"{filename!r}: expected {expected}, got {files}"
            # exactly one input file, so the other branch never also fired
            assert files == ["enrichment.json", expected], f"{filename!r}: stray files {files}"
    finally:
        webapp.run_job = orig_run
        for job_id in created:
            shutil.rmtree(webapp.UPLOADS / job_id, ignore_errors=True)


def test_upload_captures_demographics():
    """Optional name/sex/age are validated and stored on the job (-> genome meta)."""
    client = TestClient(webapp.app)
    orig_run = webapp.run_job
    webapp.run_job = lambda *a, **k: None
    created = []
    try:
        r = client.post(
            "/upload",
            data={"name": "Ada Lovelace", "sex": "Female", "age": "36",
                  "remote_metadata": "on"},
            files={"file": ("s.vcf", VCF, "application/octet-stream")})
        assert r.status_code == 202, r.text
        job_id = r.json()["job_id"]; created.append(job_id)
        j = webapp._get(job_id)
        assert j["subject_name"] == "Ada Lovelace", j
        assert j["subject_sex"] == "female", j      # normalized to lowercase
        assert j["subject_age"] == "36", j
        assert webapp.Enrichment.load(webapp.UPLOADS / job_id) == webapp.Enrichment(False, True, False)

        # invalid values are rejected (400), not silently dropped
        for bad in ({"sex": "dog"}, {"age": "200"}, {"age": "x"}):
            rr = client.post("/upload", data=bad,
                             files={"file": ("s.vcf", VCF, "application/octet-stream")})
            assert rr.status_code == 400, (bad, rr.status_code)

        # omitting them all still works (back-compat) and records nothing
        r2 = client.post("/upload",
                         files={"file": ("s.vcf", VCF, "application/octet-stream")})
        assert r2.status_code == 202
        jid2 = r2.json()["job_id"]; created.append(jid2)
        second = webapp._get(jid2)
        assert not {"subject_name", "subject_sex", "subject_age"} & second.keys()
        assert webapp.Enrichment.load(webapp.UPLOADS / jid2) == webapp.Enrichment(False, False, False)
    finally:
        webapp.run_job = orig_run
        for jid in created:
            shutil.rmtree(webapp.UPLOADS / jid, ignore_errors=True)


def test_coverage_track_saved_where_pipeline_finds_it():
    """An optional coverage BED is stored under a name _coverage_track() picks up, so
    the `callable` phase ingests it before PRS precompute — that is what turns on the
    coverage-aware hom-ref calibration. Without one, nothing is stored (phase skips)."""
    client = TestClient(webapp.app)
    orig_run = webapp.run_job
    webapp.run_job = lambda *a, **k: None
    bed = b"1\t0\t1000\tcallable\n1\t1000\t2000\tno_coverage\n"
    cases = [
        # (coverage part or None, expected coverage file name or None)
        (("out.quantized.bed.gz", gzip.compress(bed)), "callable.bed.gz"),  # mosdepth
        (("depth.txt", bed), "callable.bed"),          # plain, routed by content
        (None, None),
    ]
    created = []
    try:
        for cov, expected in cases:
            files = {"file": ("s.vcf", VCF, "application/octet-stream")}
            if cov:
                files["coverage"] = (cov[0], cov[1], "application/octet-stream")
            r = client.post("/upload", files=files)
            assert r.status_code == 202, (cov, r.status_code, r.text)
            jid = r.json()["job_id"]; created.append(jid)
            found = webapp._coverage_track(webapp.UPLOADS / jid)
            if expected is None:
                assert found is None, found
                assert _job_files(jid) == ["enrichment.json", "input.vcf"], _job_files(jid)
            else:
                assert found is not None and found.name == expected, (cov[0], found)
                assert found.read_bytes() == cov[1]
        # An empty coverage file is rejected and leaves no half-made job behind.
        before = set(_job_files_all())
        r = client.post("/upload", files={
            "file": ("s.vcf", VCF, "application/octet-stream"),
            "coverage": ("c.bed", b"", "application/octet-stream")})
        assert r.status_code == 400, r.text
        assert set(_job_files_all()) == before
    finally:
        webapp.run_job = orig_run
        for jid in created:
            shutil.rmtree(webapp.UPLOADS / jid, ignore_errors=True)


def _job_files_all() -> list[str]:
    return [d.name for d in webapp.UPLOADS.iterdir()] if webapp.UPLOADS.is_dir() else []


def test_empty_upload_rejected():
    client = TestClient(webapp.app)
    orig_run = webapp.run_job
    webapp.run_job = lambda *a, **k: None
    try:
        r = client.post("/upload",
                        files={"file": ("empty.vcf", b"", "application/octet-stream")})
        assert r.status_code == 400, r.text
    finally:
        webapp.run_job = orig_run


def test_header_equivalence_gzip_vs_bgzip():
    """The non-gap: bcftools reads plain gzip and bgzip identically."""
    job = webapp.UPLOADS / "_verify_hdr"
    job.mkdir(parents=True, exist_ok=True)
    try:
        g, b = job / "g.vcf.gz", job / "b.vcf.gz"
        g.write_bytes(gzip.compress(VCF))
        b.write_bytes(_bgzip(VCF))
        # bcftools appends a "##bcftools_*Command=...;Date=..." provenance line
        # embedding the input path + timestamp; strip it before comparing content.
        strip = lambda h: [l for l in h if not l.startswith("##bcftools")]
        hg, hb = webapp._header_lines(g), webapp._header_lines(b)
        assert strip(hg) == strip(hb), "plain-gzip and bgzip headers differ"
        assert webapp.detect_build(hg) == "GRCh37", webapp.detect_build(hg)
    finally:
        shutil.rmtree(job, ignore_errors=True)


def test_corrupt_gzip_distinct_error():
    """A truncated gzip fails the integrity preflight with a specific message."""
    job_id = "_verify_corrupt"
    job = webapp.UPLOADS / job_id
    job.mkdir(parents=True, exist_ok=True)
    try:
        # Valid gzip, trailer chopped off -> magic bytes ok, `gzip -t` fails.
        (job / "input.vcf.gz").write_bytes(gzip.compress(VCF)[:-5])
        with webapp.admission.hold(job.parent, "upload", directory=job) as lease:
            webapp._set(job_id, state="queued", source_filename="x.vcf.gz", _lease=lease)
            webapp.run_job(job_id, job / "input.vcf.gz")
        j = webapp._get(job_id)
        assert j["state"] == "error", j
        assert "corrupt or truncated" in j["message"], j["message"]
        assert "not a readable VCF" not in j["message"], j["message"]
    finally:
        shutil.rmtree(job, ignore_errors=True)
        with webapp._jobs_lock:
            webapp._jobs.pop(job_id, None)


def test_valid_gzip_passes_validation():
    """A valid gzipped VCF clears gzip+VCF validation (reaches bundle preflight)."""
    job_id = "_verify_valid"
    job = webapp.UPLOADS / job_id
    job.mkdir(parents=True, exist_ok=True)
    try:
        (job / "input.vcf.gz").write_bytes(gzip.compress(VCF))
        with (webapp.admission.hold(job.parent, "upload", directory=job) as lease,
              patch.object(webapp, "_reference_bundle", side_effect=ValueError("Reference bundle not ready"))):
            webapp._set(job_id, state="queued", source_filename="x.vcf.gz", _lease=lease)
            webapp.run_job(job_id, job / "input.vcf.gz")
        j = webapp._get(job_id)
        assert j["state"] == "error", j
        assert "Reference bundle not ready" in j["message"], j["message"]
        assert j.get("build") == "GRCh37", j
    finally:
        shutil.rmtree(job, ignore_errors=True)
        with webapp._jobs_lock:
            webapp._jobs.pop(job_id, None)


def test_upload_page_offers_only_the_vcf_picker():
    """The owner removed the optional coverage box from the upload page: the form
    takes one file, the VCF. The /upload endpoint still accepts a `coverage` part
    (test_coverage_track_saved_where_pipeline_finds_it) for scripted uploads; only the
    page stopped offering it, so nothing on it should mention coverage."""
    r = TestClient(webapp.app).get("/")
    assert r.status_code == 200, r.status_code
    assert r.text.count('type="file"') == 1, "upload page has more than one file input"
    assert 'id="file"' in r.text
    assert "coverage" not in r.text.lower()
    controls = re.findall(r'<input type="checkbox"[^>]+>', r.text)
    assert len(controls) == 3 and all("checked" not in control for control in controls)
    for field in ("remote_dbsnp", "remote_metadata", "remote_fulltext"):
        assert any(f'name="{field}"' in control for control in controls)
    for disclosure in ("rsIDs", "PMIDs", "PMCIDs", "NCBI dbSNP", "NCBI PubMed", "Amazon S3"):
        assert disclosure in r.text


def test_connect_page_has_a_tab_per_assistant_with_the_mcp_address():
    """/connect shows a tab each for Claude, ChatGPT and Gemini, Claude selected
    first, and every tab carries this deployment's own MCP address (rendered from the
    request, never hard-coded): whichever assistant the person picks, the address
    to paste, `/mcp` suffix included, is right there."""
    r = TestClient(webapp.app).get(
        "/connect", headers={"host": "genome.example", "x-forwarded-proto": "https"})
    assert r.status_code == 200, r.status_code
    html, url = r.text, "https://genome.example/mcp"
    tabs = re.findall(r'<button[^>]*role="tab"[^>]*>([^<]+)</button>', html)
    assert tabs == ["Claude", "ChatGPT", "Gemini"], tabs
    assert re.search(r'id="tab-claude"[^>]*aria-selected="true"', html)
    panels = re.split(r'<div role="tabpanel" id="panel-', html)[1:]
    assert [p.split('"', 1)[0] for p in panels] == ["claude", "chatgpt", "gemini"]
    for p in panels:
        body = p.split("<h2>", 1)[0]  # the last panel ends at the next section
        assert url in body, f"MCP address missing from panel {p.split(chr(34), 1)[0]}"
    # The Gemini steps are the owner's own, from connecting it: Google's help page names
    # a different menu path, and without "Allow always" Gemini asks before every lookup.
    gemini = panels[2].split("<h2>", 1)[0]
    for step in ("Customize", "+ Connector", "Allow always"):
        assert step in gemini, f"Gemini tab lost the step {step!r}"


def suite():
    """Collect the bare functions only in the dedicated upload process."""
    if not __debug__:
        raise SystemExit("Upload assertions require unoptimized Python")
    return unittest.TestSuite(unittest.FunctionTestCase(fn)
                              for name, fn in sorted(globals().items())
                              if name.startswith("test_"))


if __name__ == "__main__":
    tests = suite()
    if not tests.countTestCases():
        raise SystemExit("Empty upload suite")
    result = unittest.TextTestRunner(verbosity=2).run(tests)
    sys.exit(not result.wasSuccessful() or bool(result.skipped))
