"""Exercise the upload page in a pinned Chromium build and a loopback-only namespace."""
from __future__ import annotations

import argparse
import json
import logging
import os
import socket
import subprocess
import tempfile
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import uvicorn
from websockets.sync.client import connect

import webapp
from mcp_server import config
from mcp_server.schemas import GenomeSummaryOut, VariantsOut
from tests import service_client
from tests.test_e2e_ingest import GRCH37_CHR1_LENGTH, _build_dbsnp, _build_reference
from tests.test_reference_bundle import CATALOG_VCF, UPLOAD_VCF


def wait_for(check, description, timeout=30):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        result = check()
        if result:
            return result
        time.sleep(0.05)
    raise AssertionError(f"Timed out waiting for {description}")


# Each held or dropped response first reaches the actual backend. The test can
# then reproduce a transport failure or deliver an old response out of order.
PROBE = """
window.probe = { requests: [], hold: {}, drop: {}, replace: {} };
const realFetch = window.fetch;
// A page upload is several requests. Report it as one '/upload' entry that settles when
// it is refused or gets its job. Holds and drops then apply to that last reply.
window.fetch = async (path, options) => {
  const begins = path === '/upload/parts';
  const ends = !begins && path.startsWith('/upload/parts/');
  const request = ends ? probe.upload : {path: begins ? '/upload' : path, status: null, released: false};
  if (!ends) probe.requests.push(request);
  if (begins) {
    probe.upload = request;
    request.fields = Object.keys(JSON.parse(options.body)).filter(key => !['filename', 'size'].includes(key)).sort();
    const response = await realFetch(path, options);
    if (!response.ok) request.status = response.status;
    return response;
  }
  const url = path;
  path = request.path;
  let hold = probe.hold[path];
  const drop = probe.drop[path];
  const replacement = probe.replace[path];
  delete probe.replace[path];
  if (drop) delete probe.drop[path];
  const response = await realFetch(url, options);
  if (ends && response.ok) {
    request.job = (await response.clone().json()).job_id;
  }
  // Browser.request waits on status and reads the job ID immediately.
  request.status = response.status;
  if (hold === 'releaseStatus' && (await response.clone().json()).state !== 'done') {
    hold = null;
  }
  if (hold) {
    delete probe.hold[path];
    await new Promise(resolve => { probe[hold] = resolve; });
  }
  request.released = true;
  if (drop) throw new TypeError('Synthetic lost reply');
  if (replacement) return new Response(replacement.body, {status: replacement.status});
  return response;
};
"""


class Browser:
    def __init__(self, ws):
        self.ws = ws
        self.id = 0

    def cdp(self, method, **params):
        self.id += 1
        self.ws.send(json.dumps(dict(id=self.id, method=method, params=params)))
        while (message := json.loads(self.ws.recv(timeout=15))).get("id") != self.id:
            pass
        if "error" in message:
            raise AssertionError(f"{method}: {message['error']}")
        return message["result"]

    def js(self, expression):
        result = self.cdp("Runtime.evaluate", expression=expression,
                          returnByValue=True, userGesture=True)
        if "exceptionDetails" in result:
            raise AssertionError(f"Failed browser expression: {expression}")
        return result["result"].get("value")

    def navigate(self, base):
        previous_document = self.js("performance.timeOrigin")
        self.cdp("Page.navigate", url=base)
        self.until(f"performance.timeOrigin !== {previous_document} && "
                   "document.readyState === 'complete' && !!document.querySelector('#file')",
                   "new upload page document")

    def until(self, condition, description, **kwargs):
        return wait_for(lambda: self.js(condition), description, **kwargs)

    def file(self, file):
        root = self.cdp("DOM.getDocument")["root"]["nodeId"]
        node = self.cdp("DOM.querySelector", nodeId=root, selector="#file")["nodeId"]
        self.cdp("DOM.setFileInputFiles", files=[str(file)], nodeId=node)

    def fields(self, name, sex, age):
        values = json.dumps(dict(name=name, sex=sex, age=age))
        self.js(f"""for (const [id, value] of Object.entries({values})) {{
            const el = document.getElementById(id);
            el.value = value;
            el.dispatchEvent(new Event('input', {{bubbles: true}}));
            el.dispatchEvent(new Event('change', {{bubbles: true}}));
        }}""")

    def enter(self, selector):
        self.js(f"document.querySelector({json.dumps(selector)}).focus()")
        for type_ in ("keyDown", "keyUp"):
            self.cdp("Input.dispatchKeyEvent", type=type_, key="Enter", code="Enter",
                     windowsVirtualKeyCode=13, nativeVirtualKeyCode=13,
                     **({"text": "\r", "unmodifiedText": "\r"} if type_ == "keyDown" else {}))

    def request(self, path, status, *, count=1):
        where = f"probe.requests.filter(r => r.path === {json.dumps(path)} && r.status === {status})"
        return self.until(f"{where}.length >= {count} && {where}[{count - 1}]",
                          f"{path} reply {status}")

    def confirm_clean(self, accept, *, required=True):
        self.js("setTimeout(() => document.querySelector('#clean-btn').click(), 0)")
        try:
            while (message := json.loads(self.ws.recv(timeout=4))).get("method") != "Page.javascriptDialogOpening":
                pass
        except TimeoutError as exc:
            if required:
                raise AssertionError("Cleanup did not ask for confirmation") from exc
            return
        self.cdp("Page.handleJavaScriptDialog", accept=accept)
        prompt = message["params"]["message"].lower()
        assert "all" in prompt and "job" in prompt and "selection" in prompt, prompt

    def done(self, job):
        self.until(f"""!document.querySelector('#ready').hidden &&
                       document.querySelector('#selection').textContent.includes({json.dumps(job)}) &&
                       document.querySelector('#upload-label').textContent.includes({json.dumps(job)})""",
                   "completed job matching verified selection")

    def draft(self):
        return self.js("['name', 'sex', 'age'].map(id => document.getElementById(id).value)")

    def assert_cleared(self):
        assert self.js("document.querySelector('#selection').textContent.includes('cleared')"), \
            "selection must show the durable clear"
        assert self.js("document.querySelector('#ready').hidden"), "ready link must be hidden"


@contextmanager
def chromium(binary, version, root):
    profile = root / "profile"
    with (root / "browser.log").open("w") as log:
        proc = subprocess.Popen(
            [binary, "--headless=new", "--no-sandbox", "--disable-dev-shm-usage",
             "--disable-background-networking", "--no-proxy-server", "--no-first-run",
             "--remote-debugging-port=0", f"--user-data-dir={profile}", "about:blank"],
            stdout=log, stderr=log)
        try:
            def port_file():
                if proc.poll() is not None:
                    raise AssertionError(f"Browser exited ({proc.returncode})")
                path = profile / "DevToolsActivePort"
                return path.read_text().splitlines() if path.exists() else None

            port = wait_for(port_file, "Chromium DevTools port")[0]
            with service_client.client(f"http://127.0.0.1:{port}") as http:
                actual = http.get("/json/version").raise_for_status().json()["Browser"]
                if actual != version:
                    raise AssertionError(f"Expected browser {version}, got {actual}")
                tabs = http.get("/json/list").raise_for_status().json()
            tab, = [t for t in tabs if t["type"] == "page"]
            with connect(tab["webSocketDebuggerUrl"], proxy=None) as ws:
                browser = Browser(ws)
                browser.cdp("Page.enable")
                browser.cdp("Page.addScriptToEvaluateOnNewDocument", source=PROBE)
                yield browser
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait(timeout=5)


@contextmanager
def backend(root):
    ref = root / "ref"
    ref.mkdir()
    _build_reference(ref / "GRCh37_chr.fa", chr1_length=GRCH37_CHR1_LENGTH)
    _build_dbsnp(ref / "dbsnp_GRCh37_chr.vcf", CATALOG_VCF)
    # Real upload, annotation, publication, and MCP. Omit optional enrichment.
    with patch.object(config, "SCRIPT_DIR", root), patch.object(webapp, "UPLOADS", root / "uploads"), \
            patch.object(webapp._Upload, "enrich", return_value=""), \
            socket.socket(socket.AF_INET, socket.SOCK_STREAM) as listener:
        listener.bind(("127.0.0.1", 0))
        url = f"http://127.0.0.1:{listener.getsockname()[1]}"
        server = uvicorn.Server(uvicorn.Config(webapp.app, log_level="error", ws="none"))
        worker = threading.Thread(target=server.run, kwargs={"sockets": [listener]}, daemon=True)
        worker.start()
        try:
            wait_for(lambda: server.started, "loopback API startup")
            with service_client.client(url) as http:
                assert http.get("/health").raise_for_status().json()["dbsnp_ready"]
                yield url, http
        finally:
            server.should_exit = True
            worker.join(timeout=20)
            assert not worker.is_alive(), "Loopback API did not stop"


def summary(http, expected_subject, gt):
    mcp = service_client.Session(http)
    result = mcp.call("genome_summary", GenomeSummaryOut)
    subject = result.subject
    assert ((subject.name, subject.sex, subject.age) if subject else None) == expected_subject
    calls = mcp.call("query_variant", VariantsOut, chrom="3", pos=5)
    assert [row.gt for row in calls.variants] == [gt]


def current(http):
    return http.get("/current").raise_for_status().json()


def first_upload(browser, http, root, *, check_pending=False):
    a = root / "a.vcf"
    a.write_text(UPLOAD_VCF)
    browser.file(a)
    browser.fields("Synthetic Alpha", "female", "36")
    if check_pending:
        browser.js("probe.hold['/upload'] = 'releaseUpload'")
    browser.enter("#name")
    request = browser.request("/upload", 202)
    job = request["job"]
    assert request["fields"] == ["age", "name", "sex"]
    if check_pending:
        browser.until("!!probe.releaseUpload", "held upload response")
        assert browser.js("document.querySelector('.transfer .progress-text').textContent").endswith("checking the file…")
        # Editing back to the same value still marks the field as newly entered.
        browser.js("""
            const name = document.querySelector('#name');
            name.value = 'Synthetic Edit';
            name.dispatchEvent(new Event('input'));
            name.value = 'Synthetic Alpha';
            name.dispatchEvent(new Event('input'));
            document.querySelector('#submit-btn').click();
            document.querySelector('#upload-form').dispatchEvent(new SubmitEvent('submit'));
            probe.releaseUpload();
        """)
        browser.until("!document.querySelector('#submit-btn').disabled", "completed first upload")
        assert browser.js("probe.requests.filter(r => r.path === '/upload').length") == 1
        assert browser.js("document.querySelector('#name').value") == "Synthetic Alpha"
        assert browser.draft() == ["Synthetic Alpha", "", ""]
    browser.done(job)
    assert current(http)["active_job_id"] == job
    summary(http, ("Synthetic Alpha", "female", "36"), "0/1")
    return job


def second_upload(browser, http, root):
    b = root / "b.vcf"
    b.write_text(UPLOAD_VCF.replace("0/1:30:99", "1/1:30:99"))
    browser.file(b)
    browser.js("document.querySelector('#submit-btn').click()")
    request = browser.request("/upload", 202, count=2)
    job = request["job"]
    browser.done(job)
    assert current(http)["active_job_id"] == job
    summary(http, None, "1/1")
    assert request["fields"] == [], "File B unexpectedly inherited multipart fields"
    return job


CLEARED = {"job_id": None, "active_job_id": None, "selection_state": "cleared"}


def partial_clean(browser, http, root, job, *, require_confirmation):
    directory = root / "uploads" / job
    directory.chmod(0o500)
    try:
        browser.confirm_clean(True, required=require_confirmation)
        browser.request("/clean", 503)
        assert current(http) == CLEARED
        assert (directory / "result.sqlite").is_file(), "Removal did not leave the target files"
        browser.until("document.querySelector('#selection').textContent.includes('cleared')",
                      "selection reconciled after partial deletion", timeout=4)
        browser.assert_cleared()
    finally:
        directory.chmod(0o700)


def rejection_and_retry(browser, root):
    empty = root / "empty.vcf"
    empty.touch()
    browser.file(empty)
    browser.enter("#name")
    browser.request("/upload", 400)
    browser.until("!document.querySelector('#submit-btn').disabled", "empty file rejection")

    candidate = root / "retry.vcf"
    candidate.write_text(UPLOAD_VCF)
    browser.file(candidate)
    browser.fields("Synthetic Retry", "other", "200")
    before = browser.js("probe.requests.filter(r => r.path === '/upload').length")
    browser.enter("#age")
    assert browser.js("probe.requests.filter(r => r.path === '/upload').length") == before

    # Numerically in range in the browser, but the API requires decimal digits.
    browser.js("document.querySelector('#age').value = '1e2'")
    browser.enter("#age")
    browser.request("/upload", 400, count=2)
    browser.until("!document.querySelector('#submit-btn').disabled", "invalid value rejection")
    assert browser.draft() == ["Synthetic Retry", "other", "1e2"]
    browser.js("document.querySelector('#age').value = '0'")


@contextmanager
def pause_worker():
    started = threading.Event()
    release = threading.Event()
    run_job = webapp.run_job

    def delayed(job, path):
        started.set()
        if not release.wait(25):
            raise AssertionError("Timed out waiting to release the synthetic worker")
        run_job(job, path)

    with patch.object(webapp, "run_job", delayed):
        try:
            yield started, release
        finally:
            release.set()


def cleanup_with_late_responses(browser, url, http, root):
    browser.navigate(url)
    assert browser.js("document.querySelector('#name').matches(':disabled')")
    browser.enter("#submit-btn")
    assert browser.js("probe.requests.every(r => r.path !== '/upload')")
    rejection_and_retry(browser, root)

    # The next attempt really succeeds. Before the accepted response arrives,
    # select a different file and re-enter a draft for it.
    with pause_worker() as (started, release):
        browser.js("probe.hold['/upload'] = 'releaseUpload'")
        browser.enter("#name")
        job = browser.request("/upload", 202)["job"]
        browser.until("!!probe.releaseUpload", "held accepted retry")
        assert started.wait(5)
        next_file = root / "next.vcf"
        next_file.write_text(UPLOAD_VCF.replace("0/1:30:99", "1/1:30:99"))
        browser.file(next_file)
        assert browser.draft() == ["", "", ""]
        browser.fields("Synthetic Next", "male", "55")
        browser.js("probe.releaseUpload()")
        browser.request(f"/status/{job}", 200)
        browser.until("!document.querySelector('#clean-btn').disabled", "cleanup button enabled")
        browser.confirm_clean(True)
        browser.request("/clean", 409)
        browser.until("document.querySelector('#operation-message').textContent.includes('running')",
                      "busy refusal")
        assert current(http)["job_id"] == job
        assert browser.js("document.querySelector('#ready').hidden")

        # Next poll must fetch the completed result but wait before delivering it.
        status_path = f"/status/{job}"
        browser.js(f"probe.hold[{json.dumps(status_path)}] = 'releaseStatus'")
        release.set()
        browser.until("!!probe.releaseStatus", "held terminal poll")
        assert http.get(status_path).raise_for_status().json()["state"] == "done"
        summary(http, ("Synthetic Retry", "other", "0"), "0/1")
        assert browser.draft() == ["Synthetic Next", "male", "55"]

        # A lost cleanup reply followed by a failed state refresh must hide the
        # old job even when its real, already received terminal poll arrives.
        browser.js("probe.drop['/clean'] = probe.drop['/current'] = true")
        browser.confirm_clean(True)
        browser.request("/clean", 200)
        browser.until("document.querySelector('#selection').textContent.includes('Could not verify')",
                      "unknown state after lost cleanup and refresh replies")
        assert current(http) == CLEARED
        browser.js("probe.releaseStatus()")
        browser.until(f"probe.requests.filter(r => r.path === {json.dumps(status_path)}).at(-1).released",
                      "late response delivered")
        assert browser.js("document.querySelector('#ready').hidden && "
                          "document.querySelector('#result').hidden")
        assert browser.js("document.querySelector('#selection').textContent.includes('Could not verify')")
        assert browser.draft() == ["Synthetic Next", "male", "55"]

    # The page asks again after a lost reply and gets the same job. It
    # follows that job and consumes its submitted draft.
    browser.js("probe.drop['/upload'] = true")
    browser.enter("#name")
    last = browser.request("/upload", 202, count=2)["job"]
    browser.done(last)
    assert current(http)["active_job_id"] == last
    summary(http, ("Synthetic Next", "male", "55"), "1/1")
    assert browser.js("probe.requests.filter(r => r.path === '/upload').length") == 4
    assert browser.draft() == ["", "", ""]

    # Include the success path and verify the server's state after reload.
    browser.confirm_clean(True)
    browser.request("/clean", 200, count=2)
    browser.until("document.querySelector('#operation-message').textContent.includes('jobs cleared')",
                  "successful cleanup")
    browser.assert_cleared()
    browser.navigate(url)
    browser.until("document.querySelector('#selection').textContent.includes('cleared')",
                  "selection on reload")
    browser.assert_cleared()
    assert current(http) == CLEARED
    print("PASS validation, same-file retry, newer draft, busy refusal, lost replies and late poll")


def ambiguous_responses(browser, url, http, root):
    fixture = root / "reply.vcf"
    fixture.write_text(UPLOAD_VCF)
    previous = None
    for response_status, response_body in ((202, ""), (503, "<html>Upstream failure</html>")):
        browser.navigate(url)
        if previous:
            browser.done(previous)
        browser.file(fixture)
        browser.fields("Synthetic Reply", "other", "20")
        browser.js("probe.replace['/upload'] = " + json.dumps(
            {"status": response_status, "body": response_body}))
        browser.enter("#name")
        job = browser.request("/upload", 202)["job"]
        browser.done(job)
        assert current(http)["active_job_id"] == job
        previous = job
        assert browser.draft() == ["", "", ""]
        assert browser.js("probe.requests.filter(r => r.path === '/upload').length") == 1
        assert browser.js("document.querySelector('#operation-message').textContent.includes('Upload accepted')")

    browser.navigate(url)
    browser.done(previous)
    browser.file(fixture)
    browser.fields("Synthetic Refusal", "male", "21")
    with webapp.admission.hold(webapp.UPLOADS, "upload"):
        browser.enter("#name")
        browser.request("/upload", 409)
        browser.until("!document.querySelector('#submit-btn').disabled", "busy refusal")
        assert browser.draft() == ["Synthetic Refusal", "male", "21"]
    with patch.object(webapp.admission, "probe", return_value=(0, 0, 4096)):
        browser.enter("#name")
        browser.request("/upload", 507)
        browser.until("!document.querySelector('#submit-btn').disabled", "retention refusal")
        assert browser.draft() == ["Synthetic Refusal", "male", "21"]
        assert browser.js("document.querySelector('#operation-message').textContent.includes('backups')")
        assert current(http)["active_job_id"] == previous
    with patch.object(webapp, "_save_upload", side_effect=PermissionError):
        browser.enter("#name")
        browser.request("/upload", 503)
        browser.until("!document.querySelector('#submit-btn').disabled", "definitive 503 refusal")
        assert browser.draft() == ["Synthetic Refusal", "male", "21"]
    browser.enter("#name")
    retry = browser.request("/upload", 202)["job"]
    browser.done(retry)
    summary(http, ("Synthetic Refusal", "male", "21"), "0/1")
    print("PASS malformed acceptance, opaque gateway error, definitive 503 and retry")


def dropped_connection(browser, http, root):
    """The line drops in the middle of a file of several parts. The upload goes on."""
    fixture = root / "large.vcf"
    # Long rows that the PASS filter removes make the file large without more variants.
    start = UPLOAD_VCF.index("chr1\t10\t")
    filler = f"chr1\t10\t.\tG\tA\t55\tLowQual\tS={'x' * 1_000_000}\tGT:DP:GQ\t1/1:25:90\n"
    fixture.write_text(UPLOAD_VCF[:start] + filler * 20 + UPLOAD_VCF[start:])
    browser.cdp("Network.enable")

    def network(offline):
        browser.cdp("Network.emulateNetworkConditions", offline=offline, latency=0,
                    downloadThroughput=-1, uploadThroughput=6_000_000)

    network(False)
    browser.file(fixture)
    browser.enter("#name")
    browser.until("document.querySelector('.transfer progress')?.value > 9e6", "second part under way")
    network(True)
    browser.until("document.querySelector('#message').textContent.includes('Connection lost')", "noticed loss")
    assert browser.js("document.querySelector('.transfer progress').value") >= 8 * 1024 * 1024
    network(False)
    job = browser.request("/upload", 202, count=browser.js(
        "probe.requests.filter(r => r.path === '/upload' && r.status === 202).length + 1"))["job"]
    browser.cdp("Network.disable")
    browser.done(job)
    assert (root / "uploads" / job / "input.vcf").read_bytes() == fixture.read_bytes()
    print("PASS a dropped connection costs one part of the upload")


def cleanup_without_receipt(browser, http, root):
    fixture = root / "draft.vcf"
    fixture.write_text(UPLOAD_VCF)
    browser.file(fixture)
    browser.fields("Synthetic Draft", "other", "24")
    invalid_receipts = ["<html>Gateway page</html>", '{"ok": true, "removed": "0"}']
    for count, body in enumerate(invalid_receipts, start=1):
        browser.js("probe.replace['/clean'] = " + json.dumps({"status": 200, "body": body}))
        browser.confirm_clean(True)
        browser.request("/clean", 200, count=count)
        browser.until("!document.querySelector('#clean-btn').disabled", "cleanup reconciliation")
        assert current(http) == CLEARED
        browser.assert_cleared()
        assert browser.js("document.querySelector('#operation-message').textContent.includes('Could not confirm')"), \
            "An HTTP 200 without a valid receipt must not claim cleanup success"
        assert browser.js("document.querySelector('#file').files.length") == 1
        assert browser.draft() == ["Synthetic Draft", "other", "24"]

    browser.confirm_clean(True)
    browser.request("/clean", 200, count=3)
    browser.until("!document.querySelector('#clean-btn').disabled", "cleanup with valid receipt")
    assert browser.js("document.querySelector('#operation-message').textContent.includes('jobs cleared')")
    assert browser.js("document.querySelector('#file').files.length") == 0
    assert browser.draft() == ["", "", ""]
    print("PASS invalid cleanup receipts preserve the draft and a valid receipt clears it")


def removed_job_stops_polling(browser, http, root):
    fixture = root / "removed.vcf"
    fixture.write_text(UPLOAD_VCF)
    browser.file(fixture)
    next_upload = browser.js("probe.requests.filter(r => r.path === '/upload' && r.status === 202).length") + 1
    browser.js("probe.hold['/upload'] = 'releaseUpload'")
    browser.enter("#submit-btn")
    job = browser.request("/upload", 202, count=next_upload)["job"]
    browser.until("!!probe.releaseUpload", "held accepted upload")
    status_path = f"/status/{job}"
    wait_for(lambda: http.get(status_path).raise_for_status().json()["state"] == "done",
             "upload finished on server")
    # Another operator clears the completed job before this tab starts polling.
    assert http.post("/clean").raise_for_status().json() == {"ok": True, "removed": 1}
    assert current(http) == CLEARED
    assert http.get(status_path).status_code == 404
    browser.js(f"probe.drop[{json.dumps(status_path)}] = true; probe.releaseUpload()")
    browser.until("document.querySelector('#message').textContent.includes('Retrying')",
                  "retry after lost status reply")
    assert browser.js("document.querySelector('#submit-btn').disabled")
    browser.request(status_path, 404, count=2)
    browser.until("!document.querySelector('#submit-btn').disabled", "submission re-enabled after known 404",
                  timeout=4)
    browser.assert_cleared()
    assert browser.js("document.querySelector('#message').textContent.includes('no longer available')")
    assert browser.js("document.querySelector('#downloads').children.length") == 0
    print("PASS transient status loss retries, confirmed disappearance stops polling")


def optional_outcomes(browser, url, http, root):
    fixture = root / "optional.vcf"
    fixture.write_text(UPLOAD_VCF)
    labels = {"done": "Done", "failed": "Failed", "skipped": "Skipped", "timeout": "Timed out"}
    targets = {"allele_freq": "Allele frequencies", "genome_summary": "Genome summary"}
    run = webapp._run_step

    def step(job, phase, *args):
        if phase not in targets:
            return run(job, phase, *args)
        webapp._enter_phase(job, phase)
        outcome = outcomes[phase]
        if outcome == "timeout":
            raise subprocess.TimeoutExpired(["private-CANARY"], 1)
        if outcome == "exception":
            raise RuntimeError("private-CANARY")
        return {"done": 0, "failed": 1, "skipped": 2}[outcome]

    def enrich(worker, count):
        for phase in webapp.Phase:
            if phase in targets:
                worker.step(phase, "synthetic.py")
            elif phase in ("catalogs", "prs_precompute", "pmids"):
                webapp._finish_phase(worker.job_id, phase, "skipped")
        return ""

    for freq, stats in (("failed", "timeout"), ("timeout", "skipped"), ("skipped", "exception"),
                        ("exception", "done"), ("done", "failed"), ("done", "done")):
        outcomes = {"allele_freq": freq, "genome_summary": stats}
        previous = current(http)["job_id"]
        browser.navigate(url)
        if previous:
            browser.done(previous)
        browser.until("!document.querySelector('#submit-btn').disabled", "ready for upload")
        browser.file(fixture)
        with patch.object(webapp._Upload, "enrich", enrich), patch.object(webapp, "_run_step", step):
            browser.js("document.querySelector('#submit-btn').click()")
            request = browser.until("probe.requests.find(r => r.path === '/upload' && r.released)",
                                    "accepted optional upload")
            assert request["status"] == 202, request
            job = request["job"]
            browser.done(job)
            webapp._executor.submit(lambda: None).result(timeout=10)
        for restarted in (False, True):
            if restarted:
                with webapp._jobs_lock:
                    webapp._jobs.clear()
                browser.navigate(url)
                browser.done(job)
            rows = browser.js("""[...document.querySelectorAll('#stepper .step')].map(row =>
                [row.dataset.phase, row.querySelector('.label').textContent,
                 row.querySelector('.outcome').textContent, row.querySelector('.elapsed').textContent])""")
            assert [r[0] for r in rows] == list(webapp.Phase), rows
            for key, name, status, elapsed in rows:
                if key in targets:
                    expected = "failed" if outcomes[key] == "exception" else outcomes[key]
                    assert [name, status] == [targets[key], labels[expected]], rows
                if restarted:
                    assert elapsed == "", rows
            if restarted:
                assert browser.js("document.querySelector('#total-elapsed').textContent") == ""
            assert browser.js("document.querySelector('#optional-note').hidden") == (freq == stats == "done")
            assert browser.js("!document.body.textContent.includes('private-CANARY')")
            paths = browser.js("[...document.querySelectorAll('#downloads a')].map(a => a.pathname)")
            assert paths == [f"/download/{job}/sqlite", f"/download/{job}/vcf"], paths
            assert current(http)["active_job_id"] == job
    with patch.object(webapp, "read_outcomes", return_value={}):
        browser.navigate(url)
        browser.done(job)
        assert browser.js("""[...document.querySelectorAll('#stepper .outcome')].map(e => e.textContent)""") == [
            "Unknown"] * 9
        assert browser.js("document.querySelector('#total-elapsed').textContent") == ""
        assert browser.js("[...document.querySelectorAll('#downloads a')].map(a => a.pathname)") == paths
    print("PASS independent builder failures, exceptions, timeouts, skips, success and unknown on reload")


def run_case(browser, url, http, root, case):
    browser.navigate(url)
    if case == "phases":
        optional_outcomes(browser, url, http, root)
        return
    if case == "opaque-clean":
        cleanup_without_receipt(browser, http, root)
        return
    if case == "removed-poll":
        removed_job_stops_polling(browser, http, root)
        return
    if case == "dropped":
        dropped_connection(browser, http, root)
        return
    job = first_upload(browser, http, root, check_pending=case == "all")
    if case in {"identity", "all"}:
        job = second_upload(browser, http, root)
        print("PASS independent subjects and genotypes")
    if case in {"cancel", "all"}:
        before = browser.js("probe.requests.length")
        browser.confirm_clean(False)
        assert browser.js("probe.requests.length") == before
        assert current(http)["active_job_id"] == job
        browser.done(job)
        print("PASS cancel sent zero requests")
    if case in {"partial", "all"}:
        partial_clean(browser, http, root, job, require_confirmation=case == "all")
        print("PASS partial removal leaves files and clears browser readiness")
    if case == "all":
        browser.navigate(url)
        browser.until("document.querySelector('#selection').textContent.includes('cleared')",
                      "still cleared after reload")
        browser.assert_cleared()
        browser.confirm_clean(True)
        browser.request("/clean", 200)
        assert not any(path.is_dir() for path in (root / "uploads").iterdir())
        print("PASS cleanup retry after reload removed the retained files")
        cleanup_with_late_responses(browser, url, http, root)
        cleanup_without_receipt(browser, http, root)
        removed_job_stops_polling(browser, http, root)
        ambiguous_responses(browser, url, http, root)
        dropped_connection(browser, http, root)
        optional_outcomes(browser, url, http, root)


def main():
    if not __debug__:
        raise SystemExit("Browser assertions require unoptimized Python")
    logging.disable(logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", required=True, help="Absolute path to the Chromium executable")
    parser.add_argument("--browser-version", required=True, help="Exact DevTools Browser version, e.g. Chrome/159.0.8154.113")
    parser.add_argument("--case", default="all",
                        choices=["all", "identity", "cancel", "partial", "opaque-clean", "removed-poll", "phases", "dropped"])
    args = parser.parse_args()
    browser = str(Path(args.browser).absolute())
    if os.geteuid() == 0 or {name for _, name in socket.if_nameindex()} != {"lo"}:
        parser.error("Use an unprivileged user in a loopback-only network namespace")
    with tempfile.TemporaryDirectory(prefix="genoscope-browser-") as directory:
        root = Path(directory)
        env = {key: os.environ[key] for key in ("PATH", "PYTHONPATH", "LD_LIBRARY_PATH",
               "GENOSCOPE_USAGE_LOG", "PYTHONHASHSEED", "LC_ALL") if key in os.environ}
        env.update(HOME=str(root), GENOSCOPE_REQUIRE_AUTH="0", GENOSCOPE_USAGE_LOG="off")
        with patch.dict(os.environ, env, clear=True), backend(root) as (url, http), \
                chromium(browser, args.browser_version, root) as driver:
            print(f"Browser {args.browser_version}")
            run_case(driver, url, http, root, args.case)


if __name__ == "__main__":
    main()
