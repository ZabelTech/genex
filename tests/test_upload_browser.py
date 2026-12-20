"""Fast checks of the upload page's form and recovery controls."""
from html.parser import HTMLParser
from pathlib import Path
import unittest


class Controls(HTMLParser):
    def __init__(self):
        super().__init__()
        self.element = {}
        self.feed((Path(__file__).resolve().parents[1] / "templates" / "index.html").read_text())

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        if "id" in attributes:
            self.element[attributes["id"]] = tag, attributes


class UploadPageContract(unittest.TestCase):
    def test_form_supports_native_file_and_demographic_validation(self):
        elements = Controls().element
        self.assertIn("required", elements["file"][1])
        self.assertEqual(elements["submit-btn"][1]["type"], "submit")
        age = elements["age"][1]
        self.assertEqual((age["type"], age["min"], age["max"]), ("number", "0", "120"))

    def test_optional_notice_is_separate_from_private_worker_diagnostics(self):
        elements = Controls().element
        self.assertIn("stepper", elements)
        self.assertEqual(elements["optional-note"][1]["role"], "status")
        self.assertIn("hidden", elements["optional-note"][1])
        self.assertNotIn("log", elements)

    def test_cleanup_outcome_and_selection_have_independent_live_regions(self):
        elements = Controls().element
        self.assertEqual(elements["selection"][1]["role"], "status")
        self.assertEqual(elements["operation-message"][1]["role"], "status")
        self.assertEqual(elements["clean-btn"][1]["type"], "button")
        self.assertIn("hidden", elements["ready"][1])


HANDLER_EXERCISE = r"""
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');

function deferred() {
    let resolve;
    const promise = new Promise(settle => { resolve = settle; });
    return {promise, resolve};
}

class Element {
    constructor(id) {
        this.id = id;
        this.value = '';
        this.files = [];
        this.hidden = id === 'ready';
        this.listeners = new Map();
    }
    addEventListener(event, callback) {
        this.listeners.set(event, callback);
    }
    fire(event) {
        return this.listeners.get(event)?.({preventDefault() {}});
    }
    reportValidity() {
        return true;
    }
}

async function exercise() {
    const elements = new Map();
    function element(id) {
        if (!elements.has(id)) elements.set(id, new Element(id));
        return elements.get(id);
    }
    const form = element('upload-form');
    const file = element('file');
    const name = element('name');
    const subject = [name, element('sex'), element('age')];
    const permission = Object.assign(element('permission'), {type: 'checkbox', checked: false});
    form.querySelectorAll = selector => selector.startsWith('#subject') ? subject : [permission];

    const upload = deferred();
    const status = deferred();
    const job = '1'.repeat(32);
    let server = {selection_state: 'empty', active_job_id: null};
    const requests = [];
    let approved = false;
    const response = (code, data) => ({status: code, ok: code < 400, json: async () => data});
    const script = fs.readFileSync(process.argv[1], 'utf8').match(/<script>([\s\S]*)<\/script>/)[1];
    vm.runInNewContext(script, {
        document: {getElementById: element},
        window: {confirm: () => approved},
        FormData: class {
            fields = {};
            append(key, value) { this.fields[key] = value; }
        },
        fetch: async (path, options) => {
            requests.push({path, options});
            if (path === '/health') return response(200, {});
            if (path === '/current') return response(200, server);
            if (path === '/upload') return upload.promise;
            if (path === '/status/' + job) return status.promise;
            if (path === '/clean') {
                server = {selection_state: 'cleared', active_job_id: null};
                return response(503, {});
            }
            throw new Error('Unexpected request: ' + path);
        },
        setTimeout() {}, clearTimeout() {}, setInterval() {}, clearInterval() {},
    });

    file.files = [{name: 'old.vcf'}];
    file.fire('change');
    name.value = 'Synthetic Old';
    permission.checked = true;
    const pending = form.fire('submit');
    assert.equal(requests.find(request => request.path === '/upload').options.body.fields.name,
                 'Synthetic Old');
    file.files = [{name: 'replacement.vcf'}];
    file.fire('change');
    assert.equal(name.value, '');
    assert.equal(permission.checked, false);
    name.value = 'Synthetic Replacement';
    name.fire('input');
    permission.checked = true;
    permission.fire('change');
    upload.resolve(response(202, {job_id: job}));
    await pending;
    assert.equal(name.value, 'Synthetic Replacement');
    assert.equal(permission.checked, true);
    assert(requests.some(request => request.path === '/status/' + job));

    const before = requests.length;
    await element('clean-btn').fire('click');
    assert.equal(requests.length, before);
    approved = true;
    await element('clean-btn').fire('click');
    assert.equal(element('selection').textContent, 'The MCP genome has been cleared.');
    assert.equal(element('ready').hidden, true);

    status.resolve(response(200, {job_id: job, state: 'done'}));
    await new Promise(resolve => setImmediate(resolve));
    assert.equal(element('selection').textContent, 'The MCP genome has been cleared.');
    assert.equal(element('ready').hidden, true);
    assert.equal(requests.length, before + 2, 'The old poll must not issue another refresh');
}

exercise().catch(error => {
    console.error(error);
    process.exitCode = 1;
});
"""


if __name__ == "__main__":
    import argparse
    import subprocess

    parser = argparse.ArgumentParser(description="Run the fast JS handler exercise with Node.")
    parser.add_argument("--handlers", action="store_true", required=True)
    parser.parse_args()
    template = Path(__file__).resolve().parents[1] / "templates" / "index.html"
    result = subprocess.run(["node", "-e", HANDLER_EXERCISE, str(template)], check=False)
    if result.returncode:
        raise SystemExit(result.returncode)
    print("PASS fast upload draft and stale cleanup handlers")
