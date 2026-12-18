"""Rehearse release events with the checked-in workflows and a shell stub."""

from pathlib import Path
import re
import subprocess
import unittest

import yaml


def workflow(name):
    path = Path(__file__).resolve().parents[1] / ".github/workflows" / f"{name}.yml"
    # Preserve the Actions 'on' key and read conditions as strings.
    return yaml.load(path.read_text(), Loader=yaml.BaseLoader)


def matches(condition, context):
    """Support just the conjunction of exact matches used by these gates."""
    terms = []
    for term in condition.split(" && "):
        match = re.fullmatch(r"(github[.\w]+) == '([^']+)'", term)
        if not match:
            raise AssertionError(f"review changed release condition: {term}")
        key, value = match.groups()
        terms.append(context[key] == value)
    return all(terms)


class ReleaseTest(unittest.TestCase):
    def test_candidate_is_required_for_a_main_push(self):
        tests = workflow("tests")
        self.assertIn("**", tests["on"]["push"]["branches"])
        jobs = tests["jobs"]
        self.assertNotIn("if", jobs["test"])
        gate = jobs["candidate"]
        self.assertEqual(gate["uses"], "./.github/workflows/candidate.yml")
        self.assertNotIn("needs", gate)
        for event, ref, expected in (("push", "refs/heads/main", True),
                                     ("push", "refs/heads/fix", False),
                                     ("pull_request", "refs/pull/42/merge", False)):
            self.assertEqual(matches(gate["if"], {"github.event_name": event, "github.ref": ref}),
                             expected)
        candidate = workflow("candidate")
        self.assertIn("workflow_call", candidate["on"])
        for name in ("verify", "image"):
            self.assertNotIn("if", candidate["jobs"][name])
        for job in [*jobs.values(), *candidate["jobs"].values()]:
            self.assertNotIn("continue-on-error", job)
            for step in job.get("steps", []):
                self.assertNotIn("continue-on-error", step)

    def test_only_the_successful_push_sha_reaches_flyctl(self):
        deploy = workflow("deploy")
        self.assertEqual(list(deploy["on"]), ["workflow_run"])
        trigger = deploy["on"]["workflow_run"]
        self.assertEqual(trigger, {"workflows": [workflow("tests")["name"]],
                                   "branches": ["main"], "types": ["completed"]})
        job = deploy["jobs"]["deploy"]
        ref = "${{ github.event.workflow_run.head_sha }}"
        self.assertEqual(job["steps"][0]["with"]["ref"], ref)
        setup = job["steps"][1]
        self.assertRegex(setup["uses"], r"\Asuperfly/flyctl-actions/setup-flyctl@[0-9a-f]{40}\Z")
        self.assertRegex(setup["with"]["version"], r"\A[0-9]+\.[0-9]+\.[0-9]+\Z")
        command, = [step["run"] for step in job["steps"] if "run" in step]
        self.assertEqual(command, f"flyctl deploy --remote-only --build-arg GIT_COMMIT_SHA={ref}")

        def rehearse(name, branch, event, conclusion, sha):
            context = {"github.event.workflow_run.event": event,
                       "github.event.workflow_run.conclusion": conclusion}
            if (name not in trigger["workflows"] or branch not in trigger["branches"]
                    or not matches(job["if"], context)):
                return ""
            # Run the actual command with an empty PATH and no inherited credentials.
            stub = 'flyctl() { printf "%s" "$*"; }\n'
            return subprocess.check_output(["/bin/bash", "-ec", stub + command.replace(ref, sha)],
                                           env={"PATH": ""}, text=True)

        nightly = workflow("candidate")["name"]
        push = workflow("tests")["name"]
        sha = "0123456789" * 4
        self.assertEqual(rehearse(nightly, "main", "schedule", "success", "a" * 40), "")
        # Actions propagates failure of a required reusable job to the caller.
        self.assertEqual(rehearse(push, "main", "push", "failure", sha), "")
        self.assertEqual(rehearse(push, "main", "push", "cancelled", sha), "")
        self.assertEqual(rehearse(push, "main", "pull_request", "success", sha), "")
        self.assertEqual(rehearse(push, "fix", "push", "success", sha), "")
        self.assertEqual(rehearse(push, "main", "push", "success", sha),
                         f"deploy --remote-only --build-arg GIT_COMMIT_SHA={sha}")
