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
    """Evaluate the exact comparisons and groups used by these gates."""
    groups = []
    for group in condition.split(" || "):
        terms = []
        for term in group.removeprefix("(").removesuffix(")").split(" && "):
            match = re.fullmatch(r"(github[.\w]+) (==|!=) '([^']+)'", term)
            if not match:
                raise AssertionError(f"review changed release condition: {term}")
            key, operator, value = match.groups()
            terms.append((context[key] == value) == (operator == "=="))
        groups.append(all(terms))
    return any(groups)


class ReleaseTest(unittest.TestCase):
    def test_candidate_checks_run_on_the_expected_events(self):
        tests = workflow("tests")
        self.assertIn("**", tests["on"]["push"]["branches"])
        self.assertIn("pull_request", tests["on"])
        self.assertNotIn("pull_request_target", tests["on"])
        jobs = tests["jobs"]
        self.assertNotIn("if", jobs["test"])
        gate = jobs["candidate"]
        self.assertEqual(gate["uses"], "./.github/workflows/candidate.yml")
        self.assertNotIn("needs", gate)
        candidate = workflow("candidate")
        for trigger in ("workflow_call", "workflow_dispatch", "schedule"):
            self.assertIn(trigger, candidate["on"])
        for event, ref, expected in (
            ("push", "refs/heads/main", {"verify", "image"}),
            ("push", "refs/heads/fix", set()),
            ("pull_request", "refs/pull/42/merge", {"image"}),
            ("schedule", "refs/heads/main", {"verify", "image", "performance"}),
            ("workflow_dispatch", "refs/heads/main", {"verify", "image", "performance"}),
        ):
            with self.subTest(event=event, ref=ref):
                context = {"github.event_name": event, "github.ref": ref}
                called = event in ("schedule", "workflow_dispatch") or matches(gate["if"], context)
                active_jobs = {name for name, job in candidate["jobs"].items()
                               if called and ("if" not in job or matches(job["if"], context))}
                self.assertEqual(active_jobs, expected)
        for job in [*jobs.values(), *candidate["jobs"].values()]:
            self.assertNotIn("continue-on-error", job)
            for step in job.get("steps", []):
                self.assertNotIn("continue-on-error", step)

    def test_pr_image_checks_use_read_only_permissions_and_report_failure(self):
        tests, candidate = workflow("tests"), workflow("candidate")
        for release_workflow in (tests, candidate):
            self.assertEqual(release_workflow["permissions"], {"contents": "read"})
        gate = tests["jobs"]["candidate"]
        self.assertNotIn("secrets", gate)
        self.assertNotIn("secrets", candidate["on"]["workflow_call"])
        image = candidate["jobs"]["image"]
        self.assertNotIn("permissions", gate)
        self.assertNotIn("permissions", image)
        checkout, *_, probe = image["steps"]
        self.assertTrue(checkout["uses"].startswith("actions/checkout@"))
        self.assertEqual(checkout["with"]["ref"], "${{ github.sha }}")
        self.assertEqual(checkout["with"]["persist-credentials"], "false")
        self.assertNotIn("if", probe)

        # Use the runner's shell flags and the checked-in command with no inherited
        # environment. A broken publication must leave the required image step red.
        stub = '''python() {
            [[ "$*" == "-m tests.check_image" ]] || return 96
            printf "%s" "synthetic publication failed" >&2
            return 37
        }
        '''
        result = subprocess.run(
            ["/bin/bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", stub + probe["run"]],
            env={"PATH": ""}, capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 37, result.stderr)
        self.assertEqual(result.stderr, "synthetic publication failed")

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
