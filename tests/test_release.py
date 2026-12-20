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
            match = re.fullmatch(r"(github[.\w]+) (==|!=) ('[^']+'|github.repository)", term)
            if not match:
                raise AssertionError(f"review changed release condition: {term}")
            key, operator, value = match.groups()
            value = value.strip("'") if value.startswith("'") else context[value]
            terms.append((context[key] == value) == (operator == "=="))
        groups.append(all(terms))
    return any(groups)


TESTED_SHA = "${{ github.event.workflow_run.head_sha }}"


def rehearse_deploy(sha, tip, *, lookup_status=0, name="tests", branch="main",
                    event="push", conclusion="success", repository="org/repo",
                    path=".github/workflows/tests.yml", attempt="1"):
    deploy = workflow("deploy")
    trigger = deploy["on"]["workflow_run"]
    job = deploy["jobs"]["deploy"]
    context = {"github.repository": "org/repo",
               "github.event.workflow_run.head_repository.full_name": repository,
               "github.event.workflow_run.path": path,
               "github.event.workflow_run.event": event,
               "github.event.workflow_run.conclusion": conclusion}
    if (name not in trigger["workflows"] or branch not in trigger["branches"]
            or not matches(job["if"], context)):
        return None

    # Execute the final step without inherited credentials or external commands.
    # Only flyctl writes to stdout outside the lookup's command substitution.
    step = job["steps"][-1]
    stub = r'''
    git() {
        [[ "$*" == "ls-remote --exit-code origin refs/heads/main" ]] || return 96
        printf '%s\trefs/heads/main\n' "$TIP"
        return "$LOOKUP_STATUS"
    }
    flyctl() { printf '%s\n' "$*"; }
    '''
    return subprocess.run(
        ["/bin/bash", "--noprofile", "--norc", "-eo", "pipefail", "-c",
         stub + step["run"]],
        env={"PATH": "", "TESTED_SHA": sha, "ATTEMPT": attempt, "TIP": tip, "LOOKUP_STATUS": str(lookup_status)},
        capture_output=True, text=True, check=False,
    )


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

    def test_deploy_trigger_and_checkout(self):
        deploy = workflow("deploy")
        self.assertEqual(list(deploy["on"]), ["workflow_run"])
        trigger = deploy["on"]["workflow_run"]
        self.assertEqual(trigger, {"workflows": [workflow("tests")["name"]],
                                   "branches": ["main"], "types": ["completed"]})
        self.assertEqual(deploy["permissions"], {"contents": "read"})
        self.assertEqual(list(deploy["jobs"]), ["deploy"])
        checkout, release = deploy["jobs"]["deploy"]["steps"]
        self.assertTrue(checkout["uses"].startswith("actions/checkout@"))
        self.assertEqual(checkout["with"]["ref"], TESTED_SHA)
        self.assertEqual(release["env"], {"TESTED_SHA": TESTED_SHA,
                                         "ATTEMPT": "${{ github.event.workflow_run.run_attempt }}"})
        for forbidden in ("secrets.", "flyctl", "docker ", "download-artifact", "id-token"):
            self.assertNotIn(forbidden, str(deploy))
        self.assertEqual(release["shell"], "bash")

    def test_a_rerun_cannot_cancel_running_or_displace_pending_releases(self):
        deploy = workflow("deploy")
        self.assertNotIn("concurrency", deploy)
        self.assertEqual(deploy["jobs"]["deploy"]["concurrency"],
                         {"group": "deploy-fly", "queue": "max"})

    def test_only_successful_main_pushes_enter_the_deploy_step(self):
        sha = "0123456789" * 4
        for change in (
            {"name": workflow("candidate")["name"]},
            {"event": "schedule"},
            {"repository": "fork/repo"},
            {"path": ".github/workflows/namesake.yml"},
            {"event": "pull_request"},
            {"event": "workflow_dispatch"},
            {"branch": "fix"},
            {"conclusion": "failure"},
            {"conclusion": "cancelled"},
            {"conclusion": "skipped"},
        ):
            with self.subTest(**change):
                self.assertIsNone(rehearse_deploy(sha, sha, **change))

    def test_no_promotion_even_for_current_success(self):
        old, current = "a" * 40, "b" * 40
        for order in ((current, old), (old, current)):
            for sha in order:
                result = rehearse_deploy(sha, current)
                self.assertEqual(result.stdout, "")
                if sha == current:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Promotion held", result.stderr)
                else:
                    self.assertEqual(result.returncode, 0)
                    self.assertIn("Skipping superseded", result.stderr)
        for sha, attempt in ((current, "2"), (current, ""), (current[:12], "1")):
            result = rehearse_deploy(sha, current, attempt=attempt)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertIn("Release held", result.stderr)

    def test_unverified_tip_blocks_deployment(self):
        sha = "a" * 40
        # Even a matching SHA cannot be trusted if the lookup exits nonzero.
        for tip, status in ((sha, 37), ("", 0), (sha[:7], 0), (sha + "\n" + sha, 0)):
            with self.subTest(tip=tip, status=status):
                result = rehearse_deploy(sha, tip, lookup_status=status)
                self.assertEqual(result.stdout, "")
                self.assertNotEqual(result.returncode, 0)
