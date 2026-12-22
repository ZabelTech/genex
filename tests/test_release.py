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
            ("push", "refs/heads/main", {"verify", "advisories", "image"}),
            ("push", "refs/heads/fix", set()),
            ("pull_request", "refs/pull/42/merge", {"advisories", "image"}),
            ("schedule", "refs/heads/main", {"verify", "advisories", "image", "performance"}),
            ("workflow_dispatch", "refs/heads/main", {"verify", "advisories", "image", "performance"}),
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


class AdvisoryTests(unittest.TestCase):
    """The web framework once stayed on a release with seven published advisories,
    because nothing compared the pins with them."""

    def problems(self, replies):
        from urllib.error import HTTPError
        from tests.check_advisories import problems

        def fetch(name, version):
            reply = replies[name, version]
            if isinstance(reply, int):
                raise HTTPError("https://pypi.example", reply, "", {}, None)
            return reply

        return problems("# comment\nold==1.0\nown==0.1.0\n",
                        "old>=1\nown @ git+https://git.example/own@abc\n", fetch)

    def test_an_advisory_for_a_pinned_version_fails_with_the_repaired_release(self):
        advisory = {"id": "GHSA-1", "fixed_in": ["1.1"], "withdrawn": None}
        self.assertEqual(self.problems({("old", "1.0"): [advisory]}), ["old==1.0: GHSA-1, fixed in 1.1"])
        self.assertEqual(self.problems({("old", "1.0"): [advisory | {"withdrawn": "2026-01-01"}]}), [])
        # A version PyPI does not know was not checked and must not pass silently.
        self.assertEqual(self.problems({("old", "1.0"): 404}), ["old==1.0: PyPI answers 404"])

    def test_advisories_are_checked_daily_and_before_a_merge(self):
        job = workflow("candidate")["jobs"]["advisories"]
        self.assertNotIn("if", job)
        self.assertEqual(job["steps"][-1]["run"], "python -m tests.check_advisories")


def drill_fixture(candidate, git):
    """Invented local custody records for exercising the joins. No provider authority."""
    from tests import check_release as release
    from tests.check_release import sha

    def digest(text):
        return "sha256:" + sha(text.encode())

    layers = [digest(str(i)) for i in range(8)]

    def image(commit):
        return dict(commit=commit, local_id=digest(commit), platform="linux/amd64",
                    manifest=digest(commit+"child"), config=digest(commit+"config"),
                    layers=layers + [digest(commit+"app")])

    retained = image(candidate)
    inputs = sha(git("archive", candidate))
    recipe = git("show", candidate + ":Dockerfile")
    tag = "example.invalid/deps"
    dependency = digest(tag)
    build = dict(commit=candidate, input_sha256=inputs, local_id=retained["local_id"],
                 dependencies=dependency, recipe_sha256=sha(recipe),
                 offline_recipe_sha256=sha(b"FROM " + tag.encode() + b"\nCOPY . ." + recipe.split(b"COPY . .", 1)[1]))
    deps = dict(tag=tag, deps=dict(digest=dependency), layers=layers,
                source_material=dict(digest=dict(sha256=sha(b"base"))))
    probe = dict(version=1, run="trial-1", image=retained, inputs=inputs,
                 settings=sha(git("show", candidate + ":fly.toml")),
                 probes=sha(git("archive", candidate, *release.PROBES)),
                 native=dict.fromkeys(("bcftools", "samtools", "tabix", "gosu"), "1"),
                 packages=dict.fromkeys(release.scored.RUNNER_PACKAGES, "package-v1"),
                 checks=["private-empty", "private-active", "restart", "interrupted", "broken-schema"])
    data = {"image.json": probe, "build.json": build, "deps.json": deps}
    for layout, commit in release.LAYOUTS.items():
        old = image(commit)
        copies = [dict(step="restore" if i == 2 else "forward", seconds=1,
                       image=(old if i == 2 else retained)["local_id"], volume=sha((layout+str(i)).encode()))
                  for i in range(3)]
        data[layout+".json"] = dict(version=1, run="trial-1", candidate=candidate, local_id=retained["local_id"],
                                    probes=sha(git("archive", candidate, *release.PROBES, "tests/rehearse_migration.py")),
                                    previous=old, source=sha(layout.encode()), before=sha(commit.encode()),
                                    after=sha(commit.encode()), copies=copies)
    return data


def synthetic_profile(candidate, case, baseline):
    """Expand BENCH's small synthetic event templates, without doing any performance measurement."""
    from copy import deepcopy
    import hashlib
    from tests import check_prs_scale as scored, check_scale
    from tests.test_scale_gate import example, report_bytes

    events, expected = example()
    conf = expected["configuration"]
    conf.update(revisions=dict(baseline=baseline, candidate=candidate), pairs=5, start="baseline",
                gc_diagnostics=False, cases=[case])
    fixture = expected["fixtures"].pop("smoke")
    shape = fixture["shape"] = scored.workload(case)
    expected["fixtures"][case] = fixture
    for role, revision in conf["revisions"].items():
        fixture["artifacts"][role].update(revision=revision,
            work=scored.oracle.expected(shape["variants"], revision, "e"*64))
    count, n = shape["coverage_intervals"], shape["variants"]
    panels = []
    if case.endswith("-model-mix"):
        previous = None
        for model, _, width in scored.models(n, case):
            if width != previous:
                panels.extend([model, width, 0.75 * width, cohort, 50.0] for cohort in ("EUR", "AFR"))
            previous = width
    templates = {}
    for start in (2, 13):
        label = events[start]["label"]
        trial = {row["event"]: row for row in events[start+1:start+10] if not row["event"].startswith("gc_")}
        trial["initial"].update(variant_rows=n, model_mix_panels=panels,
                                lookup_s=scored.distribution([0.05] * (70 if shape["fragmented"] else 68)))
        trial["refresh"].update(concurrent_lookup_s=scored.distribution([0.1, 0.1]),
                                ready_score_s=scored.distribution([0.18]),
                                first_score_during_poll=True, post_refresh_score_s=0.18,
                                ready_request_ids=[4], warm_request_id=5)
        for event in ("initial", "refresh", "restart"):
            schema = conf["contracts"][label]
            updated = event != "initial"
            trial[event].update(scores=scored.score_truth(n, updated, schema),
                                cache_sha256=scored.cache_truth(n, updated, case),
                                coverage_intervals=count, explicit_origins=count if schema["origins"] else 0)
        templates[label] = trial
    rows = [dict(event="configuration", **conf), dict(event="fixture", case=case, **fixture)]
    samples = dict(baseline=[], candidate=[])
    for repeat in range(1, 6):
        for label in check_scale.trial_order(samples, repeat, "baseline"):
            identity = dict(case=case, repeat=repeat, revision=conf["revisions"][label], label=label)
            rows.append(dict(event="trial_start", **identity))
            trial = deepcopy(templates[label])
            run_id = hashlib.sha256(f"{case}-{repeat}-{label}".encode()).hexdigest()[:32]
            trial["trial_inputs"].update(run_id=run_id, repeat=repeat, revision=conf["revisions"][label])
            trial["resources"].update(run_id=run_id)
            trial["resources"]["verifier"]["work"] = fixture["artifacts"][label]["work"]
            rows.extend(trial.values())
            samples[label].append(trial)
            rows.append(dict(event="trial_end", **identity, exit_code=0))
    rows.append(dict(event="medians", case=case, **scored.summarize(samples)))
    return expected, report_bytes(rows)


class LocalEvidenceTests(unittest.TestCase):
    def setUp(self):
        import tempfile
        from unittest.mock import patch
        from tests import check_release

        self.release = check_release
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.candidate = check_release.scored.oracle.B

        def git(*args):
            if args[0] == "status":
                return b""
            if args[0] == "rev-parse":
                return self.candidate.encode()
            if args[0] == "show" and args[1].endswith("Dockerfile"):
                return b"FROM python\nCOPY . .\n"
            return " ".join(args).encode()

        self.enterContext(patch.object(check_release, "git", side_effect=git))
        self.data = drill_fixture(self.candidate, git)
        self.policy = dict(candidate=self.candidate, local_id=self.data["build.json"]["local_id"],
                           run="trial-1", runner_id="test-runner")
        for name, (case, baseline) in check_release.PROFILES.items():
            self.data[name+".expected.json"] = dict(configuration=dict(
                cases=[case], revisions=dict(candidate=self.candidate, baseline=baseline),
                pairs=5, start="baseline", gc_diagnostics=False, runner=dict(
                    id="test-runner", dependencies=self.data["image.json"]["packages"])))
            self.data[name+".jsonl"] = b"stub"

    def collect(self):
        import json
        pins = []
        for name, value in self.data.items():
            raw = value if isinstance(value, bytes) else json.dumps(value).encode()
            (self.root / name).write_bytes(raw)
            pins.append(f"{self.release.sha(raw)}  {name}\n")
        return "".join(pins).encode()

    def validate(self, pins, **changes):
        return self.release.validate(self.root, pins, **(dict(self.policy, pins_sha256=self.release.sha(pins)) | changes))

    def test_exact_profiles_through_real_report_checker(self):
        for name, (case, baseline) in self.release.PROFILES.items():
            expected, report = synthetic_profile(self.candidate, case, baseline)
            self.data[name+".expected.json"] = expected
            self.data[name+".jsonl"] = report
        pins = self.collect()
        self.assertEqual(self.validate(pins), {})
        self.data["historical-4m.jsonl"] = self.data["historical-4m.jsonl"].replace(
            b'"prs_precompute": "done"', b'"prs_precompute": "skipped"', 1)
        with self.assertRaisesRegex(ValueError, "scored phase"):
            self.validate(self.collect())

    def test_pins_cannot_be_substituted_or_filled_from_report(self):
        pins = self.collect()
        (self.root / "image.json").write_bytes(b"{}")
        with self.assertRaisesRegex(ValueError, "receipt mismatch"):
            self.validate(pins)
        pins = self.collect()
        self.data["image.json"]["settings"] = self.release.sha(b"other")
        with self.assertRaisesRegex(ValueError, "untrusted receipt list"):
            self.validate(self.collect(), pins_sha256=self.release.sha(pins))
        for bad in (pins + pins, pins.split(b"\n", 1)[1]):
            with self.assertRaises(ValueError):
                self.validate(bad)
        changed = self.collect()
        (self.root / "historical-4m.jsonl").unlink()
        with self.assertRaisesRegex(ValueError, "missing or linked"):
            self.validate(changed)

    def test_wrong_joins_fail_even_with_new_byte_hashes(self):
        from copy import deepcopy
        from unittest.mock import patch

        # No invalid join below may reach BENCH, even if a report stub would fail there too.
        self.enterContext(patch.object(self.release.gate, "validate_report",
                                       side_effect=AssertionError("accepted invalid join")))
        original = self.data
        variants = [
            ("image.json", ["run"], "trial-2"), ("image.json", ["settings"], "0"*64),
            ("image.json", ["image", "platform"], "linux/arm64"),
            ("image.json", ["image", "local_id"], "sha256:" + "1"*64),
            ("image.json", ["image", "manifest"], original["image.json"]["image"]["config"]),
            ("image.json", ["checks"], ["restart"]), ("build.json", ["dependencies"], "sha256:"+"2"*64),
            ("deps.json", ["layers", 3], "sha256:"+"3"*64),
            ("pre-registry.json", ["after"], "2"*64), ("registry.json", ["candidate"], "1"*40),
            ("registry.json", ["source"], original["pre-registry.json"]["source"]),
            ("registry.json", ["copies", 1, "volume"], original["registry.json"]["source"]),
            ("registry.json", ["copies", 2, "image"], self.policy["local_id"]),
            ("registry.json", ["previous", "commit"], self.candidate),
            ("registry.json", ["copies"], []),
        ]
        for key, value in (("pairs", 1), ("gc_diagnostics", True), ("start", "candidate"), ("cases", ["smoke"]),
                           ("revisions", dict(candidate="a"*40, baseline="b"*40))):
            variants.append(("historical-4m.expected.json", ["configuration", key], value))
        for name, path, value in variants:
            self.data = deepcopy(original)
            item = self.data[name]
            for part in path[:-1]:
                item = item[part]
            item[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.validate(self.collect())

    def test_no_silent_warning_clearance_or_promotion(self):
        from contextlib import redirect_stdout, redirect_stderr
        from io import StringIO
        from unittest.mock import patch

        pins = self.collect()
        path = self.root / "protected"
        path.write_bytes(pins)
        args = ["--candidate", self.candidate, "--evidence", str(self.root), "--run-id", "trial-1",
                "--runner-id", "test-runner", "--image-id", self.policy["local_id"], "--pins", str(path),
                "--pins-sha256", self.release.sha(pins)]
        for warning in ([], ["upload_s"]):
            observed = StringIO()
            results = [{case: warning} for case, _ in self.release.PROFILES.values()]
            with (patch.object(self.release.gate, "validate_report", side_effect=results) as checker,
                  redirect_stdout(observed), redirect_stderr(StringIO())):
                if warning:
                    with self.assertRaises(SystemExit) as caught:
                        self.release.main(args)
                    self.assertEqual(caught.exception.code, 2)
                    self.assertIn("upload_s", observed.getvalue())
                else:
                    self.release.main(args)
                self.assertIn('"promotion": "held"', observed.getvalue())
                self.assertEqual(checker.call_count, 3)
        for changes in (dict(runner_id="other"), dict(run="trial-0"), dict(candidate="a"*40)):
            with self.assertRaises(ValueError):
                self.validate(pins, **changes)

    def test_supplemental_followup_requires_independent_complete_trials(self):
        import json
        from unittest.mock import patch

        release = self.release
        self.assertEqual(len(release.FILES), 11)
        matrix = release.supplemental_matrix(self.candidate)
        self.assertEqual(len(matrix), 27)
        self.assertEqual(matrix["old-light-gc"], ("light", release.scored.projections.BASE,
                                                  self.candidate, "gc"))
        name = "historical-4m-followup"
        for profile, (case, baseline) in release.PROFILES.items():
            expected, report = synthetic_profile(self.candidate, case, baseline)
            self.data[profile+".expected.json"] = expected
            self.data[profile+".jsonl"] = report
        self.assertEqual(self.validate(self.collect()), {})
        # Keep a single supplement in this unit test, retaining the full report checker.
        self.enterContext(patch.object(release, "supplemental_matrix", return_value={name: matrix[name]}))
        folder = self.root / "supplements"
        folder.mkdir()
        expected = json.dumps(self.data["historical-4m.expected.json"]).encode()
        (folder / (name+".expected.json")).write_bytes(expected)
        original = self.data["historical-4m.jsonl"]
        fresh = original
        for trial in release.trial_ids(original):
            fresh = fresh.replace(trial.encode(), release.sha(trial.encode())[:32].encode())
        first, *_, last = release.trial_ids(fresh)
        argv = ["-m", "tests.check_prs_scale", "--scratch", "/disk", "--cpus", "2,4",
                "--runner-id", "test-runner", "--baseline", release.scored.SAFE,
                "--candidate", self.candidate, "--case", "4m", "--pairs", "5"]
        item = dict(case="4m", baseline=release.scored.SAFE, candidate=self.candidate, phase="followup",
                    argv=argv, prepare_argv=[*argv, "--prepare"], prepare_exit=0, scratch="/disk",
                    runner_id="test-runner", run="trial-1", exit_code=0, gate_status=0,
                    block_id="block-A", attempt_id="attempt-A", pid=42, started_ns=1, finished_ns=2,
                    first_trial=first, last_trial=last, expected_sha256=release.sha(expected),
                    report_sha256=release.sha(fresh))
        path = folder / (name+".jsonl")
        path.write_bytes(fresh)

        def validate(records):
            pins = json.dumps(records).encode()
            return release.validate_supplements(folder, pins, release.sha(pins), self.data, **self.policy)

        self.assertEqual(validate({name: item}), {})
        for bad in ({}, {name: item, "extra": item}):
            with self.assertRaisesRegex(ValueError, "matrix"):
                validate(bad)
        for key, value in (("candidate", release.scored.oracle.R), ("baseline", self.candidate),
                           ("exit_code", 1), ("gate_status", 1), ("runner_id", "other"),
                           ("first_trial", last), ("phase", "gc"), ("run", "trial-2"),
                           ("finished_ns", 1), ("expected_sha256", "0"*64),
                           ("prepare_exit", 1), ("argv", [*argv, "--gc-diagnostics"])):
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate({name: item | {key: value}})
        path.unlink()
        with self.assertRaisesRegex(ValueError, "files mismatch"):
            validate({name: item})
        for raw in (original, original.replace(b": ", b":  "), fresh[:-1], fresh.replace(
                b'"prs_precompute": "done"', b'"prs_precompute": "skipped"', 1)):
            path.write_bytes(raw)
            with self.assertRaises(ValueError):
                validate({name: item})
            with self.assertRaises(ValueError):
                validate({name: dict(item, report_sha256=release.sha(raw))})
        path.write_bytes(fresh)
        self.assertEqual(validate({name: item}), {})
