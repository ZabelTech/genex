"""Exercise the CI and retained Docker image paths without a daemon."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
import subprocess
import unittest
from unittest.mock import call, patch

from tests import check_image

COMMIT = "a" * 40
IMAGE_ID = "sha256:" + "b" * 64
SCRIPTS = b"archived probes"


class ImageCheckTest(unittest.TestCase):
    def setUp(self):
        self.enterContext(redirect_stdout(StringIO()))
        self.git = self.enterContext(patch.object(check_image, "git",
                                                 side_effect=[COMMIT.encode(), SCRIPTS]))
        self.build = self.enterContext(patch.object(check_image, "build"))
        self.docker = self.enterContext(patch.object(check_image, "docker"))
        self.runtime = self.enterContext(patch.object(check_image, "check_runtime"))
        self.scenario = self.enterContext(patch.object(check_image, "scenario"))

    def inspect(self, image_id=IMAGE_ID, environment=("GIT_COMMIT_SHA=" + COMMIT,)):
        self.docker.return_value.stdout = json.dumps([image_id, environment]).encode()

    def assert_probes(self, image):
        self.runtime.assert_called_once_with(image, COMMIT, SCRIPTS)
        self.assertEqual(self.scenario.call_args_list, [
            call(image, COMMIT, SCRIPTS, interrupted=True),
            call(image, COMMIT, SCRIPTS, interrupted=False),
        ])

    def assert_rejected(self, image, message):
        stderr = StringIO()
        with redirect_stderr(stderr), self.assertRaises(SystemExit) as caught:
            check_image.main(["--image-id", image])
        self.assertEqual(caught.exception.code, 2)
        self.assertIn(message, stderr.getvalue())
        self.build.assert_not_called()
        self.runtime.assert_not_called()
        self.scenario.assert_not_called()

    def test_default_builds_probes_and_removes_its_tag(self):
        check_image.main([])

        tag = self.build.call_args.args[0]
        self.assertTrue(tag.startswith("genoscope-check-"))
        self.build.assert_called_once_with(tag, COMMIT)
        self.assert_probes(tag)
        self.docker.assert_called_once_with("image", "rm", tag)

    def test_default_removes_its_tag_on_probe_failure(self):
        self.scenario.side_effect = AssertionError("failed service probe")
        with self.assertRaisesRegex(AssertionError, "failed service probe"):
            check_image.main([])

        self.docker.assert_called_once_with("image", "rm", self.build.call_args.args[0])

    def test_retained_image_runs_the_same_probes_by_id_without_build_or_cleanup(self):
        self.inspect()
        check_image.main(["--image-id", IMAGE_ID])

        self.assert_probes(IMAGE_ID)
        self.build.assert_not_called()
        self.assertEqual(self.docker.call_count, 1)
        self.assertEqual(self.docker.call_args.args[:2], ("image", "inspect"))
        self.assertEqual(self.docker.call_args.args[-1], IMAGE_ID)

    def test_retained_image_survives_probe_failure(self):
        self.inspect()
        self.scenario.side_effect = AssertionError("failed service probe")
        with self.assertRaisesRegex(AssertionError, "failed service probe"):
            check_image.main(["--image-id", IMAGE_ID])

        self.build.assert_not_called()
        self.assertEqual(self.docker.call_count, 1)
        self.assertEqual(self.docker.call_args.args[:2], ("image", "inspect"))

    def test_rejects_references_other_than_full_local_image_ids(self):
        for reference in ("app:latest", IMAGE_ID[:19], "app@" + IMAGE_ID):
            with self.subTest(reference=reference):
                self.git.side_effect = [COMMIT.encode(), SCRIPTS]
                self.assert_rejected(reference, "Use a full local Docker image ID")
        self.docker.assert_not_called()

    def test_rejects_unexpected_inspected_id_even_with_matching_commit(self):
        self.inspect(image_id="sha256:" + "c" * 64)
        self.assert_rejected(IMAGE_ID, "Image ID mismatch")

    def test_rejects_missing_mismatched_or_duplicate_commit(self):
        for environment in (None, ("GIT_COMMIT_SHA=" + "d" * 40,), ("GIT_COMMIT_SHA=" + COMMIT,) * 2):
            with self.subTest(environment=environment):
                self.git.side_effect = [COMMIT.encode(), SCRIPTS]
                self.inspect(environment=environment)
                self.assert_rejected(IMAGE_ID, f"does not report Git HEAD commit {COMMIT}")

    def test_missing_local_id_does_not_fall_back_to_build_or_pull(self):
        self.docker.side_effect = subprocess.CalledProcessError(1, "docker image inspect")
        self.assert_rejected(IMAGE_ID, "Cannot inspect local image")
        self.assertEqual(self.docker.call_count, 1)
