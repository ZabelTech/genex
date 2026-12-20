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
            call(image, COMMIT, SCRIPTS, interrupted=True, scratch=None),
            call(image, COMMIT, SCRIPTS, interrupted=False, scratch=None),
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

    def test_receipt_requires_retained_input_and_successful_probes(self):
        import tempfile
        from pathlib import Path

        destination = Path(self.enterContext(tempfile.TemporaryDirectory())) / "image.json"
        args = ["--receipt", str(destination), "--run-id", "trial-1"]
        with self.assertRaises(SystemExit):
            check_image.main(args)
        self.build.assert_not_called()
        self.assertFalse(destination.exists())
        self.git.side_effect = [COMMIT.encode(), SCRIPTS, b"source", b"settings"]
        self.docker.return_value.stdout = b""
        self.docker.side_effect = [
            subprocess.CompletedProcess([], 0, stdout=json.dumps([IMAGE_ID, ["GIT_COMMIT_SHA="+COMMIT]]).encode()),
            subprocess.CompletedProcess([], 0, stdout=b"tabix\t1.2\n"),
        ]
        self.runtime.return_value = {"example": "1"}
        with patch.object(check_image, "image_record", return_value={"local_id": IMAGE_ID}):
            check_image.main(["--image-id", IMAGE_ID, *args])
        self.assert_probes(IMAGE_ID)
        self.build.assert_not_called()
        record = json.loads(destination.read_bytes())
        self.assertEqual(record["native"], {"tabix": "1.2"})
        self.assertEqual(record["image"]["local_id"], IMAGE_ID)
        self.assertEqual(record["run"], "trial-1")
        self.assertEqual(destination.stat().st_mode & 0o777, 0o600)
        with self.assertRaises(FileExistsError):
            check_image.write_receipt(destination, {})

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


class ArchiveTests(unittest.TestCase):
    def archive(self, *, variant=False, duplicate=False, corrupt=False, wrong_layer=False):
        import gzip
        import hashlib
        from io import BytesIO
        import tarfile

        archive = BytesIO()
        with tarfile.open(fileobj=archive, mode="w") as tar:
            def add(name, data):
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, BytesIO(data))

            def blob(kind, value):
                data = value if isinstance(value, bytes) else json.dumps(value).encode()
                digest = hashlib.sha256(data).hexdigest()
                add("blobs/sha256/" + digest, b"x" * len(data) if corrupt and kind.endswith("gzip") else data)
                return dict(mediaType="application/vnd.oci.image." + kind, size=len(data), digest="sha256:" + digest)

            layer = blob("layer.v1.tar+gzip", gzip.compress(b"contents"))
            diff = IMAGE_ID if wrong_layer else "sha256:" + hashlib.sha256(b"contents").hexdigest()
            config = blob("config.v1+json",
                          dict(os="linux", architecture="arm64" if variant else "amd64",
                               config=dict(Env=["GIT_COMMIT_SHA=" + COMMIT]), rootfs=dict(diff_ids=[diff])))
            child = blob("manifest.v1+json", dict(config=config, layers=[layer]))
            child.update(platform=dict(os="linux", architecture="amd64"))
            root = blob("index.v1+json", dict(manifests=[child] * (2 if duplicate else 1)))
            add("index.json", json.dumps(dict(manifests=[root])).encode())
        archive.seek(0)
        return self.enterContext(tarfile.open(fileobj=archive)), root["digest"], child["digest"], config["digest"]

    def test_index_child_config_and_layer_relationships(self):
        archive, local, child, config = self.archive()
        record = check_image.read_oci(archive, local, COMMIT)
        self.assertEqual((record["local_id"], record["manifest"], record["config"]), (local, child, config))
        for substitution in (child, config):
            with self.assertRaises(ValueError):
                check_image.read_oci(archive, substitution, COMMIT)
        with self.assertRaises(ValueError):
            check_image.read_oci(archive, local, "f" * 40)
        for change in ("variant", "duplicate", "corrupt", "wrong_layer"):
            archive, local, *_ = self.archive(**{change: True})
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_image.read_oci(archive, local, COMMIT)

    def test_new_bind_backing_only_and_no_cleanup_after_failed_volume_removal(self):
        import tempfile
        from pathlib import Path

        scratch = Path(self.enterContext(tempfile.TemporaryDirectory()))
        keep = scratch / "preserve"
        keep.touch()
        docker = self.enterContext(patch.object(check_image, "docker"))
        docker.return_value.stdout = b"a"*64 + b"\n"
        name, device = check_image.fresh_volume(scratch)
        self.assertIn(f"device={device}", docker.call_args.args)
        self.assertEqual(device.parent.parent, scratch)
        self.assertEqual(device.stat().st_mode & 0o777, 0o755)
        self.assertEqual(device.parent.stat().st_mode & 0o777, 0o700)
        docker.side_effect = subprocess.CalledProcessError(1, ["docker"])
        with self.assertRaises(subprocess.CalledProcessError):
            check_image.discard_volume(name, device, IMAGE_ID)
        self.assertTrue(device.is_dir())
        docker.side_effect = None
        check_image.discard_volume(name, device, IMAGE_ID)
        self.assertIn("--network=none", docker.call_args.args)
        self.assertIn("--pull=never", docker.call_args.args)
        self.assertEqual(list(scratch.iterdir()), [keep])
