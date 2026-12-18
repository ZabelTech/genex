"""Probe git HEAD with a Docker daemon. Run python -m tests.check_image.

Build from a tracked archive so local secrets and uploads cannot enter the
context, or pass --image-id with the full local Docker ID of a retained build.
Run every container with only loopback, including the volume seeder.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import re
import subprocess
import tarfile
import tempfile
import uuid
from contextlib import ExitStack
from importlib import metadata
from pathlib import Path

from tests.service_client import auth_environment, signing_key

ROOT = Path(__file__).resolve().parents[1]
BASE = "http://127.0.0.1:8080"


def docker(*args, timeout=120, **kwargs):
    return subprocess.run(["docker", *args], check=True, timeout=timeout, **kwargs)


def check_runtime(image, commit, scripts):
    # Import the archived client using only the image's runtime dependencies.
    # This container has no credentials, mounts or access to the network.
    command = ('tar -C /tmp -xf - && PYTHONPATH=/tmp python -c "import tests.service_client" && '
               'exec python -m pip --disable-pip-version-check list --exclude pip --format=json')
    probe = docker("run", "--rm", "-i", "--pull=never", "--network=none", "--user", "appuser",
                   "--entrypoint", "sh", image, "-ec", command, input=scripts,
                   stdout=subprocess.PIPE)
    packages = {dist["name"]: dist["version"] for dist in json.loads(probe.stdout)}
    report = ROOT / "test-results/image-runtime.json"
    report.parent.mkdir(exist_ok=True)
    report.write_text(json.dumps({"commit": commit, "packages": packages}, indent=2,
                                 sort_keys=True) + "\n")

    def normalized(name):
        return re.sub(r"[-_.]+", "-", name).lower()

    host = {normalized(dist.name): dist.version for dist in metadata.distributions()}
    differences = [f"{name}: image {version}, tests {host.get(normalized(name), 'missing')}"
                   for name, version in packages.items() if host.get(normalized(name)) != version]
    if differences:
        raise AssertionError("Runtime package versions differ:\n" + "\n".join(differences))
    print(f"Image and test environment agree on {len(packages)} package versions", flush=True)


def scenario(image, commit, scripts, *, interrupted):
    with ExitStack() as cleanup:
        volume = docker("volume", "create", stdout=subprocess.PIPE).stdout.decode().strip()
        cleanup.callback(docker, "volume", "rm", volume)
        common = ("--pull=never", "--network=none", "--volume", volume + ":/data",
                  "-e", "PYTHONPATH=/data")
        docker("run", "--rm", "-i", *common, "--entrypoint", "sh", image,
               "-ec", "tar -C /data -xf - && python -m tests.image_service seed", input=scripts)

        # Pass keys by environment name only. The schema scenario runs the
        # default CMD. Only the interruption scenario needs two pause points.
        env = {**auth_environment(BASE, signing_key()), "GENOME_DB": ""}
        flags = [arg for key in env for arg in ("--env", key)]
        command = (["uvicorn", "tests.image_service:paused_app", "--factory", "--port", "8080"]
                   if interrupted else [])
        identifier = docker("run", "-d", *common, *flags, image, *command,
                            env={**os.environ, **env}, stdout=subprocess.PIPE).stdout.decode().strip()
        cleanup.callback(docker, "rm", "-f", identifier)

        def probe(step):
            print(f"Image check {step}", flush=True)
            docker("exec", "--user", "appuser", identifier, "python", "-m",
                   "tests.image_service", step, commit, timeout=180)

        try:
            if interrupted:
                probe("publish-a")
                docker("restart", identifier)
                probe("interrupt-b")
                docker("kill", identifier)
                docker("start", identifier)
                probe("resume-b")
            else:
                probe("broken-schema")
        except Exception:
            # Never dump container config (contains the key), logs, cookies or headers.
            docker("inspect", "--format", "state={{.State.Status}} exit={{.State.ExitCode}} "
                   "oom={{.State.OOMKilled}}", identifier)
            raise


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, timeout=60)


def build(tag, commit):
    # A tar stream sent directly to docker build can bypass .dockerignore.
    with tempfile.TemporaryDirectory(dir=ROOT) as context:
        with tarfile.open(fileobj=io.BytesIO(git("archive", commit))) as archive:
            archive.extractall(context, filter="data")
        docker("build", "-t", tag, "--build-arg", "GIT_COMMIT_SHA=" + commit,
               context, timeout=1200)


def verify_image(image_id, commit):
    if not re.fullmatch(r"sha256:[0-9a-f]{64}", image_id):
        raise ValueError("Use a full local Docker image ID (sha256: and 64 lowercase hex digits)")
    try:
        result = docker("image", "inspect", "--format", "[{{json .Id}},{{json .Config.Env}}]",
                        image_id, stdout=subprocess.PIPE)
    except subprocess.CalledProcessError as error:
        raise ValueError(f"Cannot inspect local image {image_id}") from error
    reported_id, environment = json.loads(result.stdout)
    if reported_id != image_id:
        raise ValueError(f"Image ID mismatch: expected {image_id}, got {reported_id}")
    versions = [value for value in (environment or []) if value.startswith("GIT_COMMIT_SHA=")]
    if versions != ["GIT_COMMIT_SHA=" + commit]:
        raise ValueError(f"Image {image_id} does not report Git HEAD commit {commit}")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Run the package and service probes for Git HEAD.")
    parser.add_argument("--image-id", help="reuse an existing full local Docker image ID")
    args = parser.parse_args(argv)
    commit = git("rev-parse", "HEAD").decode().strip()
    scripts = git("archive", commit, "tests/__init__.py", "tests/test_e2e_ingest.py",
                  "tests/service_client.py", "tests/image_service.py")
    print(f"Candidate {commit}, probe archive sha256={hashlib.sha256(scripts).hexdigest()}",
          flush=True)
    with ExitStack() as cleanup:
        if args.image_id is None:
            image = "genoscope-check-" + uuid.uuid4().hex
            build(image, commit)
            cleanup.callback(docker, "image", "rm", image)
        else:
            image = args.image_id
            try:
                verify_image(image, commit)
            except ValueError as error:
                parser.error(str(error))
            print(f"Verified local image {image} for Git HEAD {commit}", flush=True)

        check_runtime(image, commit, scripts)
        scenario(image, commit, scripts, interrupted=True)
        scenario(image, commit, scripts, interrupted=False)


if __name__ == "__main__":
    main()
