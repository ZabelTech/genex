"""Build and probe git HEAD. Run python -m tests.check_image with a Docker daemon.

Build from a tracked archive so local secrets and uploads cannot enter the
context. Run every container with only loopback, including the volume seeder.
No test code or credentials are added to the image.
"""
from __future__ import annotations

import hashlib
import io
import os
import subprocess
import tarfile
import tempfile
import uuid
from contextlib import ExitStack
from pathlib import Path

from tests.service_client import auth_environment, signing_key

ROOT = Path(__file__).resolve().parents[1]
BASE = "http://127.0.0.1:8080"


def docker(*args, timeout=120, **kwargs):
    return subprocess.run(["docker", *args], check=True, timeout=timeout, **kwargs)


def scenario(image, commit, scripts, *, interrupted):
    with ExitStack() as cleanup:
        volume = docker("volume", "create", stdout=subprocess.PIPE).stdout.decode().strip()
        cleanup.callback(docker, "volume", "rm", volume)
        common = ("--network=none", "--volume", volume + ":/data", "-e", "PYTHONPATH=/data")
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


def main():
    commit = git("rev-parse", "HEAD").decode().strip()
    scripts = git("archive", commit, "tests/__init__.py", "tests/test_e2e_ingest.py",
                  "tests/service_client.py", "tests/image_service.py")
    print(f"Candidate {commit}, probe archive sha256={hashlib.sha256(scripts).hexdigest()}",
          flush=True)
    tag = "genoscope-check-" + uuid.uuid4().hex
    build(tag, commit)
    try:
        scenario(tag, commit, scripts, interrupted=True)
        scenario(tag, commit, scripts, interrupted=False)
    finally:
        docker("image", "rm", tag)


if __name__ == "__main__":
    main()
