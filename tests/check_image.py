"""Probe git HEAD with a Docker daemon. Run python -m tests.check_image.

Build from a tracked archive so local secrets and uploads cannot enter the
context, or pass --image-id with the full local Docker ID of a retained build.
Run every container with only loopback, including the volume seeder.
"""
from __future__ import annotations

import argparse
import gzip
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


def fresh_volume(scratch):
    """Allocate an anonymous synthetic volume, never reuse the supplied directory."""
    options = []
    device = None
    if scratch is not None:
        if not scratch.is_absolute() or not scratch.is_dir() or "," in str(scratch.resolve()):
            raise ValueError("Supply an absolute scratch directory without commas")
        device = Path(tempfile.mkdtemp(dir=scratch.resolve())) / "volume"
        device.mkdir()
        # The private parent stays 0700. appuser must traverse the mounted child.
        device.chmod(0o755)
        options = ["--driver", "local", "--opt", "type=none", "--opt", f"device={device}", "--opt", "o=bind"]
    volume = docker("volume", "create", *options, stdout=subprocess.PIPE).stdout.decode().strip()
    if not re.fullmatch("[0-9a-f]{64}", volume):
        raise ValueError("Expected new anonymous Docker volume")
    return volume, device


def discard_volume(volume, device, image):
    # Only for a fresh temporary copy, after all users have exited. A failed
    # volume removal must never lead to touching the backing directory.
    docker("volume", "rm", volume)
    if device is not None:
        if device.is_symlink() or device.name != "volume":
            raise ValueError("Invalid scratch backing")
        # Docker does not remove bind-backed content. The host user cannot
        # unlink root/appuser-owned children. Bind only this new directory.
        docker("run", "--rm", "--pull=never", "--network=none", "--read-only",
               "--mount", f"type=bind,src={device},dst=/scratch",
               "--entrypoint", "find", image, "/scratch", "-xdev", "-mindepth", "1", "-delete")
        device.rmdir()
        device.parent.rmdir()


def add_receipt_options(parser):
    parser.add_argument("--scratch", type=Path, help="parent for new disposable Docker volume backing")
    parser.add_argument("--receipt", type=Path, help="new private output file for local drill evidence")
    parser.add_argument("--run-id", help="protected local drill reservation, including attempt")


def write_receipt(path, record):
    fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    with os.fdopen(fd, "w") as file:
        json.dump(record, file, indent=2, sort_keys=True)
        file.write("\n")


def read_oci(archive, local_id, commit):
    """Verify the containerd store's OCI index, linux/amd64 child, config and layers."""
    from tests.check_scale_gate import parse_json, require

    members = {member.name: member for member in archive}
    require(len(members) == len(archive.getmembers()), "duplicate archive member")

    def stream(name):
        member = members[name]
        require(member.isfile(), "nonregular OCI blob")
        return archive.extractfile(member)

    def verify(descriptor, *, layer=False):
        digest = descriptor["digest"]
        require(re.fullmatch("sha256:[a-f0-9]{64}", digest), "invalid image digest")
        name = "blobs/" + digest.replace(":", "/")
        require(members[name].size == descriptor["size"], "descriptor size")
        with stream(name) as file:
            require("sha256:" + hashlib.file_digest(file, "sha256").hexdigest() == digest, "blob digest")
        if layer:
            with stream(name) as raw:
                kind = descriptor["mediaType"]
                require(kind in ("application/vnd.oci.image.layer.v1.tar",
                                 "application/vnd.oci.image.layer.v1.tar+gzip"), "layer media type")
                data = gzip.GzipFile(fileobj=raw) if kind.endswith("+gzip") else raw
                return "sha256:" + hashlib.file_digest(data, "sha256").hexdigest()
        with stream(name) as file:
            return parse_json(file.read())

    with stream("index.json") as file:
        root, = parse_json(file.read())["manifests"]
    require(root["digest"] == local_id and root["mediaType"] == "application/vnd.oci.image.index.v1+json",
            "expected local ID to name a retained OCI index")
    index = verify(root)
    platform = {"os": "linux", "architecture": "amd64"}
    child, = [item for item in index["manifests"] if item.get("platform") == platform]
    require(child["mediaType"] == "application/vnd.oci.image.manifest.v1+json", "platform manifest")
    manifest = verify(child)
    require(manifest["config"]["mediaType"] == "application/vnd.oci.image.config.v1+json", "image config")
    config = verify(manifest["config"])
    require(config["os"] == "linux" and config["architecture"] == "amd64" and not config.get("variant"),
            "image platform")
    versions = [v for v in config["config"]["Env"] if v.startswith("GIT_COMMIT_SHA=")]
    require(versions == ["GIT_COMMIT_SHA=" + commit], "archive commit")
    layers = [verify(layer, layer=True) for layer in manifest["layers"]]
    require(layers and layers == config["rootfs"]["diff_ids"], "layer content")
    return dict(local_id=local_id, commit=commit, platform="linux/amd64", manifest=child["digest"],
                config=manifest["config"]["digest"], layers=layers)


def image_record(image, commit, scratch):
    # Never extract archive paths to the filesystem or dump Config.Env.
    with tempfile.TemporaryDirectory(dir=scratch) as root:
        path = Path(root) / "image.tar"
        docker("image", "save", "--output", str(path), image, timeout=600)
        with tarfile.open(path) as archive:
            return read_oci(archive, image, commit)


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
    return packages


def scenario(image, commit, scripts, *, interrupted, scratch=None):
    with ExitStack() as cleanup:
        volume, device = fresh_volume(scratch)
        cleanup.callback(discard_volume, volume, device, image)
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
    add_receipt_options(parser)
    args = parser.parse_args(argv)
    if bool(args.receipt) != bool(args.run_id) or (args.receipt and not args.image_id):
        parser.error("Receipts require --image-id, --receipt and --run-id")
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

        packages = check_runtime(image, commit, scripts)
        for interrupted in (True, False):
            scenario(image, commit, scripts, interrupted=interrupted, scratch=args.scratch)
        if args.receipt:
            record = image_record(image, commit, args.scratch)
            native = docker("run", "--rm", "--pull=never", "--network=none", "--user", "appuser",
                            "--entrypoint", "dpkg-query", image, "-W", stdout=subprocess.PIPE)
            write_receipt(args.receipt, dict(
                version=1, run=args.run_id, image=record, packages=packages,
                native=dict(line.split("\t") for line in native.stdout.decode().splitlines()),
                inputs=hashlib.sha256(git("archive", commit)).hexdigest(),
                settings=hashlib.sha256(git("show", commit + ":fly.toml")).hexdigest(),
                probes=hashlib.sha256(scripts).hexdigest(),
                checks=["private-empty", "private-active", "restart", "interrupted", "broken-schema"]))


if __name__ == "__main__":
    main()
