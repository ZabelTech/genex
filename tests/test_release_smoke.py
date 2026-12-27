"""Private release verification through the authenticated loopback service."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from tests import image_service
from tests.service_client import bearer, client


def identity(*fields):
    return hashlib.sha256(json.dumps(fields).encode()).hexdigest()


def exercise():
    # The FastMCP session manager runs once per process. Borrow the existing
    # authenticated server fixture with its disposable database and key.
    from tests.test_service_auth import ServiceTests, webapp
    from tests.test_publication_sessions import stage
    from mcp_server import admission, publication

    check = unittest.TestCase()
    ServiceTests.setUpClass()
    try:
        base, key = ServiceTests.base, ServiceTests.key
        commit = "b" * 40
        path = Path(os.environ["GENOME_DB"])
        stat = path.stat()
        direct = dict(commit=commit, mode="direct", job=None, uploads=False,
                      identity=identity(str(path), stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns),
                      known=("rs53576", "A", "G", "0/1"))
        with client(base, bearer(base, key, ttl=-300)) as expired:
            check.assertEqual(expired.get("/release-readiness").status_code, 401)
        with client(base, bearer(base, key)) as http, patch.dict(os.environ, GIT_COMMIT_SHA=commit):
            check.assertEqual(http.get("/release-readiness").headers["cache-control"], "no-store")
            check.assertEqual(http.get("/release-readiness", headers={"Forwarded": "for=127.0.0.1"}).status_code, 403)
            with patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="0"):
                check.assertEqual(http.get("/release-readiness").status_code, 403)
            image_service.private_smoke(http, **direct)
            for change in (dict(commit="c"*40), dict(identity="f"*64), dict(uploads=True),
                           dict(known=("rs53576", "A", "G", "1/1")),
                           dict(mode="active", job="wrong"), dict(mode="empty", identity=None, known=None)):
                with check.assertRaises(ValueError):
                    image_service.private_smoke(http, **(direct | change))
            os.environ["GENOME_DB"] = ""
            empty = dict(commit=commit, mode="empty", identity=None, job=None, known=None, uploads=False)
            image_service.private_smoke(http, **empty)
            root = webapp.UPLOADS.parent
            replacement = root / "unowned"
            replacement.mkdir()
            with (patch.object(webapp, "UPLOADS", replacement), patch.object(webapp, "dbsnp_ready", return_value=True),
                  check.assertRaisesRegex(ValueError, "upload readiness")):
                image_service.private_smoke(http, **(empty | {"uploads": True}))
            job = stage(root, "A", "0/1")
            selected = publication.publish(job)
            active = dict(commit=commit, mode="active", job="A", uploads=True,
                          identity=identity("A", selected.publication_id, selected.generation),
                          known=("rs2", "A", "T", "0/1"))
            with patch.object(webapp, "dbsnp_ready", return_value=True):
                image_service.private_smoke(http, **active)
                with patch.object(admission, "probe", return_value=(0, 0, 4096)):
                    with check.assertRaisesRegex(ValueError, "upload readiness"):
                        image_service.private_smoke(http, **active)
                with admission.hold(webapp.UPLOADS, "upload"):
                    with check.assertRaisesRegex(ValueError, "upload readiness"):
                        image_service.private_smoke(http, **active)
                for change in (dict(identity="f"*64), dict(job="B"), dict(known=("rs2", "A", "T", "1/1"))):
                    with check.assertRaises(ValueError):
                        image_service.private_smoke(http, **(active | change))
                with check.assertRaises(ValueError):
                    image_service.private_smoke(http, **empty)
                image_service.private_smoke(http, **active)
    finally:
        ServiceTests.doClassCleanups()


class ReleaseSmokeTests(unittest.TestCase):
    def test_authenticated_modes_and_independent_mismatches(self):
        result = subprocess.run([sys.executable, "-m", "tests.test_release_smoke"],
                                text=True, capture_output=True, timeout=90)
        self.assertEqual(result.returncode, 0, result.stderr[-2500:])


if __name__ == "__main__":
    exercise()
