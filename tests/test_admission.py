"""Finite, synthetic fault probes for request and disk limits."""
import asyncio
import os
import sqlite3
import tempfile
import threading
import unittest
from concurrent.futures import Future
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from fastapi.testclient import TestClient

import webapp
from mcp_server import publication

BOUNDARY = "synthetic"
TYPE = f"multipart/form-data; boundary={BOUNDARY}"


def body(*parts):
    result = []
    for field, value in parts:
        name = f'; filename="{field}.vcf"' if field in ("file", "coverage") else ""
        result.append(f'--{BOUNDARY}\r\nContent-Disposition: form-data; name="{field}"{name}\r\n\r\n'.encode()
                      + value + b"\r\n")
    return b"".join(result) + f"--{BOUNDARY}--\r\n".encode()


class AdmissionTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="0", GENOME_DB=""))
        self.future = Future()
        self.enterContext(patch.object(webapp._executor, "submit", return_value=self.future))
        self.addCleanup(lambda: self.future.cancel())
        self.http = TestClient(webapp.app)
        self.addCleanup(self.http.close)
        job = self.uploads / "old"
        job.mkdir(parents=True)
        self.path = job / "result.sqlite"
        with closing(sqlite3.connect(self.path)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('published_ns','pending')")
        self.old = publication.publish(job)

    def post(self, payload):
        return self.http.post("/upload", content=payload, headers={"content-type": TYPE})

    async def stream(self, data, headers=()):
        received, sent = [], []
        scope = {"type": "http", "method": "POST", "path": "/upload", "query_string": b"",
                 "scheme": "http", "server": ("testserver", 80),
                 "headers": [(b"content-type", TYPE.encode()), *headers]}

        async def receive():
            received.append(True)
            index = len(received) - 1
            if index >= len(data):
                return {"type": "http.disconnect"}
            return {"type": "http.request", "body": data[index], "more_body": index + 1 < len(data)}

        async def send(message):
            sent.append(message)

        await webapp.app(scope, receive, send)
        return sent[0]["status"], len(received)

    def test_one_upload_before_parser_even_chunked(self):
        data = body(("file", b"first"))
        self.assertEqual(self.post(data).status_code, 202)
        self.assertEqual(asyncio.run(self.stream([data])), (409, 0))
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_one_unlinked_snapshot_through_last_close(self):
        response = webapp.download("old", "sqlite")
        stream, _ = response._prepare(threading.Event())
        with stream:
            self.assertEqual(os.fstat(stream.fileno()).st_nlink, 0)
            self.assertEqual(self.http.get("/download/old/sqlite").status_code, 409)
            self.assertEqual(self.http.post("/clean").status_code, 409)
        self.assertEqual(self.http.get("/download/old/sqlite").status_code, 200)
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_unknown_and_duplicate_parts_are_not_spooled(self):
        for field in ("file", "unknown"):
            with self.subTest(field=field):
                self.assertEqual(self.post(body(("file", b"one"), (field, b"two"))).status_code, 400)
        self.assertFalse(webapp._jobs)
