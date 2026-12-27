"""Real, redirect-free HTTP checks. Run python -m unittest tests.test_service_auth."""
from __future__ import annotations

import logging
import os
import socket
import sqlite3
import tempfile
import threading
import time
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import uvicorn

import ncbi_eutils
from mcp_server import config
from mcp_server.schemas import VariantsOut
from tests.test_variant_identity import CATALOG_META
from tests.service_client import Session, auth_environment, bearer, client, initialize, signing_key

with patch.object(ncbi_eutils, "load_env"):
    import webapp
    from tests.test_e2e_ingest import INPUT_VCF


class ServiceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The FastMCP session manager runs once per process. Each request case
        # gets a fresh client (empty cookie jar and no MCP session identifier).
        # Don't print ephemeral session identifiers from the transport.
        cls.addClassCleanup(logging.disable, logging.root.manager.disable)
        logging.disable(logging.INFO)
        root = Path(cls.enterClassContext(tempfile.TemporaryDirectory()))
        sock = cls.enterClassContext(socket.socket())
        sock.bind(("127.0.0.1", 0))
        cls.base = f"http://127.0.0.1:{sock.getsockname()[1]}"
        cls.key = signing_key()
        genome = root / "synthetic.sqlite"
        with closing(sqlite3.connect(genome)) as db, db:
            db.executescript(webapp.DDL + CATALOG_META)
            db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            db.execute("INSERT INTO variants (chrom,pos,rsid,ref,alt,gt,dp,gq,rsid_status) "
                       "VALUES ('chr3',5,'rs53576','A','G','0/1',30,99,'matched')")
        cls.enterClassContext(patch.dict(os.environ, {
            **auth_environment(cls.base, cls.key), "GENOME_DB": str(genome),
            "GENOSCOPE_AS_TOKEN_TTL": "600", "GENOSCOPE_MAX_RESPONSE_CHARS": "100000",
            "SNPEDIA_DB": "", "PRS_DB": "", "PUBMED_DB": "", "FULLTEXT_MANIFEST": ""}))
        for module, name, path in ((config, "SCRIPT_DIR", root), (webapp, "SCRIPT_DIR", root),
                                   (webapp, "UPLOADS", root / "uploads")):
            cls.enterClassContext(patch.object(module, name, path))
        # Keep JWT parsing, signature, expiry, issuer, audience and allowlist
        # checks live. The image suite also exercises the actual JWKS endpoint.
        cls.enterClassContext(patch.object(webapp.mcp_auth.JwksTokenVerifier,
                                           "_signing_key", return_value=cls.key.public_key()))
        server = uvicorn.Server(uvicorn.Config(webapp.app, loop="asyncio", ws="none",
                                               log_config=None, access_log=False))
        thread = threading.Thread(target=server.run, kwargs={"sockets": [sock]}, daemon=True)

        def stop():
            server.should_exit = True
            thread.join(10)
            if thread.is_alive():
                raise RuntimeError("loopback server did not shut down")

        thread.start()
        cls.addClassCleanup(stop)
        deadline = time.monotonic() + 10
        while not server.started:
            if not thread.is_alive() or time.monotonic() >= deadline:
                raise RuntimeError("loopback server failed to start")
            time.sleep(0.01)

    def credentials(self):
        yield "absent", {}, 401, 401
        yield "bad signature", bearer(self.base, signing_key()), 401, 401
        yield "expired", bearer(self.base, self.key, ttl=-120), 401, 401
        yield "outside allowlist", bearer(self.base, self.key, sub="other"), 401, 403
        yield "allowed", bearer(self.base, self.key), 401, 200
        yield "web session", self.session(), 202, 401

    @staticmethod
    def session():
        return {"Cookie": "genoscope_session=" + webapp.mcp_auth_server.make_session("tester")}

    def test_upload_requires_primary_file_even_with_coverage(self):
        with (client(self.base, self.session()) as http,
              patch.object(webapp._executor, "submit") as submit):
            reply = http.post("/upload", files={"coverage": ("track.bed", b"chr1\t0\t1")})
            self.assertEqual(reply.status_code, 422)
            self.assertEqual([d["loc"] for d in reply.json()["detail"]], [["body", "file"]])
            submit.assert_not_called()

    def test_upload_gate(self):
        body = INPUT_VCF.replace("chr1,length=15>", "chr1,length=249250621>").encode()
        for case, headers, expected, _ in self.credentials():
            with (self.subTest(case=case), client(self.base, headers) as http,
                  tempfile.TemporaryDirectory() as dest,
                  patch.object(webapp, "UPLOADS", Path(dest)),
                  patch.object(webapp, "_jobs", {}) as jobs,
                  patch.object(webapp._executor, "submit") as submit):
                reply = http.post("/upload", files={"file": ("sample.vcf", body)})
                self.assertEqual(reply.status_code, expected)
                if expected == 401:
                    self.assertFalse(jobs)
                    self.assertEqual(list(Path(dest).iterdir()), [])
                    submit.assert_not_called()
                else:
                    job_id = reply.json()["job_id"]
                    self.assertRegex(job_id, r"^[a-f0-9]{32}$")
                    self.assertEqual(list(jobs), [job_id])
                    path = Path(dest) / job_id / "input.vcf"
                    self.assertEqual(path.read_bytes(), body)
                    submit.assert_called_once_with(webapp.run_job, job_id, path)

    def test_access_token_reads_but_cannot_clear_the_genome(self):
        """Every connected AI app holds such a token and is promised read access only."""
        with patch.object(webapp.publication, "writer") as writer:
            with client(self.base, bearer(self.base, self.key)) as http:
                self.assertEqual(http.get("/current").status_code, 200)
                self.assertEqual(http.post("/clean").status_code, 401)
                # A browser session wins on its own merits, whatever else is sent.
                self.assertEqual(http.post("/clean", headers={"Cookie": "genoscope_session=x"}).status_code, 401)
            writer.assert_not_called()

    def test_mcp_gate(self):
        manager = webapp.genoscope_mcp.session_manager
        for case, headers, _, expected in self.credentials():
            for path in ("/mcp", "/mcp/"):
                with (self.subTest(case=case, path=path), client(self.base, headers) as http,
                      patch.object(manager, "handle_request", wraps=manager.handle_request) as transport):
                    if expected == 200:
                        self.assertTrue(Session(http, path).id)
                        self.assertGreater(transport.await_count, 0)
                    else:
                        reply = initialize(http, path)
                        self.assertEqual(reply.status_code, expected)
                        if expected == 401:
                            self.assertRegex(reply.headers["www-authenticate"], r"^Bearer( |$)")
                        transport.assert_not_called()

    def test_initialize_advertises_tool_changes_on_both_transports(self):
        from tests.interface_contract import http_connection, stdio_connection

        request = dict(jsonrpc="2.0", id=1, method="initialize",
                       params=dict(protocolVersion="2025-06-18", capabilities={},
                                   clientInfo=dict(name="probe", version="1")))
        with (client(self.base, bearer(self.base, self.key)) as http,
              http_connection(http) as send_http, stdio_connection() as send_stdio):
            for mode, send in (("http", send_http), ("stdio", send_stdio)):
                with self.subTest(mode=mode):
                    capabilities = send(request)["result"]["capabilities"]
                    self.assertIs(capabilities["tools"]["listChanged"], True)

    def test_explicit_sdk_options_still_override_the_default(self):
        from mcp.server.lowlevel.server import NotificationOptions

        create = webapp.genoscope_mcp._mcp_server.create_initialization_options
        opts = create(notification_options=NotificationOptions(tools_changed=False),
                      experimental_capabilities={"probe": {}})
        self.assertIs(opts.capabilities.tools.listChanged, False)
        self.assertEqual(opts.capabilities.experimental, {"probe": {}})

    def test_mcp_paths_return_identical_genotypes(self):
        sessions, results = [], []
        for path in ("/mcp", "/mcp/"):
            with client(self.base, bearer(self.base, self.key)) as http:
                session = Session(http, path)
                sessions.append(session.id)
                tool, = [t for t in session.tools() if t.name == "query_variant"]
                self.assertTrue(tool.outputSchema)
                out = session.call("query_variant", VariantsOut, rsid="rs53576")
                self.assertEqual(out.total_matches, 1)
                row, = out.variants
                self.assertEqual((row.rsid, row.ref, row.alt, row.gt, row.dp, row.gq),
                                 ("rs53576", "A", "G", "0/1", 30, 99))
                results.append(out)
                # A session identifier alone must never authorize a genome read.
                with client(self.base) as anonymous:
                    denied = anonymous.post(path, headers=session.headers, json={
                        "jsonrpc": "2.0", "id": 4, "method": "tools/call",
                        "params": {"name": "query_variant", "arguments": {"rsid": "rs53576"}}})
                    self.assertEqual(denied.status_code, 401)
        self.assertNotEqual(*sessions)
        self.assertEqual(*results)
