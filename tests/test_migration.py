"""Small offline failure drills. Full container exercise in tests.rehearse_migration."""
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import webapp
from mcp_server import artifacts, publication
from mcp_server.errors import GenoscopeError
from tests.rehearse_migration import RESULT, TARGET, check_capacity, inventory, manifest, sources


class MigrationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.uploads.mkdir()

    def stage(self, name: str, marker: str | None = None) -> Path:
        job = self.uploads / name
        job.mkdir()
        (job / "input.vcf.gz").write_bytes(b"fixture")
        (job / "callable.bed").write_bytes(b"fixture")
        with closing(sqlite3.connect(job / RESULT)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build','hg19')")
            if marker is not None:
                db.execute("INSERT INTO meta VALUES ('published_ns',?)", (marker,))
        return job

    def test_exercise_knows_the_versions_it_migrates_to(self) -> None:
        # The exercise needs Docker. Without this check a new version outdates it unnoticed.
        self.assertEqual(inventory(self.root)["target_versions"], TARGET)

    def test_migration_cli_after_offline_staging_and_during_service(self) -> None:
        from mcp_server import prs_lock
        from tests import rehearse_migration

        publication.publish(self.stage("A", "pending"))
        publication.publish(self.stage("B", "pending"))
        publication.activate(self.uploads, "A")
        with patch.object(rehearse_migration, "UPLOADS", self.uploads):
            # Neither offline staging nor explicit repair may keep a lease
            # that prevents the next process from activating the copy.
            rehearse_migration.activate("B")
            self.assertEqual(publication.resolve(self.uploads).job_id, "B")
            prs_lock.service_owner(self.uploads)
            rehearse_migration.activate("A", live=True)
            selected = publication.resolve(self.uploads)
            self.assertEqual(selected.job_id, "A")
            rehearse_migration.activate("B", rollback=True, live=True)
            rolled_back = publication.resolve(self.uploads)
            self.assertEqual(rolled_back.job_id, "B")
            self.assertNotEqual(selected.generation, rolled_back.generation)

    def test_cleanup_retry_after_busy_job_preserves_and_then_clears_selection(self):
        import os

        from fastapi.testclient import TestClient

        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", GENOSCOPE_REQUIRE_AUTH="0"))
        selected = publication.publish(self.stage("Active", "pending"))
        inactive = self.stage("Queued")
        webapp._set("Queued", state="queued")
        client = TestClient(webapp.app)
        self.addCleanup(client.close)

        before = manifest(self.uploads)
        response = client.post("/clean")
        self.assertEqual(response.status_code, 409)
        self.assertIn("still running", response.json()["detail"])
        self.assertEqual(manifest(self.uploads), before)
        self.assertEqual(publication.resolve(self.uploads), selected)
        self.assertEqual(client.get("/current").json()["active_job_id"], "Active")

        webapp._set("Queued", state="done")
        response = client.post("/clean")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), {"ok": True, "removed": 2})
        self.assertFalse(inactive.exists())
        self.assertFalse((self.uploads / "Active").exists())
        self.assertEqual(client.get("/current").json()["selection_state"], "cleared")
        self.assertEqual(client.post("/clean").json(), {"ok": True, "removed": 0})

    def test_coverage_origins_bind_publication_refresh_and_export(self):
        import os
        from fastapi.testclient import TestClient
        import build_callable_regions
        import build_prs_precomputed
        from mcp_server import config, coverage, pgx, prs_store
        from tests.test_coverage_recovery import CoverageRecoveryTests, seed

        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PRS_DB="", SNPEDIA_DB="",
                                     GENOSCOPE_REQUIRE_AUTH="0"))
        http = TestClient(webapp.app)
        self.addCleanup(http.close)
        genome = seed(self.root, "callable\t30")
        prs = self.root / "data/prs.db"
        args = ["--genome", str(genome), "--prs", str(prs), "--if-stale"]
        url = "/download/Old/sqlite"

        def check(origin):
            self.assertTrue(prs_store.precompute_fresh(str(genome), str(prs)))
            gene, = pgx._pharmacogenomics("TPMT").genes
            self.assertEqual((gene.sites_measured, gene.sites_supplied_reference), (0, 45))
            self.assertEqual({s.origin for s in gene.sites}, {origin})
            download = http.get(url)
            self.assertEqual(download.status_code, 200)
            copy = self.root / "backup.sqlite"
            copy.write_bytes(download.content)
            with closing(sqlite3.connect(copy)) as db:
                prs_store.require_exportable_scores(db)
                self.assertEqual(coverage.site_coverage(db, [("1", 1)]).origin, origin)
            self.assertEqual(inventory(self.root)["jobs"]["Old"]["decision"], "clean")

        check("supplied_explicit")
        before = genome.read_bytes()
        for change in ("DELETE FROM coverage_origins WHERE chrom='1'",
                       "UPDATE coverage_origins SET origin='depth' WHERE start=1",
                       "DELETE FROM coverage_origins WHERE chrom=''",
                       "DROP TABLE coverage_origins",
                       "CREATE TABLE restored AS SELECT * FROM coverage_origins LIMIT 1;"
                       "DROP TABLE coverage_origins; ALTER TABLE restored RENAME TO coverage_origins"):
            with self.subTest(change=change):
                with closing(sqlite3.connect(genome)) as db:
                    db.executescript(change)
                self.assertIsNone(prs_store.current_revision())
                self.assertEqual(publication.resolve(self.uploads).state, "unavailable")
                self.assertEqual(http.get(url).status_code, 404)
                self.assertEqual(inventory(self.root)["jobs"]["Old"]["decision"], "unknown")
                self.assertEqual(build_prs_precomputed.main(args), 1)
                genome.write_bytes(before)

        # A previous guarded five-column track can still be read. Rescoring
        # cannot say which form its BED used. Original-input replay can.
        with closing(sqlite3.connect(genome)) as db, db:
            CoverageRecoveryTests.legacy_track(db)
            db.execute("DROP TABLE coverage_origins")
            coverage.guard_track(db, "provided")
        self.assertEqual(http.get(url).status_code, 404)
        self.assertEqual(build_prs_precomputed.main(args), 0)
        check("supplied_unknown")
        prior = prs_store.current_revision()
        build_callable_regions.build(genome.parent / "callable.bed", genome)
        self.assertIsNone(prs_store.current_revision())
        self.assertEqual(build_prs_precomputed.main(args), 0)
        self.assertNotEqual(prs_store.current_revision(), prior)
        check("supplied_explicit")

    def test_inventory_and_space_requirements(self) -> None:
        self.assertEqual(inventory(self.root)["registry"], "empty")
        raw = self.stage("raw")
        self.stage("interrupted", "pending")
        self.stage("A", "3")
        self.stage("damaged", "-1")
        before = manifest(self.root)
        first = inventory(self.root)
        self.assertEqual(first, inventory(self.root))
        self.assertEqual(first["registry"], "migration_required")
        self.assertEqual({job: info["state"] for job, info in first["jobs"].items()}, {
            "raw": "unmarked", "interrupted": "pending", "A": "marked", "damaged": "unmarked"})
        required = 2 * first["bytes"] + 3 * (raw / RESULT).stat().st_size + 100
        self.assertEqual(check_capacity(first, required, 100, 3), required)
        with self.assertRaisesRegex(ValueError, "Insufficient space"):
            check_capacity(first, required - 1, 100, 3)
        self.assertEqual(manifest(self.root), before)

    def test_missing_and_ambiguous_sources_block_reprocessing(self) -> None:
        job = self.stage("A")
        # A stray file next to a result cannot turn estimated depth into supplied coverage.
        info = inventory(self.root)["jobs"]["A"]
        with self.assertRaises(ValueError):
            sources(job, dict(info, coverage="estimated"), provided=True)
        for filename in ("input.vcf", "callable.bed.gz"):
            (job / filename).touch()
            with self.assertRaises(ValueError):
                sources(job, inventory(self.root)["jobs"]["A"], provided=True)
            (job / filename).unlink()
        for filename in ("callable.bed", "input.vcf.gz"):
            (job / filename).unlink()
            with self.assertRaises(ValueError):
                sources(job, inventory(self.root)["jobs"]["A"], provided=filename == "callable.bed")
        self.assertEqual(publication.resolve(self.uploads).state, "migration_required")

    def test_inventory_separates_selection_from_identity_and_cache_proofs(self) -> None:
        retained = self.stage("retained", "pending")
        publication.publish(retained)
        active = self.stage("active", "pending")
        with closing(sqlite3.connect(active / RESULT)) as db, db:
            db.execute("INSERT INTO variants (chrom,pos,rsid,rsid_status,ref,alt) "
                       "VALUES ('1', 10, 'rs9', 'matched', 'G', 'T')")
            db.execute("INSERT INTO meta VALUES ('genome_summary_stats', ?)", ('{"stats_version":3}',))
            db.execute("CREATE TABLE prs_precomputed(catalog_sig TEXT)")
            db.execute("INSERT INTO prs_precomputed VALUES ('catalog:v4:coverage1')")
        selected = publication.publish(active)
        (self.root / "ref").mkdir()
        (self.root / "ref" / "reference.fa").write_bytes(b"synthetic")
        before = manifest(self.root)
        report = inventory(self.root, (active / RESULT).relative_to(self.root))
        self.assertEqual((report["registry"], report["registry_job"], report["generation"]),
                         ("active", active.name, selected.generation))
        self.assertEqual(report["reference"], {"ref/reference.fa": before["ref/reference.fa"]})
        self.assertEqual(report["jobs"][retained.name]["state"], "bound")
        self.assertEqual(report["target_versions"], {"summary": 4, "scoring": 6, "coverage": 6})
        for info in (report["jobs"][active.name], report["direct"]):
            self.assertEqual((info["variants"], info["matched_rows"]), (1, 0))
            self.assertIsNone(info["rsid_bundle"])
            self.assertEqual(info["summary_version"], 3)
            self.assertFalse(info["summary_current"])
            self.assertEqual(info["score_signatures"], ["catalog:v4:coverage1"])
            self.assertIsNone(info["score_revision"])
        self.assertEqual(before, manifest(self.root))

    def test_inventory_requires_stability_epoch_and_complete_snapshot(self) -> None:
        import build_prs_models
        import build_prs_precomputed
        from mcp_server import prs_store

        prs = self.root / "data/prs.db"
        prs.parent.mkdir()
        with closing(sqlite3.connect(prs)) as db, db:
            build_prs_models.create_schema(db)
            db.execute("INSERT INTO prs_scores VALUES ('one','one',NULL,'beta',1,'GRCh37',NULL)")
            db.execute("INSERT INTO prs_models VALUES ('one','1',1,'G','A',1,.5,'A')")
        genome = self.stage("A") / RESULT
        args = ["--genome", str(genome), "--prs", str(prs), "--if-stale"]
        with patch.object(prs_store, "COVERAGE_VERSION", 4):
            self.assertEqual(build_prs_precomputed.main(args), 0)
        self.assertIsNone(inventory(self.root)["jobs"]["A"]["score_revision"])
        self.assertEqual(build_prs_precomputed.main(args), 0)
        current = inventory(self.root)["jobs"]["A"]
        self.assertTrue(current["score_revision"])
        self.assertTrue(current["score_signatures"][0].endswith(":v6:coverage6"))
        with closing(sqlite3.connect(genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET stability='damaged'")
        before = manifest(self.root)
        self.assertIsNone(inventory(self.root)["jobs"]["A"]["score_revision"])
        self.assertEqual(manifest(self.root), before)

    def test_direct_and_unsafe_input(self) -> None:
        genome = self.stage("A") / RESULT
        relative = genome.relative_to(self.root)
        before = manifest(self.root)
        for _ in range(2):
            self.assertEqual(inventory(self.root, relative)["direct"]["state"], "direct")
        self.assertEqual(before, manifest(self.root))
        with closing(sqlite3.connect(genome)) as db, db:
            db.execute("DELETE FROM meta WHERE key='build'")
        self.assertEqual(inventory(self.root, relative)["direct"]["state"], "incompatible")
        Path(str(genome) + "-wal").touch()
        with self.assertRaisesRegex(ValueError, "Recover"):
            inventory(self.root)
        (self.root / "alias").symlink_to(genome)
        with self.assertRaisesRegex(ValueError, "symlink"):
            inventory(self.root)

    def test_inventory_rejects_incompatible_assemblies_without_relabeling(self) -> None:
        active = self.stage("A", "pending")
        publication.publish(active)
        legacy = self.stage("legacy", "17")
        pending = self.stage("interrupted", "pending")
        for job in (active, legacy, pending):
            with closing(sqlite3.connect(job / RESULT)) as db, db:
                db.execute("UPDATE meta SET value='GRCh38' WHERE key='build'")
        before = manifest(self.root)
        report = inventory(self.root, (legacy / RESULT).relative_to(self.root))
        self.assertEqual(report["registry"], "unavailable")
        for info in (report["direct"], *report["jobs"].values()):
            self.assertEqual((info["state"], info["build"]), ("incompatible", "GRCh38"))
        self.assertEqual(manifest(self.root), before)

    def test_explicit_recovery_after_failed_switch_loss_or_damage(self) -> None:
        self.stage("A", "1")
        self.stage("B", "999")
        registry = self.uploads / publication.REGISTRY
        active = publication.activate(self.uploads, "A", adopt_legacy=True)
        with patch("os.replace", side_effect=OSError("switch failed")), self.assertRaises(OSError):
            publication.activate(self.uploads, "B", adopt_legacy=True)
        self.assertEqual(publication.resolve(self.uploads), active)
        self.assertEqual(inventory(self.root)["jobs"]["B"]["state"], "bound")
        for damaged in (False, True):
            if damaged:
                registry.write_text("{}")
            else:
                registry.unlink()
            before = manifest(self.root)
            self.assertEqual(inventory(self.root)["registry"], "unavailable")
            self.assertEqual(publication.resolve(self.uploads).state, "unavailable")
            self.assertEqual(manifest(self.root), before)
            publication.activate(self.uploads, "A")
            self.assertEqual(publication.resolve(self.uploads).job_id, "A")

    def test_copy_requires_identity_check_and_loses_optional_proof(self) -> None:
        job = self.stage("A", "pending")
        (job / "pmids.tsv").write_text("synthetic")
        stage = artifacts.Stage.verified(job, "pmids", artifacts.Counts(1, 1, 0, 0))
        artifacts.save(job, {"pmids": stage})
        publication.publish(job)
        self.assertTrue(artifacts.read(job)["pmids"].complete())
        copy = self.root / "copy"
        uploads = shutil.copytree(self.uploads, copy / "uploads")
        self.assertEqual(inventory(copy)["registry"], "unavailable")
        self.assertEqual(publication.resolve(uploads).state, "unavailable")
        publication.activate(uploads, "A")
        self.assertEqual(publication.resolve(uploads).job_id, "A")
        self.assertFalse(artifacts.available(artifacts.read(uploads / "A"), "pmids"))
        shutil.copytree(job, uploads / "B")
        with self.assertRaises(GenoscopeError):
            publication.activate(uploads, "B", adopt_legacy=True)
        self.assertEqual(publication.resolve(uploads).job_id, "A")


class MigrationReceiptTests(unittest.TestCase):
    def test_receipt_requires_verified_source_and_separate_restore_clone(self):
        import json
        from tests import check_image, rehearse_migration

        directory = Path(self.enterContext(tempfile.TemporaryDirectory()))
        old, image = ("sha256:" + char * 64 for char in "ab")
        previous, candidate = rehearse_migration.BASELINE_COMMIT, "2"*40
        source, digest = "f"*64, "d"*64
        invoke = self.enterContext(patch.object(rehearse_migration.subprocess, "run"))
        self.enterContext(patch.object(rehearse_migration.subprocess, "check_output",
                                       side_effect=[candidate, b"probes"] * 2))
        self.enterContext(patch.object(check_image, "verify_image"))
        self.enterContext(patch.object(check_image, "image_record", return_value={"local_id": old}))
        devices = [(char*64, None) for char in "123456"]
        self.enterContext(patch.object(check_image, "fresh_volume", side_effect=devices))
        discard = self.enterContext(patch.object(check_image, "discard_volume"))
        for index, final in enumerate((digest, "9"*64)):
            receipt = directory / str(index)
            # Volume inspect, source verification, preflight, three clones, final read.
            from subprocess import CompletedProcess
            invoke.side_effect = [CompletedProcess([], 0, stdout=value.encode())
                                  for value in ("", digest, "", "", "", "", final)]
            args = old, image, source, digest, previous, candidate
            if final != digest:
                with self.assertRaisesRegex(AssertionError, "fixture changed"):
                    rehearse_migration.rehearse(*args, receipt=receipt, run_id="test")
                self.assertFalse(receipt.exists())
                continue
            rehearse_migration.rehearse(*args, receipt=receipt, run_id="test")
            data = json.loads(receipt.read_bytes())
            self.assertEqual(data["source"], source)
            self.assertEqual(data["before"], data["after"])
            self.assertEqual([copy["image"] for copy in data["copies"]], [image, image, old])
            self.assertEqual([copy["volume"] for copy in data["copies"]], [d[0] for d in devices[:3]])
        self.assertEqual([item.args[0] for item in discard.call_args_list], [d[0] for d in devices])
        for item in invoke.call_args_list:
            if item.args[0][:2] == ["docker", "run"]:
                self.assertIn("REHEARSAL_SOURCE_SHA=" + previous, item.args[0])
            for field in item.args[0]:
                if field.startswith(source + ":"):
                    self.assertTrue(field.endswith(":ro"))
