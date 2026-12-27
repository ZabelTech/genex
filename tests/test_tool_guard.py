"""Verify nested request isolation, error conversion, paging and usage together."""

import asyncio
import inspect
import os
import unittest
from unittest.mock import patch

from mcp_server import config, usage
from mcp_server.errors import NotFound
from mcp_server.schemas import ErrorOut, VariantOut, VariantsOut
from mcp_server.tool_guard import tool_guard


class GuardTests(unittest.IsolatedAsyncioTestCase):
    async def test_nested_failure_restores_outer_selection_and_records_both_calls(self):
        @tool_guard
        async def inner():
            self.assertEqual(await asyncio.to_thread(config.genome_db_path), "first.db")
            raise NotFound("missing", entity="fixture", suggestion="retry")

        @tool_guard
        async def outer(*, offset: int = 0, continuation: str | None = None):
            self.assertEqual(config.genome_db_path(), "first.db")
            os.environ["GENOME_DB"] = "second.db"
            error = await inner()
            self.assertEqual(error, ErrorOut(error_type="not_found", message="missing",
                                             entity="fixture", suggestion="retry"))
            self.assertEqual(await asyncio.to_thread(config.genome_db_path), "first.db")
            return VariantsOut(total_matches=5, variants=[
                VariantOut(chrom="1", pos=42, ref="A", alt="G")])

        self.assertEqual(inspect.signature(outer), inspect.signature(outer.__wrapped__))
        with patch.dict(os.environ, GENOME_DB="first.db"), \
                patch.object(config, "genome_scope", wraps=config.genome_scope) as scope, \
                patch.object(usage, "record") as record:
            result = await outer(offset=0)
            self.assertEqual(config.genome_db_path(), "second.db")
        self.assertEqual(scope.call_count, 2)
        self.assertIn("outer(offset=1, continuation=", result.more_results)
        self.assertEqual([call.args[:2] for call in record.call_args_list],
                         [("inner", {}), ("outer", {"offset": 0})])
        self.assertIsInstance(record.call_args_list[0].args[2], ErrorOut)
        self.assertIs(record.call_args_list[1].args[2], result)

    async def test_unexpected_error_propagates_and_releases_selection(self):
        @tool_guard
        async def broken():
            self.assertEqual(config.genome_db_path(), "first.db")
            os.environ["GENOME_DB"] = "second.db"
            raise RuntimeError("unhandled")

        with patch.dict(os.environ, GENOME_DB="first.db"):
            with self.assertRaisesRegex(RuntimeError, "unhandled"):
                await broken()
            self.assertEqual(config.genome_db_path(), "second.db")

    async def test_registered_tools_enter_one_scope_and_emit_one_event_each(self):
        from mcp_server.server import mcp

        cases = {
            "query_variant": {"rsid": "invalid"},
            "query_findings": {"order_by": "invalid"},
            "infer_ancestry": {},
            "search_literature": {"order_by": "invalid"},
            "polygenic_scores": {"order_by": "invalid"},
            "genome_summary": {},
            "discover": {"lens": "invalid"},
            "clinical_variants": {},
            "list_vocabulary": {"kind": "invalid"},
            "pharmacogenomics": {},
            "lineage": {},
        }
        self.assertCountEqual([tool.name for tool in await mcp.list_tools()], cases)
        for name, args in cases.items():
            with self.subTest(tool=name), \
                    patch.object(config, "connect_ro", side_effect=NotFound("fixture")), \
                    patch.object(config, "genome_scope", wraps=config.genome_scope) as scope, \
                    patch.object(usage, "record") as record:
                response = await mcp.call_tool(name, args)
                payload = response[1] if isinstance(response, tuple) else response
                result = payload.get("result", payload)
                self.assertTrue(result["error"])
                scope.assert_called_once_with()
                record.assert_called_once()
                self.assertEqual(record.call_args.args[0], name)
                self.assertIsInstance(record.call_args.args[2], ErrorOut)
                self.assertEqual(record.call_args.args[2].message, result["message"])
