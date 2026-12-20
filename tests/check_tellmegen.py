"""Check literal quotations against an external English tellmeGen snapshot offline."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from tests import tellmegen_sources as sources

SCOPE = "tellmegen.summary.exact"
FIELDS = {"claim_type", "report", "sha256", "page", "label", "value", "action"}


def judge(obj, index):
    if not isinstance(obj, dict) or set(obj) != FIELDS or obj["claim_type"] != SCOPE:
        return "review", "scope_or_schema"
    if type(obj["page"]) is not int or obj["page"] < 1:
        return "review", "missing_or_invalid"
    for field in ("report", "sha256", "label", "value"):
        if not isinstance(obj[field], str) or not obj[field].strip():
            return "review", "missing_or_invalid"

    row = index.get((obj["report"], sources.norm(obj["label"])))
    if row is None:
        return "review", "unknown_label"
    if row["sha256"] != obj["sha256"] or row["page"] != obj["page"]:
        return "review", "source_or_page"
    if row["scope"] != "exact":
        return "review", "parent_only"
    if row["action"] != obj["action"]:
        return "review", "action_context"
    if sources.norm(obj["value"]) != row["value"]:
        return "different", "wording_or_value"
    return "matched", "source_text"


def check(lines, index):
    totals = Counter()
    for number, line in enumerate(lines, 1):
        try:
            # Decode one record at a time so bad bytes cannot hide adjacent verdicts.
            if isinstance(line, bytes):
                line = line.decode("utf-8")
            obj = sources.parse(line)
        except (ValueError, TypeError, RecursionError):
            status, reason = "review", "invalid_json"
        else:
            status, reason = judge(obj, index)
        totals[status] += 1
        print(json.dumps({"line": number, "status": status, "reason": reason}))
    if not totals:
        return 2
    return 1 if totals["different"] or totals["review"] else 0


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        # argparse's default diagnostics may include private argument values.
        raise ValueError("Invalid arguments")


def main(argv=None):
    parser = _Parser(description=__doc__, allow_abbrev=False, add_help=False)
    parser.add_argument("--snapshot", required=True, action="append", metavar="DIR",
                        help="External directory with manifest and reports")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="append", metavar="JSONL",
                      help="External file of quotations, or - for stdin")
    mode.add_argument("--verify", action="count", help="Report aggregate source counts")
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv in (["--help"], ["-h"]):
        parser.print_help()
        return 0
    try:
        args = parser.parse_args(argv)
        if len(args.snapshot) != 1 or not args.snapshot[0]:
            raise ValueError("Supply one snapshot")
        if (args.verify or 0) + len(args.check or []) != 1:
            raise ValueError("Supply each option once")
        index = sources.verify(Path(args.snapshot[0]))
        if args.verify:
            counts = Counter(row["scope"] for row in index.values())
            print(json.dumps({"scope": SCOPE, "references": counts}, sort_keys=True))
            return 0
        claims = args.check[0]
        if claims == "-":
            return check(getattr(sys.stdin, "buffer", sys.stdin), index)
        path = sources.external(Path(claims))
        if not path.is_file():
            raise ValueError("Expected a regular file")
        with path.open("rb") as lines:
            return check(lines, index)
    except Exception:
        # Keep paths, conversion errors and parser diagnostics out of both streams.
        print("Check failed. Verify arguments, private inputs and pdftotext locally.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
