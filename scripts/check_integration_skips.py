#!/usr/bin/env python3
"""CI-SKIP-01: fail when an integration test skipped because a tool is missing.

Read the ``pytest -rs`` log on stdin or from a file. Exit 1 when any skip
reason says a binary is not on PATH, so a broken tool env cannot give a green job.
"""

import re
import sys
from collections.abc import Iterable
from pathlib import Path

TOOL_SKIP = re.compile(r"^SKIPPED .*(not on PATH|missing tools)")


def missing_tool_skips(lines: Iterable[str]) -> list[str]:
    return [line.rstrip() for line in lines if TOOL_SKIP.search(line)]


def main() -> int:
    if len(sys.argv) > 1:
        found = missing_tool_skips(Path(sys.argv[1]).read_text().splitlines())
    else:
        found = missing_tool_skips(sys.stdin)
    for line in found:
        print(line)
    if found:
        print(f"{len(found)} integration skip(s) from missing tools; failing.")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
