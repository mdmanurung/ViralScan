"""docs/cli_reference.md must list every parser flag (generated regions)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN = ROOT / "scripts" / "gen_cli_reference.py"


def test_generated_cli_tables_are_current() -> None:
    result = subprocess.run([sys.executable, str(GEN), "--check"], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_every_parser_flag_is_documented() -> None:
    from viralscan._internal.menu import build_parser

    doc = (ROOT / "docs" / "cli_reference.md").read_text(encoding="utf-8")
    missing: list[str] = []

    def walk(parser) -> None:
        for action in parser._actions:
            if hasattr(action, "choices") and isinstance(action.choices, dict):
                for sub in action.choices.values():
                    walk(sub)
            for opt in action.option_strings:
                if opt not in ("--help", "--version") and opt not in doc:
                    missing.append(opt)

    walk(build_parser())
    assert not missing, f"undocumented flags: {sorted(set(missing))}"


def _gen():
    import importlib.util

    spec = importlib.util.spec_from_file_location("gen_cli_reference", GEN)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_hand_written_flag_tables_match_argparse() -> None:
    from viralscan._internal.menu import build_parser

    doc = (ROOT / "docs" / "cli_reference.md").read_text(encoding="utf-8")
    assert _gen().check_prose(doc, build_parser()) == []


def test_prose_check_catches_a_wrong_default_and_an_unknown_flag() -> None:
    from viralscan._internal.menu import build_parser

    doc = (
        "## `viralscan check chemistry` — x\n\n"
        "| Flag | Short | Default | Description |\n"
        "|------|-------|---------|-------------|\n"
        "| `--technology X` | `-x` | `10xv3` | wrong: the parser default is unset |\n"
        "| `--no-such-flag N` | | `1` | not a flag |\n"
    )
    problems = _gen().check_prose(doc, build_parser())
    assert len(problems) == 2, problems
    assert "10xv3" in problems[0] and "--no-such-flag" in problems[1]
