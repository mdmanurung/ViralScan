#!/usr/bin/env python3
"""Render flag/default/help tables from the argparse parser into docs/cli_reference.md.

Only text between ``<!-- BEGIN GENERATED: <name> -->`` and ``<!-- END GENERATED -->``
is rewritten; hand-written prose stays. ``--check`` exits 1 if the doc is stale or if the
hand-written flag tables disagree with argparse (unknown flag, wrong default; HYG-15).

    PYTHONPATH=src python scripts/gen_cli_reference.py [--check]
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

DOC = Path(__file__).resolve().parents[1] / "docs" / "cli_reference.md"
REGION = re.compile(
    r"(<!-- BEGIN GENERATED: (?P<name>[\w -]+) -->\n)(?P<body>.*?)(<!-- END GENERATED -->)",
    re.DOTALL,
)


def _subparsers(parser: argparse.ArgumentParser) -> dict[str, argparse.ArgumentParser]:
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            return dict(action.choices)
    return {}


def _cell(text: str) -> str:
    return re.sub(r"\s+", " ", text).replace("|", "\\|").strip()


def _table(parser: argparse.ArgumentParser) -> str:
    fmt = parser._get_formatter()
    rows = []
    for a in parser._actions:
        if isinstance(
            a, (argparse._SubParsersAction, argparse._HelpAction, argparse._VersionAction)
        ):
            continue
        flag = ", ".join(a.option_strings) if a.option_strings else a.dest
        if a.option_strings and a.nargs != 0:
            flag += f" {a.metavar or a.dest.upper()}"
        if a.required:
            default = "*required*"
        elif a.default is None:
            default = "*(none)*"
        elif a.default is argparse.SUPPRESS:
            default = ""
        else:
            default = f"`{a.default}`"
        helptext = fmt._expand_help(a) if a.help and a.help != argparse.SUPPRESS else ""
        if a.default is None and not a.required:
            # Code resolves the default later; the help states it ("Default: 1").
            stated = re.search(
                r"\b[Dd]efault: (-?\d+(?:\.\d+)?|[a-z][\w-]*)(?=\)|\.(?:\s|$)|;|,|$)", helptext
            )
            if stated:
                default = f"`{stated.group(1)}`"
        if isinstance(a, argparse.BooleanOptionalAction):
            # Python <3.11 appends " (default: X)" to the help itself; 3.11+ does not.
            helptext = re.sub(r" \(default: [^)]*\)$", "", helptext)
        rows.append(f"| `{_cell(flag)}` | {_cell(default)} | {_cell(helptext)} |")
    return "| Flag | Default | Help |\n|------|---------|------|\n" + "\n".join(rows) + "\n"


def tables() -> dict[str, str]:
    from viralscan._internal.menu import build_parser

    root = build_parser()
    out: dict[str, str] = {}

    def walk(prefix: str, parser: argparse.ArgumentParser) -> None:
        for name, sub in _subparsers(parser).items():
            if sub.get_default("_alias_for"):  # old top-level name kept for one MINOR (CMDGROUP-01)
                continue
            key = f"{prefix} {name}".strip()
            out[key] = _table(sub)
            walk(key, sub)

    walk("", root)
    # Top-level list of subcommands, including the nested `data fetch` style ones.
    out["subcommands"] = ", ".join(f"`{k}`" for k in out) + "\n"
    return out


SECTION = re.compile(r"^## `viralscan ([^`]+)`(?: and `viralscan ([^`]+)`)?", re.M)
FLAG = re.compile(r"(?<![\w-])(--?[A-Za-z][\w-]*)")
LITERAL = re.compile(r"^`([^`]+)`$")
_EMPTY_DEFAULT = (None, False, argparse.SUPPRESS)


def _split_row(line: str) -> list[str]:
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]


def _same_value(default: object, text: str) -> bool:
    try:
        return float(default) == float(text)
    except (TypeError, ValueError):
        return str(default) == text


def _default_problem(action: argparse.Action, cell: str) -> str | None:
    """Return why a hand-written Default cell contradicts the parser, or None."""
    default = action.default
    plain = cell.strip("*_ ")
    literal = LITERAL.match(cell)
    if literal:
        text = literal.group(1)
        if "<" in text:  # a path template such as <run-dir>/posthoc/x, not a value
            return None
        if default in _EMPTY_DEFAULT:
            # The parser leaves the default to code; the help text must then state the value.
            if text.lower() in (action.help or "").lower():
                return None
            return (
                f"table says {cell}, parser default is {default!r} and its help does not say {text}"
            )
        if isinstance(default, (str, int, float)) and not _same_value(default, text):
            return f"table says {cell}, parser default is {default!r}"
    elif plain.lower() in ("off", "none", "(none)") and default not in _EMPTY_DEFAULT:
        return f"table says {plain!r}, parser default is {default!r}"
    elif plain.lower() == "(required)" and not action.required:
        return "table says required, parser does not require it"
    return None


def check_prose(text: str, root: argparse.ArgumentParser) -> list[str]:
    """Check the hand-written flag tables of each ``## `viralscan ...` `` section against argparse.

    Every flag named in a table row must exist on that section's parser, and a single-literal
    Default cell must equal the parser default. Generated regions are skipped.
    """
    text = REGION.sub(lambda m: "\n" * m.group(0).count("\n"), text)  # keep line numbers
    subs: dict[str, argparse.ArgumentParser] = {}

    def walk(prefix: str, parser: argparse.ArgumentParser) -> None:
        for name, sub in _subparsers(parser).items():
            subs[f"{prefix} {name}".strip()] = sub
            walk(f"{prefix} {name}".strip(), sub)

    walk("", root)
    problems: list[str] = []
    parsers: list[argparse.ArgumentParser] = []
    columns: list[str] = []
    for no, line in enumerate(text.splitlines(), 1):
        heading = SECTION.match(line)
        if heading:
            names = [n for n in heading.groups() if n]
            missing = [n for n in names if n not in subs]
            problems += [
                f"line {no}: heading names unknown command `viralscan {n}`" for n in missing
            ]
            parsers = [subs[n] for n in names if n in subs]
            columns = []
            continue
        if line.startswith("## "):
            parsers, columns = [], []
            continue
        if not parsers or not line.startswith("|"):
            columns = [] if not line.startswith("|") else columns
            continue
        cells = _split_row(line)
        if cells[0] in ("Flag", "Argument/flag"):
            columns = cells
            continue
        if not columns or set(cells[0]) <= set("-: "):
            continue
        flags = FLAG.findall(" ".join(re.findall(r"`([^`]*)`", cells[0])))
        if "Short" in columns:
            flags += FLAG.findall(cells[columns.index("Short")])
        if not flags or not cells[0].startswith("`-"):
            continue
        actions = {}
        for flag in flags:
            found = [a for p in parsers for a in p._actions if flag in a.option_strings]
            if not found:
                problems.append(
                    f"line {no}: `{flag}` is not a flag of `viralscan {' / '.join(subs_name(subs, parsers))}`"
                )
            else:
                actions[flag] = found[0]
        if "Default" in columns and actions:
            action = next(iter(actions.values()))
            cell = cells[columns.index("Default")] if len(cells) > columns.index("Default") else ""
            why = _default_problem(action, cell)
            if why:
                problems.append(f"line {no}: `{flags[0]}`: {why}")
    return problems


def subs_name(
    subs: dict[str, argparse.ArgumentParser], parsers: list[argparse.ArgumentParser]
) -> list[str]:
    return [n for n, p in subs.items() if p in parsers]


def render(text: str, generated: dict[str, str]) -> str:
    def sub(m: re.Match) -> str:
        name = m.group("name")
        if name not in generated:
            raise SystemExit(f"unknown generated region: {name}")
        return m.group(1) + "\n" + generated[name] + "\n" + m.group(4)

    return REGION.sub(sub, text)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="exit 1 if the doc is out of date")
    args = ap.parse_args()
    current = DOC.read_text(encoding="utf-8")
    new = render(current, tables())
    if args.check:
        from viralscan._internal.menu import build_parser

        problems = check_prose(current, build_parser())
        for problem in problems:
            print(f"{DOC.name}: {problem}", file=sys.stderr)
        if new != current:
            print(f"{DOC} is stale; run: python scripts/gen_cli_reference.py", file=sys.stderr)
        return 1 if problems or new != current else 0
    DOC.write_text(new, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
