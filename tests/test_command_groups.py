"""Grouped CLI verbs (3.0 clean CLI: no flat legacy aliases)."""

from __future__ import annotations

import pytest

from viralscan import menu, posthoc_record, rundir
from viralscan.cli.parsers import COMMAND_GROUPS, parse_args

# group path -> (canonical internal verb, minimal argv after the path that parses)
CASES = {
    "data fetch": ("data-fetch", []),
    "data fetch-sra": ("fetch-sra", ["SRR12682296", "-o", "out"]),
    "evidence run": ("evidence", ["--run-dir", "r", "--viral-fasta", "v.fa", "--virus", "EBV"]),
    "evidence plot": ("evidence-plot", ["--evidence-dir", "ev"]),
    "check chemistry": ("check-chemistry", ["--r1", "a", "--r2", "b", "-i", "i", "-t", "t"]),
    "check whitelist": ("check-whitelist", ["--r1", "a", "-w", "w", "-x", "10xv3"]),
    "check run": ("validate-run", ["--run-dir", "r"]),
    "check env": ("doctor", []),
    "discover run": ("discover", ["--run-dir", "r", "--kraken2-db", "db"]),
    "discover collapse": ("discover-collapse", ["d", "--rank", "genus"]),
    "discover states": ("discover-states", ["d", "--run-dir", "r"]),
    "rerun multimap": ("rerun-multimap", ["--run-dir", "r", "--multimap-method", "em"]),
    "rerun programs": ("rerun-programs", ["--run-dir", "r"]),
    "rerun hostresponse": ("hostresponse", ["--run-dir", "r", "--host-h5ad", "h"]),
    "build ref": ("build-ref", ["--host", "human", "-o", "o"]),
    "build translated-index": (
        "translated-index",
        ["--proteins-dir", "p", "--host-mask", "m", "-o", "o"],
    ),
    "build star-index": (
        "star-index",
        [f"--{n}=x" for n in ("host-fasta", "host-gtf", "viral-fasta", "viral-gtf", "output")],
    ),
    "dev host-loss": ("host-loss", ["--run-dir", "r", "--truth", "t"]),
}

REMOVED_FLAT_ALIASES = [
    "fetch-sra",
    "evidence-plot",
    "check-chemistry",
    "check-whitelist",
    "validate-run",
    "doctor",
    "discover-collapse",
    "discover-states",
    "rerun-multimap",
    "rerun-programs",
    "hostresponse",
    "build-ref",
    "translated-index",
    "star-index",
    "host-loss",
]


def test_every_group_word_is_covered():
    listed = {f"{g} {w}" for g, words in COMMAND_GROUPS.items() for w in words}
    assert listed == set(CASES)


@pytest.mark.parametrize("path", CASES)
def test_group_path_dispatches_to_the_canonical_verb(path):
    verb, rest = CASES[path]
    args = parse_args([*path.split(), *rest])
    assert args._subcommand == verb
    assert getattr(args, "_alias_for", None) is None


@pytest.mark.parametrize("alias", REMOVED_FLAT_ALIASES)
def test_removed_flat_aliases_are_rejected(alias):
    with pytest.raises(SystemExit) as exc:
        parse_args([alias])
    assert exc.value.code == 2


def test_bare_discover_without_subcommand_is_usage_error():
    with pytest.raises(SystemExit) as exc:
        parse_args(["discover", "--run-dir", "r", "--kraken2-db", "db"])
    assert exc.value.code == 2


def test_bare_evidence_without_subcommand_is_usage_error():
    with pytest.raises(SystemExit) as exc:
        parse_args(["evidence", "--run-dir", "r"])
    assert exc.value.code == 2


def test_keyed_on_the_canonical_verb():
    assert "rerun-programs" in rundir.SAMPLE_VERBS
    for path in ("evidence run", "rerun programs", "rerun hostresponse", "dev host-loss"):
        verb, _ = CASES[path]
        assert verb in rundir.SAMPLE_VERBS
        assert verb in posthoc_record.VERBS


@pytest.mark.parametrize("group", sorted(COMMAND_GROUPS))
def test_group_without_command_is_a_usage_error(group):
    with pytest.raises(SystemExit) as exc:
        menu._run_subcommand(parse_args([group]))
    assert exc.value.code == 2


def test_help_lists_grouped_commands_only(capsys):
    with pytest.raises(SystemExit):
        parse_args(["--help"])
    out = capsys.readouterr().out
    assert "check chemistry" in out
    assert "data fetch-sra" in out
    assert "evidence run" in out
    assert "evidence plot" in out
    assert "  validate-run" not in out
    assert "  evidence-plot" not in out
    assert "  fetch-sra" not in out
    assert "dev" not in out.split("Subcommands:")[1].split("Recommended")[0]


def test_removed_option_is_named_under_the_group_path(capsys):
    with pytest.raises(SystemExit) as exc:
        parse_args(["rerun", "hostresponse", "--run-dir", "r", "--host-h5ad", "h", "-o", "x"])
    assert exc.value.code == 2
    assert "viralscan rerun hostresponse: error: -o was removed; use --run-dir" in (
        capsys.readouterr().err
    )


@pytest.mark.parametrize("old", ["doctor", "validate-run", "detect-chemistry", "build-ref"])
def test_a_removed_command_names_its_replacement(old, capsys):
    """E2E-DOCS-01: the docs said old names still worked; the error named no replacement."""
    with pytest.raises(SystemExit):
        parse_args([old])
    assert "was removed; use 'viralscan " in capsys.readouterr().err
