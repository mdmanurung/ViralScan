"""Docs must agree with the CLI and the code (PLAN DOC-09 package side, DOC-10 consistency).

``test_cli_reference_parity`` covers the tables of ``docs/cli_reference.md``. These tests cover the
other public docs and the hand-written prose: command lines, flag names, stated defaults, the
multimap default, output file names, and the pinned tool versions. Each check has a self-test
that feeds it a wrong sentence and expects a failure, so the check cannot go silent.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pytest

from viralscan._internal import contract
from viralscan._internal.defaults import (
    DEFAULT_MULTIMAP_METHOD,
    MULTIMAP_METHOD_ALIASES,
    MULTIMAP_METHODS,
)
from viralscan._internal.menu import build_parser

ROOT = Path(__file__).resolve().parents[1]
# Plans, audits and the manuscript draft describe history, not the shipped CLI.
HISTORY = ("PUBLICATION", "ROADMAP", "IMPLEMENTATION", "manuscript")
INTERNAL_DOC_DIRS = {
    "plans",
    "reviews",
    "handoffs",
    "superpowers",
    "vignettes",
    "_build",
    "install_runs",
}
DOC_FILES = (
    [ROOT / "README.md"]
    + [
        p
        for p in sorted((ROOT / "docs").rglob("*.md"))
        if not any(h in p.name for h in HISTORY)
        and not (set(p.relative_to(ROOT / "docs").parts[:-1]) & INTERNAL_DOC_DIRS)
    ]
    + sorted((ROOT / "src" / "viralscan" / "_skills" / "data").rglob("*.md"))
)
# migration.md lists removed flags and old command names on purpose.
LIVE_FILES = [p for p in DOC_FILES if p.name != "migration.md"]

#: Flags that belong to other tools or to scripts, or that a doc names as removed.
NOT_VIRALSCAN_FLAGS = {
    "--aa": "kb ref / kb count",
    "--parity": "kb count",
    "--list": "kb --list",
    "--overwrite": "kb ref / kb count",
    "--small-thresh": "alevin-fry quant (named as the analogue of --multimap-af-small-thresh)",
    "--split-files": "fasterq-dump",
    "--include-technical": "fasterq-dump",
    "--genome": "STAR",
    "--sjdb": "STAR",
    "--run": "STAR --runMode / --runThreadN fragments",
    "--limit": "STAR --limitGenomeGenerateRAM fragments",
    "--solo": "STAR --soloStrand fragments",
    "--secondary": "minimap2 --secondary=no",
    "--out": "STAR / script --out",
    "--check": "scripts/gen_cli_reference.py, scripts/panel_integrity.py, pip",
    "--prefix": "scripts/install_tchem.py, conda",
    "--strip-components": "tar",
    "--unlock": "snakemake",
    "--bind": "apptainer",
    "--build-context": "docker buildx",
    "--extra-index-url": "pip",
    "--pre": "pip",
    "--rm": "docker run",
    "--cellranger": "tchem fetch_whitelists.sh",
    "--raw": "scripts/panel_integrity.py",
    "--gtf-manifest": "scripts/panel_integrity.py",
    "--ec-summary": "scripts/panel_integrity.py",
    "--max-ec-size": "scripts/panel_integrity.py",
    "--max-discarded-ecs": "scripts/panel_integrity.py",
    "--tier2": "scripts/swap_check.py",
    "--anello-star-only": "scripts/build_bundled_panel_ref.py",
    "--denominator": "scripts/super_expressors.py (ViralScan-reproducibility)",
    "--report-minimizer-data": "Kraken2",
    "--job-name": "sbatch",
    "--partition": "sbatch",
    "--cpus-per-task": "sbatch",
    "--mem": "sbatch",
    "--time": "sbatch",
    "--no-": "prose: the `--no-` form of a boolean flag",
    "--f1": "removed flag, named in cli_reference as removed",
    "--se-threshold": "removed flag, named in cli_reference as removed",
    "--multimap-primary-call": "removed flag, named in cli_reference as removed",
    "--agent": "ViralScan-install-skills",
    "--dest": "ViralScan-install-skills",
    "--print-path": "ViralScan-install-skills",
}

FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9-]*)")


def _parsers() -> dict[tuple[str, ...], argparse.ArgumentParser]:
    out: dict[tuple[str, ...], argparse.ArgumentParser] = {}

    def walk(parser: argparse.ArgumentParser, path: tuple[str, ...]) -> None:
        out[path] = parser
        for action in parser._actions:
            if isinstance(action, argparse._SubParsersAction):
                for name, sub in action.choices.items():
                    walk(sub, path + (name,))

    walk(build_parser(), ())
    return out


def _options(parser: argparse.ArgumentParser) -> set[str]:
    return {o for a in parser._actions for o in a.option_strings}


def _commands(text: str) -> list[tuple[int, str]]:
    """``(line, command text)`` for each ``viralscan ...`` invocation: shell lines and code spans."""
    lines = text.splitlines()
    found: list[tuple[int, str]] = []
    fenced = False
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.lstrip().startswith("```"):
            fenced = not fenced
            i += 1
            continue
        candidates = []
        if fenced:
            m = re.match(r"\s*(?:\$\s*)?viralscan\s+([a-z].*)", line)
            if m:
                candidates.append(m.group(1))
        else:
            candidates += re.findall(r"`viralscan\s+([a-z][^`]*)`", line)
        for cmd in candidates:
            j = i
            while fenced and cmd.rstrip().endswith("\\") and j + 1 < len(lines):
                j += 1
                cmd = cmd.rstrip()[:-1] + " " + lines[j].strip()
            cmd = re.split(r"\s#|\s[|>]\s", cmd)[0]
            found.append((i + 1, cmd))
            if fenced:
                i = j
        i += 1
    return found


def command_problems(text: str, where: str) -> list[str]:
    parsers = _parsers()
    problems = []
    for no, cmd in _commands(text):
        path: tuple[str, ...] = ()
        tokens = cmd.split()
        for tok in tokens:
            if tok.startswith("-") or tok[0] in "<[{$\"'":
                break
            nxt = path + (tok,)
            has_subs = any(len(k) == len(path) + 1 and k[: len(path)] == path for k in parsers)
            if nxt in parsers:
                path = nxt
            elif has_subs:
                problems.append(f"{where}:{no}: `viralscan {' '.join(path)}` has no `{tok}`")
                break
            else:
                break
        valid = _options(parsers[path]) | _options(parsers[()])
        for tok in tokens:
            flag = tok.split("=")[0].strip("`,.;)(")
            if flag.startswith("--") and FLAG.fullmatch(flag) and flag not in valid:
                if flag in NOT_VIRALSCAN_FLAGS:
                    continue
                problems.append(f"{where}:{no}: `viralscan {' '.join(path)}` has no `{flag}`")
    return problems


def flag_problems(text: str, where: str) -> list[str]:
    known = {o for p in _parsers().values() for o in _options(p)}
    problems = []
    for no, line in enumerate(text.splitlines(), 1):
        for flag in FLAG.findall(line):
            if flag not in known and flag not in NOT_VIRALSCAN_FLAGS:
                problems.append(f"{where}:{no}: `{flag}` is not a flag of any viralscan command")
    return problems


_DEFAULT = re.compile(
    r"`(--[a-z][\w-]*)(?: [A-Z_<>a-z|]+)?`[^.|]{0,80}?"
    r"\b(?:defaults?(?: is| to| of|:)?|\(default)\s*:?\s*`?([-\w./]+)`?",
    re.IGNORECASE,
)


def _numeric(value: object) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def default_problems(text: str, where: str) -> list[str]:
    actions: dict[str, list[argparse.Action]] = {}
    for parser in _parsers().values():
        for a in parser._actions:
            for o in a.option_strings:
                actions.setdefault(o, []).append(a)
    problems = []
    for no, line in enumerate(text.splitlines(), 1):
        for flag, stated in _DEFAULT.findall(line):
            reals = [
                a.default
                for a in actions.get(flag, [])
                if a.default not in (None, False, argparse.SUPPRESS)
            ]
            if not reals:
                continue  # the code resolves the value; cli_reference tables cover those
            if any(
                str(real) == stated
                or (_numeric(real) is not None and _numeric(stated) == _numeric(real))
                for real in reals
            ):
                continue
            problems.append(f"{where}:{no}: `{flag}` doc says {stated}, parser defaults {reals!r}")
    return problems


@pytest.mark.parametrize("path", DOC_FILES, ids=lambda p: p.relative_to(ROOT).as_posix())
def test_documented_command_lines_match_argparse(path: Path) -> None:
    assert command_problems(path.read_text(encoding="utf-8"), path.name) == []


@pytest.mark.parametrize("path", LIVE_FILES, ids=lambda p: p.relative_to(ROOT).as_posix())
def test_every_flag_named_in_the_docs_exists(path: Path) -> None:
    assert flag_problems(path.read_text(encoding="utf-8"), path.name) == []


@pytest.mark.parametrize("path", LIVE_FILES, ids=lambda p: p.relative_to(ROOT).as_posix())
def test_prose_defaults_match_argparse(path: Path) -> None:
    assert default_problems(path.read_text(encoding="utf-8"), path.name) == []


def test_drift_checks_catch_wrong_text() -> None:
    wrong_cmd = "```bash\nviralscan run --no-such-flag 1 \\\n  --cores 4\n```\n"
    assert any("--no-such-flag" in p for p in command_problems(wrong_cmd, "x"))
    assert any("`nope`" in p for p in command_problems("`viralscan check nope --x`", "x"))
    assert any("--run-hostresponse" in p for p in flag_problems("use `--run-hostresponse`", "x"))
    assert default_problems("`--cores N` (default 99)", "x")
    assert not default_problems("`--cores N` (default 6)", "x")
    assert not default_problems("`--min-counts` (default 10.0)", "x")
    assert default_problems("`--min-counts` (default 999)", "x")


# --- multimap default ----------------------------------------------------------------------

_VALUE = re.compile(r"--multimap-method[ =]`?([a-z][a-z-]*)")
_DEFAULT_CLAIM = (
    re.compile(r"`([a-z][a-z-]*)`(?: \([^)]*\))?,? (?:is )?the default(?! before| until)"),
    re.compile(r"default (?:multimap(?:ping)? method )?(?:is )?`([a-z][a-z-]*)`(?! before)"),
)
_HISTORIC = re.compile(r"before|earlier|previous|older|until|restores", re.IGNORECASE)


def multimap_problems(text: str, where: str) -> list[str]:
    valid = set(MULTIMAP_METHODS) | set(MULTIMAP_METHOD_ALIASES)
    default_names = {DEFAULT_MULTIMAP_METHOD} | {
        k for k, v in MULTIMAP_METHOD_ALIASES.items() if v == DEFAULT_MULTIMAP_METHOD
    }
    problems = []
    for no, line in enumerate(text.splitlines(), 1):
        for value in _VALUE.findall(line):
            if value not in valid:
                problems.append(f"{where}:{no}: `{value}` is not a --multimap-method value")
        if _HISTORIC.search(line):
            continue
        for pattern in _DEFAULT_CLAIM:
            for name in pattern.findall(line):
                if name in valid and name not in default_names:
                    problems.append(
                        f"{where}:{no}: `{name}` is called the default; the default is "
                        f"`{DEFAULT_MULTIMAP_METHOD}`"
                    )
    return problems


@pytest.mark.parametrize("path", LIVE_FILES, ids=lambda p: p.relative_to(ROOT).as_posix())
def test_multimap_method_wording(path: Path) -> None:
    assert multimap_problems(path.read_text(encoding="utf-8"), path.name) == []


def test_multimap_wording_check_catches_wrong_text() -> None:
    assert multimap_problems("`host-conservative` is the default", "x")
    assert multimap_problems("The default multimap method is `equal`.", "x")
    assert multimap_problems("pass `--multimap-method fancy`", "x")
    assert not multimap_problems("`host-conservative-em-cell-af` is the default", "x")
    assert not multimap_problems("`host-conservative`, the default before 2026-12-01", "x")


# --- output file names ---------------------------------------------------------------------

_EXT = r"(?:tsv|json|h5ad|png|pdf|csv|bam|bai|fa|fasta|gtf|txt|yaml|html|gz|mtx|log|bus|svg)"
#: Names a doc mentions that the package does not write: inputs, examples, repro or repo files.
NOT_PACKAGE_OUTPUTS = {
    "<run>_R2.fastq.gz": "example input",
    "sample_R1.fastq.gz": "example input",
    "Torque_teno_virus_NC_002076.gtf": "example input",
    "Human_herpesvirus_1_gene_weights.csv": "example of the templated per-virus name",
    "evidence/coverage_map.VIRUS|VIRAL_GENOME.png": "example of the templated name",
    "hpv16_fig/evidence_splice/coverage_map.VIRUS|NC_001526.4.png": "example of the templated name",
    "check_env.json": "tester packet: the user's --json PATH",
    "pool_manifest.tsv": "example input of scripts/swap_check.py",
    "environment.explicit.txt": "generated by conda in the install steps",
    "environment.tools.lock.txt": "repository file listed in reference_licences",
    "tchem-v0.1.0-<target>.tar.gz": "upstream release asset",
    "ref_human_virus/index.idx.build_manifest.json": "built from virus_identity.MANIFEST_SUFFIX",
    "molecule_read_verdicts.tsv.gz": "written by the repro DSR post-processing; the doc says so",
    "molecule_read_verdict_summary.tsv": "written by the repro DSR post-processing; the doc says so",
}


def _source_text() -> str:
    parts = [p.read_text(errors="ignore") for p in (ROOT / "src" / "viralscan").rglob("*.py")]
    parts.append((ROOT / "src" / "viralscan" / "Snakefile").read_text())
    return "\n".join(parts)


def filename_problems(text: str, where: str, source: str) -> list[str]:
    problems = []
    suffix = re.compile(rf"\.{_EXT}(?:\.gz)?$")
    for no, line in enumerate(text.splitlines(), 1):
        for token in re.findall(r"`([^`\s]+)`", line):
            if not suffix.search(token) or token in NOT_PACKAGE_OUTPUTS:
                continue
            if token.startswith(("-", ".")) or re.match(
                r"(curation|docs|analysis|src|data|ViralScan-reproducibility)/", token
            ):
                continue  # repository paths and inputs, not run outputs
            raw = token.rstrip("/").split("/")[-1]
            base = re.sub(r"<[^>]*>|\{[^}]*\}|\*", "", raw)
            stem = suffix.sub("", base)
            # A templated name is built from pieces: its literal tail after the last placeholder
            # must still appear in the code.
            tail = re.split(r"<[^>]*>|\{[^}]*\}|\*", raw)[-1] if base != raw else base
            if len(stem) < 3 or base in source or stem in source or (tail and tail in source):
                continue
            problems.append(f"{where}:{no}: `{token}` appears nowhere in the package code")
    return problems


@pytest.mark.parametrize("path", LIVE_FILES, ids=lambda p: p.relative_to(ROOT).as_posix())
def test_documented_output_files_exist_in_code(path: Path) -> None:
    problems = filename_problems(path.read_text(encoding="utf-8"), path.name, _source_text())
    assert problems == []


def test_filename_check_catches_an_invented_file() -> None:
    bad = "The run writes `totally_invented_table.tsv` and `viral_summary.tsv`."
    problems = filename_problems(bad, "x", _source_text())
    assert len(problems) == 1 and "totally_invented_table.tsv" in problems[0]


# --- pinned versions -----------------------------------------------------------------------


def test_tchem_pins_in_docs_match_code() -> None:
    from viralscan._internal.tchem import PINNED_VERSION

    install = (ROOT / "scripts" / "install_tchem.py").read_text()
    sha = dict(re.findall(r'"([a-z0-9_-]+-[a-z-]+)":\s*"([0-9a-f]{64})"', install))
    assert re.search(rf'VERSION = "{re.escape(PINNED_VERSION)}"', install)
    installation = (ROOT / "docs" / "installation.md").read_text()
    assert f"**v{PINNED_VERSION}**" in installation
    for target, digest in sha.items():
        assert f"`{target}` | `{digest}`" in installation, f"{target} digest drifted"
    assert installation.count(f"tchem-v{PINNED_VERSION}-") >= len(sha)
    assert f"{PINNED_VERSION} expected" in (ROOT / "docs" / "quickstart.md").read_text()
    assert f"not {PINNED_VERSION}" in installation
    assert f"tchem v{PINNED_VERSION}" in (ROOT / "Dockerfile").read_text()
    assert sha["x86_64-unknown-linux-musl"] in (ROOT / "Dockerfile").read_text()


def test_release_policy_pins_match_sources() -> None:
    policy = (ROOT / "docs" / "release_policy.md").read_text()
    from viralscan import __version__

    assert f"`{__version__}`" in policy
    env = (ROOT / "environment.yml").read_text()
    for name, label in [
        ("kb-python", "`kb-python`"),
        ("kallisto", "kallisto"),
        ("bustools", "bustools"),
        ("star", "STAR"),
        ("snakemake", "snakemake"),
    ]:
        pinned = re.search(rf"^\s*- {name}=([\w.]+)", env, re.M).group(1)
        assert f"{label} {pinned}" in policy, f"release_policy.md: {name} {pinned}"
    ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
    matrix = re.search(r"python-version: \[([^\]]*)\]", ci).group(1)
    assert "3.11 and 3.12" in policy and [v.strip('" ') for v in matrix.split(",")] == [
        "3.11",
        "3.12",
    ]
    assert f"JSON `schema_version` `{contract.SCHEMA_VERSION}`" in policy
    assert f"`count_schema_version` `{contract.COUNT_SCHEMA_VERSION}`" in policy
    assert f"output layout {contract.LAYOUT_VERSION}" in policy
    supported = ", ".join(map(str, contract.SUPPORTED_LAYOUT_VERSIONS[:-1]))
    assert f"layouts {supported} and {contract.SUPPORTED_LAYOUT_VERSIONS[-1]}" in policy
    assert f"inventory schema `{contract.INVENTORY_SCHEMA_VERSION}`" in policy
