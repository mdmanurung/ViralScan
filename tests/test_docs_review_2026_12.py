"""Docs claims from review 2026-12-24 (unit docs) must match the code."""

import json
import re
from pathlib import Path

from viralscan._internal.cli.parsers import REMOVED_COMMANDS

ROOT = Path(__file__).resolve().parents[1]


def _read(rel: str) -> str:
    return (ROOT / rel).read_text()


def test_readme_install_lines_work_for_a_release_candidate():
    # docs-1: rc tags go to TestPyPI and never advance the :latest image.
    text = _read("README.md")
    assert "ghcr.io/mdmanurung/viralscan:latest" not in text
    assert "test.pypi.org" in text


def test_readme_evidence_is_a_group_and_scope_pages_are_linked():
    # docs-13
    text = _read("README.md")
    assert "`viralscan evidence`" not in text
    for page in ("docs/scope.md", "docs/faq.md", "docs/release_policy.md"):
        assert f"https://github.com/mdmanurung/ViralScan/blob/main/{page})" in text, page


def test_readme_has_no_relative_links_for_pypi_rendering():
    text = _read("README.md")
    # Strip fenced code blocks before scanning markdown link targets.
    body = re.sub(r"```.*?```", "", text, flags=re.S)
    targets = re.findall(r"\]\(([^)]+)\)", body)
    assert targets
    bad = [t for t in targets if not t.startswith(("https://", "http://", "#"))]
    assert not bad, f"README.md has relative links that break on PyPI: {bad}"


def test_current_docs_do_not_use_stale_3x_release_line_wording():
    opt = _read("docs/reference/outputs/optional_arms.md")
    assert "Before 3.0.0b1" not in opt
    assert "until 3.1.0" not in opt
    ev = _read("docs/reference/outputs/evidence_and_qc.md")
    assert "tier in 3.0" not in ev
    policy = _read("docs/release_policy.md")
    assert "`>=3.11,<3.13`" in policy


def test_pip_tier_names_the_native_tools_build_ref_and_evidence_need():
    # docs-5: build ref exits 2 without kb and dustmasker; evidence run needs
    # minimap2 and samtools.
    head = _read("docs/installation.md").split("## Conda", 1)[0]
    assert "No Snakemake or native tools needed" not in head
    for word in ("--no-kb-ref", "--no-mask", "minimap2", "samtools"):
        assert word in head, word
    readme = _read("README.md")
    assert "--no-kb-ref" in readme


def test_removed_command_table_exists_where_cli_reference_points():
    # docs-3: cli_reference links to a table in the release policy.
    policy = _read("docs/release_policy.md")
    section = policy.split("(upgrading-2x)=", 1)[1].split("\n## ", 2)[1]
    for old, new in REMOVED_COMMANDS.items():
        assert f"`{old}`" in section and f"`{new}`" in section, old


def test_defaults_status_wording_is_not_tied_to_the_3_0_line():
    # docs-10: the package is 1.0.0rc1; the status changes when G5 closes.
    for rel in ("docs/reference/outputs/core_tables.md", "docs/results.md"):
        text = _read(rel)
        assert "3.0.0.devN" not in text, rel
        assert "bN" not in text and "rcN" not in text, rel
    assert "final from rc" not in _read("src/viralscan/_internal/run_safety.py")
    for rel in ("README.md", "docs/scope.md"):
        assert "provisional" in _read(rel), rel


def test_anello_align_docs_say_the_index_build_needs_a_checkout():
    # docs-12: scripts/build_bundled_panel_ref.py is not in the sdist or wheel.
    text = _read("docs/reference/outputs/optional_arms.md")
    assert "git checkout" in text


def test_changelog_explains_the_pre_rename_headings_and_dead_links():
    # docs-4
    text = _read("CHANGELOG.md")
    assert "never released under those numbers" in text
    for gone in ("docs/ROADMAP.md", "docs/migration.md", "docs/IMPLEMENTATION_PLAN.md"):
        assert not (ROOT / gone).exists()
        assert gone not in text, gone


def test_contributing_names_the_generators_and_the_plan_rule():
    # docs-14
    text = _read("CONTRIBUTING.md")
    for word in ("gen_cli_reference.py", "check_versions.py", "PLAN.md"):
        assert word in text, word


def test_multimapping_vignette_does_not_teach_em_global_as_the_example():
    # docs-15
    nb = json.loads(_read("docs/vignettes/multimapping_correction.ipynb"))
    cells = {i: "".join(c["source"]) for i, c in enumerate(nb["cells"])}
    how_to = next(s for s in cells.values() if "choosing the method" in s)
    assert "--multimap-method em-global" not in how_to
    assert "--multimap-method em-cell" in how_to
    assert "stop-rule" in how_to


def test_enrichment_vignette_names_the_supported_api_and_the_barcode_rule():
    # docs-8
    nb = json.loads(_read("docs/vignettes/cell_type_enrichment.ipynb"))
    text = "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "markdown")
    assert "viralscan.enrichment` API" not in text
    assert "Run.enrichment" in text
    assert "exactly (including any `-1` suffix)" not in text
    mm = json.loads(_read("docs/vignettes/multimapping_correction.ipynb"))
    first = "".join(mm["cells"][0]["source"])
    assert "`viralscan.multimapping.em_gene_abundances`" not in first


def test_cli_reference_default_column_reads_the_help_default():
    # docs-7: argparse default None with 'Default: N' in the help is not '(none)'.
    stated = re.compile(r"[Dd]efault: -?\d+(?:\.\d+)?[).]")
    bad = []
    for line in _read("docs/cli_reference.md").splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) > 3 and cells[2] == "*(none)*" and stated.search(cells[3]):
            bad.append(cells[1])
    assert not bad, bad
