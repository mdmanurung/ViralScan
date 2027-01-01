# Developer guide

This guide summarizes ViralScan's codebase architecture, generated
documentation contracts, and release quality gates for contributors and
maintainers. For environment setup, pre-commit hook installation, and
continuous integration (CI) commands, see
[CONTRIBUTING.md](https://github.com/mdmanurung/ViralScan/blob/main/CONTRIBUTING.md)
on GitHub.

## Codebase architecture

ViralScan separates its compact, stable public interface from internal workflow
and analysis modules (see {doc}`/api` and {doc}`/release_policy`):

```text
src/viralscan/
├── __init__.py          # Stable public exports (__all__, __version__)
├── __main__.py          # Console entry point (`viralscan`)
├── run.py               # Run, open_run, open_runs, list_samples
├── references.py        # Public reference-building & fetch helpers
├── errors.py            # ViralScanError, RunOpenError, ViralScanDataError
├── Snakefile            # Single-cell Snakemake 9 workflow DAG
├── data/                # Packaged taxonomy, catalogues, gene programmes, demo FASTQs
├── schemas/v3/          # JSON schemas & H5AD/table column contracts
├── templates/           # Self-contained HTML report & igv.js templates
├── _skills/             # Bundled agent skill (`ViralScan-install-skills`)
└── _internal/           # Private CLI parsers, science modules, Snakemake scripts
    ├── cli/             # Grouped argparse definitions & REMOVED_NO_EFFECT registry
    ├── scripts/         # Per-rule execution scripts (detection, hostresponse, ...)
    └── *.py             # multimapping, sensitivity, super_expressor, bulk, evidence, ...
```

## Generated docs and contract gates

Pull requests must pass automated checks that keep generated reference pages,
distribution manifests, and deterministic output digests synchronized:

| Gate | Tool / script | Enforced contract |
|---|---|---|
| Lint & formatting | `ruff` | Code style, import ordering, bugbear, and pyupgrade checks (100-character line limit) |
| Static typing | `mypy src/viralscan` | Static type checking targeting Python 3.11 with strict checking on core internal modules |
| CLI reference sync | `scripts/gen_cli_reference.py` | Regenerates {doc}`/cli_reference` directly from argparse CLI definitions |
| Version agreement | `scripts/check_versions.py` | Verifies version agreement across the package, `CITATION.cff`, `Dockerfile`, and conda recipe |
| Data governance | `scripts/check_data_governance.py` | Blocks private sample identifiers, unpinned raw datasets, and unapproved repository artefacts |
| Ship-scope & size | `scripts/check_ship_scope.py`, `scripts/check_dist_size.py` | Verifies exact wheel, sdist, and Docker file inventories against `MANIFEST.in` and the ship-scope manifest |
| Strict docs build | `sphinx-build -W -E -a -b html` | Enforces zero Sphinx warnings, valid intersphinx resolution, and zero broken internal or external links |

```bash
# Quick local quality sweep
ruff check .
mypy src/viralscan
PYTHONPATH=src python scripts/check_versions.py
PYTHONPATH=src python scripts/check_data_governance.py
pixi run -e docs docs
```

## Testing tiers

```bash
# Fast unit suite (default: excludes network, integration, and research markers)
PYTHONPATH=src pytest tests/ -q

# Byte-identical regression digests across CLI, multimapping, detection, and bulk
PYTHONPATH=src pytest tests/test_byte_identical_outputs.py -v

# Full-tool integration suite (requires kb, kallisto, bustools, STAR, minimap2, samtools, R)
PYTHONPATH=src pytest -m "integration and not network" -v
```

See [ci.yml](https://github.com/mdmanurung/ViralScan/blob/main/.github/workflows/ci.yml)
for the complete test matrix, vignette execution workflow, and lock-replay
commands run on pull requests.

## Documentation & ship-scope checklist

When adding a new documentation page or static asset under `docs/`:

1. Add the page to a `toctree` directive (keep external `https://` URLs out of
   the root `toctree`; link them through cards or prose instead).
2. Add an `include` entry for the file in `MANIFEST.in`.
3. Register the exact path in the repository ship-scope manifest (listing
   Markdown pages under both sdist members and public documentation).
4. Record the addition in the
   [Changelog](https://github.com/mdmanurung/ViralScan/blob/main/CHANGELOG.md)
   under `## [Unreleased]` (and in `PLAN.md` for maintainer-tracked milestones).
5. Verify the build with strict Sphinx HTML (`-W -E -a -b html`) and the
   documentation and manifest test suites:

```bash
sphinx-build -W -E -a -b html docs /tmp/vs-docs
PYTHONPATH=src pytest \
  tests/test_docs_sources.py \
  tests/test_docs_consistency.py \
  tests/test_docs_review_2026_12.py \
  tests/test_docs_cli_drift.py \
  tests/test_manifest_matches_ship_scope.py
```
