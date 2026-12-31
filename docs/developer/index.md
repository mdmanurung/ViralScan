# Developer guide

This section summarizes ViralScan's codebase layout, contract generators, and
release-quality gates for contributors and maintainers. For the full setup,
hook installation, and CI command flags, see
[CONTRIBUTING.md](https://github.com/mdmanurung/ViralScan/blob/main/CONTRIBUTING.md)
on GitHub.

## Codebase architecture

ViralScan strictly separates its small stable public facade from workflow
implementation internals (see {doc}`/api` and {doc}`/release_policy`):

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

Every pull request keeps generated references, package manifests, and
deterministic output digests synchronized:

| Gate | Tool / script | Enforced contract |
|---|---|---|
| Lint & formatting | `ruff` | Style, imports, bugbear, pyupgrade (line length 100) |
| Static typing | `mypy src/viralscan` | Python 3.11 target; strict typing on core internal modules |
| CLI reference sync | `scripts/gen_cli_reference.py` | Regenerates {doc}`/cli_reference` directly from argparse definitions |
| Version agreement | `scripts/check_versions.py` | Synchronizes package version, `CITATION.cff`, `Dockerfile`, and conda recipe |
| Data governance | `scripts/check_data_governance.py` | Blocks private sample IDs, unpinned raw data, and unapproved artifacts |
| Ship-scope & size | `scripts/check_ship_scope.py`, `scripts/check_dist_size.py` | Exact wheel, sdist, and Docker inventory against `MANIFEST.in` and the ship-scope manifest |
| Strict docs build | `sphinx-build -W -E -a -b html` | Zero Sphinx warnings, clean intersphinx, zero broken internal or external links |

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
for the full matrix, vignette execution, and lock-replay commands run on pull requests.

## Documentation & ship-scope checklist

When adding a new documentation page or static asset under `docs/`:

1. Add the file to a `toctree` (keep external `https://` links out of the root
   toctree; link them via cards or prose).
2. Add an `include` line for the file in `MANIFEST.in`.
3. Register the exact path in the repository ship-scope manifest (both sdist
   members and public docs for Markdown files).
4. Record the change in [Changelog](https://github.com/mdmanurung/ViralScan/blob/main/CHANGELOG.md)
   under `## [Unreleased]` (and in `PLAN.md` for maintainer-tracked milestones).
5. Verify with strict Sphinx HTML (`-W -E -a -b html`) and the docs/manifest test suites:

```bash
sphinx-build -W -E -a -b html docs /tmp/vs-docs
PYTHONPATH=src pytest \
  tests/test_docs_sources.py \
  tests/test_docs_consistency.py \
  tests/test_docs_review_2026_12.py \
  tests/test_docs_cli_drift.py \
  tests/test_manifest_matches_ship_scope.py
```
