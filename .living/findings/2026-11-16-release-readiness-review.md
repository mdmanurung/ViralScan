# Release-readiness review, 2026-11-16

SHA reviewed: 9f12b93 (`codex/kbparams-guide`; main is ed7da79). Read-only; no commit.
Evidence: tests run by me; code claims read by four read-only agents, three re-verified by me
(`run_safety.py:161,375`, no `kb_params` in `run_safety.py`, `CHANGELOG.md:147`).
Science claims: unsupported: no inspected figure. No repro result file was opened by me.

## Gates run
- pytest, env viralscan_test_full, 6+2 foreground chunks: 5,662 passed, 5 skipped, 61 deselected
  (network/integration/research), 0 failed. Integration marker not run. Host load average ~70.
- ruff check, ruff format --check, mypy on tracked files: clean. 41 ruff errors exist only in
  untracked `curation/by-result|by-type` (local link farm; never commit).

## Would force a behaviour change after release (major-revision risk)
1. G3 protocol is `draft`, no G5 result. Headline defaults are fixture-validated only:
   `infected_min_molecules` 1.0 -> 2.0 (2026-11-09; cell-level effect not measured),
   host-conservative allocation, evidence tiers (no calibration), programme/mixed veto
   (held-out gate open), `detection_min_cells`=1 so one 2-molecule cell sets `detected`.
   `DEFAULTS_STATUS` is still `provisional` (`run_safety.py:90`). Closing gate: G3 freeze, G5 truth panel.
2. Run-fingerprint contract is not release-stable. `viralscan_version` is hashed, so `--resume`
   is refused across any version bump. `_OMIT_AT_DEFAULT` reads live parser defaults, so any later
   default change invalidates old runs. `--kb-params` (default "off") is hashed, contradicting the
   KBPARAMS-01 row ("fingerprint keys unchanged").
3. Nothing is published. Image audit failed before push; RC-02, RC-04, STB-02, REL-15 are owner-gated.
   Author list and citation order (pyproject/CFF list one person; git shows more) cannot be undone
   after first public tag.
4. Policy not implemented: no deprecation mechanism; behaviour changes of 2026-11-09/10
   (INFECTED-MINMOL-02, STRAND-EXPLICIT-01, HOSTFILTER-ONLIST-01, KBPARAMS-01) are absent from
   CHANGELOG/migration; `CHANGELOG.md:147` still says default 1.0; no stable Python API boundary.
5. Claims gate not enforced (DOC-09/10 `[~]`); manuscript is a placeholder; 3 of 10 registry claims validated.

## Fixable in 3.0.x
1. `docs/PUBLICATION_READINESS*.md` (v2.5, 557/582 tests, old AUROCs) contradict rc1: delete or banner.
2. README/quickstart `run` examples omit `--strand` (now required unless tchem confirms 3').
3. Extra `full` has no kb-python; snakemake marker skips py3.10; README "195 pre-bundled GTFs" vs wheel with no GTFs.
4. 3.13 and macOS undeclared; core deps unpinned; `pyBigWig` in no extra.
5. EM non-convergence has no user-facing warning; run-manifest schema `additionalProperties: true`;
   no single limitations page.

## Not verified
Integration tests, wheel contents, clean install, DOI resolution, repro result files, CI on this SHA.
