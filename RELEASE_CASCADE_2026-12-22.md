# ViralScan release cascade (plan only, nothing implemented)

Written 2026-12-22 from files read in this checkout (`main` at `42c39200`, version `1.0.0rc1`).
No analysis output or figure was inspected. Scientific results live in the sibling repo
`ViralScan-reproducibility`, which I did not read, so every result claim below is "cannot tell".
Paths in the Status column are the evidence for that status.

## 1. Scope paragraph

ViralScan quantifies viral RNA at single-cell level from paired-end scRNA-seq FASTQs. It builds a combined
host + virus kallisto index, counts corrected (barcode, UMI) molecules with `kb-python`, allocates ambiguous
molecules (default `host-conservative-em-cell-af`), calls cells with EmptyDrops on the host transcriptome, and
reports per-virus and per-cell tables with LOD95 sensitivity (`README.md`, `docs/results.md`). Intended users are
bioinformaticians running Linux/macOS pipelines (`pyproject.toml`: Python >= 3.11; full toolchain linux-64 only,
`docs/release_policy.md`). Language: Python, Snakemake, R (EmptyDrops). The claim is clear. Two gaps: the
validated data regime (chemistries, depth, donors, 3' vs 5') is not stated in one place (only
`docs/reference_panel.md` "Known limitations" and `docs/installation.md` chemistry rules), and the release line
is renamed (`1.0.0rc1`) while `PLAN.md`, `MAINTAINER_CHECKLIST.md` ("latest stable 3.x") still say 3.0.

## 2. Cascade

Status values: done / partial / missing / cannot tell. R = required, r = recommended.

### Stage A: claims and scope

| ID | Step | Why (goal) | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| A1 | Settle release name and version across all files (1.0.0rc1 vs 3.0.0 text) | friendly | none | `scripts/check_versions.py` passes; `rg "3\.0\.0"` finds only history | CI log, grep output | partial: `PLAN.md` rows `RENAME-1.0-01`, `DOCS-RECONCILE-1.0-01` are `[~]`; `MAINTAINER_CHECKLIST.md` still says 3.x | R |
| A2 | One "scope and non-use" page: question answered, assumptions, supported chemistries, depth, donor and cell counts, 3'/5', missing modalities, when not to use | scientific, friendly | A1 | each limit traces to a test or a validation row; linked from README | `docs/scope.md` (new), docs-check CI | done 2026-12-22 as `docs/scope.md` (unreviewed by the user) | R |
| A3 | State the unit of replication (donor) and what cell-level percentages mean | statistical | A2 | `pct_infected_called` doc says it is cell-level, not donor-level | `docs/results.md` | partial: `docs/results.md` defines `pct_infected_called` as a per-cell rate over this run's called cells; the donor-level caveat was missing and is now in `docs/scope.md` (2026-12-22) | R |

Gate A: scope page merged, version strings agree.

### Stage B: software correctness

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| B1 | Full suite on the release SHA, with native tools | scientific | A1 | 0 failed; skips only from `local_only` | pytest chunk log | done 2026-12-22 on `6b9b376e` (code identical to `origin/main` `251c3fe5`): 6662 passed, 6 failed, 9 skipped, 62 deselected in 3 chunks; all 6 failures read the gitignored GTF corpus, whose 393 symlinks in `src/viralscan/data/` point to a deleted repro path (`ViralScan-reproducibility/data/references/gtf/data/`). A copy sits in `benchmark_ref_2026-12-21/_panel_cache/data/`. After relinking the corpus to `benchmark_ref_2026-12-21/_panel_cache/data/`, the 6 tests pass (32 passed, 1 skipped); repeat the full suite on the release SHA | R |
| B2 | Integration CI green after the solver split | scientific | none | `integration` job green on `main` | Actions run | done 2026-12-22: CI run on `main` `251c3fe5` shows `Integration tests (real bioinformatics tools)` success, all 11 jobs success | R |
| B3 | Frozen-output regression tests for counts, allocation and tables | scientific | B1 | golden diff empty | `tests/integration/test_golden_outputs.py`, `tests/_frozen_oracles/` | done | R |
| B4 | Report and cap EM non-convergence | statistical | B1 | note emitted; rate stated in docs | `tests/test_em_nonconvergence_note.py`; 2,510/192,901 cells hit `--multimap-em-max-iter` on EBV (`PLAN.md` `FIRSTRUN-KB`) | partial: note exists; effect of the cap on counts not measured | R |
| B5 | Raise coverage floor from 60% to a measured level | scientific | B1 | `--cov-fail-under` = current minus 2 points | `.github/workflows/ci.yml` L114 | partial | r (cheap guard) |
| B6 | CI on every supported Python and OS | friendly | none | 3.11/3.12 on ubuntu and macOS | `ci.yml` matrix | done | R |

Gate B: B1-B4 pass on the candidate SHA.

### Stage C: statistical robustness (validate before optimising)

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| C1 | Freeze the validation protocol (G3): seeds, factor levels, thresholds, holdout salt | statistical | A2 | signed, hashed protocol; no pre-freeze outcomes on scored sets | protocol file, hash | missing: `PLAN.md` gate dashboard G3 `[ ]`; user act | R |
| C2 | Planted-truth generator and scorer, versioned | statistical | C1 | same seed gives identical FASTQ hashes | `tests/test_generate_truth_panel_real.py` (in repro), `VAL-09` | partial: code in repro; freeze blocked on C1 | R |
| C3 | Null simulations: host-only, host-homology, negative libraries; false-call rate | statistical | C2 | false-call rate with interval at stated thresholds | scorer output, figure | partial: `VAL-03` `[~]`; `docs/vignettes/specificity_true_negative.ipynb` is synthetic and illustrative only | R |
| C4 | Recovery and LOD calibration (probit LOD95, unit-level BCa bootstrap) | statistical | C2 | LOD95 with interval per virus class; `not_reached` reported, never extrapolated | `scripts/v3_lod.py` (repro), `tests/test_v3_lod.py` | partial: estimator done; wiring waits on C1 | R |
| C5 | Allocation method ablation vs simple baselines (unique-only, conservative, em, em-cell-af) on identical truth | statistical | C2 | table of recall, precision, host-virus misallocation per method | scorer output | partial: `tests/test_allocation_science.py` covers mechanics only; head-to-head cannot tell; draft DEV-042 (repro PR #41) | R |
| C6 | Sensitivity to preprocessing, hyperparameters and seeds | statistical | C2 | headline calls stable or the spread is reported | sweep table | missing: seeds and `--emptydrops-seed` default 100 (`PLAN.md` `D-CC-seed`), Kraken2 literals (`D-DISCOVER`) | R |
| C7 | Calibrate `discover`, `translated`, `--anello-align` thresholds | statistical | C2 | thresholds fit on a training set, scored on holdout | calibration report | missing: `DISC-CAL-300` `[ ]` | R if these arms ship as supported; else label experimental |
| C8 | Comparators on the same data and metrics | scientific | C2 | all comparators scored by one scorer | scored bundle | partial: envs and input contracts only (repro PRs #59, #60); no results | R for any superiority claim; r otherwise |
| C9 | Multiple-testing family and null for host-response modelling | statistical | C2 | family named; permutation null calibrated | `tests/test_hostresponse_null.py` (contract tests, synthetic) | partial: calibration on real data cannot tell | r |
| C10 | Freeze defaults (`defaults_status` provisional to final) | friendly, statistical | C3-C6 | every default has a plan row and a measured basis | `run_safety.py`, `DEF-FREEZE-01` | missing | R |

Gate C (G5): truth holdout scored, uncertainty reported, comparators scored, bundle frozen.

### Stage D: scientific validation on real data

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| D1 | Publish and register the reference panel archive | scientific | none | `data fetch` works on a clean machine | DOI record | missing: `REF-11` `[!]` | R |
| D2 | Positive controls with orthogonal read-level evidence (EBV, HHV-6B, KSHV) | scientific | B1 | detection plus read-level evidence agree | `viralscan evidence` output | partial: EBV `SRR12682296` ran end to end (`PLAN.md` `FIRSTRUN-KB`); other viruses cannot tell | R |
| D3 | Negative controls on real libraries | scientific | D1 | zero or explained calls | run tables | cannot tell | R |
| D4 | Reproduce one published result | scientific | D2 | agreement with the paper's stated finding | comparison table | partial: KSHV GSE190558 reruns mentioned (`PROG-MIXED-VETO-01`); target paper to be identified | r |
| D5 | Confounding, batch and ambient RNA | scientific | D2 | ambient/swap screen run on multi-sample data | `tests/test_ambient_screen.py`; real-data result cannot tell | partial | R |
| D6 | Anellovirus claims limited to screening unless an orthogonal positive exists | scientific | none | claim text matches evidence | `PLAN.md` stop rules, `REF-10` | partial: sample to be identified (collaborator) | R (keep wording limited) |
| D7 | Reproducibility pins: env locks, seeds, versioned data, figure workflow | scientific | C1 | one command regenerates each reported figure | repro tracker | partial: `REPRO-REPIN` `[ ]`; benchmark re-pin in repro PR #58 | R |

Gate D: D1-D3, D5, D7 pass; D6 wording checked.

### Stage E: user friendliness

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| E1 | Clean-environment install: pip, conda, container | friendly | B1 | tiny workflow passes in each | `scripts/release_parity.py`, parity report | partial: `REL-03..10` `[~]` | R |
| E2 | Quickstart that runs in minutes on bundled data | friendly | E1, D1 | runtime stated and measured | CI notebook run | partial: vignettes run in CI on synthetic data (`docs/vignettes/README.md`); real build-ref took 9:50:22 and 45.8 GiB (`FIRSTRUN-KB`), so no prebuilt small reference exists for a first run | R |
| E3 | Out-of-regime warnings | friendly | A2 | warning fires on mismatched chemistry, low depth, unknown strand | tests | partial: `--kb-params auto`, chemistry check, `informative_negative` exist; depth and donor-count warnings cannot tell | R |
| E4 | Error messages say what to do next | friendly | none | exit-code table plus fix text | `tests/test_exit_code_table.py` | partial | r |
| E5 | Executable docs and claim registry | friendly | C-gate for numbers | CLI/doc drift tests green; each number has a claim row | `tests/test_docs_cli_drift.py`; `DOC-09`, `DOC-10` `[~]` | partial | R |
| E6 | Interpretation guide | friendly | none | per-output meaning and caveats | `docs/results.md`, `docs/output_reference.md` | done | R |
| E7 | Citation, changelog, ORCIDs | friendly | decision | CFF complete | `CITATION.cff`, `CHANGELOG.md` | partial: ORCIDs, CRediT deferred (`MAINTAINER_CHECKLIST.md`) | r |

Gate E: E1-E3 and E5 pass.

### Stage F: performance (starts after gate C)

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| F1 | Profile before changing anything: `build-ref` and `run` | performance | gate C | per-stage wall and RSS table | profile output | partial: one point each: build-ref 9:50:22, 45.8 GiB, 6 h 33 m in manifest writing; `run` on EBV 1:00:32, 10.5 GiB (`FIRSTRUN-KB`) | R |
| F2 | Scaling benchmark over cells, reads, panel size | performance | F1 | runtime and RSS vs size, 3 or more sizes | benchmark table | missing | R |
| F3 | Hardware requirements in the docs | friendly, performance | F1 | stated minimum RAM and cores | `docs/installation.md` | missing: no memory figure found there | R |
| F4 | Fix the manifest-writing hotspot | performance | F1, B3 | counts unchanged, wall time lower | before/after table, golden diff | cannot tell: `BUILDREF-SPEED-01` named in `PLAN.md`, status not read | r |
| F5 | Timing regression guard | performance | F2 | CI flags slowdown over a stated margin | CI job | missing: `tests/test_perf_*` are exactness oracles, not timing | r |
| F6 | Exactness proof for each optimisation | performance | any optimisation | bitwise or stated tolerance | `tests/test_perf_wave*.py` | done for 13 accepted cards (`PERF-EXEC-04`); whole-run measurement deferred | R |

Gate F: F1-F3 done; any optimisation passes F6.

### Stage G: release and maintenance

| ID | Step | Why | Dep | Acceptance | Evidence | Status | R/r |
|---|---|---|---|---|---|---|---|
| G1 | Trusted Publisher on TestPyPI and PyPI | friendly | none | TestPyPI dry run succeeds | release run | missing: `MAINTAINER_CHECKLIST.md` box open; `RC-02` `[!]`; rerun of 50567287356 pending (`todo/2026-12-20-resume.md`) | R (owner) |
| G2 | Image audit and lock audit clean or reasoned | scientific | none | `.grype.yaml` exceptions signed | `security/reviewed_exceptions.yaml`, `image-audit.yml` | partial: `IMAGE-CVE-01` `[~]` | R |
| G3 | Three external lab installs | friendly | G1, gate E | three closed tester reports | `RC-04` | missing (`[!]`) | R for a stable tag; r for a first pre-release |
| G4 | Software DOI, separate from reference DOI | friendly | G1 | DOI in CFF | Zenodo record | missing (`STB-02` `[!]`) | r (can follow the tag) |
| G5 | Licence, contribution, security, deprecation policy | friendly | none | files present and linked | `LICENSE`, `CONTRIBUTING.md`, `SECURITY.md`, `docs/release_policy.md` | done | R |
| G6 | Incident and patch process | friendly | G1 | triage rows live | `OPS-03..05` | missing | r |

## 3. Gates

- **A** scope page merged; one version string everywhere.
- **B** full suite, integration and golden diff green on the candidate SHA.
- **C** protocol frozen; null, recovery, ablation and sensitivity scored on the truth panel; defaults final.
- **D** reference archive public; positive and negative real controls and batch checks done; claims worded to the evidence.
- **E** clean installs pass; quickstart runtime stated; warnings and docs drift tests green.
- **F** profile, scaling table and hardware note exist; every optimisation proven result-neutral.
- **G** publisher configured, TestPyPI dry run passes, image audit reasoned.

## 4. Critical path to a defensible first release

A1, A2 -> B1, B2 -> C1 -> C2 -> C3, C4, C5, C6 -> C10 -> D1, D2, D3, D5, D7 -> E1, E2, E3, E5 -> F1, F2, F3 -> G1, G2 -> tag.

A pre-release (beta or rc) can ship earlier with the claims limited to what B and D2 support. `PLAN.md` already plans
a b1 tag before the science gates for the TestPyPI dry run (`RELEASE-PLAN-01`). I did not check whether that plan is still current after the rename.

## 5. Open decisions (yours) and unverified items

Decisions:
1. Release name and number: keep `1.0.0rc1`, or return to 3.0. Options: rename everywhere (A1), or revert.
2. Which arms are "supported" at first release. Options: all arms with C7 done, or core quantification only and `discover`, `translated`, `--anello-align` labelled experimental.
3. Whether a superiority claim over comparators is made (needs C8) or the paper claims only measured sensitivity and specificity.
4. Seed and threshold values flagged impactful in `PLAN.md` (`D-CC-seed`, `D-DISCOVER`, tier cutoffs at G3). Each needs your confirmation; I name no values.
5. Whether a small prebuilt reference ships for the quickstart (E2) or the quickstart stays build-it-yourself.
6. Whether G3 (three external labs) blocks the first public stable tag. `PLAN.md` says G6 and G8 items no longer block `3.0.0` (user, 2026-11-26).

Not verified:
- Any result in `ViralScan-reproducibility` (truth panel, comparators, real-data runs, DEV drafts beyond titles).
- Whether `main` CI is green now; open GitHub issue count (my query returned 0, which may include or exclude PRs).
- `BUILDREF-SPEED-01` status; real `data fetch` on a clean machine; docs pages beyond README, results, reference_panel, release_policy.
- No figure was opened, so no scientific conclusion here is `figure-supported`: `unsupported: no inspected figure`.
