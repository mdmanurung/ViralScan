# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- **Documentation theme and full `scvi-tools 1.3.3` structure (`DOCS-SCVI-STYLE-01` / `DOCS-SCVI-STYLE-02`).** Migrated Sphinx docs to `sphinx_book_theme` with light/dark sidebar wordmarks (`docs/_static/logo*.svg`), `user_guide/background/` mathematical primers (multimapping EM, denominators/ambient/LOD95, principled super-expressors, host-response E-values & read-level evidence), `developer/index.md`, `references.md`, FAQ jump navigation, and full ENA/NCBI public dataset provenance (`PUB-READY-PHASE2-4-LOCAL`), dropping unused `scanpydoc` from docs extras.
- **Container lock security refresh (`IMAGE-CVE-02`).** Re-solved `environment.explicit.txt` from `environment.image.yml` (`curl`/`libcurl 8.24.0`, `numcodecs 0.16.6`, `krb5 1.22.5`, `setuptools 84.2.1`, `tornado 6.6.2`), bumped `Dockerfile` base Python to `>=3.14.11,<3.15` (clearing `CVE-2026-119170`), and added an owner-approved `.grype.yaml` exception for unreachable `docutils 0.22.4` (`GHSA-c3cf-rq9c-2hg9`, pinned `<0.23` by `snakemake-minimal`).
- **Dropped unused direct `seaborn` dependency (`packaging-4`).** Removed direct `seaborn` declarations across `pyproject.toml`, `conda-recipe/meta.yaml`, `environment*.yml`, `pixi.toml`, and `docs/installation.md`, and refreshed `uv.lock`.
- **Internal codebase consolidation (`DEBLOAT-SWARM-01`).** Consolidated shared I/O, SAM/BAM, and CLI helpers across core, science, and evidence/reference modules with 39 pinned output-digest regression tests (`tests/test_byte_identical_outputs.py`) verifying byte-identical outputs.
- **Simplified public CLI and Python API (PLAN `API-SIMPLIFY-01`).** Stripped non-tuning internal micro-knobs and duplicate options across 13 CLI subcommands (`run`: 108 → 63 flags, `rerun hostresponse`: 31 → 21 flags after restoring audit/permutation options, plus reductions on `bulk`, `rerun multimap`, `rerun programs`, `evidence run/plot`, `build ref/star-index/translated-index`, `discover run`, `check whitelist`, and `data fetch-sra`) so only user-tunable options are exposed; removed flags are fixed to their calibrated internal defaults and fail fast with exit code 2 (`REMOVED_NO_EFFECT`) explaining the change or pointing to `viralscan rerun hostresponse`. Slimmed the public Python wrappers (`viralscan.references.build_combined_reference` 15 → 9 parameters, `viralscan.references.fetch_viral_data` 4 → 2 parameters, `Run.extract_reads` drops duplicate `output=`, `Run.enrichment` drops internal `group_by_virus=`). All internal config keys, calibrated defaults, `Snakefile` behavior, run fingerprints, and 16 `golden/tiny_run.json` deterministic digests remain unchanged.
- **Empirically calibrated defaults across 5 subsystems (PLAN `DEFAULTS-CALIBRATION-01`).** Following an 8-suite empirical sweep across 16 full-depth public cohorts (`1.81 B` read pairs) and synthetic rare-cell simulations, five defaults were upgraded (`defaults_status` remains `provisional` until G5 closes):
  1. `--multimap-em-tol`: `1e-6` → `1e-4` (`0.000000` called-cell L1 error across EBV, HSV-1, and HHV-6B; eliminates max-iteration non-convergence warnings and speeds up EM by 13–33%).
  2. UMAP QC `--min-counts`: `1000` → `500` (recovers 5.7× more real T cells in 10x 5′ CAR-T `SRR20710641` while retaining 90.9–99.1% of cells in deeper cohorts; `--min-genes` stays `200`).
  3. Host-response depth matching (`--hostresponse-depth-match` on `run`, `--depth-match` on `rerun hostresponse`): switched to `BooleanOptionalAction` enabled by default (`--no-*` to opt out), eliminating `depth_alone_auc_mean` = 0.68–0.79 confounding across 5/5 cohorts (0.500–0.505 matched).
  4. KSHV (`Human herpesvirus 8`) mixed veto in `src/viralscan/data/gene_program_vetoes.tsv`: `any` → `betabinomial` (cuts load-driven spurious `mixed` calls on lytic KSHV `SRR17180394` by 96% from 448 to 18 while keeping latent KSHV and BC-1 PEL exact).
  5. `viralscan bulk`: added `--min-rpm` (default `0.5`) alongside `--min-counts 10.0` and `--min-genes 1`, rejecting host-homologous low-RPM background on deep >100 M-pair bulk libraries (`SRR12287753`, 0.17–0.42 RPM, verified `host_dominated` by `minimap2`). All 16 `golden/tiny_run.json` deterministic digests remain byte-identical.
- **Python support capped at `>=3.11,<3.13` (#362, `packaging-6`).** `pyproject.toml` (`requires-python`) and `conda-recipe/meta.yaml` now match the CI-tested Python versions (3.11 and 3.12); Python 3.13 is unsupported for 1.0.
- **Deprecation removal target aligned to `1.1.0` (#362, `docs-2`, `api-10`).** `DEPRECATION_REMOVAL` and the CLI/release-policy deprecation notices now target `1.1.0` instead of the pre-rename `3.1.0`.
- **BREAKING for `sensitivity.tsv` readers: `informative_negative` is `false` on every run with the default gate (PLAN `LOD95-FLOOR-01`).** With `infected_min_molecules` 2.0 or `--detection-min-cells` above 1 the LOD95 is a pooled floor, so `lod95_is_floor` is `true` and `negative_blockers` carries `lod95-is-floor`. LOD95 values are unchanged. The tiny-run golden digest of `results/sensitivity.tsv` and `demo/expected_digests.json` changed with the new columns.

### Added

- **Principled super-expressor calling (`SUPER-EXPRESSOR-PRINCIPLED-01`).** Added an ambient- and depth-aware 3-gate statistical super-expressor classifier (`viralscan._internal.super_expressor`) alongside the legacy threshold fallback.
- **`Run.coinfection()` Python API helper.** Added `Run.coinfection()` for single-cell viral co-occurrence analysis, including `same_genus` and `same_family` taxonomy annotations.
- **Common-outcome host-response E-values and called-cell sensitivity depth (`PUB-READY-PHASE0-1`).** Added VanderWeele & Ding (2017) common-outcome square-root E-value scaling with penalized Fisher-information Wald 95% CIs in `hostresponse`, and switched `sensitivity.tsv` host-depth calculation to called cells.
- **Full-depth 16-library public dataset showcase (`FULL-PUBLIC-SHOWCASE-01`).** Replaced subsample and pre-1.0 showcase rows in `docs/benchmarks_and_showcase.md`, `docs/installation.md`, and `docs/vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb` with 16 full-depth `1.0.0rc1` runs (`1.81 B` read pairs total against the unified 393-virus + Ensembl 116 combined index, all passing `viralscan check run`): 11 scRNA-seq cohorts (including 325 M-pair BC-1 PEL `SRR12287751` with 100% dual EBV+KSHV coinfection, 310.5 M-pair HPV16 `SRR13927092`, 273.9 M-pair Ebolavirus `SRR12698509`, SARS-CoV-2 Calu-3 + HiSeq 4000 mock index-hopping, EBV, HHV-6B, HSV-1, KSHV latent/lytic with SV40 contaminant flagging, and PBMC negative) and 5 bulk RNA-seq libraries (`SRR11550043` SARS-CoV-2, `SRR25779462` Influenza A, `SRR25779471` clean NHBE mock, `SRR11550035` Calu-3 mock index-hopping, and `SRR12287753` 138 M deep PE cDNA diagnostic), plus the 8-suite empirical default-calibration summary.
- **Benchmarks, real public data showcase, and bulk documentation (`DOCS-BENCH-SHOWCASE-01`).** Added `docs/benchmarks_and_showcase.md` with measured `1.0.0rc1` wall-time/peak-RSS benchmarks (`demo`, `bulk`, `bulk --samplesheet --evidence`, Drop-seq Ebolavirus, 10x 5′ BALF, full EBV, `build ref`) and descriptive multi-class public-dataset showcase tables (EBV, HHV-6B, KSHV latent/lytic, Ebolavirus `SRR12698509`, HPV16 `SRR13927092`, 10x 5′ strand-pilot `SRR11181955`, Influenza A bulk `SRR25779462`, plus scRNA PBMC and bulk NHBE mock negatives), added pre-rendered Tier-D vignette `docs/vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb`, and updated `docs/{index,installation,quickstart,results,output_reference,api}.md`, `docs/reference/outputs/core_tables.md`, `README.md`, and bundled skill references for `viralscan bulk`.
- **Bulk RNA-seq quantification and competitive read-level evidence (`viralscan bulk`, PLAN `BULK-RNASEQ-01`).** Supports paired-end (`--r1`/`--r2`), single-end (`--single`), and multi-sample (`--samplesheet`) bulk RNA-seq reusing ViralScan's combined host + virus kallisto index and `VirusIdentityTable`. Writes `viral_summary.tsv`, `viral_summary_core.tsv`, `viral_genes.tsv`, `sensitivity.tsv` (fragment-level Poisson LOD95 RPM), `virus_identity.tsv`, `combined_summary.tsv`, `summary.txt`, `report.html`, `run_manifest.json` (`modality: "bulk"`), and `run_complete.json`. Passing `--evidence` runs two-stage competitive `minimap2` viral-vs-host alignment per detected virus without copying the host FASTA (`viral_reads.bam`, `fragment_verdicts.tsv`, `coverage.tsv`, `alignment_qc.tsv`, `interpretation_flags.tsv`). Integrates with `viralscan check run`, `open_run()`/`open_runs()`/`list_samples()`, `Run.modality`, and `Run.viral_genes()`; single-cell-only `Run` methods raise `RunOpenError` on bulk runs. No single-cell counts, thresholds, defaults, Snakefile, or run fingerprints changed.
- **`sensitivity.tsv` labels the LOD95 as a floor and blocks the informative negative when the cell rule is stricter (PLAN `LOD95-FLOOR-01`, review findings detection-1, science-1, science-2), output-changing.** The LOD95 is a pooled Poisson depth floor (about 3 expected observed molecules in the whole library), but a call needs `detection_min_cells` called cells that each hold `infected_min_molecules` molecules (default 2.0). New column `lod95_is_floor` is `true` when `infected_min_molecules` is above 1 or `detection_min_cells` is above 1. Then `informative_negative` is `false` and `negative_blockers` gains `lod95-is-floor`; `summary.txt` and `report.html` say the limit is a floor. No LOD95 number changes, and nothing else in the table changes for a run with one molecule in one cell. With the default gate, no row is an informative negative until the LOD models the cell rule.
- **`sensitivity.tsv` gains `capture_lo` and `capture_hi` (PLAN `CAPTURE-CI-01`, review finding science-4).** The exact (Clopper-Pearson) 95 % interval of the measured capture, read as `observed` of `expected` planted molecules; empty when capture is not measured or the counts are not whole. Reported only: the LOD95 still uses the point estimate.
- **The masking stage counts the bases it masked (PLAN `MASKED-GUARD-01`, review finding reference-1).** `scripts/build_bundled_panel_ref.py` counts the N added by the whole masking stage (N after minus N before), prints it, and stops with an error when it is 0; it also prints the count for the dustmasker pass alone and warns when that is 0. `build_reference.mask_low_complexity` logs the count and warns when it is 0. No merge behaviour or output byte changes. Measured with the installed dustmasker: its `-outfmt fasta` output is lowercase and the pass alone adds 0 N, so the pass-alone count is reported, not enforced.

### Fixed

- **Hostile critical-review remediation Waves 1–4 (`HOSTILE-REVIEW-WAVE1-01` .. `WAVE4-01`).** Fixed two-step 10x 5′ `--soloStrand` alignment, zero-pseudoaligned empty-count handling, GEM-suffix stripping and `.gz` decompression in barcode whitelists, competitive BLAST `-max_target_seqs`, `bulk.py` P0 fixes and `host_homology_loci` counting, `build ref --genome-dlist` Q77 combined FASTA + genome parity, reference metadata hygiene (`reference-4/6/9`), `Dockerfile` `x86_64` architecture guard, `conda-recipe` `wheel` build dep, safety/path confinement, and 6 refreshed vignettes.
- **`pct_infected_called` is now `None` (`NA`) when `n_called_cells == 0` (#362, `detection-8`).** `viral_summary.tsv` leaves the cell blank and `summary.txt` / `report.html` render `NA` instead of `0.00%` when no cells are called.
- **Unaligned anellovirus rows leave ratio, identity, coverage, and breadth columns blank (#362, `arms-4`).** `anello_align.merge_summary_rows` sets the 7 alignment count columns to `0` and the 10 ratio/identity/coverage/breadth columns to `""` for unaligned rows.
- **Pre-1.0 code-review hardening pass (#353, #359).** Preserved ignored `SIGHUP` in `run_in_group` so `nohup` runs survive dropped sessions; fixed `--force` cleanup in `build star-index` and `discover run`, mixed gz/plain mate rejection in anellovirus alignment, and called-cell propagation in discovery evidence builders; added crash guards across evidence, counting, and downstream modules; streamed `build ref` inputs; hardened release-workflow and sdist checks; and refreshed current-facing documentation and vignettes.
- **`viralscan discover translated --run-dir <run root>` works again (PLAN `E2E-TRRUNDIR-01`).** `translated` is a sample verb, so the command line replaces `--run-dir` by the sample directory before `run_translated` runs, and `run_translated` then looked for `run_manifest.json` inside that sample directory and stopped with "is not a completed ViralScan run". `_sample_config` now accepts a sample directory as well as a run root. Found by the showcase re-run of HHV-6B (`SRR20710641`).
- **`scripts/build_bundled_panel_ref.py` runs again (PLAN `PANEL-REF-CACHEDIR-01`).** It passed the host cache directory to `fetch_host_cdna` by position, which has been keyword-only since the module move, so the build stopped after one minute.
- **`build translated-index` leaves out PalmDB members that carry a sequencing adapter (PLAN `PALMDB-ADAPTER-01`), output-changing for new indexes.** PalmDB member `u226460` ends in the translated TruSeq read 2 adapter, so adapter read-through in R2 gave a "Picornaviridae" hit in 92% of barcodes of HHV-6B `SRR20710641` (93,056 matching reads in 4 M; the viral part of the protein had no read hit). A member is dropped when it shares 9 amino acids with the six-frame translation of a TruSeq, Nextera or 10x adapter, primer or template-switch oligo: 19 of 296,561 members (23 at 8 aa against 0.15 expected by chance, 19 at 9 aa against 0.01). The dropped members are listed in `reference/reference.json` and the count in `translated_index.json`; `--no-palmdb-adapter-filter` keeps them. Existing indexes are unchanged: rebuild to benefit.
- **The PalmDB adapter filter also drops members with a short adapter fragment at an end (PLAN `PALMDB-ADAPTER-01`), output-changing for new indexes.** A member is also dropped when a 7-amino-acid word of the translated adapters lies wholly in its first or last 10 residues: 20 more of 296,561 members (39 in all), where PalmDB's composition predicts 0.7 by chance. The receipt in `reference/reference.json` lists them as `dropped_terminal_only`; the same `--no-palmdb-adapter-filter` switches both rules off.
- **Gene-programme markers named by symbol now resolve on a `build ref` index (PLAN `PROG-SYMBOL-01`), output-changing.** The catalogue names the HHV-6B markers `HUM_HERP6B_U94` while a `build ref` index names the same genes `NC_000898.1_HhV6Bgp094`, so none of the 7 HHV-6B markers resolved and every HHV-6B cell had no programme evidence. When no catalogue ID form matches, `refseq_gene` is now compared with the index gene symbol (`t2g.txt` column 3) among the requested virus's own genes, and only when exactly one gene carries the symbol. It needs the Virus Identity table and the index `t2g.txt` named in the run config; with either missing, resolution is as before. On HHV-6B `SRR20710641`, 6 of 347 called cells now have marker evidence (2 productive, 4 indeterminate; before: 0).

## [1.0.0rc1] - 2026-12-19

First release candidate of the ViralScan 1.0 series.

The `3.0.0b1` and `3.0.0rc1` headings below are the development history from before the 1.0 rename. They were never released under those numbers, and the roadmap, migration and implementation-plan pages they once cited are no longer in the repository. Entries under `3.0.0b1` and `3.0.0rc1` apply to the 1.0.0rc1 install.

### Added & Changed

- **Streamlined public module layout & Python API:** Moved all internal workflow modules, CLI parsers, and Snakemake helper scripts under `viralscan._internal`, leaving only `viralscan`, `viralscan.run`, `viralscan.errors`, `viralscan.references`, and `py.typed` at the top level. Added `RunOpenError`, `ViralScanDataError`, `Run.report_path`, `Run.detected()`, `Run.status()`, default `out_dir` on `Run.extract_reads()`, `viralscan.references.install_tchem()`, and `viralscan.__dir__()`.
- **CLI & packaging polish:** Added `viralscan data install-tchem`, moved `translated` under `viralscan discover translated`, added `--run-dir` discovery resolution on `discover collapse`/`states` and default `-o` on `build star-index`/`translated-index`, and cleaned `--help` descriptions.
- **Harmonized output directory layout (`LAYOUT_VERSION = 4`):** Consolidated bulky machine-only directories under `<sample>/intermediate/{kb-python,read_filtered,host_filtered,star_hostvirus}/` with transparent v1–v3 reader fallback and flattened `<sample>/posthoc/programs/`.
- **393-annotation viral panel (`viral-panel-v3.0`):** `viralscan data fetch` downloads and SHA-256-verifies the 393-GTF viral panel from GitHub Releases.
- **Simplified core documentation:** Consolidated user documentation to core guides and refreshed all 12 vignettes.
- **Bundled agent skill:** Added the benchmarked `viralscan` agent skill and `ViralScan-install-skills` console script (`--agent {claude,codex,agents,claude-science}` or `--dest`).
- **Run readers and multi-sample helpers (#331):** `open_runs()` and `list_samples()` open every sample of a run root; `Run` gains `sensitivity()`, `multimap_evidence()`, `count_audit()`, `virus_identity()`, `called_cells()`, `programs()`, `host_response()`, `discovery()`, `translated()` and `evidence()`. `open_run()` raises `RunOpenError` (a `ValueError`) for a missing, incomplete or ambiguous directory. The Kraken2 discovery defaults (`--confidence` 0.05, `--minimum-hit-groups` 4) now live in `DEFAULTS` as `discover_confidence` and `discover_minimum_hit_groups`.
- **Pre-rendered vignettes (#334, #335):** all 12 `docs/vignettes/*.ipynb` notebooks ship with executed 300-dpi outputs (`scripts/prerender_vignettes.py`), and the package plots (`detection`, `umap`, `evidence`, `competitive_plot`) share one figure style (`viralscan._internal.figure_style`).

## 3.0.0b1 (beta for outside laboratories on TestPyPI; date set when tagged)

A beta of the 3.0.0 series for outside laboratories (user decisions 2026-11-04 and 2026-11-25). It carries no validation claim: gates G3 to G8 are open and the defaults stay provisional until G5. The rc1 entries below were never published; rc1 is cut only after laboratory testing, G5, and the defaults approval.

### Breaking since 3.0.0rc1

`3.0.0rc1` was never published, so these changes reach only runs made by development builds.

- **`--resume` needs the same ViralScan version (PLAN `CONTRACT-FP-01`).** The run fingerprint hashes every option at its resolved value (an unset option takes its documented default, so `--detection-min-cells 1` and no flag are the same run) and the ViralScan version. A run from another version is refused, and the message names both versions. `cores` and `--kb-params` are recorded and never hashed. The omit-at-default tables and the legacy-hash branches are gone.
- **`--multimap-method` defaults to `host-conservative-em-cell-af` (alias `conservative-em`; PLAN `MULTIMAP-DEFAULT-01`), OUTPUT-CHANGING.** Host-virus ambiguous classes still give viral genes no mass (the `host-conservative` rule). Every other ambiguous class (virus-virus, host-host) is now allocated by the `em-cell-af` per-cell EM, fitted per cell on those classes only with unique molecules as fixed mass, instead of an equal split. Why: on EBV SRR12682296 `host-conservative` gives EBV-2 16.1 % of EBV molecules against a 396:1 unique-molecule ratio; `em-cell-af` gives 4.1 % but shares host-virus mass into viral genes, which risks host-homology false positives on combined host+virus indexes. User decision 2026-12-01; it replaces the 2026-11-26 "no default change before G5" part, and G5 still compares the methods on planted truth. The default is provisional: `defaults_status` in `run_manifest.json` stays `provisional` until G5 closes and the multimap row (`D-MM`) is approved, and a different G5 result ships in a new candidate. Existing runs keep their recorded method. `--resume` of a run begun under the old default is refused: the fingerprint hashes the resolved `multimap_method`, so the new default is a different run, and the error lists `--multimap-method` among the options that differ. To finish such a run, repeat `--resume` with `--multimap-method conservative`; if the ViralScan version also changed, the version check refuses it and the run must restart in a new `--output`. `viralscan rerun multimap` needs a finished run, so it cannot complete an interrupted one. To get the old behaviour, pass `--multimap-method conservative` (`host-conservative`). `run_manifest.schema.json` `allocation_method` lists the new value; `multimap_diagnostics` has `model_scope: cell` and `cell_models`; `counts_host_viral_selected` is zero. `host-conservative` and `em-cell-af` are unchanged and still selectable.
- **`--infected-min-molecules` defaults to 2.0 (PLAN `INFECTED-MINMOL-02`), output-changing.** A cell counts as infected with a virus only with at least two summed allocated molecules; `--infected-min-molecules 1` restores the earlier rule. `detection_threshold`, `detection_min_cells` and `hostresponse_min_umi` are unchanged. The effect on infected-cell counts has not been validated against the truth panel (G5).
- **`run` without `--strand` stops (exit 2) unless tchem confirms a 3' chemistry (PLAN `STRAND-EXPLICIT-01`).** 10x 5' and unknown chemistries lose reads under the wrong strand. Pass `--strand forward|reverse|unstranded|auto`, or use `--kb-params auto`.
- **`--host-filter starsolo` passes named 10x chemistries the bundled barcode on-list (PLAN `HOSTFILTER-ONLIST-01`), output-changing.** Drop-seq and custom `bc:umi:seq` geometries still pass none; an explicit `-w` still wins.
- **`run` refuses `--cell-calling none` or `knee` together with `--host-index` (PLAN `CELLCALL-PCT-01`),** exit 2.
- **`run --help` lists 16 options; four no-effect options are removed; six spellings are renamed (PLAN `FLAGS-01`).** `viralscan run --help-all` lists every option. `--f1`, `--multimap-primary-call` and `--se-threshold` are removed without an alias and exit 2 with a message; `--positive-control-scope virus_key` is no longer a choice and exits 2 with a message (`RunConfig` already refused it). `--se-threshold` only set the cut-off of the exploratory high-burden plot, now fixed at its default 10. Renamed, and the old spelling exits 2 naming the new one: `--programme-min-umi` to `--programme-min-molecules` (`run`, `rerun programs`), `--hostresponse-min-umi` to `--hostresponse-min-molecules` (`run`), `hostresponse --min-umi` to `--min-molecules`, `discover --host-subtract` to `--host-filter`, `discover --called-cells` and `translated --cells` to `--called-cells-file`. `build ref --virus-accessions` also takes comma-separated accessions. Defaults, outputs, config keys and the `run_fingerprint` of a run that used only kept flags are unchanged.
- **Post-hoc verbs find their run by `--run-dir <run root>` and an optional `--sample` (PLAN `RUNDIR-01`).** `evidence`, `rerun-programs`, `hostresponse` and `host-loss` took one sample directory as `--run-dir`; they now take the run root, like `rerun-multimap`, `discover`, `discover-states` and `translated`, plus `--sample NAME` (optional when the run has one sample). One resolver, `rundir.resolve_sample`, reuses `discovery.resolve_sample_dir`, so an unfinished run (no `run_complete.json`) is refused. Deprecated, removed in 3.1.0: a sample directory as `--run-dir` (all four verbs and `status`) still works and prints a warning that names `--run-dir RUN --sample NAME`. Outputs and default locations are unchanged; a post-hoc record of a root-form call carries the resolved sample. `discover` now refuses an `--output` inside the run with the shared `run_safety.refuse_primary_tree` message. `rerun-multimap`, `validate-run` and `status` act on the whole run and take no `--sample`.
- **Commands are grouped (PLAN `CMDGROUP-01`).** `data fetch-sra`, `evidence {run,plot}`, `check {chemistry,whitelist,run,env}`, `discover {run,collapse,states}`, `rerun {multimap,programs,hostresponse}`, `build {ref,star-index,translated-index}` and a hidden `dev host-loss` replace `fetch-sra`, `evidence`, `evidence-plot`, `detect-chemistry`, `check-chemistry`, `check-whitelist`, `validate-run`, `doctor`, `discover`, `discover-collapse`, `discover-states`, `rerun-multimap`, `rerun-programs`, `hostresponse`, `build-ref`, `star-index`, `translated-index` and `host-loss`. The old names are removed. Each exits 2 and names the new one, except `discover` and `evidence`: they are now group names, so their old flat form exits 2 with a usage error. Options, outputs and exit codes of the new commands are unchanged; post-hoc records keep the old verb name in `verb`.
- **Output contract.** `h5ad_contract.json` requires `adata.uns["multimap_diagnostics"]`, and `run_manifest.schema.json` requires `run_fingerprint` and `options` (PLAN `CONTRACT-DIAG-01`, `CONTRACT-VERSIONS-01`). Layout and schema versions are unchanged (layout 3, schema 3.0.0).
- **Six `viral_summary.tsv` column names changed (PLAN `COLNAMES-01`), output-changing.** `background_umis` is `background_molecules`, `infected_called` is `infected_called_cells`, `infected_cells` is `infected_barcodes`, `total_cells` is `n_barcodes`, `pct_infected` is `pct_infected_barcodes` and `molecules_unique_to_virus` is `molecules_unique`. `combined_summary.tsv` and the `compute_stats` keys follow. Values, column order and every other column are unchanged; there is no alias in a TSV. New `results/viral_summary_core.tsv` holds 12 core columns of the same table, and `Run.summary(core=True)` reads it. `docs/output_reference.md` has a "Column vocabulary" section.
- **Two `gene_program_summary.tsv` columns are renamed (PLAN `PROG-ZEROEV-01`), output-changing, no alias.** `n_cells_total` is `n_cells_with_evidence` and `n_cells_indeterminate` is `n_cells_indeterminate_with_evidence`. Values are unchanged. A cell with no marker evidence on any layer gets no row, so both counts and the two breadth medians are over cells with evidence, not over the called cells scored; `n_called_cells` is the full denominator. Refresh an old run with `viralscan rerun programs`.
- **KSHV `ORF50` is an immediate-early marker (PLAN `PROG-KSHV-ORF50-IE-01`), output-changing for KSHV programme calls.** Cells whose only marker is `ORF50` move from `indeterminate` to `reactivating`; other states are unchanged. KSHV now has a productive immediate-early marker, so `reactivation_reachable` is true and `n_cells_reactivating` is a number, not `not_applicable`. The `reactivating` state is exploratory: a presence-based call is weak. Existing runs change only through `viralscan rerun programs`.
- **Depth-based sensitivity columns are `NA` when the index cannot give a host depth (PLAN `LOD95-DEPTH-01`), output-changing.** For a virus-only index, or when gene identity is unavailable, `lod95_per_10k`, `depth_sufficient`, `depth_only_sufficient`, `lod_interpretation`, `expected_molecules_at_1_per_10k` and `p_detect_at_1_per_10k` are `NA` with a note naming the reason, and `informative_negative` is false (blocker `depth-not-certifiable`). `lod95_molecules` and runs on a combined host+virus index are unchanged. Refresh a finished virus-only run with a detection-only rerun.
- **`viralscan evidence` corrects barcodes in the replay the way the run did (PLAN `EVID-ONLIST-01`), output-changing.** The replay read only `kb-python/whitelist.txt`, but kb leaves a packaged on-list under its own name (`10x_version3_whitelist.txt`, `10x_version2_whitelist.txt`), so the replay of a named-10x run skipped correction while the run corrected. It now reads a single `*_whitelist.txt`; two are refused, so pass `--whitelist`. Rerun `viralscan evidence` for every earlier evidence directory of a corrected run.
- **Evidence tables change in three places (PLAN `EVID-DECISIONS-01`).** `interpretation_flags.tsv` `host_homology` reads `host_best_all` when the alignment QC has host rows but no virus row, and BLAST fractions divide by all queried reads, no-hit reads included (new `n_queried` and `n_hit` columns). With `--splice`, `spliced_molecules` counts a junction only when its motif is canonical (GT-AG, GC-AG, AT-AC) or it matches an annotated intron exactly; `splice_summary.tsv` gains `unique_junctions_excluded_noncanonical` and `molecules_excluded_noncanonical`, and `junctions.tsv` gains `counted_in_spliced_molecules`. Rerun `viralscan evidence` (`--blast`, `--splice`) to refresh.

### Fixed since 3.0.0rc1

- **Reference manifest host summary, reviewed source licences, GitHub Release panel fetch, and maintainer metadata (`PUB-PKG-FINISH-01`, `D3`, `REF-05`, `REF-11`, `REL-15`, `REL-11`).** `write_reference_manifest` now records host transcriptome provenance at archive/source level under `host_transcriptome` while keeping per-sequence viral records in `sequences`; `source_licences.py` emits reviewed source-licence records for known sources (`NCBI nuccore`, `Ensembl cDNA`, `local_input`); `viralscan data fetch` uses GitHub Releases (`viral-panel-v3.0`) with SHA-256 asset verification while preserving legacy cache compatibility; and `CITATION.cff`, `pyproject.toml`, `LICENSE`, `docs/release_policy.md`, and security exception sign-offs are finalized.
- **Documentation restructured into a 5-section Diátaxis architecture with four new modality guides and four Tier-D herpesvirus case-study vignettes (PLAN `DOCS-DIATAXIS-01`).** Consolidated `docs/happy_path.md` into `docs/quickstart.md`, surfaced `v3_counting_contract.md`, `evidence_unit.md`, `panel_integrity.md`, `workflow_comparison.md`, and `reference_licences.md`, split `docs/output_reference.md` into a hub plus stage-specific schema pages (`docs/reference/outputs/`), added guides for STAR confirmation, gene programmes, translated search, and post-hoc reruns (`docs/guides/`), and added four `[skip-ci]` Tier-D herpesvirus notebooks (EBV, HHV-6B, KSHV, HSV-1) under `docs/vignettes/`.
- **`k2 inspect` / `kraken2` no longer fail with `AF_UNIX path too long` under deep `TMPDIR` paths (PLAN `E2E-K2TMP-01`).** `discover run` now uses a short temporary directory when `TMPDIR` exceeds 60 characters.
- **`--scautoqc` no longer crashes in PCA when two-step called cells have zero residual host counts (PLAN `E2E-SCAUTOQC-NAN-01`).** `add_scautoqc` sanitizes `NaN` QC percentages and drops zero-variance metrics before `sctk.generate_qc_clusters` while preserving `NaN` in `adata.obs`.
- **`viralscan translated` accepts valid 6-frame PalmDB hits on negative and two-step runs while preserving format/sample mismatch aborts (PLAN `E2E-TRGATE-02`).** Two-step STARsolo non-zero host barcodes enter `primary_space`, and the 90% gate passes when formats match, called cells belong to `primary_space`, and at least 90% of called cells or translated barcodes overlap.
- **`viralscan evidence plot --coverage-map` infers the target from `evidence_manifest.json` and accepts bare accession `--target` names (PLAN `E2E-EVPLOT-01`).**
- **Consistent API and CLI spellings across all commands (`API-CONSISTENCY-01`).** Unified `references.fetch_viral_data(..., url=, sha256=)` to match `data fetch`; unified `--program-*` (`run`, `rerun programs`), `--transcripts`/`-t` (`data fetch-sra`, `build star-index`), `--index`/`-i` (`translated`), `--discovery-dir` (`discover collapse`, `discover states`), `--force` (`run`), `-o`/`--output` (`rerun hostresponse`), and `--cores`/`-c` (removed `--threads` alias on 4 commands). Old CLI spellings exit 2 naming their replacement.

- **`translated` checks that >=90% of translated barcodes match the primary barcode space rather than requiring >=90% of all called cells to have viral-protein hits (PLAN `E2E-TRGATE-01`).** Valid viral-hit-only matrices and zero-hit negatives now pass while genuine barcode format or chemistry mismatches still abort.
- **`references.fetch_reference` accepts a single accession string and `fetch_host_cdna` raises a `ViralScanError` for unknown species (PLAN `E2E-FETCHREF-01`).** Passing a bare string previously iterated it character by character.
- **Directory handoffs work directly between `build` and downstream commands (PLAN `E2E-HANDOFF-01`).** `run --star-hostvirus-index` and `translated --index` accept either the parent `-o DIR` or `DIR/index`, and `run --auto-evidence` discovers `viral/viral.masked.fa` written by `viralscan build ref`.
- **`discover states --minimap2` works on published discovery directories (PLAN `E2E-DISCOVER-KEEPREADS-01`).** `discover run` now records the published `<discovery_dir>/host_subtraction/` paths instead of pre-publish `.partial/` paths, and `discover states` also resolves legacy `.partial/` paths and moved runs.
- **`rerun hostresponse --diff --enrichment` writes separate differential and stability enrichment CSVs, and `Run.enrichment()` raises `FileNotFoundError` on a missing CSV (PLAN `E2E-HRDIFF-UX-01`).** Differential enrichment writes `<virus>_differential_enrichment_<db>.csv`, `TypeError` in `gget.enrichr` propagates, and `docs/output_reference.md` documents the `1e-6` infected-cell tolerance and enrichment BH family.
- **The `translated` barcode gate names its real cause (PLAN `E2E-TRMSG-01`).** It said 'barcode formats differ' even when they matched; it now gives the matrix and called-cell counts. The 90 % threshold is unchanged.
- **`run --host-h5ad` completes (PLAN `E2E-SRHR-01`).** The host-response analysis ran, then the job failed with `the following arguments are required: --virus-h5ad, ...`, and the run ended in `snakemake failed`. Results are unchanged.
- **`discover collapse` and `evidence plot -o` / `--cross-call` refuse a path inside a run, outside `posthoc/` (PLAN `E2E-OUTINSIDE-01`).** `discover collapse -o` and `evidence plot -o` wrote into `results/`. All now exit 1, as the other post-hoc verbs do. For `discover collapse`, the default output (inside the discovery directory) is guarded too. For `--cross-call`, the check covers the written `PREFIX.tsv` and `PREFIX.png`. Other outputs are unchanged.
- **A rejected NCBI API key is no longer repeated in errors (PLAN `E2E-APIKEY-01`).** NCBI echoes the key in its HTTP 400 body, and `build ref`, `run --ncbi-accession` and `data fetch-sra` printed that body. The key in urllib3 DEBUG request URLs is redacted too.
- **`evidence run` flag mistakes exit 2, and `translated --quiet` is quiet (PLAN `E2E-FLAGS-01`).** A missing or conflicting flag (`--competitor-fasta` without `--competitor-manifest`, a negative `--blast-tie-delta`, `--blast`, `--splice` or `--html` without `--viral-fasta`) exited 1; it now exits 2 as `docs/cli_reference.md` says. `translated --quiet` and `build translated-index --quiet` no longer pass `kb`'s INFO lines through; a failing `kb` still shows its output. No computed value changes.
- **`rerun hostresponse --enrichment` writes its enrichment tables (PLAN `E2E-ENRICHR-01`).** Every `gget.enrichr` call passed `quiet=True`, which `gget.enrichr` does not take, so each one failed with only a warning. The `enrichment` extra now needs `gget>=0.27.9`, the first release with the `background_list` argument the call uses.
- **Read-filter worker processes exit when the filter is killed (PLAN `E2E-WORKERS-01`).** After `kill -9` or `SIGTERM` of the script alone, the workers stayed alive and held stdout open. Outputs do not change.
- **`rerun hostresponse` refuses an invalid CV mode, permutation null, cell-type or panel-in-fold combination with exit 2 (PLAN `E2E-HRPERMCELL-01`).** For example, `--permutations` without group CV ended in a Python traceback (exit 1). The rule is unchanged.
- **`run --read-filter` uses the `--cores` budget and is faster (PLAN `READFILTER-SPEED-01`).** It ran on one core and was about 76% of a full EBV run. On 1M real 10x v2 pairs the two modes together took 91 s before and 9.0 s with 16 cores (13.3 s with the default 6, 67 s with 1). Decompressed outputs and counts are unchanged. The `.gz` files are now one gzip member per 20,000 pairs, so their compressed bytes differ.
- **`Run.enrichment()` tests only detected viruses (PLAN `E2E-ENRICHFAMILY-01`). OUTPUT-CHANGING** for the Python API. It tested every indexed virus, so its adjusted p-values differed from `results/cell_type_enrichment.tsv`. Pass `viruses=` to test others.
- **`Run.enrichment(write=True)` writes to `posthoc/enrichment/` (PLAN `E2E-ENRICHWRITE-01`). OUTPUT-CHANGING.** It added a file to `results/`, so `check run` then failed.
- **`viralscan demo` takes `-o`, `-c`, `--verbose` and `--quiet` (PLAN `E2E-DEMOARGS-01`),** like the other commands.
- **`data fetch-sra` and `check chemistry` refuse a missing index, t2g or R2 file at once (PLAN `E2E-PREFLIGHT-01`),** not after a minute of work.
- **`open_run` accepts `"."` inside a sample folder and a sample folder with its own `sample=` (PLAN `E2E-OPENRUN-01`).** Its errors are now `RunOpenError`, a `ViralScanError` that is still a `ValueError`, and name `sample=`.
- **`cache_valid` and `ensure_viral_data` accept the directory `fetch_viral_data` returns (PLAN `E2E-DATAFETCH-01`),** as well as the cache root.
- **A removed command such as `doctor` or `build-ref` now names its replacement (PLAN `E2E-DOCS-01`),** and the docs no longer say the old names still work. The old flat `discover` and `evidence` forms still give a usage error.
- **`evidence run --review-candidates` no longer needs `--virus` (PLAN `E2E-REVIEWCAND-01`).** The candidate review never reads the target, but argparse required `--virus` anyway. It is now optional with `--review-candidates` and still required (exit 2, one error line) for a target run. `docs/cli_reference.md` regenerated. Found by the 2026-12-13 end-to-end test (case `P4-01c`).
- **`discover states --minimap2` says up front when the host-subtracted reads are gone (PLAN `E2E-STATESPARTIAL-01`).** Publishing a discovery deletes its own host-subtracted pair, so route (ii) cannot re-read it. The command now names the missing file and asks for a run with `host_filtered/` output.
- **`evidence run --virus` accepts a genome accession (PLAN `E2E-VIRUSACC-01`).** The help and error message say an accession is accepted, but `--virus NC_007605.1` found no target because only gene IDs, labels and calls were tried. A genome accession, versioned or bare, now selects that genome's whole virus, every segment included; an unknown accession is still refused. Found by the 2026-12-13 end-to-end test (case `P4-01b`).
- **`--cross-call` counts same-named directories of two samples separately, and `evidence plot` no longer overwrites one sample's figures with another's (PLAN `E2E-PLOTCOLLIDE-01`).** With `-o`, each evidence directory wrote to `<output>/<directory name>`, so the same virus in two samples shared one folder. A repeated name now gets its sample name in front (`S1_EBV`, `S2_EBV`); names that still collide are refused. Names that are already distinct are unchanged. Applies to the figures, `--coverage-map` and `--html`. Found by the 2026-12-13 end-to-end test (case `P4-02c`).
- **Post-run commands work on a copied or moved run (PLAN `E2E-MOVEDRUN-01`).** `config.yaml` keeps the absolute path of the place the run was made, and `rerun programs` (and the other post-run readers) looked for the count matrices there, so a copy failed with `Multimap H5AD not found at <old path>`. They now read the config through `RunConfig.load_here`, which uses the directory the file is in. `RunConfig.load` is unchanged. Covers `rerun programs`, `rerun hostresponse`, `evidence run`, `discover` and `translated`. Found by the 2026-12-13 end-to-end test (case `P5-02b`).
- **`run --reference --fasta ref.fa.gz` no longer crashes (PLAN `E2E-GZREF-01`).** `prepare_reference_inputs` read the FASTA headers as plain text, and the comma-separated join copied gzip bytes as they were, so a gzipped reference died with `UnicodeDecodeError`. Found by the 2026-12-13 end-to-end test (case `P2-03e`). No output change for plain FASTA.
- **`viralscan status --run-dir` refuses a missing path, a file, or a directory with no `run_manifest.json` in it or above it (PLAN `E2E-STATUS-01`), exit 2.** A sample directory still warns and lists, and a directory inside a run still works. It used to print `No post-hoc records` and exit 0, so a mistyped path looked like a run with no records. Found by the 2026-12-13 end-to-end test (case `P8-bad-run-dir`).
- **`build translated-index` refuses a `--host-mask` that is not a FASTA (PLAN `E2E-HOSTMASK-01`).** The file went to `kb ref --d-list` unchecked, so a JSON retrieval receipt next to the FASTA built an index with no host masking. Found by the 2026-12-13 end-to-end test (case `P1-06b`).
- **Gene programmes now find the marker genes of a `viralscan build ref` reference (PLAN `E2E-PROGIDS-01`), OUTPUT-CHANGING.** `build ref` names a gene `<accession>_<ID>` (`NC_007605.1_HHV4_BDLF3`) and writes `/` as `_`; the catalogue holds the bare STARsolo-form ID, so none of the 17 EBV markers matched and layer 2 skipped the virus with one warning. The STARsolo-form ID now also matches `<accession>_<ID>` when exactly one gene in the matrix has it; an ID found on two accessions stays unresolved, and exact matches, zero-padding and the unassigned-gene rule are unchanged. Runs on a `build ref` reference that used to print `none resolved` now get programme calls, so `gene_program_summary.tsv` and `gene_program_cells.tsv` change for them; `rerun programs` refreshes a finished run. Found by the 2026-12-13 end-to-end test (case `P2-02`). User decision 2026-12-14.
- **`viralscan build star-index` gives CDS-only viral genes an exon (PLAN `STAR-CDS-EXON-01`).** STAR builds genes from `exon` lines only, but most viral GTFs are CDS-only: in the cat42d panel 2,461 of 6,115 genes (164 of 2,343 viruses) had no exon, so STARsolo had 16 EBV-1 features where kb has 96 and `--star-confirm` reported EBV-2 as 80 % of EBV molecules on SRR12682296 (kb: 4 %). The viral GTF now gets one `exon` over the `gene` row of each such gene, the span kb indexes, so the STAR and kb viral gene sets are identical on that panel (6,114 genes; one gene with no `gene` row is absent from both). The manifest records `viral_gtf_prep` and its schema is `viralscan.star_hostvirus_index/2`. **Existing STAR indexes must be rebuilt** (`viralscan build star-index --force`): `run --star-confirm` refuses a `/1` index. New options `--kb-t2g` (fail if the gene sets differ) and `--prepare-only` (write the reference, no index). Only `star_*` labels change; no call, tier or threshold does (`STAR-GATE-01`).
- **Every number in `report.html` tolerates `NA` (PLAN `LANE1-FIXUP-01`).** Rates, multimap evidence, enrichment statistics and capture print `NA` for a missing or non-numeric value, including NaN, instead of stopping the report. The docs now give exit code 1, not 2, for a `--kb-params auto` refusal.
- **`--resume` keeps the strand that `--kb-params auto` chose (PLAN `KBPARAMS-02`).** The recorded strand pilot was reused only for `--strand auto`, so a resumed `--kb-params auto` run piloted again and could pick another strand. The advice for each sample (`-x`, `-w`, `--strand`, statuses and evidence) is now recorded in `run_manifest.json` under `kb_params`, also when it stops the run, and the per-sample step reuses the run's chemistry detection and tchem call instead of running them again.
- **`report.html` renders when the sensitivity depth fields are `NA` (PLAN `REPORT-NA-01`).** Since `LOD95-DEPTH-01`, a virus-only index (every two-step run) or a run without gene identity stopped in the `detection` rule with `TypeError: must be real number, not str`, because the report applied a number format to `"NA"`. Those cells now print `NA`, and "Depth OK" prints `NA` instead of a tick (the string `"NA"` was read as true). `sensitivity.tsv` and every other output are unchanged.
- **The chemistry check accepts an R1 longer than barcode + UMI (PLAN `CHEM-R1LEN-01`).** A 10x v2 library sequenced with a 28-cycle R1 (BC-1, GSE154900) was refused with "R1 implies a 12 bp UMI, not 10", because a bare R1 length of 28 was read as a 12 bp UMI. When the barcodes match an on-list, the on-list fixes the chemistry and only a TSO or poly-T at a conflicting offset, or an R1 shorter than barcode + UMI, refuses. `check chemistry`, `run -x` and `run --kb-params auto` now call 10xv2; the report's `chemistry` block gains `trailing_bases` (R1 bases kb ignores after the UMI) and `umi_len` is the called chemistry's. 10xv3 was not affected for R1 >= 28; an R1 of 26 on a v3 list now says "too short" instead of "implies 10 bp". Any R1 shorter than barcode + UMI on an on-list match is now refused, including 27 bp on v3 and 24 or 25 bp on v2; before, only 26 and 28 bp gave a UMI guess, so other short R1s passed with `umi_len: null`. The `chemistry` block changes for every called library: it gains `trailing_bases`, and `umi_len` is the chemistry's (for example 10, not null, for a 150 bp v2 R1 without adapter). The kb-params decision (technology, status, whitelist) does not read either field.
- **`rerun programs` finishes when no virus is detected (PLAN `PROGRAMS-EMPTY-01`).** It crashed with `KeyError: 'virus_name'` on libraries where layer 1 detected nothing, such as mock airway samples. It now writes `gene_program_summary.tsv` and `gene_program_cells.tsv` with their usual header and no rows, logs `no virus detected by layer 1`, and exits 0. The in-run gene-programme step shares the code.
- **`sibling_crossmap_note` compares unique molecules, not allocated totals (PLAN `SIBLING-UNIQUE-01`), output-changing for the note only.** The weaker of two near-identical siblings is flagged when its `molecules_unique` is at least 50 times lower than the dominant sibling's (threshold unchanged), or is zero while it has allocated molecules (the note says it has no unique support). The dominant sibling is the one with the most unique molecules; both zero gives no note. Allocation had flattened the old ratio: on EBV SRR12682296, EBV-1 vs EBV-2 allocated totals are 594328 vs 111538 (about 5:1, no note) while unique molecules are 448380 vs 1132 (about 396:1). The note now states the unique ratio and still names the allocated totals. Counts, `detected` and every other column are unchanged. `viralscan.compute.check_sibling_crossmapping` gains an optional `unique_molecules` argument; without it (no multimap step) the allocated totals are used and the note says so.
- **`hostresponse` uses only the run's called cells (PLAN `HOSTRESP-CALLED-01`), output-changing.** `rerun hostresponse` and the in-run rule keep the host barcodes listed in `results/called_cells.tsv` and drop the rest before alignment, so empty droplets no longer enter the models. Results change for any run whose host h5ad held uncalled barcodes (for example `counts_unfiltered/adata.h5ad`). On EBV `SRR12682296` the unfiltered matrix has 399957 barcodes; the old path densified all of them and was killed at 64 GB. With `--cell-calling none` every barcode is called, so nothing changes. `hostresponse_manifest.json` gains a `called_cells` block (`n_host_barcodes`, `n_called_cells`, `n_host_called`, `n_excluded_not_called`), and one INFO line reports the counts. A missing `called_cells.tsv` stops with a `ViralScanError` that names the file; it never falls back to all barcodes.
- **`run` checks for the bundled annotations before kb count (PLAN `PREFLIGHT-GTF-01`).** Without `--gtf`, an index without `<index>.build_manifest.json` and no `viralscan data fetch` cache made the `analysis` rule fail after 20 to 29 minutes of kb count. `run` now raises the same `ViralScanDataError` text before the output directory, kb or snakemake is touched (exit 1). A `--gtf`, `--reference`, `--ncbi-accession` or an index with a build manifest passes. `check env` prints a `warning:` line when the annotations are absent and keeps `ok` unchanged; the JSON report has a `viral_annotations` block.
- **One gem-group rule for barcode on-lists (PLAN `WHITELIST-RULE-01`).** The `check-whitelist` preflight and the chemistry check both drop one trailing all-digit `-N` (`utils.strip_gem_group`). Before, the chemistry check split at the first `-` and the preflight kept `-0`. Lines such as `GGGG-1-2` or `TTTT-0` can now change the preflight match rate and its pass or fail. Counts are unchanged.
- **One SAM layer (PLAN `SAM-01`).** CIGAR parsing, `AS`/`NH` tag reads and the `samtools view` stream live in `viralscan/sam.py` instead of five copies each. No output change. `strand_qc` and `competitive_plot` raise `CalledProcessError` when samtools fails.
- **The barcode-whitelist preflight moved into `chemistry` (PLAN `WHITELIST-FOLD-01`).** `viralscan check-whitelist` output is unchanged; `viralscan.whitelist_preflight` re-exports the same functions.
- **One barcode rule: a trailing `-N` gem-group suffix is dropped everywhere (PLAN `BARCODE-01`).** Multimap and enrichment dropped only `-1`, so barcodes ending `-2` or higher did not join to cell calling. Output changes only for such multi-lane runs; `-1` and bare barcodes are unchanged.
- **A missing `ngs_tools` stops the anellovirus alignment and discovery arms (PLAN `ONLIST-01`).** Both caught the error as "this chemistry has no on-list" and ran without barcode correction. One rule in `chemistry.onlist_path_or_none` now gives `None` only for Drop-seq and explicit geometries; a broken kb-python install raises.
- **One FASTA reader and one GTF reader (PLAN `SEQIO-01`).** `fasta_reader` and `gtf_reader` replace seven FASTA parsers and eight GTF row or attribute parsers; outputs are unchanged, `.gz` FASTA now opens everywhere, and a `>` line with no identifier raises a named error instead of `IndexError`. Two GTF `gene_id` rules that disagree on `ref_gene_id`, repeated keys and empty values are kept apart for a maintainer decision.
- **One PATH preflight and one STARsolo barcode-argument builder (PLAN `TOOLCHECK-01`).** `validation.missing_tools` and `star_run.starsolo_barcode_args` replace the pasted copies in `menu`, `host_filter` and `star_hostvirus`. STAR arguments, their order and every error message are unchanged.
- **The multimap step matches the kb matrix to its barcode and gene lists by name (PLAN `MULTIMAP-ALIGN-01`).** It matched them by position with a length check. It now reorders by name, logs how many rows and genes moved, and stops when the name sets differ. A transcript beyond `transcripts.txt`, a transcript missing from the t2g, or a t2g gene missing from `genes.txt` stops the run with counts and examples. A run whose files agree is unchanged. Use `viralscan rerun multimap` for a run that hits either case.
- **A cached Ensembl download is checked before reuse (PLAN `REF-CACHE-HASH-01`).** Reuse compares the file with the sha256 in its `.retrieval.json` and raises `RuntimeError` on a mismatch or a missing receipt; it never re-downloads over an existing file. Downloads go to `<name>.part` and are renamed, so a broken stream leaves nothing at the cache path. A cache without a receipt fails with a delete-to-refetch message. Built indexes and finished runs are untouched.
- **Host-response input is classified from every stored value (PLAN `HOSTRESP-RAW-01`).** The raw-versus-normalised decision used the top-left 100 by 100 block, so raw counts with a quiet corner skipped normalisation. A negative or non-finite value now raises; all-integer data is raw and is normalised; any non-integer value means normalised and logs a warning. Output changes only for inputs the old rule misclassified. Refresh with `viralscan rerun hostresponse`.

### Added since 3.0.0rc1

- **`viralscan fetch-sra <SRR|SRX|SRP|GSM...>` resolves runs, advises `kb count` parameters from the reads and downloads them with provenance (PLAN `FETCH-SRA-01`), new command.** It pulls the first 1,000,000 spots, names R1 and R2 by read length, runs the `--kb-params auto` advice (chemistry, tchem, strand pilot with `-i`/`-t`) and refuses unless every parameter is accepted. It then downloads every run in full (ENA FASTQ with md5 check, else `prefetch` + `vdb-validate` + `fasterq-dump`), removes partial files on failure, writes `fetch_manifest.json` (new schema `fetch_manifest.schema.json`, decompressed sha256 per FASTQ) and prints one `viralscan run` line per experiment (paths shell-quoted). A failed multi-run fetch removes the files of the runs it finished in that attempt (no resume); FASTQs of an earlier fetch that `--force` replaces are restored on failure; a run whose files or read lengths do not match its experiment's roles, a truncated NCBI result and malformed run accessions are refused. `--max-sra-gb N` caps the expected size; no cap by default. 10x GEM-X 5' and Multiome are refused (no kb-bundled on-list). Existing commands are unchanged.
- **`--multimap-af-small-thresh N`, alevin-fry's tiny-cell rule for `em-cell-af` (PLAN `EMAF-SMALL-01`), opt-in, not output-changing.** `run` and `rerun multimap` accept it; it applies to `em-cell-af` and the default `host-conservative-em-cell-af` (for the default, host-virus molecules are not counted and still give viral genes no mass); a cell with fewer than `N` molecules is not fitted and its ambiguous molecules split equally (alevin-fry resolves such cells, below its `--small-thresh` of 100, by winner-take-all and drops ties; ViralScan keeps one unit per molecule). Unset keeps every cell fitted, outputs and the run fingerprint unchanged. `em_cell_af_abundances(..., small_thresh=None)` and `build_multimap_layers(..., af_small_thresh=None)` take it keyword-only. Whether it moves the EBV-2 share is not measured.

- **`--multimap-af-resolution parsimony`: alevin-fry's UMI-graph molecule resolution for `em-cell-af` (PLAN `EMAF-PARSIMONY-01`), opt-in, explore, not output-changing when unset.** `viralscan run` and `rerun multimap` accept `--multimap-af-resolution {cb-umi,parsimony}` (`em-cell-af` and the default `host-conservative-em-cell-af`: molecules are resolved first, then host-virus classes are classified per resolved molecule and keep giving viral genes no mass). `parsimony` builds alevin-fry's per-cell graph on the BUS records (nodes are transcript set and UMI, Hamming-1 edges directed by read count, greedy cover by one transcript) before the per-cell EM. It changes the unique layer as well, because one-edit UMIs of one gene merge. Ties resolve in sorted order and the tiny-cell path is not mirrored. Unset keeps `cb-umi`: layers, `config.yaml` and the run fingerprint are unchanged. Design note: `docs/plans/2026-12-01-emaf-parsimony.md`; contract: `docs/v3_counting_contract.md`.
- **`em-cell-af`, a per-cell EM that mirrors alevin-fry and simpleaf (PLAN `EM-CELL-AF-01`), opt-in, not output-changing for existing runs.** `--multimap-method em-cell-af` (also `rerun multimap`) reallocates ambiguous molecules with one EM per cell over all of the cell's multi-gene classes, as `alevin-fry quant -r parsimony-em` does: unique molecules are fixed mass, the start is `(unique + 0.5) * 1e-3`, there is no sample prior, pseudocount or equal-split rule, and abundances below 0.01 are set to zero. A sibling with unique support in the cell therefore takes the ambiguous mass that `em-cell` partly keeps for the sibling without it. Each cell conserves one unit per ambiguous molecule; `multimap_diagnostics` has `model_scope: cell` and `cell_models` and no `global_model`. `--multimap-em-max-iter` is alevin-fry's iteration limit and `--multimap-em-tol` its per-gene absolute change limit (alevin-fry 1e-2, ViralScan default unchanged at 1e-6). The name is accepted but not listed in `--help`, and the default `host-conservative` is unchanged. `run_manifest.schema.json` `allocation_method` lists the new value. See `docs/v3_counting_contract.md`.
- **`viralscan demo` and the tester packet (PLAN `DEMO-01`).** `viralscan demo [--output DIR] [--cores N] [--keep] [--force]` copies a bundled two-read-pair dataset (2.3 KB under `viralscan/data/demo/`, the fixture of the golden test) into a new directory, builds its kallisto index, runs `viralscan run` and `check run`, and compares the 16 deterministic outputs with the pinned sha256 digests, printing PASS or FAIL per file. Exit 0 all pass, 1 a mismatch or failed step, 2 a missing tool (`check env --profile full` hint) or a non-empty output (the shared freshness guard). It writes `demo_report.json`; `--keep` keeps the run. `docs/tester_packet.md` gives the test.pypi.org install route for `b1` and `rc` tags (those tags publish to TestPyPI only), the environment check, the demo and what to send back. No pipeline output change; the golden digests are unchanged.
- **One tested page from install to the report, and one answer to "what do I open first" (PLAN `HAPPYPATH-01`, `OPENFIRST-01`).** `docs/happy_path.md` lists install, `build ref`, `check chemistry`, `run --kb-params auto`, `check run` and `status` in order; `tests/test_docs_sources.py` parses its commands against the CLI. There is no preset flag for the bundled panel: the page documents the `build ref --host ... --virus-accessions ...` command line instead. The first files to open are `report.html`, `results/viral_summary_core.tsv` and `results/sensitivity.tsv`, stated in the README, `docs/results.md` and `docs/output_reference.md`. Docs only.
- **tchem v0.1.0 has an install source (PLAN `TCHEM-SOURCE-01`, `FIRSTRUN-01`).** The Docker image and `Singularity.pixi.def` download the pinned release asset and check it against a sha256 stored in the repo; `Singularity.def` tests for the version; `scripts/install_tchem.py` and `pixi run install-tchem` do the same on a workstation; `docs/installation.md` gives the commands for Linux x86_64 and macOS and says how to fetch tchem's barcode lists. `viralscan check env` now prints a `tchem` block (path, version, expected `0.1.0`) and warns when tchem is missing or another version; `ok` does not depend on it. The README, the quickstart and the quickstart vignette use `--kb-params auto`; the reference vignette builds one `ref_human/` index. No pipeline output change.
- **Cell-calling flags on `run` (PLAN `CONFIG-KEYS-01`):** `--emptydrops-fdr` (0.01), `--emptydrops-lower` (100), `--knee-min-umi` (10.0) and `--cell-caller-rscript` (`Rscript`) set the config keys that had no flag. The defaults are unchanged, so outputs are unchanged. The run manifest records them, and a changed value changes the run fingerprint. `RunConfig.overwrite`, `RunConfig.f1` and `RunConfig.reference` are removed (nothing read them); `config.yaml` no longer carries those keys.
- **`viralscan.compute` (PLAN `API-FACADE-02`)** is the stable import path for `compute_stats`, `check_sibling_crossmapping`, `external_cells` and `CellCallingError`. It re-exports the worker-module objects, so output is unchanged. Four CI vignettes import from it instead of `viralscan.scripts.*`.
- **`viralscan.open_run(path)` (PLAN `API-FACADE-01`)** opens a finished run read-only: `.summary()` (`viral_summary.tsv`), `.cells()` (`per_cell_viral.tsv`) and `.adata()` (`adata_multimap.h5ad`). It accepts a run root or a sample directory and writes nothing. Documented in `docs/api.md`.
- **`run --kb-params auto` (PLAN `KBPARAMS-01`)** fills `-x` (when absent) and `--strand` (when absent or `auto`) from the built-in detector, tchem and the strand pilot, and stops the run unless every signal agrees.
- **EM non-convergence is visible (PLAN `CONTRACT-DIAG-01`).** A run whose EM allocation stops at `--multimap-em-max-iter` logs a warning and writes it into `summary.txt`.
- **`viralscan.contract`** holds the schema, count-schema, layout and inventory versions in one module (PLAN `CONTRACT-VERSIONS-01`); defaults are one table in `viralscan.defaults` (PLAN `CONTRACT-DEFAULTS-01`).
- **Deprecation mechanism (PLAN `DEPRECATE-01`).** A deprecated flag or Python name names its replacement and the first release that may remove it (3.1.0 for anything deprecated in 3.0). The bare `viralscan [OPTIONS]` form and `sensitivity.fragment_capture` carry the warning.
- **`viralscan.errors.ViralScanError` (PLAN `ERRORS-01`)** is the base class of all 19 exception classes the package raises on purpose (`ChemistryError`, `NCBIFetchError`, `ViralScanDataError`, `DiscoveryError`, `RunSafetyError` and the rest). Each keeps its `ValueError` or `RuntimeError` base, so existing `except` clauses still work. The CLI handles the base in one place: one `ERROR` line, exit 1. Exit codes and messages are unchanged.
- Docs: an exit-code table in the CLI reference, an API stability section, `docs/limitations.md`.
- **`docs/read_level_evidence.md` (PLAN `DOCS-RELEASE-01`)** is the user guide to the read-level evidence views: when to run `viralscan evidence`, what each output is, how to read the coverage map, the igv.js page and `strand_qc.tsv`, and what the views do not claim. The README has a "What's new in 3.0" pointer to it and to the migration guide.

- Fix (PLAN `EVID-COUNTED-01`): `molecule_support.tsv` gains a `counted` column and `read_support_summary.tsv` scores counted molecules only (new `n_molecules_not_counted`), so it matches `molecule_verdicts`, strand QC and splice. `viralscan evidence` now stops when the replay's barcode correction differs from the primary run (a missing `kb-python/whitelist.txt` after a corrected run, or a counted replay barcode absent from the primary matrix). Evidence directories made before this change score uncounted molecules in `read_support_summary.tsv`; rerun `viralscan evidence` to refresh them.
- Fix (PLAN `EVID-REVIEW-02`): `--dedup markdup|none` now applies to `read_start_profile.tsv` (the UMI BAM had replaced it), and `read_start_entropy`, `read_start_gini` and `max_50bp_window_fraction` use the 5' read start, so hotspot flags can change on reverse-strand reads. Rerun `viralscan evidence` to refresh.
- **Changed (PLAN `MECH-F`):** `viral_molecules_per_10k_est` is NA, with `denominator_note`, when the index has no host genes (virus-only index or unavailable gene identity); it no longer divides by the virus-only total. `pct_infected` is unchanged. A zero overlap between the matrix barcodes and the host barcode set logs a WARNING with the counts and continues (PLAN `AUD-13` B-10).
- **Removed (PLAN `TIER-01`):** the `strong` tier of `viralscan.evidence_tiers` (no `strong` tier in 3.0). `Calibration.strong` and `TIER_STRONG` are gone, a calibration with a `strong` point is refused, and study levels `L2`/`L3` map to `probable`. The module has no production caller yet, so no shipped output changes.
- **New option (PLAN `EVID-04`):** `viralscan evidence --html` (off by default; also `viralscan evidence-plot --evidence-dir DIR --html [--viral-fasta FA] [--annotation GTF]` on an existing directory) writes `igv_browser.html`: one self-contained igv.js 2.15.11 page (MIT, vendored in the wheel with its licence) with the viral genome, a seeded sample (cap 4000 reads per contig, fixed seed) of the member reads of counted virus-best molecules, `splice/splice.bam` reads when present, and a BED12 gene track. No network is used when the page is opened. The page states its sampling rule, population and the genes left out, and shows no number computed from the sample. Above 25 MB the read sample is halved and the page says so. Existing outputs do not change; the file is listed in `evidence_manifest.json`.
- Build (PLAN `REL-07`, `REL-08`, `REL-09`, `REL-10`, `REL-14`): `release.yml` records the tool versions (kb-python, kallisto, bustools, minimap2, samtools, snakemake, STAR) from inside the published image as `tool-manifest.json`, builds the Apptainer image from the image digest in a new `sif` job and keeps its SHA-256, and runs the tiny workflow in the locked conda environment, the image digest and the SIF in a new `parity` job that writes `parity_report.json`. `publish` now waits for both. New `scripts/release_parity.py` (`versions`, `run`, `compare`). No change to the package.
- Plot (PLAN `EVID-05`): `evidence-plot --coverage-map` draws one coverage track (deduplicated depth; raw stays in the `.tsv.gz`) over a `+` and a `-` gene lane. Only the 8 most covered genes are labelled, packed so labels never overlap. Genes longer than 20 kb are left out and counted on the figure; CDS-only genes reach their UTR ends and repeat copies are drawn separately. `coverage_map.<target>.json` gains `coverage_track` and `gene_track`. Figure only: file names and tables are unchanged.
- **New (PLAN `EVID-03`):** `viralscan evidence` writes `strand_qc.tsv` beside the other evidence outputs: aligned blocks of the counted virus-best molecules' reads, classified `sense`, `antisense`, `ambiguous_overlap` or `outside_annotation` against the panel GTF, with counts of blocks, reads and molecules. The expected orientation is calibrated per library on host reads that overlap one gene's exons, so a 10x 5' library (viral reads antisense) is not flagged. New optional `--host-gtf` supplies the host exons; without it, or with an unknown chemistry, too few host blocks (< 200) or no clear host orientation (< 80 % agreeing), the status is `not_assessed` with a reason. No existing output changes; `alignment_qc.tsv` is byte-identical. The `--strand` default is not changed.
- **New option (PLAN `EVID-02`):** `viralscan evidence --splice` (off by default) realigns the member reads of counted virus-best molecules to the viral genome alone with `minimap2 -ax splice:sr` (needs minimap2 >= 2.29, no fallback) and writes `splice/` (`splice.bam`, `junctions.tsv`, `splice_summary.tsv`, `splice_manifest.json`). Junctions count molecules, with reads beside them; annotated introns come from exon rows only (CDS-only genomes are `intron_matching_not_evaluable`); competitor mode is `not_assessed`. A junction supports viral RNA processing, not origin, infection or reactivation. Existing evidence outputs do not change.
- **New option (PLAN `PROG-MIXED-VETO-01`):** `--programme-mixed-veto {catalogue,any,betabinomial}` and `--programme-mixed-veto-alpha A` (also on `rerun-programs`) choose how a latent molecule turns a `productive` cell into `mixed`. `betabinomial` vetoes only when the cell's latent-veto molecules are improbably many for a lytic cell at its load (one-sided beta-binomial test per cell, default alpha 0.01), using a per-virus fit in the new packaged `gene_program_vetoes.tsv`. Default `catalogue` keeps every virus on `any`, the earlier rule, so no call changes; unset flags keep `--resume` fingerprints. KSHV ships a fit (mean 0.007365, rho 0.006506) but stays on `any` until a held-out test passes. `gene_program_summary.tsv` gains `mixed_veto_rule`, `mixed_veto_mean`, `mixed_veto_rho` and `mixed_veto_alpha`.
- **New columns (PLAN `PROG-MIXED-VETO-01`):** `gene_program_summary.tsv` gains `n_cells_lytic_programme` (productive + mixed) and `gene_program_cells.tsv` gains `lytic_programme`. The productive/mixed split is load-driven; their sum is not.
- Build (PLAN `REL-12`, `REL-13`): `tests/test_workflows_pinned.py` parses every workflow and fails on a `uses:` that is not a 40-hex commit pin with a `# vX.Y.Z` comment, and on a release job that does not reach the `ci-gate` job. No workflow change: all 15 actions were re-resolved against their tags and match.
- **New (PLAN `EVID-01`):** every post-hoc verb (`evidence`, `evidence-plot`, `rerun-multimap`, `rerun-programs`, `host-loss`, `discover`, `discover-collapse`, `discover-states`, `hostresponse`, `translated`) writes one JSON record per invocation to `<run>/posthoc/records/` (or `<output>.records/` when `--output` is outside the run): state, settings, code identity, input and output hashes. New `viralscan status --run-dir RUN` lists them. No output of any verb changes.
- **New option (PLAN `PROG-MINMOL-01`):** `--programme-productive-min-molecules N` (also on `rerun-programs`, `programme_productive_min_molecules` in the config) sets the molecules a productive marker needs before it counts toward productive breadth; latent breadth is unchanged. The default stays 1 (any nonzero value), so no call changes. On the development libraries `N=2` cut BC-1 `mixed` calls but also cut lytic KSHV productive calls and moved HSV-1 productive calls to `indeterminate`, so it did not pass the default gate (numbers in PLAN `PROG-MINMOL-01`). `gene_program_summary.tsv` gains a `productive_min_molecules` column.
- **Output change (PLAN `PROG-KSHV-MARKERS-01`):** KSHV gene-programme calls change. PAN, K4, K3 and ORF52 are now productive markers and ORF37 (never seen on the unique layer) is dropped. K12 carries the new `induced_in_lytic` catalogue column: it still supports `latent` but no longer turns a `productive` cell into `mixed`. The column is optional, so other catalogues load unchanged.
- Fix (PLAN `SCAUTOQC-01`): `--scautoqc` retries the Ensembl BioMart annotation query (3 attempts, 5 and 15 s waits) before failing, so one transient BioMart error no longer aborts a long run.
- Fix (PLAN `BUILDREF-HOSTDUP-01`): `build-ref --host` no longer fails on identical host transcripts (Ensembl cDNA has them); they are kept and counted in the log. Exact duplicates involving a viral record still stop the build.

## 3.0.0rc1 (release candidate; date set when tagged)

The `v3.0.0rc1` tag of 2026-10-23 never produced a release (its three release runs failed before publication), so everything since is part of this candidate and the tag will be moved when rc1 is cut (PLAN `RC-03`).

- Build (PLAN `REL-11`): the Docker base image is now Miniforge 26.9.4-0 on Ubuntu 24.04 (was a 2024 Ubuntu 20.04 image), the image lock drops dev tools and carries security bumps, and the release job prints and keeps the image-scan findings, reading reviewed exceptions from `.grype.yaml`.
- Fix `--tchem auto` stopping every 10x 5' run: tchem gives no kb command for 5' v1/v2, so the layout's own barcode+UMI lengths are now compared with `-x` (agree if equal, stop if different) (PLAN `TCHEM-5P-01`).
- Fix `--scautoqc` on multimap H5ADs: scoring called cells only crashed when the AnnData carried sparse non-QC `obsm` matrices (`viral_groups_*`); only `scautoqc_*` keys are written back now (PLAN `SCAUTOQC-01`).
- Fix `--tchem auto` stopping a Drop-seq run: tchem names the layout but gives no kb command, which was a `no_call`. It now agrees when the layout name matches `-x` (`dropseq`); other unmappable layouts still stop the run (PLAN `TCHEM-DROPSEQ-01`).
- Fix `--scautoqc`: sctk 0.2.0 crashed with `TypeError: ... unexpected keyword argument 'warm_start'` when a QC Gaussian fit did not converge; ViralScan now patches that retry (PLAN `SCAUTOQC-01`).
- Feat (PLAN `DEF-04`): a reference where some viruses have only a whole-genome unit (`gene_biotype whole_genome`) now logs one warning naming them. The unit is kept; their counts are whole-genome, not per-gene.
- Reference (PLAN `REF-13`): `build-reference` normalises the viral GTF before `kb ref`. CDS-only genes get exon rows, single-protein spliced genes lose their introns, and HHV-6B repeat copies get one transcript each, so target counts of user-built references change. `viralscan --reference` does the same on a copy (`index/reference.normalised.gtf`, hashed as `content_files.normalised_gtf`); your GTF is never modified and host cDNA rows are copied unchanged. Shipped GTFs are untouched.
- Docs (PLAN `DOC-10`): unbacked quantitative wording is removed or softened in `cli_reference.md`, `reference_panel.md`, `faq.md`, `output_reference.md` and this file (host-filter `p_unique` table, "3.5x", "lost 96.5%", TTV k-mer share, "~3x faster / ~6x lower memory"); the claim checker lives in ViralScan-reproducibility and becomes a failing gate there. Registered markers added where an existing claim covers the number.
- Removed (PLAN `DLIST-02`): the opt-in `--host-capture` option, its `host_capture` rule and `results/host_capture.tsv`. The gate was never met and it never ran end to end on real kallisto. Default runs and their `--resume` fingerprints are unchanged.
- Change (PLAN `SCAUTOQC-01`): `--scautoqc` now runs after detection and scores only the called cells (`results/called_cells.tsv`); empty droplets no longer shape the SCTK distributions. Other barcodes keep NA flags and NaN QC coordinates. The legacy UMAP count/gene filter is unchanged.
- Docs (PLAN `AUD3-02-OPEN`): the report no longer says the neighbour-enrichment null is uncalibrated. On the host-only graph it holds its nominal false-positive rate when positive cells are random; a new test pins that rate.
- Fix (PLAN `SIGTERM-GROUP-01`): SIGTERM or Ctrl-C during the `kb ref` index build or the `--strand auto` pilot now stops kb and kallisto too; before, only a running snakemake got the signal.
- Fix (PLAN `CORES-AFFINITY-01`): `--cores` is clamped to the CPUs the process may use (a Slurm allocation), not every CPU on the node.
- Fixes (PLAN `REVIEW-FIX-E`): post-hoc verbs refuse an `--output` inside a run's own tree (outside `posthoc/`), `--force` included; `rerun-multimap` validates its options before copying and leaves a NOT FINISHED tree if it fails midway; `hostresponse --force` restores the old results when the run fails and `too_few_shared_barcodes` exits 1; auto-evidence drops folders of genera no longer detected. No scientific output changed.
- Run lifecycle (PLAN `REVIEW-FIX-D`): `run` holds `<output>/.viralscan.lock`, so a second run on the same output is refused; `--resume` clears snakemake's stale lock itself; SIGTERM/Ctrl-C stop snakemake and kb (SIGTERM exits 143); READMEs say NOT FINISHED as soon as a resume starts; crash `.tmp` files no longer make an output look non-empty; a file or unwritable path as `--output` gives one error; `summary.txt` Runtime is cumulative across resumes and `--resume` logs `resume_attempts` in `run_manifest.json` instead of overwriting the first attempt's chemistry and tool blocks.
- Fixes (PLAN `REVIEW-FIX-G`): bad inputs (truncated `.gz`, a directory where a file is expected, unwritable paths) end in one `ERROR` line and exit 1 instead of a traceback; `translated-index` checks its input paths before downloading PalmDB.
- Fix (PLAN `REVIEW-FIX-F`): `validate-run` now checks every file listed in `results/artifact_inventory.json` (issues `inventory_artifact_missing`, `inventory_hash_mismatch`); a deleted or truncated result file no longer passes. Runs without an inventory are unaffected.
- **Output changes (REVIEW-FIX-A):** `em-cell` now splits a molecule equally when none of its genes has cell-local unique support, even if the cell has support at other genes (before, the sample prior decided it), so em-cell `counts_ambiguous_allocated` can change for such cells. `host_viral_ambig_fraction` is now mixed / (unique viral + mixed) and no longer clamped, so it can change under every method (under host-conservative it was clamped to 1.0 or NA). `rerun-multimap` now updates `uns["multimap_diagnostics"]` (`method`, `model_scope`). New `count_audit.tsv` column `offlist_barcode_molecules` (CB-UMIs whose barcode is not in the kb barcode list). A barcode list where `AAAC` and `AAAC-1` collide is now an error.
- **Output change (REVIEW-FIX-C):** `read_support_summary.tsv` `n_human_equal_or_better` counts only molecules with the `human_equal_or_better` flag; it used to include host-only and unaligned molecules. Cell-type enrichment now raises `ValueError` when obs barcodes such as `AAAC-1` and `AAAC` collide after the `-1` strip. The support fraction S is unchanged (host-only and unaligned molecules stay outside it, now documented).
- Fixes (PLAN `REVIEW-FIX-B`): an explicit `0` for `emptydrops_lower` or `hostresponse_stab_min_prob` is no longer replaced by the default. `emptydrops_fdr` outside (0,1), `emptydrops_niters`, `hostresponse_n_stab_iter` or `hostresponse_top_n_genes` below 1, and `knee_min_umi` <= 0 now exit 2. `--cores` above the CPU count is clamped with a warning.
- **Output change (REVIEW-FIX-H):** a run whose R1 and R2 have different read counts now fails with `R1 has N reads, R2 has M` (new `fastq_pair_check` rule); before, kallisto paired by position and silently dropped reads. The pair count goes to `log/fastq_pair_check.json` (`"pairs": null` when an old run resumes after its FASTQs were deleted).
- Dependencies (PLAN `REVIEW-FIX-H`): `scanpy>=1.10` is now required (`sc.pp.pca(mask_var=...)`); the deprecated `use_highly_variable=True` is gone; `sctk` (`scautoqc` extra) installs on Python < 3.12 only; `scipy.io.mmread` results are wrapped so scipy 1.20 `coo_array` works.
- **Output change (ALIAS-LAYERS-01):** `adata_multimap.h5ad` no longer has the four duplicate layers `counts_original` (use `counts_unique`), `counts_corrected` (use `counts_ambiguous_allocated`), `counts_combined` (use `adata.X`) and `counts_host_viral_selected_sibling_weighted` (use `counts_host_viral_selected_equal`); `rerun-multimap` stops writing them too. Values of `X` and every other layer are unchanged. Readers in the package prefer the new name and fall back to the old one, so h5ads from earlier versions still work.
- Fixes (PLAN `RUN-CORRECT-01`): cell-type enrichment no longer drops cells when only one side has a `-1` barcode suffix; `--gene-programs` with `--no-multimapping` exits 2; stale `viral_loci.tsv` / `cell_type_enrichment.tsv` are removed on a rerun that no longer produces them; `rerun-multimap` no longer copies `<sample>/posthoc/` and records the current `layout_version`; a failing `kb count` shows the tail of `kb_count.log`; the `.snakemake/log` hint names the real directory.
- **Output change (MOLVERDICT-01):** `viralscan evidence` keeps unmapped reads in `molecule_verdicts.tsv.gz`. A molecule whose reads are all unmapped is now an `unaligned` row (before, it was dropped and the `unaligned` count in `molecule_verdict_summary.tsv` was always 0), and `reads`/`counted` include unmapped reads. Tier measures now report counted all-unmapped molecules as `n_excluded_unaligned`. The support fraction can change: a molecule whose only counted read is unmapped, but whose other reads aligned, now enters its denominator.
- **Breaking (LAYOUT-V3-01, layout version 3):** `log/analysis.txt` -> `results/analysis_genes.txt`, `log/found_genes.txt` -> `results/found_genes.txt`, `plots/SuperExpressor_<virus>.{tsv,json}` -> `results/superexpressor/`, in-run `hostresponse/` -> `results/hostresponse/`; `discover` and `translated` default to `<run>/<sample>/posthoc/<verb>/` (one post-hoc level; `rerun-multimap` stays at `<run>/posthoc/`). Layout v1/v2 runs still validate and every reader falls back to the old paths. New: `<sample>/README.txt`, run-level `README.txt`, `results/artifact_inventory.json` (schema `artifact_inventory.schema.json`, `git_sha` now nullable, optional `size_bytes`). `docs/output_reference.md` tree synced with the code.
- Findability (PLAN `FINDABILITY-01`): `README.txt` is also written at run start, marked NOT FINISHED, and lists only the files of the enabled options, how to read a negative and what is safe to delete; the report's file table is generated from `outputs.RESULT_FILES`; `docs/output_reference.md` documents every `adata_multimap.h5ad` layer; `summary.txt` keeps one runtime footer across `--resume`; `host-loss`, `rerun-programs` and `hostresponse` refuse a non-empty `--output` unless `--force` (one guard, `run_safety.require_fresh_output`, also used by `rerun-multimap` and `translated`); `--run-dir` help says run root vs sample directory. No scientific output changed.
- CLI: malformed run manifests, unwritable `--json` paths and a missing `evidence-plot` directory give one error line instead of a traceback; flag errors (`--cores 0`, `--cell-calling external` without its file, `--star-confirm` and `--auto-evidence` combinations, `build-ref` without `--host`) exit 2; `run` checks RunConfig rules before the chemistry check or any download; `--ncbi-accession` with `-i`/`-t` is rejected; options with no effect in the chosen mode log a warning (PLAN `CLI-EXIT-02`).
- CLI: Ctrl-C exits 130; declining the `--reference` prompt exits 1; flag-combination errors exit 2; `--cores/-c` is the thread flag everywhere (`--threads` stays an alias); `translated-index` takes `--output/-o` (`--out-dir` stays); `--verbose` and `--quiet` are mutually exclusive; `viralscan --version` no longer imports numpy/yaml; plain usage when not a TTY or `NO_COLOR` is set; bare `viralscan` prints help to stderr and exits 2 (PLAN `CLI-MATURE-01`).
- Added `viralscan host-loss`: D15/D16 truth-read loss at the STAR host filter from `fragment_lineage.tsv.gz`, reported as a lower bound under `posthoc/host_loss/` (PLAN `HOST-05a`). `--star-confirm` now keeps `star_hostvirus/star_read_fates.tsv.gz`, per-read STAR fates written before the prune (PLAN `STAR-FATE-01`).
- Added the kallisto translated search as an exploratory post-hoc arm (AA-11 oracle in the reproducibility repo reproduces the frozen arm P summaries for three chemistries): `viralscan translated-index` (annotated viral proteins + PalmDB RdRP, `kb ref --aa`, plain host D-list, kallisto >= 0.51.1 required) and `viralscan translated` (`kb count --aa` on a completed run, per-virus/protein UMI summaries under `posthoc/translated/<sample>/`). Never changes `detected` or tiers (PLAN `AA-08`..`AA-12`).
- `viralscan run --discover --kraken2-db DIR` runs Kraken2 discovery on every sample once the run is complete, into `posthoc/discovery/<sample>/` (PLAN `DISC-14`).
- `viralscan discover` defaults `-o` to `<run-dir>/posthoc/discovery/<sample>`; an explicit output may sit under the run's `posthoc/` folder (PLAN `DISC-16`).
- Added `viralscan discover-states`: candidate states for a published discovery from the run's own STAR or kb evidence (optional minimap2 read support). A Kraken2-only taxon stays `observation`: the `prioritized` state and `--k` were removed before release because the frozen DISC-12 benchmark found no `k` (rule 2) and says to leave it unbuilt. Never changes `detected` or tiers (PLAN `DISC-15`).
- CI runs the real-STAR tests (`star` in the integration environment) and a new end-to-end `run --host-filter starsolo --star-confirm` test on the tiny fixture; `star_hostvirus.star_index` accepts `sa_index_nbases` (PLAN `STAR-05`, `STAR-06`).
- Docs: the site is cut to 13 sidebar pages. `docs/results.md` replaces `inspect_results.md` + `assess_evidence.md`; `api_reference.md` is folded into `api.md`; `reference_help.md` and `project_info.md` are removed. `v3_counting_contract.md`, `panel_integrity.md`, `workflow_comparison.md` and `reference_maintenance.md` leave the sidebar but keep their paths (PLAN `DOCS-REV-02`).

- `viralscan discover --called-cells FILE` replaces the run's own `called_cells.tsv` (e.g. the EmptyDrops cells of a full-matrix run when a two-step run called only virus-carrying barcodes). The file's barcode space comes from its own `cell_calling_input.json`; its path and sha256 are recorded in `provenance.json` and the sha256 enters the fingerprint.

- Added `viralscan discover` and `viralscan discover-collapse` (PLAN `DISC`): Kraken2 classification of a completed run's host-unmapped reads, grouped by cell barcode and UMI into `cell_taxon.h5ad`, `candidates.tsv` (observation state only), `qc.json` and `provenance.json`, published atomically with a fingerprint and a no-op rerun. Classifications are not infection calls; the primary counts, `detected` and tiers do not change, and no discovery performance claim is made. Optional `environment.discovery.yml` and `viralscan doctor --profile discovery`. See `docs/discovery.md`.

- **Breaking (CLI-UNIFY-02, layout version 2):** post-hoc verbs write under `<run-dir>/posthoc/` by default
  and never modify the run's own outputs. `evidence`: `--output` optional (`posthoc/evidence/<virus>`);
  `rerun-multimap`: `-o` optional (`posthoc/multimap_<method>`, still must be empty); `rerun-programs`: writes
  `posthoc/programs/` (no longer in place, no marker re-stamp); `hostresponse`: `posthoc/hostresponse`;
  `evidence --review-candidates`: `evidence_review.tsv` moves from `results/` to the evidence output
  directory. `run_manifest.json` records `layout_version: 2`; `validate-run` accepts 1 and 2 and ignores
  `posthoc/`.

- The evidence step writes scPathoQuant-style coverage maps (`<ref>_coveragemap.<layer>.{png,pdf}`, via `bamCoverage`, `gtf2bed` and `pyGenomeTracks`) plus a read-competition track figure and a stacked histogram, replacing `coverage.raw_vs_deduplicated.png`. New tools in `environment.coverage.yml` (optional; `viralscan doctor --profile coverage`): `pygenometracks`, `deeptools`, `bedops`. The read-competition classification also works on STAR/STARsolo BAMs (no `SA` tag): partners come from the other records of `NH`>1 reads (`samtools view -N`).
- **Breaking:** `viralscan hostresponse -o RUN_DIR` is now `--run-dir RUN_DIR` (it was an input run
  directory, unlike `-o/--output` elsewhere). `-o` errors with the replacement; `--output DIR` is optional and
  names where hostresponse writes (see the layout-version-2 entry above for the default).

- Added `viralscan.star_hostvirus` (PLAN STAR-HOSTVIRUS-01): builds one STAR index of the host genome
  (`HOST|` contigs) plus the viral panel (`VIRUS|`), and aligns host-unmapped read pairs with STARsolo
  (multimappers kept, CB/UB tags) to a coordinate-sorted, indexed BAM for coverage maps. Run from the
  workflow with `viralscan run --star-confirm` (PLAN STAR-04, below).
- New `viralscan star-index` verb (PLAN STAR-03) builds the host + viral-panel STAR index and writes
  `star_hostvirus_index.json` (input sha256, STAR version, arguments). `viralscan run --star-confirm
  --star-hostvirus-index DIR` (PLAN STAR-04; needs `--host-filter starsolo`) aligns the host-filtered reads
  to it and adds `star_reads_primary`, `star_reads_any`, `star_molecules`, `star_host_competing`,
  `star_other_virus` to `viral_summary.tsv` plus `results/star_support_by_virus.tsv`. Labels only: no call
  changes. STAR can miss short fragments, drops reads over 100 loci (HHV-6A/6B/7 telomeric repeats, so `star_host_competing` is a lower bound) and does not wrap circular genomes; the
  spike-in detection-limit experiment (SPIKE-01) has not been run.
- `star_hostvirus` hardening (PLAN STAR-02): barcodes are corrected against the chemistry's on-list by
  default (raw barcodes only for list-less chemistries); `--strand forward|reverse|unstranded` maps to
  `--soloStrand` (it was fixed to Unstranded); STAR 2.7.11b's exit-139 zero-mapped crash is recovered through a
  shared `viralscan.star_run` (also used by `anello_align`); new per-virus summary
  (`star_reads_primary/any`, `star_molecules`, `star_host_competing`, `star_other_virus`) and an optional
  prune to a VIRUS|-only BAM.
- `evidence-plot --coverage-map` now accepts a bare GTF seqid `ACC` for a viral BAM
  reference `CLASS|ACC` (host contigs are never prefix-stripped) and records the matched
  seqid and whether it was normalised in `coverage_map.<target>.json`.
- SuperExpressor summaries now require a complete called-cell denominator. In the
  fixture with 1,000 called cells, 50 viral-positive cells and two reaching 10
  allocated molecules, the derived percentage changes from **4.0% to 0.2%**.
  Explicit legacy subset mode remains available with warning/provenance. Empty
  summaries retain the full header. Primary counts and detection defaults do not change.
- High-burden PNGs use called cells and host-only depth, with exact TSV/JSON
  sidecars, explicit missing-null status, display-floor wording, and labelled
  figure-only truncation. Coverage comparisons preserve uncovered viral bases.
- Added opt-in accession coverage maps, source-labelled candidate review, and
  pool-scoped tier-2 molecule fingerprints. These are diagnostics, with no
  scientific performance claim or change to the frozen validation gate.

---

## 3.0.0rc1 (continued): entries from the 3.0.0 development series, formerly `[Unreleased]`

### Added
- **Research-tree size guard (RESTREE-01).** `.gitignore` rules keep bulk analysis outputs untracked, and `scripts/check_tracked_file_sizes.py` (run by `tests/test_tracked_file_sizes.py`) fails if a tracked or staged `analysis/` or `results/` file exceeds 1 MB, unless listed in `config/large_file_allowlist.txt`.
- **Near-duplicate screen and host-homology warning at reference build (AUD3-05, P2-01).** `validate_reference_records` now also flags records that are a near-copy of another record on either strand (under 5% of the record's canonical 31-mers outside the others, the existing `kmer_twin_of` cut, now in `viralscan.kmer_sharing`); a warning by default, a build failure with the new `--strict-reference` on `build-ref` and `scripts/build_bundled_panel_ref.py`. Declared catalogue siblings are exempt. A diverged (about 10%) homologue is not flagged: its threshold is PLAN REF-08. A build without `--genome-dlist` now logs that host homology was not measured. Exit status is unchanged by default.
- **Probable/strong evidence-tier code (TIER-01).** `viralscan.evidence_tiers` is a pure module built to the frozen `calibration.threshold_search` contract of the v3 protocol: it reads the 45-point cutoff grid from the protocol, selects the most conservative eligible point within one standard error of the best training F1, and returns no tier when no grid point has zero host-only and planted-homology false calls. Without a supplied calibration result the tier is `uncalibrated`; nothing assigns `probable` or `strong` otherwise. Not wired into any output yet, and no calibration was run. `scripts/adjudicate_candidates.py` appends a `package_tier_analogue` column (L0 candidate, L1 probable, L2 strong, L3 strong); package tiers and study claim levels remain separate scales.
- **Discovery-study tooling (Track B, ADJ-01, LONG-01/02, CAL-13, LOCK-02).** Four checkout scripts for the broad virus discovery study; none ships a numeric threshold, the values come from a calibrated protocol lock. `scripts/adjudicate_candidates.py` assigns claim levels L0-L3 per library and virus from the DSR-02 read evidence and the unique layer (host expression is never read; anelloviruses cap at L1, non-herpesviruses at L2; without a lock every call is L0). `scripts/longitudinal_compile.py` builds per-subject depth-normalised trajectories and event labels and demotes a new detection or burden increase whose molecules or loci appear in another subject's library in the same run or lane. `scripts/cal13_decoys.py` makes seeded 6-let-preserving shuffled decoys and scores calls against them (stratified empirical p, target-decoy and BH q, expected false calls per library). `schemas/v3/protocol_lock.schema.json` and `scripts/validate_protocol_lock.py` validate `protocol-v1.lock.json` and re-hash every file it cites.
- **TusslChemistry (`tchem`) second opinion on the chemistry (CHEM-02).** `viralscan` and `viralscan check-chemistry` run [tchem](https://github.com/Tussl-Co/TusslChemistry) (v0.1.0, a Rust binary the user installs; barcode lists via its `scripts/fetch_whitelists.sh`) beside the built-in detector and compare barcode+UMI geometry. Flags `--tchem {auto,require,off}` (default `auto`: used when a binary is found, skipped otherwise), `--tchem-bin`, `--tchem-whitelists` (also `$VIRALSCAN_TCHEM`, `$VIRALSCAN_TCHEM_WHITELISTS`, `$TUSSL_CHEMISTRY_WHITELISTS`). A disagreement with `-x`, or a tchem `ambiguous`/`no_match`, stops the run unless `--force-technology`. The call is recorded under a `tchem` key per sample in the manifest. Checked against the real binary on 80 Track A libraries.
- **Truth-panel generator (VAL-01/02/03/05, tiny scale).** `scripts/generate_truth_panel.py` writes seeded paired FASTQs with truth manifests for the v3 validation panel (synthetic background; `--generation-seed` required; `--production` refuses until the protocol is frozen). `v3_partition.unit_id`/`split_libraries` add the donor-library split. Code only: no outcome run.
- **Truth-panel generator takes real references and barcodes (AUD-18).** `--viral-fasta` + `--gene-spans` (and optional `--sibling-pairs`) plant reads from real genomes and strand-aware gene models, with `unique`/`ambiguous` truth following those models; `--onlist` draws all barcodes from a real 10x on-list. Input hashes go under `inputs` in `run_manifest.json`. Without the options the output is byte-identical to before. See the generator design doc, section 8a.
- **Truth-panel generator: CB-preserving hops (M04-GEN, Arm X).** `--hop-preserve-cb` makes a hopped molecule keep the donor `(CB, UMI)` instead of taking a random uninfected barcode of the recipient. `truth_manifest.tsv` then gains `hop_donor_sample_id`, `hop_donor_molecule_id`, `hop_cb_preserved` and `hop_landing` (`cell`, `empty` or `other`, from the recipient's barcode pool), and `run_manifest.json` gains `hop_mode`. Off by default: without the option the output is byte-identical to before. See the generator design doc, section 8b.
- **Truth-panel generator: real-background `D1` mode (M04-GEN, Arm P).** `--background-r1/--background-r2` (+ `--background-chemistry`, `--n-background`) take a real 10x FASTQ pair as the background: each planted `synthetic_factorial` sample is the library's reads verbatim (names rewritten, qualities kept) plus planted molecules, and every one has an unplanted twin made of the same reads with nothing added. Background reads carry truth `unknown`, planted molecules go into the library's most frequent barcodes, and `twin_sample_id` / `background_library_id` pair the arms. `plant_anello_10x.py` gains `iter_background`, which `copy_background` now uses (its output is unchanged). Without the options the output is byte-identical to before. See the generator design doc, section 8c.
- **Scorer: hopped/ambient molecules in a negative reported three ways, truth tiers T1-T5 (M04-SCORE).** `v3_score.score_negative_libraries` gives the unconditional any-virus false call (the headline, per-virus rates alongside), the rate after excluding libraries whose call is fully explained by documented hop/ambient molecules (with their provenance), and the contamination-attributable share, always together. Tiers T1-T5 are validated and never pooled (mixed tiers are refused; T5 is not scored); the scorer takes the tier as input and assigns none. `origin = unknown` background is accepted and never truth, `hop_*` columns are validated, and D1 manifests are exempt from requested == realised. No acceptance threshold.

- **Per-marker polyA capture fields in the programme catalogue (AUD-17, M-02).** `gene_programs.tsv` gains `polya_capture` (`yes`/`no`/`unknown`) and `capture_basis`. `yes` is annotation-implied from RefSeq, `unknown` is the default; HSV-1 `LAT` is `unknown` (PMID 38445887). A virus with such a marker gets a `caveat`; a productive one makes `reactivating`/`latent` read `indeterminate`. No current call changes (EBV and HCMV markers are all `yes`). The competitive host+virus reference (M-05) is a design note only: `docs/plans/competitive-host-virus-reference.md`.
- **Ambient-RNA screen and cross-run barcode-swap check (M-03).** `viral_summary.tsv` gains nine descriptive columns (`ambient_viral_fraction`, `ambient_viral_fraction_ub95`, `n_ambient_barcodes_with_virus`, `soup_expected_cells_max`, `soup_expected_cells_ge2_max`, `soup_tail_p_cells`, `viral_depth_spearman`, `ambient_assessment`, `ambient_basis`): the calibration-free `rho = 1` soup bound with a Poisson upper confidence bound, `not_assessed` (blank, never 0) for virus-only indexes, `--cell-calling none`/`knee` and runs with no host depth. `detected` and every tier are unchanged. Two-step runs carry per-barcode STARsolo host totals in `host_cells`. `scripts/swap_check.py` tests barcode overlap between libraries a user-written pool manifest declares to share a pool and whitelist. The `contamination` row of `interpretation_flags.tsv` shows the screen but stays `not_assessed`. Doublets and uptake are out of scope (claim limit in `docs/output_reference.md`).

### Changed
- **One CLI grammar; quantification is `viralscan run` (CLI-UNIFY-01, breaking).** `-s1/-s2` become `--r1/--r2`; the single-dash long flags (`-ref`, `-gtf`, `-fasta`, `-f1`, `-umap`, `-acc`, `-mm`, `-v`) and the `--visual False` value form are removed; `--data-cache-dir` becomes `--cache-dir`, run `--cell-types` becomes `--cell-type-labels`, `--hostresponse-control-mito` becomes `--hostresponse-mito-control`, `hostresponse --hostresponse-min-umi`/`--detection-threshold` become `--min-umi`, `validate-run` takes `--run-dir` and `--json PATH`, and `doctor --json` takes a path. Removed spellings fail with the replacement named; prefix matching is off on every subcommand (`allow_abbrev=False`), so an abbreviation that used to resolve, such as `--coverage` for `evidence-plot --coverage-map`, is now rejected: spell the full option. A bare `viralscan [OPTIONS]` still runs `run` with a deprecation warning. Config keys and `run_fingerprint` are unchanged.
- **Detection and multimapping stop when the Virus Identity table does not match the kb matrix (AUD3-01a, audit P9-02).** A matrix column the table does not list (for example the table lists `vB_g1`, the matrix holds `vB_g1.2`) used to make a real detection vanish without a row, line or warning on `--cell-calling none`, an external list or two-step mode; it now raises an error asking for the analysis step to be re-run. Viral table genes that are absent from the matrix log one warning. Thresholds and denominators are unchanged.
- **Detection gate no longer loses a molecule split 6 or 7 ways to float rounding (AUD3-01b, audit P9-03).** `detect_genes` and the called-cell gate compared summed viral molecules with a bare `>=`, so six or seven copies of 1/k that sum to just under 1 in float64 dropped the virus with no row and no CANDIDATE ONLY. Both now use the same 1e-6 relative tolerance as the infected-cell rule. Thresholds, layers and denominators are unchanged; a mass of 0.99 is still below the gate.
- **UMAP neighbour-enrichment test runs on a viral-free graph (AUD3-02, P5-01/P5-07/P8-01).** The permutation p-value in the `--umap` annotation is computed on a host-only kNN graph (host size factors, HVGs without viral genes, PCA), not on the viral-inclusive UMAP whose embedding contains the genes that define the labels (random labels gave p < 0.05 in 15/15 runs). The UMAP figures are unchanged apart from being labelled viral-inclusive; the annotation states what is tested and that it does not distinguish infection from ambient RNA, uptake or doublets, and the report glossary no longer says clustering "suggests true infection". Fewer than two highly variable genes now logs a warning and skips instead of failing in PCA. The test null is still not calibrated (open item `AUD3-02-OPEN`).
- **Host-response default is `--cv auto` (AUD3-06b, audit P5-02).** `viralscan hostresponse`, `run_hostresponse` and the pipeline (`--hostresponse-cv`) now default to `auto`: group-disjoint CV on `--groups`, or on the one donor/sample-like obs column if exactly one exists (logged), otherwise cell CV with a loud donor-leakage warning (also when group CV cannot run on the auto-selected column; reason in the manifest as `cv_auto_fallback`). `--cv cell` is the explicit legacy mode and `--cv group` stays fail-closed; both are byte-identical to before for a fixed seed. Rows keep the concrete `cv_mode`; the manifest adds `cv_mode_requested`. Single-sample inputs (e.g. the EBV-matched LCL analysis) still run cell CV unchanged, now with the warning.
- **Host-response warnings; selection frequency relabelled uncalibrated (AUD3-06a).** Warnings, help text and docs only: no metric, default, file or column name changes. `hostresponse` now warns when `--groups` is given without `--cv group` (it was silently ignored) or a donor/sample-like obs column goes unused under cell CV (donor leakage possible), when a cell-CV test fold holds fewer than 5 positives (one aggregated warning per virus; with about 10 positives and the default top-50%-depth filter each test fold is 1 positive x 1 negative), and logs the skipped host normalisation at WARNING (the docstring threshold now agrees with the code: max > 10). The randomized-Lasso `stab_prob` / `stable` columns are described as an uncalibrated selection frequency (C is fixed, so noise genes pass `--stab-min-prob` as positives grow: 0 / 0 / 1.5 % / 25 % of noise genes at 30 / 100 / 400 / 1000 positives, 1500 features) and a warning is logged above 300 positives. README/PUBLICATION_READINESS host-response numbers are marked cell-level CV.
- **`em-global` residue, tier slack and gene-less ECs documented and pinned (AUD3-07).** `docs/v3_counting_contract.md` records that `em-global` (expert value, not the default) can stop after two iterations at tol 1e-6 and leave about 2.6 allocated molecules on a zero-unique-support viral gene at 1e6 unique / 4e6 ambiguous host molecules (it does not reach `detected=True`), the 1e-6 relative slack on tier cut-offs, and that gene-less ECs are skipped in the molecule intersection. No numerical change; `tests/test_em_global_residue_pinning.py` pins all three.
- **Combined-mode cell calling is host-only and fails closed on a virus-only index (CELLS-02, CELLS-05).** EmptyDrops sees the host gene columns of the kb matrix, never viral reads. A run whose viral gene partition is missing, matches no column, leaves no host column (a virus-only index: use two-step `--host-filter starsolo` or `--called-cells-file`) or whose Virus Identity table omits a matrix column now stops with a `CellCallingError`. The `--emptydrops-seed` value 20260727002 (the frozen `seeds.cell_calling`) used to stop `emptydrops.R` (it overflows an R integer); it is now reduced modulo 2147483647, other seeds are unchanged, and `cell_calling_input.json` records `seed` and `effective_seed`, the R and DropletUtils versions and the partition file digest. Called sets and `knee`/`inflection`/`total` in `emptydrops_cells.tsv` differ from earlier host-plus-viral calls.
- **`--multimap-method` shows three options: `conservative` (default), `em`, `equal` (Q72-Q74).** They are CLI aliases resolved at parse time (`conservative` = `host-conservative`, `em` = `em-cell`); manifests, configs and outputs record only the canonical name. `unique-weighted`, `sibling-weighted`, `em-global` and the canonical names stay accepted, unlisted. Same for `rerun-multimap`. `em` = `em-cell` because the EMC-01 re-measure passed (17.6 GB, 1 h 23 min on 942,700 barcodes).
- **Infected cells and detection use molecule counts and called cells (AUD-06/AUD-07).** A cell is infected for a virus when its summed allocated molecules reach `--infected-min-molecules` (default 1.0); fractional-only cells are counted as sub-threshold. A virus is `detected` only with at least `--detection-min-cells` (default 1) infected called cells and `detection_threshold` molecules in called cells; the all-barcode candidates stay in `viral_summary.tsv` with `detected` False, and `background_umis` reports empty-droplet molecules. `summary.txt` says "candidate". Counts can drop relative to earlier versions. (The `--infected-min-molecules` default is 2.0 in the next release; see "Breaking since 3.0.0rc1".) New columns: `infected_subthreshold_cells`, `infected_subthreshold_called`, `background_umis`, `detected`.
- **Host-response per-cell label has its own threshold (B-16).** New `--hostresponse-min-umi` (default 10); the `hostresponse` subcommand's `--detection-threshold` is deprecated.
- **`lod95_molecules` now means required true molecules (SENS-CORR-03).** It was the
  expected *observed* molecules (2.996 at depth 1e6, capture 0.5); it is now the true
  molecules a virus needs for 95 % detection (5.991), equal to `depth * lod95_per_10k / 1e4`.
  <!-- viralscan-claim:lod95-poisson-depth-floor status=validated_v3 -->
  The old quantity is the new `lod95_expected_observed_molecules`. `sensitivity.tsv` gains
  `detected`, `capture_status`, `depth_only_sufficient`, `sensitivity_eligible` and
  `negative_blockers`; `informative_negative` is now `sensitivity_eligible and not detected`.
- **Diagnostic molecule representatives (EVID-CORR-01).** `viralscan evidence` keeps one
  deterministic read per corrected (CB, UMI, reference) molecule for BAM deduplication and
  the read-start profile, so one molecule aligned at two starts is no longer counted twice.
  Evidence tables from earlier runs change in the `umi` layer.

### Fixed
- **summary.txt names the two-step barcode set (AUD3-03 follow-up).** In a two-step (`--host-filter starsolo`) run the per-virus line and the headline said "all barcodes" for what is the host-filtered barcode count; they now say "host-filtered barcodes". Combined-mode text is unchanged.
- **Report headline and two-step denominators (AUD3-03, P3-03/P4-02).** `report.html` headlines the called-cell rate (`pct_infected_called`, comparable rate when there are no called cells) in the run summary and main table, with the all-barcode rate secondary and the badge on the primary rate. In two-step (`--host-filter starsolo`) runs `pct_infected` and `viral_molecules_per_10k_est` are NA (they divided by host-filtered barcodes: 100.0 / 10000.0), with a new `denominator_note` column in `viral_summary.tsv`; combined-index values are unchanged.
- **Input robustness (AUD3-09a, P3-06/P4-04/P4-06/P4-03).** `read_support` skips a molecule whose viral-aligned primary record has `SEQ=*` (one aggregated warning) instead of raising `IndexError`. `check-whitelist` strips a Cell Ranger `-<n>` GEM-group suffix before matching, so a suffixed list is no longer reported as a wrong chemistry. An explicit `bc:umi:seq` `-x` with a file index or offset the host-filter/read-filter/evidence paths cannot honour is now an error, not silently read from R1 base 0 (named technologies and plain `kb count` unchanged). The `knee_cells` docstring now states its real failure on realistic curves; behaviour unchanged.
- **Chemistry sanity gate (AUD3-09b).** A virus-only index without `--host-filter` no longer raises a `p_pseudoaligned` error on every normal run (it holds no host transcriptome, so a low rate is expected); combined indexes keep the error. An explicit `--strand forward` on a host-filtered (two-step) or virus-only run now logs a `strand` warning in `chemistry_sanity.json`, since on a 5' library it silently loses 85-93% of reads; it is never an error. `docs/output_reference.md` states that the BLAST/UMI-dedup FASTA, Q137 gates 1/2/4 and the ambiguity flag use the best-viral representative read of each molecule (diagnostic only). The reference-strategy benchmark note now carries a do-not-cite banner on its ~18x/~3.7x figures.
- **`reactivating` is no longer called for viruses whose latency is not observable in RNA (AUD-19, D-01).** Only EBV can reach it; VZV, HHV-6A/6B, HHV-7 and HCMV give `indeterminate`. A programme call is `indeterminate` when any productive catalogue marker is unresolved against the index (D-02); `n_cells_reactivating` reads `not_applicable` where unreachable (D-03); a catalogue whose rows for one virus disagree on `latency_observable_in_rna`/`panel_completeness` is rejected (D-18). Viruses that are only candidates (`detected` False) get no programme row.
- **Programme overlap groups use shared 31-mers, not transitive exon overlap (AUD-01).** A productive marker (e.g. EBV BMRF1) no longer shares a group with latent markers through a chain of overlapping genes; groups are greedy maximal cliques at a 0.5 shared-31-mer threshold. HSV-2 LAT copy `HHV2s01` is merged into `HHV2s02` (catalogue 75 -> 74 rows), like HSV-1. `gene_programs.tsv` `product`/`note` text now follows the RefSeq product annotation (AUD-03). Programme numbers (breadth, independent groups) change for EBV, HCMV, HHV-6A/6B.
- **Detection summary leads with called cells (B-05).** `summary.txt` per-virus lines now start with the called-cell count and percentage; the all-barcode figure is labelled as such. Anything parsing "cells infected (x%)" from `summary.txt` must be updated.
- **`read_start_gini` is computed over all reference positions (B-21)**, so a single-position pile-up no longer scores 0; a blank `viral_minus_host_bitscore` is "not assessed" rather than host-preferred (B-34). `detect_genes`, `super_expressor`, `measure_positive_control` and `below_gate_counts` reject bad input clearly (B-06..B-09); a `-w` list with Cell Ranger `-1` suffixes matches (B-27).
- **`build-ref` rebuilds into a non-empty output directory correctly (C-05)**: `kb ref` always gets `--overwrite`, so the index and t2g are rebuilt instead of silently kept.
- **Host cDNA cache is keyed by Ensembl release; new `build-ref --ensembl-release N` (C-06).** A release that cannot be determined is an error, not a silent fall-back to 116. Existing flat caches are re-downloaded once.
- **NCBI fetch integrity (C-14/C-15):** the FASTA is checked against the GenBank length and version before caching; duplicate accessions are collapsed (versioned form wins); the NCBI email is only required when something must be downloaded; cache write errors are reported cleanly. `data fetch` reports an unwritable cache directory cleanly (C-16); one short t2g row no longer flips the file to the legacy format (A-17).
- **`validate-run` works from any directory (AUD-10)** and resolved input paths are recorded outside the run fingerprint.
- **Competitive alignment emits secondaries, so exact host/virus ties are `tie` (AUD3-04, finding P3-02):** `align_reads_to_viral` ran `minimap2 -ax sr`, whose preset is `--secondary=no`; a read scoring the same on host and virus was reported as a win for whichever side minimap2 picked, and `molecule_verdicts` never held a `tie`. It now runs `-ax sr --secondary=yes -p 0.8 -N 5` (`evidence.MINIMAP2_ALIGN_OPTIONS`), matching the documented policy. The evidence manifest records `minimap2_options` and, for host-verdict runs too, the minimap2 version. Evidence made before this change has no ties; re-run it before using `molecule_verdicts.tsv.gz`. No verdict rule, tier cutoff or threshold changed.
- **Clean errors instead of tracebacks (C-07/08/09/10):** non-interactive `--reference` prompt honours `--yes`; snakemake failures report the exit status and log directory; missing `-w`, `--host-h5ad`, `--cell-types`, `--called-cells-file` and `--positive-control-receipt` are caught before the run; numeric options are range-checked.
- **Run fingerprint covers more inputs (C-13):** the STAR host index directory, `--host-h5ad`, `--cell-types`, `--host-fasta`, `--viral-fasta` and the fetched `-acc` sequences. `--resume` of such runs started on earlier versions is refused; use `--overwrite`. The resume error now lists the differing options.
- **`--gene-programs` no longer fails at DAG build (AUD-08)**: `rule gene_programs` listed `results/viral_summary.tsv`, which no rule produces.
- **Programme per-cell table keeps cells with selected-layer-only evidence (AUD-02)**, so `n_cells_*_selected_layer` is no longer understated; the never-filled `n_cells` column of `gene_program_cells.tsv` is removed (A-14).
- **GTF normaliser hardening (A-06/07/08):** LMP-2A/2B native-exon wrap genes are tagged `wrap_native`; invalid coordinates raise; skipped two-strand genes and missing flatfiles are logged.
- **Host-response now pools viral genes per virus and reports exact statistics (AUD-04, B-12/13/14/17).** Per-virus outputs are named by virus display name; the differential t-test uses df = n-2-k (matches OLS), zero-variance genes get direction `none` and NaN p, BH runs over finite p only, cpm labelling keeps exactly the stated number of positives, and `observed_group_auc` is now `observed_cv_auc`.
- **`--umap` no longer crashes without `plots/` (AUD-05)**, and fails non-zero when QC removes every cell (B-24).
- **`viralscan evidence` picked the wrong reads for small targets (DSR-17).** The
  exact-read replay re-runs `kallisto bus -n` and then selected reads with the
  *primary* run's `matrix.ec`. kallisto numbers equivalence classes in discovery
  order, which differs between multithreaded runs, so the replay's records named
  different classes: rare targets returned mostly host reads (and a different set
  on every rerun). The replay now captures and parses with its own
  `lineage_bus/matrix.ec` and refuses a replay whose `transcripts.txt` differs from
  the primary run's. Evidence produced before this fix for low-abundance targets
  must be regenerated.
- **Capture model is now exact, and a positive control certifies only its own
  scope (SENS-CORR-01/02).** `fragment_capture` treated overlapping k-mer
  windows as independent and overstated capture (0.90 at 10 % divergence, 90 bp,
  k=31); it now delegates to the exact substitution-only DP
  (`fragment_capture_exact`: 0.25 at 10 %, 0.063 at 15 %, 0.013 at 20 %) <!-- viralscan-claim:capture-cliff-substitution-model status=validated_v3 -->, and the
  implied-divergence inversion is renamed `substitution_model_implied_divergence`
  and labelled a heuristic. A positive control now needs
  `--positive-control-scope exact_sequence --positive-control-virus-key KEY` to
  certify a row; an existing control with no scope is read as `panel_mechanics`
  and certifies no virus (warned once). `positive_control.json` gains `scope`,
  `target`, `certified_targets`. Run fingerprints of runs that do not set the
  new flags are unchanged.
- **Evidence replay now mirrors the primary `kb count` chain.** `viralscan
  evidence` re-pseudoaligns with the primary run's barcode correction
  (`bustools sort → correct → sort` with the run's on-list, gzipped on-lists
  decompressed first) and with the primary run's `--strand` setting, instead of
  capturing from the uncorrected, default-strand BUS. Without both, the
  evidence layer could trace reads kb had discarded or mis-assign strand.
- **Fast multimap rerun swaps the host-viral evidence layer too.**
  `counts_host_viral_selected` is method-dependent; `rerun-multimap` now swaps
  it from the matching per-method layer (`counts_host_viral_selected_equal` /
  `_host_conservative` / `_unique_weighted`, stored on every run) and falls
  back to a full rerun when they are absent, instead of leaving stale
  evidence-tier labels under the new method.
- **`validate-run` accepts `--no-multimapping` runs.** It discovers kb's
  `adata.h5ad` (existence/readability only — not a v3-contract file) instead of
  erroring on the absent `adata_multimap.h5ad`.
- **Evidence manifest records the run fingerprint again.** `run_manifest.json`
  is read from the run root (one level above the per-sample `--run-dir`).
- **HPV high-risk panel carries type 68, not 69.** The IARC Group 1 / clinical
  14-type list is 16, 18, 31, 33, 35, 39, 45, 51, 52, 56, 58, 59, 66, 68;
  `hpv_genes.tsv` is regenerated from NCBI with DQ080079.1 (HPV68a) replacing
  AB027020.1 (HPV69), and a test now pins the set against the external list.
- **Merged multi-accession GTFs no longer glue lines.** The whole-genome
  fallback GTF now ends with a newline (GTF format version bumped to 3, so
  cached GTFs are rebuilt), and GTF attributes are spec-formatted with
  per-attribute semicolons.
- **`fragment_capture` returns 0 for fragments shorter than k** (no k-mer
  exists to pseudoalign) instead of an all-or-nothing clean-fragment
  probability, and `poisson_detection_probability` sums its tail in log space
  so expectations above ~745 no longer underflow to a wrong 1.0.
- **NCBI fetching hardening:** proactive ≤3 req/s (≤10 with API key) request
  spacing, a warning when an unparseable GenBank location interval is dropped,
  `--ncbi-api-key` on the run command (env var was already honored), and panel
  re-fetch now removes stale FASTA/TSV files, not just stale GTFs.
- **`--strand` help text** documents the kallisto 0.52.0 behaviour (the legacy
  per-technology forward default no longer engages; no flag effectively means
  unstranded) instead of referring to a kb per-technology default.
- **Packaging/docs:** the `full` extra requires `snakemake>=9,<10` (matching
  the conda pin), and the README notes the PyPI release can lag this repo.
- **Tests:** the evidence-dispatch and same-reads tests now assert behaviour
  (previously one swallowed all exceptions with no assertion and one grepped
  the source), and the Snakefile host-filter input test execs the real
  `_kb_count_inputs` instead of matching substrings.

### Changed
- ViralScan 3.0 uses one corrected CB-UMI molecule as its count unit. BUS read
  multiplicity is audit-only and pre-v3 corrected/combined counts are incompatible.
- The complete selected-method matrix is `X = counts_unique +
  counts_ambiguous_allocated`; fractional outputs are labelled molecule estimates.
- Multimapping methods are `equal`, `host-conservative`, `unique-weighted`,
  `em-global`, and hierarchical `em-cell`; the ambiguous plain `em` name is removed.
- Expanded anellovirus references are explicit opt-in and fail closed on missing
  accessions unless `--allow-partial-panel` is supplied.

### Added
- Exact run fingerprints, atomic manifests, explicit `--resume`/`--overwrite`,
  `viralscan doctor`, and `viralscan validate-run`.
- Streaming corrected BUS molecule resolution, conservation audits, v3 schemas,
  EM convergence diagnostics, and order/buffer-size invariance tests.

## [2.7.0] - 2026-07-21

### Added
- **Primary-call matrix consistency.** `--multimap-primary-call {legacy,unique-only,confidence}`
  now drives the viral *numerator* everywhere — `viral_summary.tsv`, `per_cell_viral.tsv`, plots,
  and cell-type enrichment — while full-library *denominators* (`umi_per_10k`, `viral_fraction`)
  stay on the complete expression matrix. Documented in `docs/output_reference.md` and the report.
- **`viralscan evidence --read-start-profile`** — per-position 5′ read-start distribution along each
  viral reference (`read_start_profile.tsv`), with `--dedup {umi,markdup,none}` and `--bin-size`.
  Exposes 3′ bias, subgenomic-RNA junctions, and EVE/integration hotspots the coverage summary
  cannot.
- **`viralscan evidence --cell-tags`** — writes `viral_reads.tagged.bam` with `CB`/`UB` tags from
  read names so viral reads can be grouped by cell in IGV.
- **`results/reference_provenance.json`** — every run records the viral reference used (index / t2g /
  GTF, technology, multimap settings) and the viral accessions in-reference and detected, so results
  are traceable to their annotation.
- **Host-response gene-symbol annotation + enrichment** — hostresponse outputs map Ensembl IDs to
  HGNC symbols (mygene.info, best-effort) and translate to symbols before `gget.enrichr`, so results
  are interpretable when the host matrix uses Ensembl IDs.
- **EVE (endogenous viral element) annotation toolchain** — `covid_viralscan/scripts/annotate_eve.py`
  + a hardened SLURM pipeline annotating artifact reads against GRCh38 (Phase A/B/C).
- **Non-human host references** — `build-ref --host` supports mouse, rat, macaque, and 13 other
  Ensembl species.
- **Documentation** — an 8-vignette suite under `docs/vignettes/` (each grounded in a manuscript
  result; 6 run in CI).
- **CI** — an nbmake job executes the CI-runnable vignettes so docs cannot silently rot.

### Changed
- The HTML report's "Infected cells (any virus)" count now counts unique virus-positive barcodes
  rather than cell×virus rows.

### Performance
- **Multimapping correction is faster and uses less peak memory** on deep samples (speed-up and memory change not benchmarked in a registered artifact): duplicate
  `(cell, ec)` records are collapsed (their per-gene shares are linear in count) before the hot loop,
  and a per-record `pd.isna` check was hoisted out. Output is numerically identical (all layers,
  rtol=1e-9, golden-tested).

### Fixed
- **EVE annotation correctness** — Phase B no longer treats BLAST subject-local coordinates as
  chromosome coordinates (clone/scaffold subjects are flagged); chromosome names are normalized
  (`chr7`↔`7`, human `NC_000001`–`24`) with a namespace-mismatch warning; legacy `gi|…|ref|NC_…|`
  subject IDs are handled; SLURM read-extraction surfaces real errors instead of swallowing them.
- **Duplicate reference gene IDs** now raise a clear, actionable error instead of a cryptic crash or
  silent undercount.
- `host_viral_ambig_fraction` is clamped to `[0, 1]`.

### Internal
- Repository slimmed for publication: the 195 bundled viral GTFs are untracked (fetched from Zenodo
  via `viralscan data fetch`); the git history was garbage-collected (`.git` 29 GB → 8.9 MB);
  institutional and third-party paths were scrubbed from shipped files. Dead code and a dead
  sparse-matrix special case were removed; primary-call plumbing was deduplicated.

## [2.6.0] - 2026-07-17

### Added
- **EVE (endogenous viral element) artifact flags in `viral_summary.tsv`** — new
  `eve_risk`, `accession_breadth`, and `host_viral_ambig_fraction` columns help
  distinguish genuine viral signal from host-homology artifacts (e.g. anellovirus reads
  that share sequence similarity with GRCh38 non-coding regions). (closes PLAN SH2.6)
- **Sibling cross-mapping warning** — a `sibling_crossmap_note` column flags closely
  related virus pairs (HHV-6A/6B, HSV-1/2) where one member dominating may reflect
  cross-mapping rather than independent detection. (SH2.3)
- **`evalue_flag` column in `<virus>_depth_diagnostics.csv`** — each stable gene is
  now classified as `fragile` (E < 1.5), `moderate` (1.5 ≤ E < 3), or `robust` (E ≥ 3)
  alongside the existing depth-adjusted odds ratio and E-value.
- **`model_auc_depth_adjusted_mean/sd` in `hostresponse_metrics.csv`** — AUC of the
  stable-gene panel logistic with `log1p(host_depth)` added as a covariate (same balanced
  split as the headline model and the depth-alone baseline). Shows how much of the
  stable-gene predictive power survives explicit depth adjustment.
- **`--hostresponse-label`, `--hostresponse-depth-match`, `--hostresponse-control-mito`,
  `--hostresponse-differential`** now exposed on the main `viralscan` pipeline CLI and
  persisted in `RunConfig` / `DEFAULTS` / the Snakemake entry block. Previously these
  knobs were only accessible via `viralscan hostresponse` standalone.

### Changed
- **Default `--multimap-method` is now `host-conservative`** (was `equal`). For viral
  detection on combined host+virus references, specificity is prioritised: host-virus
  ambiguous equivalence-class mass is kept out of primary viral counts by default. Pass
  `--multimap-method equal` for a fast unbiased first pass, or `em` for iterated allocation.

### Performance
- **Faster multimapping correction** — the EM step was vectorised into a sparse
  matrix-vector formulation, per-EC invariants were hoisted out of the inner loop, and
  weight computation now uses direct CSR buffer access (faster on the hot path, not benchmarked in a registered artifact;
  output is byte-identical and regression-tested).

### Fixed
- **Packaging: complete dependency declarations.** `anndata` is now an explicit
  dependency (previously satisfied only transitively via scanpy, despite an eager import
  in `scripts/multimap.py`); `environment.yml` gained `anndata` and `scikit-learn`; the
  Docker image installs with `--no-deps` against the complete conda environment.
- **Benchmark portability.** The reference-strategy benchmark resolves STAR from `PATH`
  (or `VIRALSCAN_STAR_BIN`) instead of a hardcoded author-specific absolute path.

## [2.5.0] - 2026-07-03

### Added — host-response scientific-hardening (v2.5)

- **Depth-confound diagnostics (always on).** `hostresponse` now reports the AUC
  from sequencing depth *alone* (`depth_alone_auc` in `hostresponse_metrics.csv`)
  next to the model AUC, plus per-gene depth-adjusted odds ratios and Ding &
  VanderWeele **E-values** (`<virus>_depth_diagnostics.csv`). Surfaces the fact
  that the raw `counts >= threshold` label tracks library size.
- **Depth-independent labels / design.** `--label {raw,cpm,fraction}`
  (depth-normalized, prevalence-matched positive call) and `--depth-match`
  (coarsened-exact depth-matched cohort) give a depth-independent host-response
  estimate.
- **`%mito` control** (`--mito-control`, default on) — per-cell mitochondrial
  fraction added as a covariate to the per-gene E-values, with leave-one-out for
  mitochondrial genes.
- **`--gene-symbols`** — annotate host-response CSVs with HGNC symbols (mygene.info).
- **`--differential`** — genome-wide, depth/%mito-adjusted differential-expression
  table (`<virus>_differential.csv`; partial correlation, p-value, BH-FDR, direction).
- **`viralscan check-whitelist`** — barcode/whitelist chemistry-mismatch preflight;
  the main run also warns automatically when an explicit `--whitelist` is supplied.
- **Called-cell denominators** — `viral_summary.tsv` reports `pct_infected_called`
  (over knee/emptyDrops/external called cells) alongside the all-barcode rate.

### Changed

- Corrected the package docstring: ViralScan supports single-cell RNA-seq only
  (bulk was never supported).

## [2.4.0] - 2026-07-02

### Fixed
- Release-readiness pass: `evidence_run.py` migrated to the typed `RunConfig`
  (last script on the legacy raw-dict path); `RunConfig.from_yaml` now normalizes
  the `output` trailing separator; early `kb` preflight in `build-ref`; canonical
  GitHub URLs (`mdmanurung/ViralScan`); single-source package version
  (`viralscan.__version__`, read dynamically by `pyproject.toml`).

### Added
- **`viralscan hostresponse` subcommand** — run host-response analysis on a
  completed viralscan output directory without re-running Snakemake. Trains
  per-virus L2 logistic regression models (Luebbert et al. 2025) and runs
  randomized Lasso stability selection to identify stably virus-associated host
  genes. Optional `--enrichment` flag runs pathway enrichment via
  `gget.enrichr` (requires `pip install "viralscan[enrichment]"`). The same
  analysis also runs inline during a full `viralscan` run when `--host-h5ad`
  is supplied.
- **CLI reference docs** for `viralscan evidence`, `viralscan rerun-multimap`,
  and `viralscan hostresponse` — all three subcommands were shipped but
  previously undocumented.
- **`README.md` Limitations section** — documents five known limitations: FPR/FNR
  not yet characterized, global-pool EM (vs per-cell), untested chemistries beyond
  10xv2/v3/Drop-seq, cross-homology inflation for HHV-6/KDM2A, and ambient RNA
  not corrected.
- **EM global-pool caveat in `em_gene_abundances` docstring** — explains that EC
  counts are pooled across all cells before EM; returned theta is transcriptome-wide,
  not per-cell; differs from alevin-fry/STARsolo; faster but ignores cell-to-cell
  abundance variation.
- **`tests/test_evidence_subcommand.py`** (18 tests) — parser tests for all
  `viralscan evidence` flags and dispatch tests confirming `main()` routes
  `_subcommand="evidence"` to `run_evidence()`.
- **Planted-signal test for `run_hostresponse`** (`TestHostresponsePlantedSignal`)
  — synthetic 200-cell matrix with 40 virus-positive cells and 5 genes amplified
  10× in positive cells; asserts ≥3 planted genes appear in top-10 by stability
  probability.

### Fixed
- sklearn ≥ 1.8 `FutureWarning` in host-response stability selection: switched
  to `solver='saga', l1_ratio=1.0` on sklearn ≥ 1.8 (was `penalty='l1'`, now
  deprecated); older sklearn still uses `penalty='l1', solver='liblinear'`.

### Changed
- Multimapping is now a Snakemake checkpoint with a new `viralscan rerun-multimap`
  subcommand to switch allocation methods on an existing run without re-running
  `kb count`. The default `--multimap-method` is `equal` (fastest; enables instant
  in-place layer swaps). `host-conservative` remains available and is **recommended
  when host-virus cross-homology matters** (e.g. HHV-6 / *KDM2A* / *DR1*), where it
  keeps host-ambiguous equivalence-class mass out of primary viral counts.

---

## [2.3.0] - 2026-05-13

### Added
- Sphinx + MyST documentation skeleton under `docs/`; Read the Docs config at `.readthedocs.yaml`.
- `CITATION.cff` for software citation.
- `environment.yml` for reproducible conda environments.
- `Dockerfile` (mamba-based) and `Singularity.def` for containerised HPC runs.
- `tests/test_errorhandler.py` — direct unit tests for every `errorhandler()` branch.
- `tests/conftest.py` — session-level `pyfiglet` stub so unit tests pass without the optional dep.
- Type annotations on all public functions in `menu.py`, `utils.py`, and `constants.py`.
- Codecov integration: coverage XML uploaded in CI; badge added to README.
- `viralscan data fetch` for downloading the external viral annotation panel from Zenodo.
- Ambiguity-aware multimapper evidence outputs and diagnostic AnnData layers.
- Optional host pre-subtraction support before viral quantification.
- Cell-type enrichment tables and HTML report section.

### Fixed
- Comma-separated custom FASTA/GTF reference inputs are now materialized before `kb ref`.
- Comma-separated custom GTF files are all parsed during viral accession discovery.
- CI dependency installation now matches the modules imported by tests and type checks.
- Release/container install metadata now targets the local `2.3.0` package.

---

## [2.2.0] - 2026-05-08

### Added
- **PR 14 Bug fixes & performance**
  - C1: Fixed double-counting of unique reads in multimapping mode (`multimap.py`).
  - C2: Fixed detection threshold off-by-one (`>` → `>=` in `detection.py`).
  - C3: Replaced O(n) `list.index()` scan in EC parsing with O(1) `dict` lookup (`multimap.py`).
  - C4: Replaced `iterrows()` with `itertuples()` for faster BUS iteration (`multimap.py`).
  - C5: Changed `2> /dev/null` → `2>&1` in Snakefile so "no reads pseudoaligned" is capturable.
  - C6: Changed `mkdir` → `mkdir -p` in Snakefile to survive re-runs.
  - C7: Removed redundant `f.close()` after `with` block in `analysis.py`.
  - C8: Fixed file-handle leak in `detection.py` by wrapping `found_genes_file` in `with`.
  - C9: Consolidated conflicting `var_names` resolution blocks in `umap.py`; added O(1) index.
  - C10: Added `sc.pp.highly_variable_genes()` before PCA in both UMAP branches.
- **PR 11 Interpretation & Reporting**
  - Structured TSV outputs: `viral_summary.tsv` and `per_cell_viral.tsv`.
  - Self-contained HTML report via Jinja2 template with embedded base64 PNG plots.
  - Normalised metrics: viral prevalence (% cells) and viral load per 10k UMI.
  - Configurable thresholds via `--se-threshold`, `--detection-threshold`, `--min-counts`, `--min-genes`.
- **PR 12 Combined Host+Virus Reference Builder**
  - `viralscan build-ref` subcommand.
  - `src/viralscan/scripts/build_reference.py`: Ensembl cDNA download + NCBI viral fetch + `kb ref`.
  - Supported host species table (`ENSEMBL_SPECIES`) in `constants.py`.
- **PR 10 NCBI accession → reference**
  - `src/viralscan/scripts/ncbi_fetch.py`: fetch FASTA + GTF from NCBI by accession.
  - `--ncbi-accession` / `-acc` and `--ncbi-email` CLI flags.
  - Per-accession cache under `~/.cache/viralscan/ncbi/` with SHA256 validation.
  - Accession validation regex; exponential backoff on 429/5xx.
- **PR 5 Tests**
  - `tests/test_ncbi_fetch.py` (18 unit tests).
  - `tests/test_cli.py` (8 test classes, 144 tests total passing).
  - `tests/test_createconfig.py`, `tests/test_analysis.py`, `tests/test_build_reference.py`.
- **PR 4 Tooling**
  - `.pre-commit-config.yaml` (ruff, ruff-format, end-of-file-fixer, etc.).
  - GitHub Actions CI (matrix Python 3.9–3.12 × ubuntu/macos) and release workflow.
- **PR 3 Code cleanup**
  - Removed ~620 lines of dead/commented-out code from `detection.py` and `umap.py`.
  - Moved `VIRUS_NAME_MAP` to `constants.py`; shared `load_config()` in `utils.py`.
  - Centralised logging via `configure_logging()` / `setup_script_logging()`.
- **PR 2 Correctness & security**
  - Fixed `--reference`, `--visual`, `--multimapping` boolean flag bugs (§1.1).
  - Replaced `os.system` and `shell=True` subprocess calls with safe `subprocess.run([...])`.
  - Replaced all bare `exit()` with `sys.exit()` via `_die()` helper.
  - Added `_check_required_tools()` preflight for `kb` and `snakemake`.
- **PR 1 Hygiene**
  - README fixes, expanded `.gitignore`, `pyproject.toml` classifiers and optional deps.

### Changed
- `createconfig.py`: boolean config values are now native Python `bool`, not strings.
- `umap.py`: removed `== "True"` string comparisons for config booleans.
- `analysis.py`: replaced `!= "None"` guard with `config.get('gtf')`.
- Snakefile: whitelist comparison no longer uses literal `"None"`.

---

## [2.1.0] - 2025-01-01

*(No structured changelog was kept before v2.2.0. See git log for history.)*

[Unreleased]: https://github.com/mdmanurung/ViralScan/compare/v2.7.0...HEAD
[2.7.0]: https://github.com/mdmanurung/ViralScan/compare/v2.6.0...v2.7.0
[2.6.0]: https://github.com/mdmanurung/ViralScan/compare/v2.5.0...v2.6.0
[2.5.0]: https://github.com/mdmanurung/ViralScan/compare/v2.4.0...v2.5.0
[2.4.0]: https://github.com/mdmanurung/ViralScan/compare/v2.3.0...v2.4.0
[2.3.0]: https://github.com/mdmanurung/ViralScan/compare/v2.2.0...v2.3.0
[2.2.0]: https://github.com/mdmanurung/ViralScan/compare/v2.1.0...v2.2.0
[2.1.0]: https://github.com/mdmanurung/ViralScan/releases/tag/v2.1.0
