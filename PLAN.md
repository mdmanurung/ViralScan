# ViralScan 3.0 execution tracker

## Next action

- [x] `CLAIM-MARKERS-RESTORE-01` (2026-12-31, `codex/restore-claim-markers`; docs/governance metadata only — zero code, CLI, schema, or output-byte changes): restored the 3 public `viralscan-claim` HTML markers required by `ViralScan-reproducibility/claims/registry.json` (`legacy-corrected-counts` and `v3-reference-homology` in `README.md`; `v3-molecule-conservation-synthetic` in `docs/user_guide/background/multimapping_and_em.md`, replacing deleted `docs/v3_counting_contract.md`) and synced `docs/faq.md` + `docs/user_guide/background/multimapping_and_em.md` into `config/public_ship_scope.json` `claim_bearing` to unblock `REPRO-REPIN` onto post-PR-#369 `main`.
- [x] `IMAGE-CVE-02` / `DOCS-SCVI-STYLE-02` (2026-12-31, on `fix/pub-ready-phase0-1`; container CVE remediation + full `scvi-tools 1.3.3` docs architecture + packaging polish — zero runtime count/gate/golden-digest changes):
  - **Container & Packaging (`environment.explicit.txt`, `Dockerfile`, `.grype.yaml`, `pyproject.toml`, `docs/requirements.txt`, `pixi.toml`, `uv.lock`, `conda-recipe/meta.yaml`, `_skills/data/{SKILL,references/run-outputs}.md`, `MAINTAINER_CHECKLIST.md`):** re-solved `environment.explicit.txt` cleanly from `environment.image.yml` (426 pkgs: `curl`/`libcurl 8.24.0`, `numcodecs 0.16.6`, `krb5 1.22.5`, `setuptools 84.2.1`, `tornado 6.6.2`, keeping `snakemake=9.23.1`, `snakemake-interface-common=1.23.0`, `cython`, and all core bioinformatics pins unchanged); moved `Dockerfile` base Python to `>=3.14.11,<3.15` and dropped obsolete `CVE-2026-119170` from `.grype.yaml`; updated `krb5` exception version `1.22.2 -> 1.22.5` and added owner-approved scoped exception for unreachable `docutils 0.22.4` (`GHSA-c3cf-rq9c-2hg9`, hard-pinned `<0.23` by `snakemake-minimal`); removed unused `scanpydoc` from `pyproject.toml`/`docs/requirements.txt`/`pixi.toml` and refreshed `uv.lock`; updated `conda-recipe/meta.yaml` description and bundled skill references for `Run.coinfection()` and principled super-expressor outputs.
  - **Full `scvi-tools 1.3.3` Docs Structure (`docs/conf.py`, `docs/_static/{logo,logo_dark}.svg`, `docs/_static/css/override.css`, `docs/user_guide/background/{index,multimapping_and_em,denominators_and_ambient,super_expressors,host_response_and_evidence}.md`, `docs/developer/index.md`, `docs/references.md`, `docs/{index,user_guide/index,faq}.md`, `MANIFEST.in`, `config/public_ship_scope.json`):** added light/dark sidebar vector wordmarks, `sphinx.ext.autosummary`, Strengths/Limitations accent cards, 4 mathematical/statistical background primers connecting formulas directly to code/tables, contributor/architecture developer hub, curated bibliography (`references.md`), and FAQ jump pills; synced `MANIFEST.in` and `config/public_ship_scope.json`.
- [x] `SEABORN-DROP-01` (2026-12-31, on `fix/pub-ready-phase0-1`, review finding `packaging-4`; zero runtime or output changes): removed unused direct `seaborn` dependency from `pyproject.toml`, `environment.yml`, `environment.image.yml`, `conda-recipe/meta.yaml`, and `docs/installation.md`, refreshed `uv.lock` (`uv lock`, 0 package version bumps; `scanpy` still provides `seaborn` transitively), and updated `MAINTAINER_CHECKLIST.md`. Verified: 229/229 packaging/lock/docs/ship-scope tests PASS.
- [x] `DEBLOAT-SWARM-01` (2026-12-31, on `fix/pub-ready-phase0-1`; swarm-driven dead-code removal, cross-module helper consolidation, and monolith readability refactor across 38 files in `src/viralscan/_internal/` — **zero behavior, CLI, schema, or output-byte changes**, verified by 39 newly pinned baseline SHA-256 digests in `tests/test_byte_identical_outputs.py` plus `golden/tiny_run.json`):
  - **Byte-Identical Regression Guard (`tests/test_byte_identical_outputs.py`):** pinned 39 deterministic SHA-256 digests on untouched `38ab2e59` covering CLI reference markdown, `REMOVED_NO_EFFECT`, parser defaults, `menu._run_config_options`, `detection.write_tsv_outputs` (incl. `alignment_only`), `bulk` tables/HTML, all 6 `multimapping` CSR layers + `viral_group_matrices`, `gene_programs`, `hostresponse`, `evidence`, `discovery`, CRLF/LF TSV writers, and JSON manifests.
  - **Shared Helper Consolidation & Ship-Scope Sync (`manifest_io.py`, `utils.py`, `sam.py`, `runconfig.py`, `config/public_ship_scope.json`, + 23 non-monolith modules):** consolidated `write_json_atomic`, `resolve_manifest_dir`, `pid_alive`, `write_tsv` (preserving per-caller `\n` vs `\r\n`), `bh_adjust` (lazy `scipy`), `is_gzip_file`, `cigar_ref_span`, and `default_viral_fasta_for_index(..., candidates=...)`; deleted 6 strictly dead constants and 8 unused top-level imports; registered `super_expressor.py` in `config/public_ship_scope.json` (`wheel` + `sdist`).
  - **3 Disjoint Monolith Slices (`cli/parsers.py`, `menu.py`, `bulk.py`, `scripts/detection.py`; `scripts/hostresponse.py`, `multimapping.py`, `gene_programs.py`; `evidence.py`, `scripts/evidence_run.py`, `discovery.py`, `scripts/build_reference.py`):** table-driven `_run_subcommand` (late `globals()` lookup for monkeypatch safety) & declarative `_run_config_options`/`REMOVED_NO_EFFECT`, deduplicated SAM-scoring `_stream_best_as`, `_SparseCOO` replacing 13 triple-list CSR builders, decomposed 513-LOC `_run_cohort` & 665-LOC `run_evidence`, removed redundant FASTA re-parse in `competitive_blast_identity`, shared KB/STAR/read-support discovery writers & Ensembl/anello fetchers; updated 2 stale Wave-3 assertions in `tests/test_aud3_09a_input_robustness.py` and `tests/test_positive_control.py`. Verified: 6,983/6,983 unit tests PASS, `test_tiny_end_to_end.py` golden digests PASS, `gen_cli_reference.py --check` PASS, `ruff check` 0 errors, `mypy src/` 0 errors across 96 files.
- [x] `DOCS-SCVI-STYLE-01` (2026-12-31, on `fix/pub-ready-phase0-1`; documentation theme, information architecture, and prose cadence overhaul modeled on `scvi-tools 1.3.3` — zero changes to runtime code, CLI flags, counts, gates, or `golden/tiny_run.json` digests):
  - **Theme & Visual Polish (`docs/conf.py`, `docs/_static/css/override.css`):** switched Sphinx HTML theme from `scanpydoc` to `sphinx_book_theme` with repository/issues header controls, `show_toc_level = 1`, `sphinx.ext.mathjax`, expanded MyST & intersphinx settings (`anndata`, `numpy`, `scipy`, `matplotlib`), and `override.css` for elevated rounded `sphinx-design` cards with hover lift, `.topic` tutorial callout boxes, and `.vs-badge` track pills.
  - **Information Architecture & Cadence (`docs/index.md`, `docs/user_guide/index.md`, `docs/reference/index.md`, `docs/tutorials/{index,quick_start,scrna_methods,herpesviruses,bulk_and_showcase}.md`, `docs/{installation,quickstart,results,reference_panel,read_level_evidence,optional_analyses,benchmarks_and_showcase,api}.md`, `docs/vignettes/README.md`):** replaced flat sidebar with `scvi-tools`-style top-level hierarchy (`Installation`, `Tutorials` [4 clickable card tracks over the 13 pre-rendered notebooks + flat index], `User guide` [task-to-command lookup tables], `API & Reference` [3 clickable cards], `FAQ`, `Release policy`, `Changelog`); added 6-card octicon landing grid on `docs/index.md`, `Quick install` tab-set on `docs/installation.md`, and `Related tutorials` topic callouts across user-guide pages while preserving all existing `.md` URLs and test contracts.
  - **Packaging Sync (`MANIFEST.in`, `config/public_ship_scope.json`):** registered all 8 new docs assets in `MANIFEST.in` and `public_ship_scope.json` (`sdist.members` + `public_docs`). Verified with `sphinx-build -W --keep-going -E -a -b html` and all docs/manifest/governance tests.
- [x] `SUPER-EXPRESSOR-PRINCIPLED-01` / `BULK-HOMOLOGY-LOCI-01` (2026-12-30, on `fix/pub-ready-phase0-1`; **ADDITIVE** on `SuperExpressor_<virus>.{tsv,json,png}` and **BUGFIX** on `bulk.py` `host_homology_loci`; default `golden/tiny_run.json` digests preserved):
  - **Principled Super-Expressor Calling (`src/viralscan/_internal/super_expressor.py`, `src/viralscan/_internal/scripts/detection.py`, `docs/reference/outputs/evidence_and_qc.md`):** replaced sole reliance on the semi-arbitrary `>= 10` UMI cutoff with a depth- and ambient-aware 3-gate statistical classifier (`call_super_expressors()`): (1) upper-tail Poisson BH-FDR (`q < 0.01`) excess over the empty-droplet `ambient_viral_fraction_ub95` bound (`mu_i = (f_U / (1 - f_U)) * H_i`, falling back to host-depth proportional null when empty droplets are unavailable) plus `>= 2` molecules, viral fraction `>= 1e-3`, and `>= 5x` fold enrichment; (2) deterministic 1D 1- vs 2-component Gaussian mixture BIC test (`delta_BIC > 10`, separation `>= 0.5` dex, high-mode posterior `>= 0.95`) on positive called cells when `n_pos >= 20`, falling back to Gate 1 when unimodal; (3) `>= 2` distinct viral genes in `counts_unique` for multi-gene viruses. Also computes threshold-free `viral_gini`, `viral_gini_positive`, `top_1pct_viral_share`, and `n_uncalled_high_burden` / `max_uncalled_viral_molecules` (auditing high-burden apoptotic cells excluded by host cell calling). Moves `compute_stats()` ahead of `super_expressor()` in `detection.py` so `soup_screen()` bounds flow in directly; preserves legacy `n_high_burden` and `se_threshold` fallback when host depth is unavailable. Tests: `tests/test_super_expressor_principled.py` + `tests/test_super_expressor_plot.py`.
  - **Bulk `host_homology_loci` Bugfix (`src/viralscan/_internal/bulk.py`, `tests/test_bulk.py`):** switched `compute_bulk_virus_tables()` from `len(host_homology_by_virus(...))` (which always returned `4` — the number of summary dict keys) to counting retained loci per virus from `host_homology_loci(identity_table, index_path)`.
- [x] `HOSTILE-REVIEW-WAVE4-01` (2026-12-30, Wave 4 of 4 from 2-round hostile critical review on `fix/pub-ready-phase0-1`; Arms, Safety, CLI, References, Scripts & Packaging P1/P2 remediation — **OUTPUT-CHANGING** on minimap2 competitive coverage-category tracks, default competitive BLAST 0-hit low-complexity retention, `rerun multimap` canonical `run_fingerprint`, and `--reference-panel anellovirus --virus-accessions`; default `golden/tiny_run.json` digests preserved):
  - **Safety, CLI, Bulk, SRA & Validation (`SEC-2`, `SEC-3`, `SAFE-1`, `SAFE-2`, `SAFE-4`, `SAFE-5`, `CLI-1`, `CLI-2`, `CLI-3`, `ARM-4`, `ARM-5`, `ARM-6`, `SCR-1`):** anchored `refuse_primary_tree` at `<run>/posthoc/` and `<run>/<sample>/posthoc/` (blocking `results/posthoc`), refused regular files and dangling symlinks in `require_fresh_output` even with `force=True`, hardened `acquire_run_lock` (resolved path + inode-checked stale replacement + `release_run_lock`), preserved `RUN_MANIFEST` until end of `--force` wipe, and hashed `star_hostvirus_index` in `build_run_manifest` when set; fixed `bulk.py` to seed `gtf_ids` from the build manifest when `--gtf` is omitted, acquire/release run lock, and write initial/final `run_manifest.json` & `run_complete.json` atomically; fixed `sra.py` multi-member/BGZF `stream_head`, `_https` `http://`/`ftp://` normalization, `fetch_sra` primary-tree refusal, and honest multi-run `run_command` docs; tightened `__main__.py` `--version` check (`sys.argv[1:] == ["--version"]`); reused completed index on `--resume` for `--ncbi-accession`/`--reference` in `menu.py`; hardened `rerun multimap` (source lock check, ignore `.viralscan.lock`, dest lock, drop `gene_programs.done`/`auto_evidence.done`/`scautoqc.done`, canonical `_fingerprint(manifest)`); added `run_fingerprint` integrity + per-sample `h5ad` checks in `validate_run` and manifest/input checks in `_validate_bulk_run`; fixed `posthoc_record.Attempt` fallback for `discover-states`/`discover-collapse` and `args.virus` target; updated `scripts/swap_check.py` to v4 `KbCountOutputs` and `RunConfig.load_here`.
  - **Evidence, Discovery, GTF `.gz`, References, API & Packaging (`ARM-2`, `ARM-8`, `ARM-9`, `ARM-10`, `ARM-13`, `ARM-14`, `ARM-15`, `REF-2`, `REF-3`, `REF-4`, `SEC-1`, `API-1`, `API-2`, `API-3`, `PKG-1`, `PKG-2`):** unified `_split_by_category` in `evidence.py` to catch minimap2 `--secondary=yes` partner contigs alongside `SA:Z:`; retained 0-hit sampled queries (including DUST-masked poly-A) in default `competitive_blast_identity` and read `n_queried` from `blast_sampling.json` even at 0 hits; cleaned stale optional artifacts on in-place `evidence run` reruns and guarded `--review-candidates` with `refuse_primary_tree` + `_posthoc_output`; switched 7 GTF readers (`strand_qc.py`, `splice.py`, `igv_html.py`, `evidence.py`, `star_hostvirus.py`) to `open_maybe_gzip`; recorded `whitelist_corrected` in `cellcalling.py` so whitelisted two-step STARsolo runs resolve to `"kb"` space in `discovery.py`, and filtered `0x800` supplementary alignments in `_best_scores_from_bam`; fixed `build_ref_main` to honor explicit `--virus-accessions` with `--reference-panel anellovirus`, guarded bare `str` and empty accessions, preserved fetched anellovirus NCBI GTFs, detected gzip by magic bytes and cleaned temporary `dlist_combined_genome.fa` after `kb ref` (also reordering gates before D-list and passing `-t` in `scripts/build_bundled_panel_ref.py`); LRU-cached `anellovirus.load_gene_table()`; hardened `data_fetch.py` (`sha256:` prefix, path containment, `cache_valid` checksum fallthrough), confined `Run.evidence(virus=...)` inside `posthoc/evidence/`, wrapped `ReferenceBuildError` (`ViralScanError`, `RuntimeError`) and `tchem.install_tchem` tar/OS errors; added `wheel` to `conda-recipe/meta.yaml` and `x86_64` build guard to `Dockerfile`.
  - Regression tests: `tests/test_wave4_p1_p2_fixes.py` + updated `tests/test_build_reference.py`.
- [x] `HOSTILE-REVIEW-WAVE3-01` (2026-12-30, Wave 3 of 4 from 2-round hostile critical review on `fix/pub-ready-phase0-1`; Core & Science P1 fixes + targeted P2 cleanups; **OUTPUT-CHANGING** on `umap.py` viral neighbor enrichment & binary >23-label plots, opt-in `em-cell`, two-step `cell_type_enrichment.tsv`, zero-margin `Run.coinfection()`/`enrichment()` rows, `HHV-4`/`KFDV` coinfection sibling bleed flags, `host_viral_ambig_fraction`, `check_sibling_crossmapping`, `hostresponse` zero-variance/CI E-value flags, and reproducible `scautoqc`; default `golden/tiny_run.json` digests preserved):
  - **Core Pipeline & Counting (`CORE-3`, `CORE-4`, `CORE-8`, `CORE-10`, `CORE-12`, `CORE-13`, `CORE-24b/d`):** fixed `umap.viral_neighbor_enrichment` to exclude self on PCA ties and re-index permuted positive rows per replicate (`tests/test_performance_exactness.py` updated), guarded `host_only_pca` for `n_obs < 2`, capped PCA `n_comps`, seeded both UMAP branches, and collapsed `>23` binary positive labels into top-22 + `"Other (>22 viruses)"`; tightened `em_cell_abundances` convergence to active ambiguous genes only while skipping wasted `selected_host_viral_*` construction on EM paths and duplicate sparse sum in `multimap.final_results`; stripped `-N` GEM suffixes in `cellcalling.py`, tolerated empty `called_cells.tsv` alongside `host_called_cells.tsv`, and guarded `!is.na(knee)` in `emptydrops.R`; cleared stale `kb_r1`/`kb_r2` on `RunConfig.with_overrides`, enforced trailing `os.sep` & finite float bounds in `RunConfig`; deduplicated stripped barcodes and fixed leading blank line in `chemistry.match_rates`, and failed closed on `cb_umi_geometry("10xv1")`.
  - **Science, Statistics & Downstream (`SCI-3`, `SCI-6`, `SCI-7b`, `SCI-8`, `SCI-8d`, `SCI-9`, `SCI-10`, `SCI-11`, `SCI-12a`, `SCI-13`, `SCI-14`, `SCI-15b/c`, `SCI-16b`, `SCI-17`, `SCI-19`, `SCI-27c`):** stripped `-N` GEM suffixes in `hostresponse.py`, emitted `NaN`/`not_estimable` for zero-variance genes, capped `E_value_ci <= 1.0` at `"fragile"`, masked non-finite columns before `_residualize` (`LinAlgError`-free), and built `symbol_map` over all genes; clamped float32/64 near-.5 rounding drift in `betabinomial_veto` and deduplicated same-`var_name` symbol-fallback markers in `resolve_markers`; emitted `NaN` for zero-margin Fisher tests in `coinfection.py` and `enrichment.py` (NaN-safe BH), added `sibling_groups_by_virus()` (`HHV-4`/`KFDV`), preferred ICTV `genus` for `Anelloviridae`, and passed `host_called_barcodes` into `enrichment` (`detection.py` & `Run.enrichment()`); replaced 12.9 GB dense `accession_breadth` `.toarray()` with sparse `.nnz`/column scan, computed `host_viral_ambig_fraction` over `in_matrix` on sparse slices, clamped `soup_screen` `f_upper <= 1.0`, dropped unused `adata.X.sum()` in `measure_positive_control`, scoped `check_sibling_crossmapping` to `detected_stats`, and carried `fallback_denominators` in `_alignment_only_template`; added `math.isfinite` guards and Poisson `p_zero_at_lod95` in `sensitivity.py`; kept `np.random.seed(random_state)` active across `sctk` clustering in `scautoqc.py` and capped ARPACK `n_pcs <= n_vars - 1`.
  - Regression tests: `tests/test_wave3_p1_fixes.py` (814/814 across 18 Wave 3 suites, `ruff` 0 issues, `mypy` 0 issues).
- [x] `HOSTILE-REVIEW-WAVE2-01` (2026-12-30, Wave 2 of 4 from 2-round hostile critical review on `fix/pub-ready-phase0-1`; docs, vignettes, bundled skill, and zero-caller dead-code cleanup — zero changes to quantification outputs or `golden/tiny_run.json` digests):
  - **Docs, CLI Reference & Bundled Skill (`DOC-1`, `DOC-4`, `DOC-5`, `DOC-7..10`, `DOC-12..15`):** removed garbled mid-sentence fragment and false `--genome-dlist` claim in `docs/cli_reference.md:271-276`; added missing `<!-- BEGIN GENERATED: data fetch -->` table and regenerated `docs/cli_reference.md` via `scripts/gen_cli_reference.py`; fixed copy-paste `viralscan run` examples missing `--strand` across `docs/{installation,output_reference,reference_panel,faq}.md` and `_skills/data/references/cli.md`; fixed `docs/benchmarks_and_showcase.md` bulk `--viral-fasta` example, `docs/optional_analyses.md` non-existent `indeterminate_with_evidence` state, "nine" → "ten" gene-programme virus counts (+ HPV16) across `docs/{faq,reference/outputs/optional_arms}.md`, `parsers.py`, `defaults.py`, `gene_programs.py`, `Snakefile`; updated permutation-null CLI docs (`--permutations`), removed-command mentions (`evidence run`, `rerun multimap`, `discover translated`), `docs/api.md` (`ViralScanDataError` `RuntimeError` base, `status()` on bulk, `fetch_reference`/`fetch_host_cdna` defaults), `docs/faq.md` (`constants.py`), `CHANGELOG.md` flag counts, and `_skills/data/references/{run-outputs,python-api}.md`.
  - **6 Vignettes Re-Rendered Offline (`DOC-2`, `DOC-3`, `DOC-6`, `DOC-11`):** fixed `bulk_rnaseq_and_nonherpes_showcase.ipynb` (bulk `fasterq-dump` vs scRNA `fetch-sra -i -t`; added host `GeneIdentity` for gate-consistent `lod95_rpm`), `multimapping_correction.ipynb` (fixed swapped Panel a `"Host-conservative"`/`"EM-global"` labels; `pseudocount=0.0` in c12 negative example), `quickstart_fastq_to_viral_load.ipynb` (synced `conservative-em` stdout and 1-molecule demo cutoff line), `herpes_hhv6b_rare_cells_and_star.ipynb` (real `viral_genes_cds_only`/`viral_exons_synthesized` stats keys + real catalog `risk_class` labels), `qc_and_read_evidence.ipynb` (`450:1` → `203:1`), and `building_a_reference.ipynb` (real catalog `role`/`risk_class` labels).
  - **Safe Dead-Code & Hygiene Sweep (`CONFIRMED-DEAD-SAFE` + `DEAD-3e`):** removed unused `V3Outputs.{host_filtered_dir,star_hostvirus_dir,superexpressor_dir}`, unused `umap` kwargs, duplicate `if merged.empty:` in `enrichment.py`, unused `DEFAULTS`/`panel_form` in `scripts/gene_programs.py`, unused `logging` in `detection.py`, unreachable empty-viral warn in `bulk.py`, duplicate BLAST `have_tools` in `evidence_run.py`, dead `complement=True` branch in `evidence.py`, unused `DRAFT_PREFIX`/`_DRAFTS` in `source_licences.py`, unused helpers in `figure_style.py`, 2 zero-caller scripts (`scripts/model_nocds_gtfs.py`, `scripts/ref07_host_homology_table.py`), personal-tool reference in `scripts/git-hooks/pre-commit`, and untracked clutter (`Log.out`, `.pybiomart.sqlite`, ghost `src/viralscan/{cli,scripts}/__pycache__`).
- [x] `HOSTILE-REVIEW-WAVE1-01` (2026-12-30, Wave 1 of 4 from 2-round hostile critical review on `fix/pub-ready-phase0-1`; **OUTPUT-CHANGING** on two-step 10x 5' STARsolo runs, two-step/`--no-multimapping` `sensitivity.tsv`, two-step `Run.coinfection()`, group-permutation null with partial size ties, default competitive BLAST `blast_identity.tsv`, and bulk `coverage.tsv` >8,000x; single-step combined `golden/tiny_run.json` digests unchanged):
  - **`CORE-1`** (`star_run.py`, `star_hostvirus.py`, `host_filter.py`): centralized `SOLO_STRAND` / `solo_strand_arg` in `star_run.py` and wired `--soloStrand` in `_starsolo_filter` (fixes ~91–94% host-UMI drop on two-step 10x 5' runs).
  - **`CORE-5`** (`kb_outputs.py`, `Snakefile`): added `allow_zero_pseudoaligned()` + `ensure_empty_kb_counts()` so two-step host-subtracted and `virus_only` true-negative runs with 0 pseudoaligned viral reads emit clean zero-detection counts instead of exiting 1 (combined single-step runs still fail closed).
  - **`CORE-7` / `CORE-6a` / `ARM-12` / `ARM-1`** (`star_run.py`, `Snakefile`, `scripts/multimap.py`, `strand.py`, `translated.py`): upgraded `plain_whitelist()` to both gunzip `.gz` and strip Cell Ranger `-N` GEM suffixes (deduplicated, preserving order) and wired it across `kb_count`, `bustools correct`, `strand._kb_pilot`, `translated.count_translated`, and STARsolo; fixed `run_star()` to handle `-signal.SIGSEGV` (`-11`) in addition to `139`.
  - **`SCI-2`** (`scripts/detection.py`): wired `host_cells` and `viral_gene_ids` into `_sensitivity_host_depth()` and `_depth_na_reason()` so two-step runs use STARsolo `GeneFull/raw` called-cell host totals (+ residual host UMIs) and `--no-multimapping` isolates host columns cleanly.
  - **`SCI-5`** (`scripts/hostresponse.py`): `permute_labels(unit="group")` now refuses cohorts with any singleton-size donor (`no_exchangeable_groups`) instead of silently keeping singleton donors at their true unpermuted labels across every null replicate.
  - **`SCI-7a`** (`run.py`): `Run.coinfection()` now prefers `results/host_called_cells.tsv` over `results/called_cells.tsv` so two-step Fisher `OR`/`n_total` use the full host-called cell denominator.
  - **`ARM-3`** (`evidence.py`): `competitive_blast_identity()` now scales `-max_target_seqs` to the full subject count in both default (`multi_class=False`) and `multi_class=True` modes, preventing `HOST|` contigs from starving out `VIRUS|` hits.
  - **`ARM-7`** (`bulk.py`): Stage-2 `samtools depth` now passes `-d 0` (uncapped above 8,000×) and streams both `samtools view` and `samtools depth` via `Popen`.
  - Regression tests: `tests/test_wave1_p0_fixes.py`.
- [x] `COINFECTION-HELPER-01` (2026-12-30, additive MINOR Python API helper on `fix/pub-ready-phase0-1`; zero changes to quantification counts, gates, thresholds, `Snakefile`, `RunConfig`, run fingerprints, or `golden/tiny_run.json` digests): added `src/viralscan/_internal/coinfection.py` and `Run.coinfection(*, kind="pairs"|"cells", called_only=True, detected_only=True, exclude_contaminants=True, exclude_bleed=True, viruses=None, min_viruses=2, write=False)` in `src/viralscan/run.py` (raises `RunOpenError` on bulk runs; computes pairwise overlap, Jaccard, expected co-occurrence under independence, two-sided Fisher exact OR/p-value against `results/called_cells.tsv` / `n_called_cells`, BH FDR `padj`, `sibling_bleed_warning`, and `same_genus`/`same_family` relatedness flags from `results/virus_identity.tsv` + packaged taxonomy; writes optional tables under `posthoc/coinfection/` without touching `results/`). Registered in `config/public_ship_scope.json`, documented in `docs/api.md` and `src/viralscan/_skills/data/references/python-api.md`, tested in `tests/test_coinfection.py` and `tests/test_bulk.py`.
- [x] `PUB-READY-PHASE2-4-LOCAL` (2026-12-30, Phase 2A/2B + Phase 4 local publication-readiness sprint on `fix/pub-ready-phase0-1`; **OUTPUT-CHANGING** for newly built `reference_manifest.json` metadata only — zero changes to existing quantification counts, gates, thresholds, or `golden/tiny_run.json` digests):
  - **Phase 2A (Reference Metadata P1s & `build ref` Q77 parity):** fixed `src/viralscan/_internal/scripts/build_reference.py` (`reference-6`: compute base `fractions` and Shannon `entropy` over unmasked `A/C/G/T` bases so N-masked regions no longer trigger false `low_complexity_flag`; `reference-9`: update `host_homology_max_identity` and `host_homology_max_query_coverage` independently as true maxima across PAF alignments while `host_homology_max_aligned_bases`/`host_homology_best_target` track the longest block; `reference-4`: verify `anellovirus.annotated_accessions()` before tagging `annotation_origin="catalogue"` so the 47/2,041 unannotated anellovirus accessions fall through to `real_gtf_blocks` or `"placeholder"`; Q77 parity: `_finish_reference_build` concatenates `fasta + genome_dlist` into `dlist_combined_genome.fa` for `kb ref --d-list`, matching `scripts/build_bundled_panel_ref.py`). Updated/added unit tests in `tests/test_build_reference.py` and `tests/test_host_homology_loci.py`.
  - **Phase 2B (Public Showcase Provenance & Docs/CI/Container Polish):** verified all 16 public SRA showcase runs + `pbmc_1k_v3` against ENA and NCBI Entrez, adding a complete **Public Dataset Provenance & Citations** table (BioProject, GEO `GSE`/`GSM`, organism/system, platform, primary DOI/PMID) to `docs/benchmarks_and_showcase.md`, correcting `SRR11550068` sequencer metadata (`HiSeq 4000` → `NovaSeq 6000`) and noting *Macaca mulatta* PBMC cross-species mapping for `SRR12698509`; registered `docs/benchmarks_and_showcase.md` in `config/public_ship_scope.json` `claim_bearing`; scrubbed stale pre-`_internal` module paths and resolved maintainer TODOs across `docs/{api,cli_reference,faq,output_reference,read_level_evidence,release_policy}.md` and `docs/reference/outputs/{evidence_and_qc,optional_arms}.md`; updated `.github/workflows/notebooks-heavy.yml` (7 `[skip-ci]` notebooks + `viralscan data install-tchem`), `Dockerfile` description, and `MAINTAINER_CHECKLIST.md` (`NAR` venue + Zenodo 3-DOI / Bioconda / RC-04 / G3+G5 checklist).
- [x] `PUB-READY-PHASE0-1` (2026-12-30, Phase 0+1 publication-readiness sprint off `main` @ `319727a4`, following 5-worker 2-round swarm audit; owner decisions: (1) keep `ViralScan` name with explicit disambiguation vs `huangyh09/ViralScan` Ban et al. *Brain* 2024, (2) switch Q77 D-list in `scripts/build_bundled_panel_ref.py` to `combined.fa + genome.fa` while keeping `reference-1` dustmasker soft-mask unchanged per locked 2026-12-25 experiment, (3) drop default 1.0 negative-certification claims, (4) target venue *NAR Genomics and Bioinformatics*, (5) scrub private LUMC leaks + refresh `.grype.yaml`; **OUTPUT-CHANGING** for `sensitivity.tsv` depth, `<virus>_depth_diagnostics.csv` E-values, and `viralscan bulk` experimental outputs):
  - **Phase 0 (Privacy, Security, Q77, Governance):** scrubbed private LUMC sample `LUM-SJ-x213-g` / unpublished PBMC metrics from `docs/reference_panel.md`, `docs/cli_reference.md`, and `docs/reference/outputs/core_tables.md`; added `"plans"` to `docs/conf.py` `exclude_patterns`; removed hardcoded `/exports/...` path from `scripts/prerender_vignettes.py` (`VIRALSCAN_OFFLINE_CACHE` / `--offline-cache`); added private sample-ID guard in `scripts/governance_utils.py` + `scripts/check_data_governance.py` (`tests/test_data_governance.py`); extended `.grype.yaml` `CVE-2026-119170` (`python 3.14.10`) review deadline `2027-01-15` → `2027-03-01`; switched `scripts/build_bundled_panel_ref.py` `--genome-dlist` to `_prepare_genome_dlist(combined_fa, genome_dlist, out)` (`tests/test_bundled_panel_mask.py`); added `huangyh09/ViralScan` disambiguation in `README.md`, `docs/index.md`, and `CITATION.cff`; dropped default negative-certification wording across `docs/{scope,results,faq}.md` and `docs/reference/outputs/core_tables.md`.
  - **Phase 1A (Scientific P0s):** fixed `src/viralscan/_internal/scripts/hostresponse.py` (`_e_value` now applies VanderWeele & Ding 2017 common-outcome `RR ≈ sqrt(OR)` when cohort prevalence is in `(0.15, 0.85)`, always active under default `--depth-match`; `_per_gene_evalues` adds penalized Fisher-information Wald 95% CI `adj_OR_ci_low`/`adj_OR_ci_high`, CI-bound `E_value_ci`, and `evalue_scale`; `tests/test_hostresponse.py`); fixed `src/viralscan/_internal/scripts/detection.py` (`_sensitivity_host_depth` sums called-cell host molecules only, excluding empty droplets and viral UMIs; `tests/test_lod95_depth_gate.py`; regenerated `results/sensitivity.tsv` digest `f649eb6dfc1ef7664ee1d18bf7fa1811b46e80020883a9a8e3644303cdfd27b8` in `tests/integration/golden/tiny_run.json` & `src/viralscan/data/demo/expected_digests.json` with 15/16 other golden digests byte-identical).
  - **Phase 1B (Bulk P0s & CLI Restores):** fenced `viralscan bulk` as `experimental` (`arm_status: "experimental"` in manifest, CLI help, report, summary, and docs) and fixed 4 `bulk.py` P0 flaws (gate-consistent chi-square Poisson `lod95_rpm` + `lod95_is_floor` + `virus_only` NA guard; `MIN_GENE_EXPRESSED_COUNTS = 1.0` filtering EM float dust; paired-end `samtools collate` + `samtools fastq -1/-2` mate-consistent `minimap2` with symmetric `flag & 2308` filter and per-mate AS summation; `DEFAULT_MIN_SUPPORTED_FRAGMENTS = 2` blocking 1-read `"supported"`; `tests/test_bulk.py`); rejected `modality == "bulk"` in single-cell post-hoc resolvers (`discovery.resolve_sample_dir(..., allow_bulk=False)` & `rundir.resolve_sample`, while `open_run`/`list_samples` pass `allow_bulk=True`); restored CLI audit flags `--cv-folds`, `--panel-in-fold`/`--no-panel-in-fold`, `--permutations`, `--permutation-unit`, `--permutation-block` (`rerun hostresponse`) and `--genome-dlist`, `--strict-reference`/`--no-strict-reference`, `--allow-partial-panel` (`build ref`) in `src/viralscan/_internal/cli/parsers.py` (`tests/test_flags_removed.py`); fixed stale flag messages in `menu.py:1071` and `evidence.py:1613`.
  - **Phase 1C (Docs, Vignettes, Skill, Packaging):** fixed 4 exit-2 CLI commands (`herpes_hhv6b_rare_cells_and_star.ipynb` c5, `qc_and_read_evidence.ipynb` c11, `_skills/data/references/cli.md:62` + `parsers.py:749`, `docs/reference_panel.md:346`), updated `quickstart_fastq_to_viral_load.ipynb` (`em-global` → `conservative-em`) & `host_response_depth_control.ipynb` (dropped redundant `--label cpm`), updated bundled skill (`SKILL.md`, `cli.md`, `python-api.md`) for bulk & full `Run` API, extended `tests/test_docs_cli_drift.py` to scan `src/viralscan/_skills/data/`, fixed layout-v4/Python `<3.13`/demo onboarding drift across `docs/`, `README.md`, `environment.yml`, and `pixi.toml`, and regenerated `docs/cli_reference.md`. Left for online step: dropping unused `seaborn` from `pyproject.toml` requires re-running `uv lock` (offline here).
- [x] `DOCS-E2E-REFRESH-01` (2026-12-29, `docs/refresh-and-e2e-verify`, post-`API-SIMPLIFY-01` documentation/vignette refresh and full multi-tier E2E re-verification on `main` @ `548b09ac`; zero code/count/threshold/fingerprint changes): refreshed `README.md`, `docs/cli_reference.md`, `docs/vignettes/README.md`, `MAINTAINER_CHECKLIST.md`, and 5 pre-rendered vignette notebooks (`host_response_depth_control.ipynb`, `multimapping_correction.ipynb`, `quickstart_fastq_to_viral_load.ipynb`, `specificity_true_negative.ipynb`, `herpes_kshv_gene_programs_veto.ipynb`) to remove stale `--hostresponse-*`/`--n-stab-iter`/`--min-match-rate` CLI flags and align examples with calibrated `1e-4` EM tolerance, depth-matched default host response, and KSHV `betabinomial` veto default; verified 131/131 docs tests (`gen_cli_reference.py --check`, `test_docs_{cli_drift,consistency,sources,review_2026_12}.py`), 6/6 `nbmake` CI synthetic vignettes, 91/91 real-tool integration tests across all 15 `tests/integration/` suites + `test_bulk.py` (1 expected `NCBI_EMAIL` skip, 0 missing-tool skips, 16/16 `golden/tiny_run.json` digests byte-identical), fresh-venv wheel smoke (`check_ship_scope.py`, `check_dist_size.py`, `release_package_smoke.py`, `ViralScan-install-skills --print-path`, removed-flag exit-2 check, `viralscan demo` 16/16 digests), and live real-world CLI + Python API E2E against the 393-virus combined index (bulk paired-end `--samplesheet --evidence` Influenza A `2,325.0` counts / `6,105.0` RPM / `9` genes / `supported` vs `0`-detection mock under `--min-rpm 0.5`, single-end `--single` `1,551.0` counts / `8` genes, and Drop-seq scRNA Ebolavirus `1,990` unique molecules / `22/314` called cells / `7/7` genes + `rerun multimap` + `status` + `check run` `ok: true`).
- [x] `API-SIMPLIFY-01` (2026-12-29, `feat/simplify-public-api`, user-approved pre-1.0 CLI hard-removal + Python API slimming; zero changes to computed counts, gates, calibrated defaults, `Snakefile`, `RunConfig`, run fingerprints, or any of the 16 `golden/tiny_run.json` digests): hard-removed 92 non-tuning CLI micro-knobs and duplicate options across 13 subcommands in `src/viralscan/_internal/cli/parsers.py` (`run` 108→64 including all 23 duplicate `--hostresponse-*`/`--enrichment*` flags; `rerun hostresponse` 31→16; `bulk` 23→20; `rerun multimap` 10→6; `rerun programs` 12→8; `evidence run` 22→18; `evidence plot` 12→10; `build ref` 20→15; `build star-index` 12→10; `build translated-index` 8→7; `discover run` 16→12; `check whitelist` 7→5; `data fetch-sra` 12→10), registering every removed flag in `REMOVED_NO_EFFECT` (exit 2 with clear guidance) while preserving internal namespace defaults via `set_defaults(...)`; slimmed public Python wrappers in `src/viralscan/references.py` (`build_combined_reference` 15→9 params, `fetch_viral_data` 4→2 params) and `src/viralscan/run.py` (`Run.extract_reads` drops duplicate `output=`, `Run.enrichment` drops internal `group_by_virus=`); regenerated `docs/cli_reference.md` via `scripts/gen_cli_reference.py` and updated `docs/{api,benchmarks_and_showcase,faq,installation,output_reference,quickstart,read_level_evidence,reference_panel,results}.md`, `docs/reference/outputs/{core_tables,evidence_and_qc,optional_arms}.md`, bundled skill references, and affected unit tests.
- [x] `DEFAULTS-CALIBRATION-01` (2026-12-29, `feat/optimal-defaults-and-full-showcase`, user-approved empirical default upgrades from 8 sweep suites across 16 full-depth public cohorts + synthetic rare-cell power simulations; `defaults_status` stays `provisional` until G5 closes; all 16 `tests/integration/golden/tiny_run.json` deterministic digests remain byte-identical): (1) `DEFAULTS["multimap_em_tol"]` `1e-6` → `1e-4` (`0.000000` called-cell L1 error across EBV/HSV-1/HHV-6B, eliminates max-iter warnings, 13–33% faster EM); (2) `DEFAULTS["min_counts"]` `1000` → `500` (recovers 5.7× more T cells in low-UMI 10x 5′ CAR-T `SRR20710641` while retaining 90.9–99.1% in deeper cohorts); (3) `DEFAULTS["hostresponse_depth_match"]` `False` → `True` with `BooleanOptionalAction` `--hostresponse-depth-match` / `--no-hostresponse-depth-match` (`run`) and `--depth-match` / `--no-depth-match` (`rerun hostresponse`), eliminating `depth_alone_auc_mean` = 0.68–0.79 confounding across 5/5 cohorts (0.500–0.505 matched); (4) `src/viralscan/data/gene_program_vetoes.tsv` `Human herpesvirus 8` `mixed_veto_rule` `any` → `betabinomial` (`-96%` spurious `mixed` calls on lytic KSHV `SRR17180394`, 448 → 18, latent KSHV and BC-1 PEL exact); (5) `viralscan bulk` adds `--min-rpm` (`DEFAULT_MIN_RPM = 0.5`) alongside `--min-counts 10.0 --min-genes 1`, blocking 100% of host-homologous deep-bulk background (`SRR12287753` at 138 M pairs, 0.17–0.42 RPM, `host_dominated`). Remaining defaults (`infected_min_molecules=2.0`, `detection_min_cells=1`, `detection_threshold=1`, `conservative-em`, EmptyDrops `0.01/100/10000/100`, chemistry `n_sample=100000`/`min_match_rate=0.5`, bulk `unstranded`/`200.0`/`20.0`/`tie_delta=5`) confirmed optimal. Tests updated/added in `tests/test_defaults_single_source.py`, `tests/test_createconfig.py`, `tests/test_bulk.py`, `tests/test_gene_programs.py`, `tests/test_hostresponse.py`; CLI reference regenerated via `scripts/gen_cli_reference.py`.
- [x] `FULL-PUBLIC-SHOWCASE-01` (2026-12-29, `feat/optimal-defaults-and-full-showcase`, descriptive full-depth public benchmarks & vignette refresh): executed 16 full-depth public libraries (`1.81 B` read pairs total) on `1.0.0rc1` against the unified 393-virus + Ensembl 116 combined index (`panel.idx`), all passing `viralscan check run` (`ok: true`, `0` issues) — 11 full scRNA-seq cohorts (BC-1 PEL `SRR12287751` 325.0 M showing 186/186 = 100% dual EBV+KSHV coinfection, HPV16 `SRR13927092` 310.5 M, Ebolavirus `SRR12698509` 273.9 M all 7/7 genes, EBV `SRR12682296` 127.0 M, HHV-6B `SRR20710641` 115.5 M, SARS-CoV-2 Calu-3 `SRR11550081` 101.9 M + HiSeq 4000 mock `SRR11550068` 56.6 M, HSV-1 `SRR8315713` 99.9 M, KSHV lytic `SRR17180394` 72.4 M + latent `SRR17180398` 46.3 M with SV40 contaminant tagging, PBMC 1k v3 negative 66.6 M) and 5 full bulk RNA-seq libraries (`SRR11550043` SARS-CoV-2 15.7 M, `SRR11550035` Calu-3 mock 13.1 M, `SRR25779462` Influenza A 26.7 M all 8 segments + `SRR25779471` clean NHBE mock 25.6 M, `SRR12287753` 138.0 M PE diagnostic). Updated `docs/benchmarks_and_showcase.md`, `docs/installation.md`, `docs/results.md`, `docs/scope.md`, `docs/optional_analyses.md`, `docs/reference/outputs/optional_arms.md`, `docs/faq.md`, `src/viralscan/_skills/data/references/cli.md`, `CHANGELOG.md`, and re-rendered `docs/vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb` at 300 dpi with full-depth Influenza A (`58,483` counts, `11/12` genes) and Ebolavirus (`72,225` unique molecules, `7/7` genes) profiles.
- [x] `DOCS-BENCH-SHOWCASE-01` (2026-12-28, `docs/benchmarks-and-showcase`, docs/vignettes/benchmarks only; zero code/count/threshold/fingerprint changes): ran uncontended `1.0.0rc1` (`c9dfe102`) `/usr/bin/time -v` benchmarks (`demo` 2m26s/4.00 GiB, `bulk` 1M Influenza A 1m02s/2.58 GiB, `bulk --samplesheet --evidence` 2×1M 2m43s/6.77 GiB, Drop-seq Ebolavirus `SRR12698509` 1M 3m08s/4.01 GiB detecting 1,990 100%-unique molecules across 7/7 genes in 22/314 called cells, 10x 5′ `SRR11181955` 1M 3m20s/4.02 GiB showing 22× strand-pilot recovery `2.7% -> 60.6%`), added `docs/benchmarks_and_showcase.md` and pre-rendered Tier-D vignette `docs/vignettes/bulk_rnaseq_and_nonherpes_showcase.ipynb` (13 vignettes total), updated `docs/{index,installation,quickstart,results,output_reference,api}.md`, `docs/reference/outputs/core_tables.md`, `README.md`, bundled skill references, `MANIFEST.in`, `config/public_ship_scope.json`, `tests/test_docs_sources.py`, and `.github/workflows/notebooks-heavy.yml`.
- [x] `BULK-RNASEQ-01` (2026-12-28, `feat/bulk-rnaseq`, bulk RNA-seq extension; zero changes to single-cell counts, gates, thresholds, defaults, Snakefile, or run fingerprints): added `viralscan bulk` (`src/viralscan/_internal/bulk.py`, paired-end, `--single`, `--samplesheet`, `kb_python`-matched `kallisto quant`, `VirusIdentityTable` rollup, fragment-level Poisson `lod95_rpm`, `viral_summary.tsv`, `viral_summary_core.tsv`, `viral_genes.tsv`, `sensitivity.tsv`, `combined_summary.tsv`, `summary.txt`, `report.html`, `run_manifest.json` with `modality: "bulk"`, `run_complete.json`, and 2-stage zero-host-copy competitive `minimap2` `--evidence` with paired-end fragment deduplication via `samtools view -G 12 -F 2304` + `samtools fastq -n`), wired `open_run()`/`Run` (`modality`, `viral_genes()`, `_require_scrna()` across all scRNA-only methods), `validate_run()` (`_validate_bulk_run`), `check chemistry` bulk advice, CLI docs (`docs/cli_reference.md`), bundled skill (`src/viralscan/_skills/data/references/cli.md`), `README.md`, `docs/scope.md`, and `config/public_ship_scope.json`. Verified with unit/live-tool tests (`tests/test_bulk.py`) and real Influenza A paired/single-end infected (`SRR25779462`) vs matched uninfected mock (`SRR25779450`) bulk E2E.
- [x] `RC1-CLEAN-REPO-01` (2026-12-26, `codex/rc1-clean-repo`, RC1 hygiene and verification receipts; no computed value, gate, threshold, default, reference, or run-fingerprint changes): verified pre-RC1 state on `3cce8222` (6,829 unit tests, 1 golden test, 6/6 GTF corpus tests, 0 dangling symlinks, wheel 1.384 MB / sdist 1.547 MB, fresh-venv smoke + `viralscan demo` 16/16 digests, measured unit coverage 91.45%); integrated docs PyPI absolute URLs, stale 3.x wording fixes, and `[Unreleased]` changelog updates (`tests/test_docs_review_2026_12.py`), raised CI coverage floor `--cov-fail-under` from 60 to 80% (`CASCADE-01` B5), gitignored `/REVIEW_*.md`, and recorded RC-gate receipts in `MAINTAINER_CHECKLIST.md` (owner-only sign-off boxes left unchecked).
- [x] `REVIEW-USER-CHOICES-01` (2026-12-25, `codex/review-user-decisions-1.0`, user-approved choices from `REVIEW_2026-12-24_needs_user.md`): (1) `detection-8`: `pct_infected_called` is `None` when `n_called_cells == 0` (TSV blank, `_virus_summary_line` and HTML report render `NA`); (2) `arms-4`: unaligned anellovirus rows in `anello_align.merge_summary_rows` get `0` for the 7 count columns and `""` for the 10 ratio/identity/coverage/breadth columns; (3) `docs-2` / `api-10`: `DEPRECATION_REMOVAL` moved from `"3.1.0"` to `"1.1.0"` and `3.0.0b1` wording updated to `1.0.0rc1` in `utils.py`, `rundir.py`, `cli/parsers.py`, `docs/release_policy.md` and `docs/cli_reference.md`; (4) `packaging-6`: `requires-python` and `conda-recipe/meta.yaml` capped at `>=3.11,<3.13`. `cli-7`/`cli-8` fingerprints kept unchanged and the remaining ~48 items in `REVIEW_2026-12-24_needs_user.md` deferred to post-1.0 / G5. `reference-1` held pending the dustmasker soft-mask impact experiment. Tests: `tests/test_review_user_decisions.py`, `tests/test_anello_align.py`, `tests/test_recipe_matches_pyproject.py`.
- [x] `LOD95-FLOOR-01` / `CAPTURE-CI-01` / `MASKED-GUARD-01` (2026-12-24, `codex/lod-floor-guard`, review findings detection-1, science-1, science-2, science-4, reference-1; maintainer-approved options; output-changing for `sensitivity.tsv` only): (A) new column `lod95_is_floor` is true when `infected_min_molecules` > 1 or `detection_min_cells` > 1; then `informative_negative` is false and `negative_blockers` gains `lod95-is-floor` (every LOD95 number unchanged; with the default gate 2.0 no row is an informative negative); (B) new columns `capture_lo`, `capture_hi` hold the exact Clopper-Pearson 95 % interval of capture as observed of expected planted molecules, blank when capture is not measured or the counts are not whole; the LOD formula is untouched; (C) the panel build script counts N added by the whole masking stage and raises when 0, `mask_low_complexity` logs the count and warns when 0, no byte changes. Tests: `tests/test_lod95_floor_capture_ci.py`, `tests/test_masked_base_guard.py`; `tests/test_sensitivity.py`, `tests/test_detection_sensitivity_contract.py` and `tests/test_lod95_depth_gate.py` updated deliberately (new columns; cell rule set to 1 molecule in 1 cell where they test capture and depth). Left: the real fix for science-1 (model the cell rule inside the LOD) and science-2 (depth from called cells); reference-1 itself (measured here with dustmasker: its lowercase output makes the dustmask pass alone add 0 N, the pass-alone count is reported, not enforced; merging lowercase as N changes `viral.fa` bytes and needs a maintainer decision). The tiny-run golden digest of `sensitivity.tsv` is regenerated (new columns and, under the default gate, informative_negative false).
- [x] `HYG-MYCELIUM-GITIGNORE-01` (2026-12-24, `codex/drop-stray-mycelium-gitignore`, repo hygiene only): #359 carried `.mycelium/.gitignore` (the mycelium tool's own file, added by a fix agent's `git add -A`). Removed from the index; the file stays on disk and nothing else changes. Lesson: parallel agents stage files by name.
- [x] `REVIEW-ARMS-01` (2026-12-24, `codex/review-arms`, unit "arms" of `REVIEW_2026-12-24.md`; no computed value changes): fixed arms-1 (evidence builders read the discovery's `--called-cells` file and refuse a changed sha256, `tests/test_discovery.py`), arms-2 (`discover --force` removes `candidate_states*`, `evidence*.tsv`, `cell_taxon_*.h5ad`), arms-3 (PalmDB value set built once, `tests/test_palmdb_adapter_filter.py`), arms-6 (`star-index --force` rebuilds a crashed build, `tests/test_star_hostvirus.py`), arms-7 (barcode abort names `--counts-dir`, `tests/test_translated.py`), arms-13 (LF endings in host/read filter tables, `tests/test_host_filter.py`, `tests/test_read_filter.py`), arms-14 (mixed gz/plain mates refused, `tests/test_anello_align.py`). Left for the user: arms-4 (0 vs blank in `viral_summary.tsv`), arms-8 (translated UMI counts), arms-9 (arm index in the run fingerprint), arms-10 (conflict groups in the matrix), arms-11 (translated input reads); arms-5 and arms-12 are unverifiable here.
- [x] `REVIEW-TESTS-CI-01` (2026-12-24, `codex/review-tests-ci`, unit "tests-ci" of `REVIEW_2026-12-24.md`; no computed value changes): `tests-1` and `gap-test-suite-depth-3` (`tests/integration/test_pipeline_counts.py` now runs `build_multimap_layers` and checks audit counts, the unique layer, ambiguous mass and non-inflation); `tests-2` and `gap-test-suite-depth-13` (the integration job checks the native tools with `command -v` and runs `scripts/check_integration_skips.py` on the `-rs` log, which fails on any "not on PATH" or "missing tools" skip; `tests/test_integration_skip_guard.py`); `gap-test-suite-depth-4` (`tests/test_contract_versions.py` guard is case-insensitive and compares all six pinned schemas; `sra.py` imports `SCHEMA_VERSION` from `contract`). Left for the user or other units: `gap-test-suite-depth-1` and `-2` (production fixes in `run_safety`/`menu` and `run.py`), and the minor and nit test findings not listed here.
- [x] `REVIEW-DOCS-01` (2026-12-24, `codex/review-docs`, unit docs of `REVIEW_2026-12-24.md`; docs, help and one generator edit, no computed value changes): fixed docs-1 (README rc install via TestPyPI, no `:latest`), docs-3 (removed-command table in `docs/release_policy.md`), docs-4 (CHANGELOG pre-rename note, dead links dropped), docs-5 (pip tier native tools and `--no-kb-ref --no-mask`), docs-7 (`scripts/gen_cli_reference.py` reads the numeric or word `Default:` from help), docs-8 and docs-15 (vignette prose, `--multimap-method em`), docs-10 (provisional wording, `run_safety.py` comment), docs-12, docs-13, docs-14. Tests: `tests/test_docs_review_2026_12.py`, `tests/test_docs_cli_drift.py` (`--pre` is a pip flag). Left for the user: docs-2 (removal version, a release-line choice), docs-6 (`run --help` flag budget is 14 to 17 and is pinned). Skipped: docs-9 (code, duplicate of api-1) and docs-11 (code change in `menu.py`).
- [x] `REVIEW-CLI-SRA-GLUE-01` (2026-12-24, `codex/review-cli-parsers-sra-glue`, from `REVIEW_2026-12-24.md`; data-loss guards, validation and messages only, no computed value changes): fixed `gap-cli-subcommand-parsers-1` (`demo --force` refuses a folder with no `demo_report.json` or `demo.log`), `gap-sra-download-1` (`fetch-sra` refuses a non-empty `<run>/fastq` without `--force`), `-5` (bad old manifest is one `SraError`), `-9` (md5 compared case-insensitively; a 404 is not reported as retries), `-14` (relative `-o` resolved), `gap-snakefile-and-script-glue-1` (`.gtf.gz` and utf-8 via `gtf_gene_ids`) and `-10` (asserts to `RuntimeError`). Tests: `test_demo.py`, `test_sra.py`, `test_analysis.py`, `test_anello_star139.py`, each failing first. Left for the user: `gap-cli-subcommand-parsers-2` (rerun hostresponse defaults would change written tables), `gap-sra-download-2` (one sample vs one command per run), and the unfixed minors listed in the PR. `gap-snakefile-and-script-glue-2` belongs to the run-safety unit.
- [x] `REVIEW-DETAPI-01` (2026-12-24, `codex/review-detection-api`, unit detection-api of `REVIEW_2026-12-24.md`; no value in a results table or count matrix changes): fixed `detection-2` (reference_provenance lists called-cell detections only), `detection-3` (path characters in display names no longer break histogram and SuperExpressor saves), `api-1` (Run.detected and Run.enrichment handle blank-detected alignment-only rows), `api-7` (validate_run reports a malformed count audit instead of raising), `api-14` (to_int and to_float return the default for blank, NA and NaN), `gap-virus-identity-and-small-helpers-3` (warning for self-named genes with no prefix), `-11` (read_gtf_rows reads .gz), `-12` (mean_block_depth clips past the reference), `-16` (assert became ValueError). Tests: `tests/test_detection_filename_safety.py`, `test_reference_provenance.py`, `test_run_facade.py`, `test_utils_numeric_cells.py`, `test_validation.py`, `test_virus_identity.py`, `test_coverage_gene_track.py`, each failing before its fix. Left for the user: detection-1, -7, -8, -9, -10, science-1 to -13 (LOD, gate, threshold or table-value choices), api-2, api-10; unattempted: other minor/nit items of the unit.
- [x] `REVIEW-EVIDENCE-01` (2026-12-24, `codex/review-evidence`, unit `evidence` of `REVIEW_2026-12-24.md`; no computed table or matrix values change): fixes `evidence-2` (coverage map uses `competitive_reads.umi_dedup.bam`, status `dedup_bam_missing`), `evidence-3` (same-contig `SA` segments are not `other_virus`), `evidence-4` (`--blast` tool check before the replay), `evidence-6` (explicit `-x` geometry with a non-positive length raises `ChemistryError`), `evidence-8` (a bad `--tchem-bin` is named, not reported as not installed), `evidence-9` (non-object tchem JSON raises `TchemError`), `evidence-11` (strand_qc reason `host_gtf_contigs_not_in_bam`), `evidence-12` (IGV session paths XML-escaped), `evidence-13` (overlapping exons merged before intron gaps), `evidence-15` (`samtools depth -r` for the target on indexed BAMs), `evidence-16` (empty FASTA header names the file). Tests: `tests/test_review_2026_12_evidence.py`. Left for the user: `evidence-1` (BLAST `-task`), `evidence-5` (user-list R1-length chemistry), `evidence-7` (explicit geometry on-list), `evidence-10` (`-N 5` tie cap), `evidence-14` (stale `read_verdicts.tsv.gz`).
- [x] `REVIEW-PACKAGING-01` (2026-12-24, `codex/review-packaging-release`, review report `REVIEW_2026-12-24.md` unit packaging-release; no computed value changes): fixed packaging-1 (container job pushes only a `sha-<commit>` tag; new `promote` job applies the version tag and `latest` after `parity` and `publish`; `tests/test_release_static.py`), packaging-2 (`ViralScan-install-skills --force` refuses to delete a directory with no `SKILL.md`; `tests/test_skills_installer.py`), packaging-10 (`environment.image.yml` in MANIFEST.in and sdist scope; `tests/test_manifest_matches_ship_scope.py`), packaging-9 (dev lock `environment.full.explicit.txt` no longer attached to releases), packaging-12 (size-cap wording). Left for the user: packaging-3 (recipe sha256 gate), 4 (drop seaborn, re-solve locks), 5, 6 (cap or test Python 3.13), 7, 8 (integration CI on the pinned lock), 11, 13. The `promote` job needs the maintainer to confirm `imagetools create` works with the `pypi` environment.
- [x] `REVIEW-DOWNSTREAM-01` (2026-12-24, `codex/review-downstream`, unit "downstream" of `REVIEW_2026-12-24.md`; crash guards and log lines only, no computed value changes): fixed downstream-3 (WARNING when host X is log1p-only with no counts layer), -4 (WARNING before differential enrichment: cell-level p, no donor term), -7 (WARNING when the patched sctk GMM force-accepts a fit), -10 (clear ValueError when a resolved marker lies outside the veto's gene group), -12 (host PCA components capped at n_obs - 1), -15 (WARNING on the HVG all-genes fallback), -16 (dense layers in `_marker_matrix`). Tests: `tests/test_review_downstream.py` (7, each failed first). Left for the user (they change values, labels or schema): downstream-1, -2, -5, -6, -8, -11, -13, -14; downstream-9 skipped (no reproduced mismatch). Not done: the uns flag and context-scoped patch for -7, and the donor-aware options for -4 and -14.
- [x] `REVIEW-PERF-01` (2026-12-24, `codex/review-performance`, unit performance of `REVIEW_2026-12-24.md`; no computed value changes): `performance-6` (part: `prepare_reference_inputs` streams the GTF and the FASTA headers instead of `read_text()` and `read().splitlines()`), `performance-3` (the comparable-cell mask is built once per `compute_stats`, not per virus), `performance-12` (`detect_genes` duplicate check uses `Counter`). Tests: `tests/test_review_performance_streaming.py` (3, each failed first). Left for the user or a later unit: `performance-6` double validation (needs a design choice on reusing `records`), `performance-1`, `-2`, `-4`, `-5`, `-7`, `-8`, `-9`, `-11` (larger rewrites with no pinned equality test; `-4` and `-5` touch CV and leakage design), `performance-10` refuted.
- [x] `REVIEW-COUNTING-01` (2026-12-24, `codex/review-counting`, unit "counting" of `REVIEW_2026-12-24.md`; no computed value changes for valid runs): fixed `counting-3` (NaN or inf `--multimap-pseudocount` and `--multimap-em-tol` now fail at config and in `build_multimap_layers`), `counting-10` (`load_genes` raises `ValueError` instead of `assert`; `load_transcripts` rejects a t2g that maps one transcript to two genes) and `counting-4` (option help and `docs/cli_reference.md` state the per-method meaning of the pseudocount). Tests: `tests/test_review_counting.py`. Left for the user (impactful): `counting-1`, `counting-2`, `counting-5`, `counting-6`, `counting-8`. Skipped: `counting-7` (documented), `counting-9` (refuted).
- [~] `REVIEW-REFGOV-01` (2026-12-24, `codex/review-reference-governance`, unit "reference-governance" of the 2026-12-24 whole-package review; no computed value changes): fixed `reference-2` (`data fetch --url` now requires `--sha256`; help and `docs/cli_reference.md` updated), `reference-3` (`_emit_viral_gtf` passes the NCBI cache dir to `normalise_gtf_file`), `gap-repo-release-governance-scripts-1` (comparer exits 2 when an input lacks `content_sha256` or `content_files`), `-2` (governance pins need a full lowercase commit id and a 64-hex digest), `-3` (non-canonical paths rejected), `-6` (`panel_promote` validates columns, panel values and duplicate accessions, writes atomically), `-8` (`panel_integrity` LF, parent dir, raw count), `-9` and `-10` (`disc12_metrics` empty groups and partial grids). Tests: `tests/test_data_fetch.py`, `test_build_reference.py`, `test_compare_reference_reproducibility.py`, `test_data_governance.py`, `test_panel_promote.py`, `test_panel_integrity_contract.py`, `test_disc12_metrics.py`, each written to fail first. Left for the user (output-changing or gate choices): `reference-1` (dustmasker soft-mask merge), `reference-4`, `-6`, `-7`, `-9`, `-16` (host-only gate on an empty summary). Not done, lower value: `reference-5`, `-8`, `-10` to `-15`, `-17`, `gap-repo-release-governance-scripts-5`, `-7`, `-11` to `-19`.
- [x] `REVIEW-RUN-SAFETY-01` (2026-12-24, `codex/review-run-safety-lifecycle`, unit run-safety-lifecycle of `REVIEW_2026-12-24.md`; no computed value changes): fixed `cli-1`/`workflow-5`/`gap-test-suite-depth-1` (`--force` refuses a directory without `run_manifest.json` and any input file inside the output, even with `--yes`), `cli-2`/`workflow-1` (`--resume` keeps the `config.yaml` mtime, so a new `--cores` no longer reruns kb_count), `cli-3` (fingerprint splits `--r1`/`--r2` like validation), `cli-4` (rerun-multimap restamps `multimap_em_max_iter` and `multimap_em_tol`), `cli-5` (cell-caller preflight before the copy), `workflow-4` (rerun-multimap refuses a source with an unfinished sample), `cli-9`/`workflow-7` (empty, dotted and `index` sample ids), `workflow-3`/`gap-snakefile-and-script-glue-2` (stale `_STARtmp` removed before STAR), `workflow-2` (`--rerun-incomplete`), `cli-10` (SIGHUP forwarded), `cli-11` (`emptydrops_lower`, `hostresponse_stab_min_prob` ranges), `cli-12` (clean `kb ref` failure), `cli-18` (host-loss freshness first), `workflow-12` (hostresponse backup restored), `workflow-14` (bad pid), `security-1` (`data fetch --url` needs `--sha256`), `security-3`, `security-5`, `security-9`. Tests: `tests/test_review_run_safety_lifecycle.py` (each fails on `origin/main`). Left for the user: `cli-7`, `cli-8` (fingerprint contents), `cli-6` (which STAR parameter set discovery uses), `cli-16`, `workflow-6`, `workflow-8` (design), `workflow-13`, `security-2`, `security-4`, `security-6`, `security-7`, `security-8`, and the `cli-3` missing-input raise.
- [x] `MANIFEST-TEST-01` (2026-12-22, `codex/manifest-scope-test`, test only, no computed value changes; follows the #344 CI failure `missing sdist member: docs/scope.md`): `tests/test_manifest_matches_ship_scope.py` fails, with the page name, when a `docs/` member of `config/public_ship_scope.json` `sdist.members` has no `include` line in `MANIFEST.in`. Checked that it fails with the `docs/scope.md` line removed and passes on `main`.
- [x] `DOCS-RESOURCES-01` (2026-12-22, `codex/docs-resources-em`, docs only, cascade steps F3 and B4): `docs/installation.md` gains "Resources (one measured example)" with the two `FIRSTRUN-KB` runs (build-ref 9 h 50 min, 45.8 GiB; EBV `run` 1 h 0 min, 10.5 GiB; code `552df863`, 8 cores; stated as examples, not requirements) and `docs/results.md` gains the EM iteration-limit warning (2,510 of 192,901 EBV cell models; effect on counts not measured). Docs tests pass (113). Left: a scaling table over library sizes (cascade `F2`).
- [ ] `CASCADE-01` (2026-12-22, `codex/release-cascade-rows`, user approved the recommended answers to Q1-Q5 and the two confirms; plan in `RELEASE_CASCADE_2026-12-22.md`, docs only, no computed value changes): the ordered release cascade (stages A-G, gates A-G). Decisions: (Q1) the release line is `1.0.0rc1`; rewrite the remaining 3.0 and "stable 3.x" text (`A1`, with `RENAME-1.0-01`); (Q2) core quantification is supported at first release, and `discover`, `translated` and `--anello-align` are labelled experimental until `DISC-CAL-300` closes (D9 still gates stable); (Q3) claim only measured sensitivity and specificity, no superiority claim over comparators; (Q4) ship a small prebuilt demo reference for the quickstart (`E2`); (Q5) external labs (`RC-04`) block the stable tag, not the first pre-release; confirmed as is: `discover_confidence` 0.05, `discover_minimum_hit_groups` 4 (`defaults.py:168-169`) and `emptydrops_seed` 100 (`defaults.py:118`). The `D-DISCOVER` text in row `D-CC-seed` is stale: its literals are now in `DEFAULTS`. Next: `A1`, then `A2` (scope page), then `B1`/`B2` on the candidate SHA. **A1 progress (2026-12-22):** the only current-facing "stable 3.x" left was `MAINTAINER_CHECKLIST.md:38`, now "latest stable 1.x"; other "3.0" hits in public docs are schema versions or history (`docs/release_policy.md:61-62`, `docs/cli_reference.md:811`). `scripts/check_versions.py` passes and `test_docs_consistency`, `test_docs_cli_drift`, `test_release_static` pass (147). Left for the user (from `RENAME-1.0-01`): `DEPRECATION_REMOVAL` is still `"3.1.0"` (`utils.py:27`, `docs/release_policy.md:137`), whether "v3" stays in output text, and the fate of the unpublished 3.0.0b1/3.0.0rc1 changelog sections. **A2/A3 (2026-12-22):** `docs/scope.md` added (toctree, `config/public_ship_scope.json` ship list; not claim-bearing, no new numbers); `docs/optional_analyses.md` marks the discovery arms experimental. `test_docs_consistency`, `test_docs_cli_drift`, `test_docs_sources`, `test_ship_scope*`, `test_release_static` pass (170), data-governance check passes. Not run: the Sphinx build (`docs-check` CI). The page says planted-truth validation is unfinished; reword it when G5 closes. **B1/B2 (2026-12-22):** CI on `main` `251c3fe5`: all 11 jobs success, including integration. Local full suite on `6b9b376e` (src and tests identical to main), env `viralscan_test_full`, 3 foreground chunks: 6662 passed, 6 failed, 9 skipped, 62 deselected. The 6 failures (`test_analysis::TestBundledGtfs` x2, `test_anellovirus_reference::TestPanelLoads::test_documented_panel_counts_match_the_packaged_tables`, `test_gene_programs::TestCatalogueIntegrity::test_every_marker_resolves_in_the_bundled_panel`, `test_virus_grouping::TestRealPanelResolution::test_bundled_panel`, `test_write_gtf_manifest::test_real_data`) need the gitignored GTF corpus: all 393 links in `src/viralscan/data/` are dangling (target `ViralScan-reproducibility/data/references/gtf/data/` is gone; a copy is at `../benchmark_ref_2026-12-21/_panel_cache/data/`). The cause was read from the errors of 5 of the 6 (the anellovirus count test was not individually checked). Not done: relinking (user-owned, uncommitted) and a rerun. Left for the user: relink, then rerun those 6. **B1 closed (2026-12-22, user: relink):** the 393 symlinks in `src/viralscan/data/` now point to `../benchmark_ref_2026-12-21/_panel_cache/data/` (0 dangling; the 11 real files there were left alone; `git status src` clean). The six failing tests and their classes rerun: 32 passed, 1 skipped (`starsolo/.../viral_genome.gtf` is a local build artifact). The full suite was not rerun in full; the other chunks passed before the relink. The cache copy is not the repro corpus: the repro path no longer exists, so corpus-content equality was not checked.
- [x] `E2E-TRRUNDIR-01` (2026-12-21, `codex/translated-rundir`, found by the showcase HHV-6B finish step `MS-tr-hhv6b_full`; no computed value changes): `viralscan discover translated --run-dir <run root>` exited 1 with "<sample dir> is not a completed ViralScan run (run_manifest.json missing)". Cause: `translated` is in `rundir.SAMPLE_VERBS`, so `menu._run_subcommand` rewrites `args.run_dir` to the sample directory (`rundir.use_sample_dir`), and `translated._sample_config` called `discovery.resolve_sample_dir` on it, which needs the manifest at the run root. Fix: `_sample_config` returns the directory unchanged when `rundir.is_sample_dir` holds, else resolves the root as before. `tests/test_translated_rundir.py` (3; two fail without the fix). Real data: HHV-6B `SRR20710641` passes the run-dir stage and starts counting (result in the PR).
- [x] `PANEL-REF-CACHEDIR-01` (2026-12-21, `codex/panel-ref-cachedir`): `scripts/build_bundled_panel_ref.py` passed `cache_dir` by position to `fetch_host_cdna`, which has taken it as keyword-only since #326, so the bundled-panel reference build died after 1 minute (found building the benchmark reference `viral_ref_bench01`, job 26370186). The call now passes `cache_dir=`; `tests/test_bundled_panel_ref_call.py` binds every call in the script to the real signature. Not output-changing.
- [x] `PALMDB-ADAPTER-01` (2026-12-21, `codex/palmdb-adapter-filter`, user: "Also add palmdb filter"; **OUTPUT-CHANGING** for newly built translated indexes; found by the HHV-6B showcase and a read-level check, agent workflow `wf_ea5f5904`): `build translated-index` drops PalmDB members sharing 9 aa with the six-frame translation of a TruSeq, Nextera or 10x adapter, primer or TSO (`translated.TECHNICAL_SEQUENCES`, `ADAPTER_KMER_AA = 9`, `adapter_members`). Evidence for the choice of 9 aa (counts on the 296,561 members; chance expectation = members x 100 aa x adapter k-mers / 20^k): 6 aa 174 vs 87, 7 aa 48 vs 3.7, 8 aa 23 vs 0.15, 9 aa 19 vs 0.01, 12 aa 4. The 19 include `u226460`, `u181379`, `u202260`, `u237705`; the cluster representative `u101227` stays (279 of 281 members kept). Poly-dT/poly-A is not a technical k-mer (poly-F/K occur in genuine proteins). Receipt: `reference/reference.json` `adapter_filter` (k, before, dropped, per-member sources); manifest field `palmdb_adapter_filter`; flag `--palmdb-adapter-filter/--no-palmdb-adapter-filter` (default on). Tests: `tests/test_palmdb_adapter_filter.py` (14); `tests/test_translated.py` unchanged and passing. Real data: `combine_palmdb` on the real PalmDB files drops 19. **Not done:** adapter trimming of reads before the translated count; rebuilding the showcase `translated_idx`; whether other PalmDB members carry shorter or mutated adapter copies (k = 9 exact only). Impactful choices: k = 9 confirmed by the user on 2026-12-21 ("Confirm k9 palmdb"); the technical sequence list (8 entries) confirmed the same day ("Confirm the list"). **Terminal rule** (`PALMDB-ADAPTER-02`, `codex/palmdb-terminus`, user: "yes for the terminus rule" on 2026-12-21): a member is also dropped when a 7-aa technical word lies wholly in its first or last 10 residues (`ADAPTER_TERMINAL_KMER_AA = 7`, `ADAPTER_TERMINAL_WINDOW_AA = 10`, `terminal_adapter_members`). Scan of the 296,561 members (chance from PalmDB composition): 7 aa in the 10-residue ends 21 hits (20 new beyond the 9-aa rule) vs 0.73 expected; 20-residue ends 33 vs 2.6; 7 aa anywhere 48 vs 9.5; 8 aa in the 10-residue ends 3 vs 0.02 (2 new). Real data: `combine_palmdb` now drops 39 (19 + 20 terminal-only), `u226460` dropped, `u101227` kept. **k = 7 and window 10 (my choice from this scan) confirmed by the user on 2026-12-21 ("Confirm 7 and 10").** Receipt adds `terminal_k_aa`, `terminal_window_aa`, `dropped_terminal_only`; one flag still switches the whole filter. Tests: 7 new in `tests/test_palmdb_adapter_filter.py`.

- [~] `RENAME-1.0-01` (2026-12-20, `codex/docs-1.0-reconcile`; found by the 2026-12-20 read-only sweep of this tracker): PRs #326 to #335 renamed the release line from `3.0.0` to `1.0.0rc1` (`src/viralscan/__init__.py`, tag `v1.0.0rc1` = `cc1b893f`), but no row recorded it and the rows below still say `3.0.0`. Read every "3.0", "3.x" and "G3 to G7 gate the stable tag" in this tracker as the 1.0 line until the user restates the gate order. **Open user decisions:** which of G3 to G7, `DISC-CAL-300`, `RC-04` and `DOC-08` block `1.0.0` stable (`PUB-READY-2026-12-12` D1 and `R35-REOPEN-01` disagree on G6); the removal version for deprecated names (`DEPRECATION_REMOVAL` is still `"3.1.0"`, `utils.py:27`); whether "v3" stays in output text (`detection.py:259,2657`, `menu.py:1560`); the fate of the unpublished `3.0.0b1` and `3.0.0rc1` changelog sections. PyPI name and trusted-publisher rows are out of scope for now (user, 2026-12-20).
- [~] `DOCS-RECONCILE-1.0-01` (2026-12-20, `codex/docs-1.0-reconcile`, docs and docstrings only, no computed value changes): (1) support text says 1.0 and 1.x (`SECURITY.md`, `SUPPORT.md`, `docs/release_policy.md`, `docs/installation.md`, `docs/api.md`, `docs/cli_reference.md`, `conda-recipe/README.md`, `CLAUDE.md` Python floor 3.11); (2) vignette numbers now match their saved outputs: cell-calling caption (100.0% called vs 50.0% all barcodes, 3 of 6 barcodes reach the 2-molecule threshold), enrichment (one-sided Fisher, column `pvalue`), multimapping panel b (3 unique molecules kept vs 15 under EM-global), EBV caption `n = 17`, HHV-6B step 1 prints the derived `iciHHV6_possible` flag from `sibling_group` (re-run, not hand-written), `n = 74` was the figure height in mm, the catalogue plotted has 4,437 rows, the unbacked "~1% of humans" ciHHV-6 figure removed; (3) installation: `git clone` before `conda env create`, one `pip install .`; (4) "Zenodo" wording replaced by the GitHub Release `viral-panel-v3.0` (`docs/api.md`, `docs/reference_panel.md`, two code strings), panel page lists 393 GTFs and 110 HPV; (5) dead links to files cut in #327 removed or repointed (`docs/discovery.md`, `docs/plans/*`, `migration.md`, `evidence_unit.md`, `reference_licences.md`, `reference_maintenance.md`); (6) pre-v4 paths gain `intermediate/`; (7) `conda-recipe/meta.yaml` gains the `ViralScan-install-skills` entry point; (8) `docs/api.md` autodoc lists `open_runs`, `list_samples`; (9) `CHANGELOG.md` gains `[Unreleased]` and the #331, #334, #335 entries. **Left open (needs the user):** deprecation version and "v3" labels (see `RENAME-1.0-01`), changelog restructure, `PLAN XXX` tags in public pages, README `pip install ViralScan` and `:latest` wording (depends on the release route), README relative links for the PyPI page.
- [x] `PROG-SYMBOL-01` (2026-12-20, `codex/prog-symbol-resolve`, user: "implement"; found by the showcase panel c: HHV-6B missing; **OUTPUT-CHANGING** for runs whose catalogue markers are named by symbol): `resolve_markers` gains a last-resort symbol form. Catalogue `refseq_gene` is compared with the index gene symbol (`gene_programs.load_gene_symbols`, `t2g.txt` column 3, read from `config.transcripts`) among the requested virus's own genes (Virus Identity `groups()`), accepted only when one gene has it; two genes with one symbol stay unresolved with a reason; no identity table or a missing `t2g.txt` keeps the earlier result. Real data: HHV-6B `SRR20710641` went from 0 to 6 of 347 called cells with marker evidence (2 productive, 4 indeterminate; table `gene_program_summary.tsv`, `table fallback: five numbers`). HHV-6A in that sample still has 0 (not checked why). Tests: `tests/test_gene_programs_symbol.py` (7); `tests/test_gene_programs*.py` 228 passed. Not covered: other viruses whose catalogue names differ from the RefSeq IDs (`check`: `reference_gates` still resolves by ID forms only); `--resume` fingerprint unchanged.

- [x] `SKILL-SHIP-01` (2026-12-19, `codex/acumen-ship-skill-v2`): The benchmarked `viralscan` agent skill (v2: `SKILL.md` + `references/{cli,python-api,run-outputs}.md`) now ships inside the wheel as `src/viralscan/_skills/data/`, with a `ViralScan-install-skills` console script (`viralscan._skills.install:main`) that copies it verbatim into `--agent {claude,codex,agents,claude-science}` or an explicit `--dest`. Because `include-package-data = false`, the Markdown had to be declared explicitly in `[tool.setuptools.package-data]` (`"viralscan._skills"`) plus `MANIFEST.in` for the sdist, and the new members were added to both allowlists in `config/public_ship_scope.json`. `install.py` is a vendored canonical template kept byte-identical to upstream, so it is excluded from `ruff format` (lint still applies) via `[tool.ruff.format] exclude`. Verified by building a wheel and installing it into a fresh non-editable venv: `ViralScan-install-skills --agent codex --dest <scratch>` reproduces the source tree byte-for-byte and `--print-path` resolves inside `site-packages`.
- [x] `PUB-PKG-FINISH-01` (2026-12-19, `codex/pkg-finish-3.0.0b1`, user decisions 2026-12-19 A2–A4): Finalized remaining `3.0.0b1` package deliverables (keeping `DEFAULTS_STATUS = "provisional"` until G5):
  - `D3`: `write_reference_manifest` now summarizes host transcriptome records at archive/source level under `host_transcriptome` (`record_count`, `total_bases`, `sequences_sha256`, `taxonomy`, `source`, `source_licence`, timestamp-invariant in `_reference_content_sha256`) while keeping full per-sequence viral records in `sequences`; `reference_manifest.schema.json` updated.
  - `REF-05`: Finalized `src/viralscan/source_licences.py` (`source_licence`, removing `DRAFT_PREFIX` and marking known sources `status: "reviewed"`, `review_required: false`) and updated `docs/reference_licences.md` + `docs/reference_maintenance.md`.
  - `REF-11` / `D6`: Switched `viralscan data fetch` from unregistered Zenodo DOI `10.5281/zenodo.20112332` to GitHub Releases (`mdmanurung/ViralScan`, tag `viral-panel-v3.0`) with SHA-256 asset verification and legacy `"doi"` cache compatibility.
  - `REL-15` / `OPS-01` / `REL-11`: Finalized author order (Emma Vonk 1st, Mikhael D. Manurung 2nd, LUMC, `m.d.manurung@lumc.nl`), `LICENSE` (`Copyright (c) 2025-2026 Leiden University Medical Centre`), docs URL (`https://mdmanurung.github.io/ViralScan/`), `docs/release_policy.md`, `MAINTAINER_CHECKLIST.md`, `security/reviewed_exceptions.yaml` (all 4 OSV entries `status: reviewed`), and `.grype.yaml`.
- [x] `DOCS-DIATAXIS-01` (2026-12-18, `codex/docs-diataxis-3.0`): Reorganized public documentation into 5 Diátaxis `{toctree}` sections (`Getting Started`, `User Guides`, `Vignettes`, `Technical Reference`, `Project & Governance`), consolidated `happy_path.md` into `quickstart.md`, surfaced the 5 previously orphaned pages, split `output_reference.md` into a hub + 3 stage-specific schema pages (`docs/reference/outputs/{core_tables,evidence_and_qc,optional_arms}.md`), added 4 new modality guides (`docs/guides/{star_confirmation,gene_programmes,translated_search,posthoc_rerun}.md`) and 4 Tier-D `[skip-ci]` herpesvirus case-study vignettes (`docs/vignettes/herpes_*.ipynb`), excluded `install_runs/**`, and updated tests and packaging allowlists (`MANIFEST.in`, `config/public_ship_scope.json`).
- [x] `E2E-K2TMP-01` (2026-12-18, `codex/e2e-fixes-02`, found by `E2E-REAL-WORLD-01` manuscript `k2 inspect` on deep `TMPDIR`): `discovery.py` now runs `kraken2 --version`, `kraken2`, and `k2 inspect` with a short `/tmp/vs_k2_*` `TMPDIR` when `tempfile.gettempdir()` exceeds 60 characters (`_short_k2_tmpdir()`), preventing `k2`'s `multiprocessing.Manager()` `AF_UNIX path too long` failure.
- [x] `E2E-SCAUTOQC-NAN-01` (2026-12-18, `codex/e2e-fixes-02`, found by `P9-run-sweepB`): `scautoqc.add_scautoqc` now sanitizes `NaN`/non-finite QC metrics and filters to variable metrics (`std > 0`) before calling `sctk.generate_qc_clusters`, avoiding `ValueError: Input X contains NaN` in `sc.pp.pca` when two-step called cells have 0 host counts while preserving `NaN` in `adata.obs`.
- [x] `E2E-TRGATE-02` (2026-12-18, `codex/e2e-fixes-02`, user decision 2026-12-18 A2, found by `P6-04b-tr-neg` and `MS-tr-hhv6b_full`): `translated.run_translated` now unions non-zero STARsolo raw host matrix barcodes into `primary_space` for two-step runs and passes the 90% barcode gate when barcode formats match (and are not reverse-complemented), called cells belong to `primary_space`, and `max(called_cells_in_translated, translated_in_called_cells, translated_in_primary_or_host_space) >= 90%`.
- [x] `E2E-EVPLOT-01` (2026-12-18, `codex/e2e-fixes-02`, found by `P4-02c-evplot-2s-cov`): `evidence.coverage_map_figure` now disambiguates multi-virus competitive BAMs from `evidence_manifest.json` when `--target` is omitted and resolves bare accession `--target` names against `CLASS|ACC` BAM references; also restored `-o` in the `docs/cli_reference.md` `rerun hostresponse` table.
- [x] `API-CONSISTENCY-01` (2026-12-17, `codex/api-consistency-01`): unified 8 API/CLI naming inconsistencies pre-3.0 without changing `run_fingerprint` or `RunConfig` keys: (1) `references.fetch_viral_data` parameters `archive_url`/`expected_sha256` -> `url`/`sha256`; (2) `--programme-*` -> `--program-*` on `run` and `rerun programs`; (3) added `-o` to `rerun hostresponse`; (4) removed `--threads` alias on `build star-index`, `build translated-index`, `translated`, `discover run`; (5) `--t2g` (`data fetch-sra`) and `--kb-t2g` (`build star-index`) -> `--transcripts`/`-t`; (6) positional `discovery_dir` -> `--discovery-dir` (`discover collapse`, `discover states`); (7) `--index-dir` -> `--index`/`-i` (`translated`); (8) `--overwrite` -> `--force` (`run`) and aligned `--multimap-*` help strings with the 4 public method names. Removed spellings exit 2 via `REMOVED_OPTIONS`.
- [x] `E2E-TRGATE-01` (2026-12-16, `codex/e2e-translated-gate-01`, user decision 2026-12-16 A2, found by `E2E-REAL-WORLD-01` cases `SP-tr-*`): `translated` previously aborted whenever fewer than 90% of *all called cells* appeared in the viral-hit-only translated matrix (which failed on valid real EBV runs at 26.7%, ceiling 69.7%). The 90% gate now checks the fraction of *translated* barcodes appearing in the primary run's barcode space (plus called cells in primary space, or translated barcodes in called cells when no primary matrix is present), so valid viral-hit-only matrices and zero-hit negatives pass while genuine barcode format or chemistry mismatches still abort.
- [x] `E2E-FETCHREF-01` (2026-12-16, `codex/e2e-remaining-fixes-01`, found by `E2E-REAL-WORLD-01` case `P1-03a`): `references.fetch_reference("NC_...")` iterated a bare string character-by-character, and `fetch_host_cdna` raised a bare `ValueError` for unknown species. `fetch_reference` now wraps a bare `str` as a one-item list, and `_ensembl_species_key` raises `UnknownHostSpeciesError(ViralScanError, ValueError)`.
- [x] `E2E-HANDOFF-01` (2026-12-16, `codex/e2e-remaining-fixes-01`, found by `E2E-REAL-WORLD-01` cases `P2-02a`, `P2-02b`, `P6-04a`): `build star-index -o DIR` and `build translated-index -o DIR` write manifests under `DIR/index/`, while `run --star-hostvirus-index DIR` and `translated --index DIR` rejected `DIR`; `run --auto-evidence` only checked `viral.fa` next to the index and ignored `viral/viral.masked.fa` written by `build ref`. Both index resolvers now accept `DIR` or `DIR/index`, and `default_viral_fasta_for_index` checks `viral.fa`, `viral/viral.masked.fa`, `viral/viral.fa`, and `viral/reference.fasta`.
- [x] `E2E-DISCOVER-KEEPREADS-01` (2026-12-16, `codex/e2e-remaining-fixes-01`, user decision 2026-12-16 A3, found by `P6-03b`): `publish()` already moved `.partial/host_subtraction/` to `<discovery_dir>/host_subtraction/`, but `provenance.json` recorded the pre-publish `.partial/` paths, breaking `discover states --minimap2`. `run_discover` now records the published paths under `<discovery_dir>/host_subtraction/`, and `run_discover_states` falls back to `<discovery_dir>/host_subtraction/` and `<sample_dir>/host_filtered/` for legacy or moved runs.
- [x] `E2E-HRDIFF-UX-01` (2026-12-16, `codex/e2e-remaining-fixes-01`): `rerun hostresponse --diff --enrichment` now writes differential enrichment to `<virus>_differential_enrichment_<db>.csv` (avoiding overwrite of stability `<virus>_enrichment_<db>.csv`) and re-raises `TypeError` instead of logging it as a warning; `Run.enrichment()` raises `FileNotFoundError` when the cell-types CSV does not exist (`P7-04b-missing`); `docs/output_reference.md` documents the `1e-6` infected-cell tolerance and global BH family across `(virus, cell_type)` rows.
- [x] `E2E-FLAGS-01` (2026-12-15, `codex/verify-flags-01`, found by the `--verbose`/`--quiet` and `--competitor-manifest` coverage pass of `E2E-REAL-WORLD-01`; no computed value changes; **output: none**): two exit-code and logging gaps. (1) `evidence run` exited 1 on a missing or conflicting flag (`--competitor-fasta` without `--competitor-manifest` or the reverse, a bad `--blast-tie-delta`, `--viral-fasta` without `--host-fasta`, `--blast`/`--read-start-profile`/`--cell-tags`/`--splice`/`--html` without `--viral-fasta`, `--html` in competitor mode); `docs/cli_reference.md` gives these exit 2. They now exit 2 through `_usage_die`. A manifest that is unreadable or fails validation still exits 1 with one ERROR line. (2) `translated --quiet` and `build translated-index --quiet` let `kb`'s own INFO lines through. `translated._run_kb` captures them under `--quiet` and prints them only if `kb` fails; `bustools text` stderr goes to DEVNULL under `--quiet`. Real data: `translated --quiet` prints 0 lines (was 15 with `kb`, then 2 bustools lines). Tests in `tests/test_evidence_competitors.py`, `tests/test_evidence_subcommand.py`, `tests/test_splice.py`, `tests/test_igv_html.py` and `tests/test_translated.py`. Real data (EBV SRR12682296 1M copy): `evidence run` with only `--competitor-manifest` exits 2 (was 1); `translated --quiet` summaries are byte-identical to the default run.
- [x] `E2E-TRMSG-01` (2026-12-15, `codex/e2e-trmsg-01`, found by `E2E-REAL-WORLD-01` case `SP-tr-counts`; message change only): the `translated` barcode gate said 'barcode formats differ' whenever fewer than 90% of called cells were in the translated matrix, also when `format_differs` was false (the matrix only holds barcodes with a viral-protein hit). The message now says which case it is and gives both counts. The 90% threshold and its denominator are unchanged; whether they should change is the user's open decision.
- [x] `E2E-SRHR-01` (2026-12-14, `codex/e2e-srhr-01`, found by `E2E-REAL-WORLD-01` cases `SR-HR-auto/cell/group`; no computed value changes): every `viralscan run --host-h5ad` failed in its last rule. Snakemake runs the script copy as `__main__`, so after the analysis `hostresponse.py` also ran its command line, argparse exited 2 and `log/hostresponse.done` was removed. Latent since the module was added (the pre-`WORKER-SHAPE-01` file had the same two guards). The CLI guard now also needs no `snakemake` object. Test: `tests/test_snakemake_script_modules.py::test_command_line_block_does_not_run_inside_the_rule` (fails before, passes after).
- [x] `E2E-OUTINSIDE-01` (2026-12-14, `codex/e2e-outinside-01`, found by `E2E-REAL-WORLD-01` cases `P8-safe-collapse` and `P8-safe-evplot`; only previously accepted unsafe paths change): `discover collapse -o` and `evidence plot -o` wrote into a sample's `results/`. Both now call `run_safety.refuse_primary_tree` before any write (exit 1); `evidence plot --cross-call` too, on the written `<prefix>.tsv` and `<prefix>.png` (review: a prefix equal to `posthoc/` wrote beside it). The `discover collapse` default output (inside the discovery directory) is guarded too. The `evidence plot` default (inside the evidence directory) is not checked. Tests in `tests/test_discovery.py` and `tests/test_competitive_plot.py` (3 fail before, pass after). Real data: on a copy of the EBV SRR12682296 `posthoc/` files both commands wrote into `results/` before and exit 1 after; a `posthoc/` output still works.
- [x] `E2E-ENRICHR-01` (2026-12-14, `codex/e2e-enrichr-01`): `rerun hostresponse --enrichment` never wrote a result: `gget.enrichr(..., quiet=True)` raised `TypeError` (the argument is `verbose`), and `_run_enrichment` logged it as a warning. Now `verbose=False`. Floor raised from `gget>=0.27` to `>=0.27.9`, the first release with `background_list` (0.27.0-0.27.8 would fail on it; dropping the background would change the statistics). This is the only gget call; no gseapy call exists. Test: `tests/test_hostresponse_enrichment.py` (fails before, passes after; no network). Open, not changed: (1) a `TypeError` here should be louder than a warning; (2) with `--diff` both enrichments write `<virus>_enrichment_<db>.csv`, so the stable-gene table overwrites the differential one.
- [x] `E2E-WORKERS-01` (2026-12-14, `codex/e2e-workers-01`, review findings on PR #311; no output change): the read filter's pool workers outlived a parent killed by `SIGKILL` or `SIGTERM` and held stdout open. A pool initializer now starts a daemon thread that waits on `multiprocessing.parent_process().sentinel` and calls `os._exit`. New tests cover the killed parent and the `threads:` to `workers=snakemake.threads` wiring.
- [x] `E2E-HRPERMCELL-01` (2026-12-14, `codex/e2e-hrpermcell-01`, found by `E2E-REAL-WORLD-01` case `SP-hr-perm-cell`; only previously refused input changes): `rerun hostresponse --permutations N` without group CV raised a `ValueError` traceback (exit 1). The subcommand now calls `validate_evaluation` before it touches the output folder and exits 2 with the same message; the rule is unchanged (`run` validates it at config time in `runconfig.py`). Not covered: the fold and support bounds (for example `--cv-folds 1`) are still checked inside `run_hostresponse`. Test: `tests/test_hostresponse_subcommand.py::TestEvaluationSettingsValidation` (fails before, passes after). Real data: the failing command on `runs/ebv_full` exits 2, no traceback, no output folder.
- [x] `READFILTER-SPEED-01` (2026-12-14, `codex/speed`, user request: speed up the read filter on up to 16 cores, decompressed outputs identical, no new dependency): the `read_filter` rule declared no threads and classified one pair at a time. It now takes `config["cores"]` threads; forked workers classify and compress 20,000-pair chunks and the parent writes them in input order (multi-member gzip). The classifiers count mismatches only at seeded offsets, with identical results. Paired, alternating, 5 repeats on one 16-core node, 1M EBV pairs, both modes: medians 91 s before; 67 s at 1 worker, 17.4 s at 4, 13.3 s at 6, 9.0 s at 16. `tso-trim` stops gaining at 4 workers (about 3.7 s, the parent's read).
- [x] `E2E-ENRICHFAMILY-01` (2026-12-14, `codex/e2e-enrich-01`, found by `E2E-REAL-WORLD-01` case `P7-04a`, user decision 2026-12-14: detected viruses only; **OUTPUT-CHANGING**): `Run.enrichment()` tested all 13 indexed viruses (52 rows) on the EBV run; the CLI file tests detected ones only (8 rows). After the fix the API table equals the CLI file and `check run` passes after `write=True`.
- [x] `E2E-ENRICHWRITE-01` (2026-12-14, `codex/e2e-enrich-01`, case `P7-04c`, user decision 2026-12-14: write to `posthoc/`; **OUTPUT-CHANGING**): `Run.enrichment(write=True)` added a file to `results/`, so `check run` failed.
- [x] `E2E-REVIEWCAND-01` (2026-12-14, `codex/e2e-reviewcand-01`, found by `E2E-REAL-WORLD-01` case `P4-01c`; CLI usage only, hash-pinned `docs/cli_reference.md` needs a re-pin in the repro): `evidence run --review-candidates` died with `the following arguments are required: --virus`. `--virus` is now optional; `run_evidence` exits 2 with `--virus is required unless --review-candidates is given` for a target run. Tests: `tests/test_evidence.py::TestVirusOptionalForReview` (2 fail before, pass after); CLI-reference parity tests pass after regenerating the doc. Real data: `evidence run --run-dir runs/multi_sample --sample ebv --review-candidates -o <scratch>` exits 0 and writes `evidence_review.tsv`.
- [x] `E2E-VIRUSACC-01` (2026-12-14, `codex/e2e-virusacc-01`, found by `E2E-REAL-WORLD-01` case `P4-01b`; only previously refused input changes): `resolve_viral_target` tried gene IDs, keys, taxids, names and organisms but not the genome accession, although `evidence run --help` and the error text list it. New "genome accession" tier in `_resolve_by_identity` (versioned or bare, case-insensitive). User decision 2026-12-14: an accession selects the whole virus (all segments), as taxid and name do; the tier runs last and strips only a trailing `.N` (review findings). Tests: `tests/test_evidence.py::TestGenomeAccessionSelector` (1 fails before, 1 guard). Real data: the Virus Identity table of `runs/ebv_full` resolves `NC_007605.1` and `NC_007605` to Epstein-Barr virus (96 genes), `NC_009334.1` to type 2 (82 genes), and refuses `NC_999999.1`.
- [x] `E2E-PLOTCOLLIDE-01` (review fixes: the sample is the folder above `posthoc`/`results`/`evidence`, so the `--auto-evidence` layout works; `--cross-call` counts the two samples as two calls; a directory given twice is accepted; 2026-12-14, `codex/e2e-plotcollide-01`, found by `E2E-REAL-WORLD-01` case `P4-02c`; no change for distinct names): `evidence plot -o` wrote each evidence directory to `<output>/<its name>`, so `EBV` of two samples overwrote each other. New `competitive_plot._output_folders` prefixes the sample name when names repeat and refuses names that still match. Tests: `tests/test_competitive_plot.py` (4, fail before, pass after; need samtools on PATH). Real data: `runs/multi_sample/{ebv,ebvB}/posthoc/evidence/Epstein-Barr_virus` now give `ebv_Epstein-Barr_virus/` and `ebvB_Epstein-Barr_virus/`, two different figures (sha256 differ); the ebvB figure shows 10,018 molecules, 9,978 virus_best, 0 host_best (`/tmp/.../plot_out/ebvB_Epstein-Barr_virus/competitive_alignment.png`, inspected).
- [x] `E2E-MOVEDRUN-01` (review fixes: `load_here` moves every saved path below the old output, `kb_r1`/`kb_r2` included, and re-validates nothing, so old and partial runs still load; 2026-12-14, `codex/e2e-movedrun-01`, found by `E2E-REAL-WORLD-01` case `P5-02b`; no change for a run that was not moved): a copied or moved run kept its old absolute `output` in `config.yaml`, so `rerun programs` read `<old path>/kb-python/.../adata_multimap.h5ad`. New `RunConfig.load_here` (anchors `output` to the config's own directory) used by `rerun programs`, `rerun hostresponse`, `evidence run` (both paths), `discover` (2 sites) and `translated`; `RunConfig.load` and `rerun multimap` are unchanged. Test: `tests/test_config_load.py::test_load_here_follows_a_copied_run`; 142 tests in `test_config_load.py` and `test_discovery.py` pass (3 discovery tests patch `RunConfig.load` with a stand-in that has no `output`, so `load_here` returns it unchanged). Real data: `rerun programs --run-dir runs/ebv_1m_MOVED` (a moved 1M-read run whose config names the old path) exits 0; before, it stopped on the old path. Only `rerun programs` was re-run on real data; the other readers share the loader.
- [x] `E2E-GZREF-01` (2026-12-14, `codex/e2e-gzref-01`, found by the end-to-end test `E2E-REAL-WORLD-01` case `P2-03e`; no output change for plain FASTA): `prepare_reference_inputs` read the `--fasta` headers with `Path.read_text()`, so `run --reference --fasta ref.fa.gz` raised `UnicodeDecodeError`. Now reads through `utils.open_maybe_gzip`, and the comma-separated join (`_materialize_reference_input`) decompresses gzip members by content. Test: `tests/test_reference_manifest_contract.py::test_gzipped_input_fasta_prepares_like_the_plain_file` (fails before, passes after). Real-data re-check: `P2-03e` command on the EBV 1M-read slice, see PR. Other E2E findings are tracked as separate `E2E-*` rows.
- [x] `E2E-STATUS-01` (2026-12-14, `codex/e2e-status-01`, found by `E2E-REAL-WORLD-01` case `P8-bad-run-dir`; behaviour change only for invalid input): `viralscan status --run-dir <missing>` exited 0 with `No post-hoc records`. Now exit 2 for a missing path, a file, and a directory with no `run_manifest.json` in it or above it (a sample `config.yaml` directory and any directory inside a run still work, as before). Tests: `tests/test_posthoc_record.py::test_status_*` (2 fail before, pass after; a run with no records still exits 0). `docs/cli_reference.md` is unchanged (no help text change).
- [x] `E2E-HOSTMASK-01` (2026-12-14, `codex/e2e-hostmask-01`, found by `E2E-REAL-WORLD-01` case `P1-06b`; behaviour change only for invalid input): `build translated-index --host-mask` was only checked with `is_file()`, so a `.retrieval.json` receipt was accepted and the index was built without host masking. Now the first non-blank line must start with `>` (gzip is detected by content, a UTF-8 BOM is allowed), else `TranslatedError`; a damaged gzip is a `TranslatedError` too. Tests: `tests/test_cli_mature.py::test_translated_index_refuses_a_host_mask_that_is_not_fasta` (8 cases fail before, pass after; valid plain, gzip, renamed gzip and BOM files are accepted). Real data: the receipt from `refs/kb_ref_20v/host` is refused; the `Homo_sapiens.GRCh38.cdna.all.fa.gz` beside it passes the check.
- [x] `E2E-DEMOARGS-01` (2026-12-14, `codex/e2e-demoargs-01`, found by `E2E-REAL-WORLD-01` case `P0-01d`; only previously refused input changes): `demo` rejected `-o`, `-c`, `--verbose` and `--quiet`.\n- [x] `E2E-PROGIDS-01` (2026-12-14, `codex/e2e-progids-01`, user decision 2026-12-14 "Yes please" to matching `build ref` IDs; **OUTPUT-CHANGING**): on the `build ref` reference of the full EBV run (SRR12682296) `resolve_markers` matched 0 of 17 EBV markers, because the index names genes `<accession>_<STARsolo-form ID>` (`/` written as `_`) and the catalogue holds the bare ID, so layer 2 skipped EBV with a warning. Now the STARsolo-form ID also matches `<accession>_<ID>` when exactly one gene has it (ambiguous across accessions: unresolved, with the accessions named in the reason); exact match first, no padding normalisation, bare unassigned IDs never. Tests: `tests/test_gene_programs.py::TestResolveMarkers` (3 fail before, pass after; 2 guards). Real data: `rerun programs` on `runs/ebv_full` (read only, `-o` scratch) resolves 16 of 17 (EBNA-1.1 is not in the index); EBV calls over 1,413 cells with evidence: latent 640, reactivating 170, mixed 130, productive 64, indeterminate 409 (table only, no figure; before the change the virus was skipped). Not changed: the catalogue, thresholds, states. Rerun class: `rerun programs` only. `docs/output_reference.md` unchanged.
- [x] `E2E-PREFLIGHT-01` (2026-12-14, `codex/e2e-preflight-01`, found by `E2E-REAL-WORLD-01`; only failing input changes): `data fetch-sra` and `check chemistry` refused a mistyped `-i`/`-t`/R2 path only after streaming or piloting. Paths are now checked first. Not changed: `fetch-sra` without `-i` still streams before refusing, because tchem and the pilot decide together.\n- [x] `E2E-PROGIDS-01` (2026-12-14, `codex/e2e-progids-01`, user decision 2026-12-14 "Yes please" to matching `build ref` IDs; **OUTPUT-CHANGING**): on the `build ref` reference of the full EBV run (SRR12682296) `resolve_markers` matched 0 of 17 EBV markers, because the index names genes `<accession>_<STARsolo-form ID>` (`/` written as `_`) and the catalogue holds the bare ID, so layer 2 skipped EBV with a warning. Now the STARsolo-form ID also matches `<accession>_<ID>` when exactly one gene has it (ambiguous across accessions: unresolved, with the accessions named in the reason); exact match first, no padding normalisation, bare unassigned IDs never. Tests: `tests/test_gene_programs.py::TestResolveMarkers` (3 fail before, pass after; 2 guards). Real data: `rerun programs` on `runs/ebv_full` (read only, `-o` scratch) resolves 16 of 17 (EBNA-1.1 is not in the index); EBV calls over 1,413 cells with evidence: latent 640, reactivating 170, mixed 130, productive 64, indeterminate 409 (table only, no figure; before the change the virus was skipped). Not changed: the catalogue, thresholds, states. Rerun class: `rerun programs` only. `docs/output_reference.md` unchanged.
- [x] `E2E-APIKEY-01` (2026-12-14, `codex/e2e-apikey-01`, found by `E2E-REAL-WORLD-01` cases `SM-api-fetchref`, `SM-br-badkey`, `SR-NCBI-badkey`): NCBI echoes a rejected API key in its HTTP 400 body, and the error text repeated it. `redact_key` now runs before truncation in the efetch and `sra` E-utilities errors, and a filter redacts `api_key=` in urllib3 DEBUG URLs. The run manifest and `config.yaml` never held the key. Checked with a fake key and fake HTTP only.
- [x] `E2E-OPENRUN-01` (2026-12-14, `codex/e2e-openrun-01`, found by `E2E-REAL-WORLD-01` cases `P7-02c/d/e`): `open_run('.')` inside a sample folder and `open_run(sample_dir, sample=name)` were refused, and failures raised a plain `ValueError` naming `--sample`. New `RunOpenError(ViralScanError, ValueError)`.
- [x] `E2E-DATAFETCH-01` (2026-12-14, `codex/e2e-datafetch-01`, found by `E2E-REAL-WORLD-01` cases `P1-01d/e`): `fetch_viral_data` returns `<root>/data`, but `cache_valid` and `ensure_viral_data` took only `<root>`. Both are accepted now.
- [x] `E2E-DOCS-01` (2026-12-14, `codex/e2e-docs-01`, found by `E2E-REAL-WORLD-01` phase 8): the CLI reference, migration guide and changelog said removed command names and option spellings still worked until 3.1. The names in `REMOVED_COMMANDS` exit 2 and name the replacement. The old flat `discover` and `evidence` forms exit 2 with a usage error and name no replacement (they are group names now). Removed option spellings exit 2, with no alias. The `cli_reference.md` headings are hand-edited because the generator does not write them. The command check runs after the removed-option loop, so `rerun-programs --programme-min-umi` still names the replacement option (`tests/test_cli_unify.py`).
- [x] `E2E-PROGIDS-01` (2026-12-14, `codex/e2e-progids-01`, user decision 2026-12-14 "Yes please" to matching `build ref` IDs; **OUTPUT-CHANGING**): on the `build ref` reference of the full EBV run (SRR12682296) `resolve_markers` matched 0 of 17 EBV markers, because the index names genes `<accession>_<STARsolo-form ID>` (`/` written as `_`) and the catalogue holds the bare ID, so layer 2 skipped EBV with a warning. Now the STARsolo-form ID also matches `<accession>_<ID>` when exactly one gene has it (ambiguous across accessions: unresolved, with the accessions named in the reason); exact match first, no padding normalisation, bare unassigned IDs never. Tests: `tests/test_gene_programs.py::TestResolveMarkers` (3 fail before, pass after; 2 guards). Real data: `rerun programs` on `runs/ebv_full` (read only, `-o` scratch) resolves 16 of 17 (EBNA-1.1 is not in the index); EBV calls over 1,413 cells with evidence: latent 640, reactivating 170, mixed 130, productive 64, indeterminate 409 (table only, no figure; before the change the virus was skipped). Not changed: the catalogue, thresholds, states. Rerun class: `rerun programs` only. `docs/output_reference.md` unchanged.
- [x] `E2E-STATESPARTIAL-01` (2026-12-14, `codex/e2e-statespartial-01`, found by `E2E-REAL-WORLD-01`; message change only): `discover states --minimap2` on a published discovery failed late, because it re-reads the host-subtracted pair that publishing deletes. It now stops before any route and names the missing file and the fix. Checked on the full EBV run. Open design question for the user: keep those reads (disk) or rebuild them (time) so route (ii) can run.
- [x] `API-SIMPLIFY-01` (2026-12-12, `codex/api-cli-simplify-3.0`, user-approved pre-3.0 full cleanup; no scientific threshold or counting-contract change): consolidated the stable Python API onto two namespaces — `viralscan` (`open_run`, `Run` with new `.enrichment()` and `.extract_reads()`, `ViralScanError`, lazy `references`, `__version__`) and `viralscan.references` (`build_combined_reference`, `fetch_host_cdna`, `fetch_reference`, `fetch_viral_data`, `ensure_viral_data`, `cache_valid`) — demoting internal worker/helper modules out of `__all__` and `docs/api.md`; made optional Python API parameters keyword-only (`*`) and widened `virus_accessions` to `Iterable[str]`. Simplified the CLI to 4 standalone commands (`run`, `translated`, `status`, `demo`) + 7 groups (`data {fetch,fetch-sra}`, `evidence {run,plot}`, `build {ref,star-index,translated-index}`, `discover {run,collapse,states}`, `rerun {multimap,programs,hostresponse}`, `check {chemistry,run,env,whitelist}`, `dev {host-loss}`), removing all 13 deprecated flat command aliases and the 6 `DEPRECATED_OPTIONS` flag aliases (now `REMOVED_OPTIONS`), unifying `build star-index`/`build translated-index` onto `--output`/`-o`, requiring `-x`/`--technology` on `check whitelist`, and standardizing utility/build `--cores` defaults to 4. Updated `config/public_ship_scope.json`, `docs/api.md`, `docs/cli_reference.md`, `docs/migration.md`, `docs/output_reference.md`, `docs/read_level_evidence.md`, `docs/results.md`, vignette `qc_and_read_evidence.ipynb`, and tests.
- [x] `BUILDREF-SPEED-01` (2026-12-12, `codex/buildref-kmer-vectorize`, found by `FIRSTRUN-KB`; no output or default change): the `FIRSTRUN-KB` full-host `build-ref` spent ~6 h 33 m inside `write_reference_manifest` over 465,769 human Ensembl 116 transcripts (1.28 Gb). Root cause: `scripts/build_reference.py::low_complexity_kmer_counts` scanned every 31-mer window in pure Python, and `kmer_sharing.py::canonical_kmers` used a `k`-step loop plus `np.unique` on every host transcript even when no k-mer overlapped the viral union. Fix: vectorized `low_complexity_kmer_counts` with NumPy prefix-sum sliding windows (same exact category priority and thresholds, 0 mismatches against the scalar oracle across 593 real records and randomized/edge tests; 397.5x faster on 593 records, full 466,162-record 1.28 Gb FASTA in 38.90 s), replaced `canonical_kmers`'s `O(k)` loop with `O(log k)` doubling (`_canonical_kmers_raw`), and deferred `np.unique` in `near_duplicate_pairs` to host records that pass `_shares_any` (full 466,162-record host scan in 338.10 s, 1 host hit). Tests: `tests/test_build_reference.py::TestLowComplexityKmers::test_vectorized_counts_match_scalar_oracle`, `tests/test_panel_kmer_sharing.py::test_doubling_canonical_kmers_matches_bit_reference` (148 passed; `ruff` and `mypy` clean).
- [~] `PUB-READY-2026-12-12` (2026-12-12, user-approved 10-point decision record for full `v3.0.0` stable readiness):
  - **D1 (Target scope):** Full `v3.0.0` stable readiness in one pass (including `G3`–`G7`, `DEF-FREEZE-01`, discovery calibration, and manuscript gates).
  - **D2 (`MANIFEST.in` / sdist / CI):** Ship full public docs (`docs/{evidence_unit,happy_path,limitations,migration,read_level_evidence,reference_licences,reference_maintenance,release_policy}.md`, `SECURITY.md`, `SUPPORT.md`) + missing TSVs (`gene_program_vetoes.tsv`, `virus_taxonomy.tsv`) in `MANIFEST.in` and `config/public_ship_scope.json`; add sdist/wheel build + `check_ship_scope.py` + `check_dist_size.py` to `.github/workflows/ci.yml`; add `.grype.yaml` to `image-audit.yml` PR paths.
  - **D3 (`build ref` scalability):** Summarize host transcriptome at archive/source level in `reference_manifest.json` (keep full per-sequence viral records) and skip host-vs-host Python k-mer scanning (eliminates 640 MB manifest and ~6.7 h Python pre-`kb-ref` overhead seen in `firstrun_kb_2026-12-03`).
  - **D4 (Core pipeline & CLI fixes):** Fix both Tier 1 (crash/correctness) and Tier 2 (robustness/API-currency/UX) bugs across 4 stacked subsystem branches/PRs (`codex/pub-packaging-ci-py311`, `codex/pub-buildref-data-fetch`, `codex/pub-cli-api-schemas`, `codex/pub-core-pipeline-fixes`).
  - **D5 (Self-contained install & extras):** Package `prepare_viral_proteins` and `build_bundled_panel_ref` under `viralscan build`; add `pybigwig` to `environment*.yml`/`pixi.toml` + `[coverage]` pip extra + `check env --profile coverage` check; guard/document `--scautoqc` as Python `3.11` only (`<3.12`); sync `docs/api.md` + `__all__`.
  - **D6 (`REF-11` panel hosting):** Replace unregistered Zenodo DOI (`10.5281/zenodo.20112332`) with a GitHub Release asset fetched and SHA-256-verified by `viralscan data fetch`; align docs and `building_a_reference.ipynb`.
  - **D7 (Python `>=3.11` & `REL-11`):** Drop EOL Python 3.10 (`requires-python = ">=3.11"` across `pyproject.toml`, `__main__.py`, `ci.yml`, `conda-recipe/meta.yaml`, docs), refresh `uv.lock` (clearing 3.10-only advisories), rebuild `environment.explicit.txt` to clear `setuptools`/`tornado`, and sign remaining `.grype.yaml` exceptions.
  - **D8 (`REL-15` / `OPS-01` / `REF-05`):** Owner supplies final authors/copyright/contacts/SLAs + GitHub Pages URL (`https://mdmanurung.github.io/ViralScan/`) for all 8 metadata files; finalize NCBI/Ensembl source licences in `source_licences.py` (removing `"DRAFT"` stamps) and exclude unlicenced `clareaulab` anellovirus from the redistributed panel.
  - **D9 (Schemas, discovery calibration & conda recipe):** Tighten non-G3 schemas (`positive_control_report`, `artifact_inventory` validation, emitted manifest fields; leave `validation_protocol.schema.json`/`workflow_comparison.md` for G3 PRs #195/#275); fix `conda-recipe/meta.yaml` & drop Anaconda `defaults` channel from `environment.yml`; keep `DEFAULTS_STATUS = "provisional"` until `G5`; **require full calibration of `discover` / `translated` / `--anello-align` as an explicit `3.0.0` gate alongside `G5`**.
  - **D10 (Execution):** Work in fresh `codex/` worktrees off `origin/main` (`552df863`), leaving shared checkout untouched.
- [x] `PUB-PR1-PACKAGING-01` (2026-12-12, `codex/pub-packaging-ci-py311`): Closes D2, D7 (`pyproject.toml`, `__main__.py`, `ci.yml`, `uv.lock`, docs/tests for `>=3.11`), `conda-recipe/meta.yaml`, `environment*.yml` (drop `defaults`, align `scanpy>=1.10`, `seaborn`, `pyfiglet`, `pybigwig`), `pixi.toml`, `.pre-commit-config.yaml`, `.readthedocs.yaml`, `image-audit.yml`, and `README.md` policy status.
- [ ] `DISC-CAL-300` (2026-12-12, user decision D9): Calibrate `discover` (Kraken2), `translated` (kallisto `--aa` / PalmDB), and `--anello-align` thresholds on ground-truth / held-out panels before `3.0.0` stable tag (explicit `3.0.0` gate alongside `G5`).
- [x] `OWNER-PACKETS-01` (2026-12-02, `codex/owner-packets`; docs only, no code, nothing signed, tagged or published; user directive 2026-12-01): `docs/plans/2026-12-02-owner-packets.md` gives the owner copy-paste packets with precondition, commands, expected output and undo. A: G3 sign-off (holdout-registry check, the three values, merge order repro #35, #41, #42, #45 then package #195, #275, `PACKAGE_BASE_SHA` move, re-pin, `check_g3_diff.py`, signing commit; digests re-read from repro `04ad7650`, refreshed by `OWNER-PACKETS-02`). B: the `v3.0.0b1` tag (REL-15, RC-02, TestPyPI publisher, REL-11 sign-off of 7 entries and the Python 3.10 decision, conda lock rebuild, image audit dispatch, delete `v3.0.0rc1`, tag, GHCR, MAIN-PROTECT). C: REF-11, REF-05, STB-02, RC-04, OPS-01/02 as a decision (7/90 days/6 months are not recorded as accepted; only the 7 days is in `SECURITY.md`), and a guarded loop for 155 package and 34 repro merged branches. Roadmap and owner-steps pages carry a status note for #276 to #284 merged. Found: no protocol field holds the holdout-salt hash; repro `PFR-20` had one `work-tree` entry (`codex/cmp-simpleaf`, no PR; moved to location repo by `DEV-050`).
- [x] `OWNER-PACKETS-02` (2026-12-02, `codex/owner-packets-digests`; docs only, nothing signed, tagged or published): `docs/plans/2026-12-02-owner-packets.md` quoted G3 digests from repro `04ad7650`. Re-read from repro `origin/codex/dev-infected-min2` tip `9dc54a51c7485f9b4d4d2be81cd9c6c4504e1f62` (all four match the expected values): `pre_freeze_runs.inventory_sha256` `541134ab0f12947795cbf2f1017eef449824a3dbc8fe5951e5db5aeabb43537e` (was `281768b6`), `frozen_inputs.contract_sha256` `af8b77a6aff9608496d7a12587d89f1594d399ed600b578a3005347e22201e7c` (was `4bd4fe21`), last `record_sha256` (`DEV-051`) `da7a003cd5ee5042808e90a91dc766bdcfa1c1fc46f6fcbe9b79a6bdb8ab406f`; protocol line numbers refreshed. Packet A now lists `DEV-050`/`DEV-051` and `PFR-21` to `PFR-23`, the `PFR-20` evidence as location repo, and the new open owner items: seed `20261104` (`PFR-21`), the `GSE351695` registry check for `PFR-22`, and the `PFR-23` confirms. Seed `20261104` was not in the page before; added.
- [x] `OWNER-PACKETS-03` (2026-12-02, `codex/owner-packets-tip`; docs only, nothing signed, tagged or published): `docs/plans/2026-12-02-owner-packets.md` quoted repro #45 tip `9dc54a51`. Test-only commits (`protocol_version` 0.3.0 pins, `DEV-034` item 5) were merged down the chain, so the live tips are #35 `79c16517`, #41 `c337816a`, #42 `8b87efab`, #45 `e20ac30e` (read with `git ls-remote`). The page now names those tips and tells the owner to re-read the #45 tip with `git ls-remote origin refs/heads/codex/dev-infected-min2` before signing. Digests unchanged and re-verified on `e20ac30e`: `inventory_sha256` `541134ab`, `contract_sha256` `af8b77a6`, `DEV-051` `record_sha256` `da7a003c`, schema `7332788c`. Packet A0 gains a subsection on the six chain-CI failures that stay until `PACKAGE_BASE_SHA` moves (inventory and claim registry pin the `7332788c` schema against the pinned `f9d00c00`; round-14 and the two schema-copy tests; `test_page_is_current` stale at the pin and at package `main`, fixed by #195's regenerated page, so #195 must be in the pin) and notes that `test_generate_truth_panel_real` (x2) and `test_v3_scorer_m04` are fixed. Each reason was reproduced in scratch clones of repro `e20ac30e` against the pin, package `main`, #195 and #275.
- [x] `CI-SOLVER-01` (2026-12-02, `codex/ci-integration-solver`): the integration job's env solve hung about 50 min, then micromamba aborted with `solver_addrule: Assertion '!p2 && d > 0' failed` (PR #195 run 46865847518, job 143406919226; PR #283 run 46851638433 hung too). setup-micromamba v1.11.0 defaults to micromamba 1.5.10-0, which bundles libsolv build 1720789969157; mamba issues #3290, #3766 and #3819 report the same assertion, closed as not reproducible and data-dependent (it depends on which package builds the channels hold that day). Fix: pin `micromamba-version: '2.10.0-0'` on the four jobs that solve unpinned specs (`integration` and `environment-file` in ci.yml, `coverage-env.yml`, `notebooks-heavy.yml`), plus a 20 min step timeout and a 60 min job timeout on integration. The locked-env jobs read explicit files and do not solve, so they stay on the default. A local dry-run of the integration specs solved in 2 min with 2.10.0. The first PR run solved to pygenometracks 3.3 (main had 3.9) and one coverage-map test failed in `BedTrack.process_bed`, so the integration spec also pins `pygenometracks=3.9`.
- [x] `CI-SOLVER-02` (2026-12-21, `codex/ci-split-tools-env`): the integration job's unpinned env solve hung at the 20 min step limit on every attempt (PRs #338 and #339, four runs; it passed on main 2026-12-20 22:32), so the required `Integration tests` check could not pass. A local reproduction with micromamba 2.10.0 hung the same way (12 min, 10 min CPU). Each half solves alone: the python tools plus libraries in about 3.5 min, the native tools (kallisto, bustools, minimap2, samtools, blast, kraken2, star, cd-hit, bedops) in about 2 min (one of them pulls python 3.15, which clashes with the `python=3.11` pin). Fix: the native tools move to a second env `viralscan-tools`, put on PATH behind the python env as `viralscan-r` is. Closed after PR #340's integration job passed: 6614 passed and 26 skipped in the tool-gated step, no skip tied to a tool on PATH (gitignored data, `sctk`, tchem only).
- [x] `STAR-CDS-EXON-01` (2026-12-01, `codex/star-index-cds-exons`, user-approved bug fix): `viralscan build star-index` built STAR genes from the viral GTF as given, and STAR reads `exon` lines only. In the cat42d `viral_panel.gtf` 2,461 of 6,115 genes (CDS-only; 164 of 2,343 accessions have CDS without exon) had none, EBV-1 had 16 of 96, so `star_*` columns undercounted (EBV-2 80 % of EBV molecules on SRR12682296, kb 4 %). Fix: `star_hostvirus.prepare_viral_gtf` adds one `exon` over the `gene` row per such gene (id `<gene_id>`, `-cN` for repeat copies), which is the transcript `kb ref` indexes; the host GTF is untouched. Result on the panel: STAR viral gene set 6,114 = kb `panel.t2g` 6,114, zero differences (one gene without a `gene` row is dropped by both). Manifest schema is now `/2` with `viral_gtf_prep` (`viral_exons_synthesized`, `viral_genes_cds_only`, `viral_genes_skipped_no_gene_row`); `/1` indexes are refused and must be rebuilt. New `--kb-t2g` (fail on a gene-set difference) and `--prepare-only`; `python -m viralscan.star_hostvirus prepare-gtf --viral-gtf IN --out OUT` writes the fixed viral GTF alone. Labels only (`STAR-GATE-01`). The repro must rebuild its STAR indexes.
- [ ] `SIMPLEAF-BACKEND-01` (2026-11-26, user: "Scope simpleaf"; post-3.0, kb stays the default): scope for a `--quantifier simpleaf`
  backend in `docs/plans/2026-11-26-simpleaf-backend-scope.md` (4 mappers, synthesis, critic, 3 adversarial reviewers). Recommendation after
  review: do not build yet. Run PR 0 (repro spike, no package change: alevin-fry molecule dump vs ViralScan molecules on EBV/HHV-6B/KSHV,
  env co-solve, stage timing, host S vs S+U+A); default outcome design C (side-by-side compare-quantifier check); design A (simpleaf maps,
  ViralScan allocates) only if the build gate in section 1 passes. Every option in section 6 is the user's; none is decided.
  Motivation: repro `CMP-SIMPLEAF-01`; the EBV-1/EBV-2 split is addressed separately by `EM-CELL-AF-01`.
Live tracker = open rows (`[ ]`, `[~]`, `[!]`) with their section headers, the shared contract sections
(How to use, Critical path, Gate dashboard, External inputs, Stop rules) and `CAT-31`. Every done row and the
dated "Next action" log up to 42b59f8 are frozen in the reproducibility repo:
[`provenance/PLAN_archive_2026-10.md`](https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/provenance/PLAN_archive_2026-10.md) (REPO-SPLIT-01 batch 4e, D63/D67/D68).

- [x] `FETCH-SRA-01` (2026-12-01, `codex/fetch-sra`, user-approved decisions Q1-Q7): `viralscan fetch-sra <accession>` in `src/viralscan/sra.py`.
  Q1 package command. Q2 subset = first 1,000,000 spots (`strand.PILOT_READS`). Q3 parameters = the existing advice (`chemistry.detect`, tchem, strand pilot,
  `kbparams.recommend_kb_parameters`); any status but `accepted` refuses (exit 1) and the refusal is written to `fetch_manifest.json`. Q4 no truncation fallback: a failed run
  removes every FASTQ of the fetch and exits 1. Q5 `--max-sra-gb N`, default no cap. Q6 ENA FASTQ over HTTPS with md5 first, else `prefetch` + `vdb-validate` +
  `fasterq-dump --split-files --include-technical --temp`; 3 retries with backoff. Q7 GEM-X 5' and Multiome refused (no kb on-list). Provenance: sha256 of the DECOMPRESSED FASTQ.
  Choices made in code: an ENA download that fails after the retries also tries the SRA Toolkit (a full re-download, never a truncated file); equal read lengths fall back to
  file order and the manifest records the basis; one subset per experiment; runs are not merged (one `run` sample per run, lane order in `experiments`); no scRecounter
  code is copied (role rule and tool sequence only), so no vendor entry. Schema `schemas/v3/fetch_manifest.schema.json`; ship scope, CLI reference and CHANGELOG updated.
  Real-data checks passed 2026-12-02: EBV SRR12682296 -> 10xv2 forward, HHV-6B SRR20710641 -> 10xv2 reverse; manifests in ViralScan-reproducibility `data/runs/round_2026-12-02_fetch_sra/`.
  Review fixes applied (PR #276): tool failures (`prefetch`, `vdb-validate`, `fasterq-dump`, `fastq-dump`) and OSError become `SraError` so the ENA -> SRA fallback and the one-ERROR-line exit 1 work; `--force` sets earlier FASTQs aside (`.fetch_previous`) and puts them back on failure, and a refusal under `--force` writes `fetch_manifest.refused.json` instead of overwriting a finished manifest; every run is checked against its experiment's roles (file keys, then roles re-derived from its own mean read lengths) and refused on a mismatch; `run_command` prints one quoted `viralscan run` line per experiment; an esearch count above the ids returned is refused; run and experiment ids from ENA/runinfo must match `[SED]RR\d+` / `[SED]RX\d+`. Limit kept (no resume): a failed multi-run fetch removes the files of every run it finished in that attempt (Q4), and a rerun downloads all runs again.
  Not run: a full-library download; the SRA Toolkit route is covered by mocked tests only.
- [x] `RELEASE-ROADMAP-01` (2026-12-01, `codex/release-roadmap`; docs only, no code, no output change; user directive 2026-12-01: decide from evidence, prepare owner steps, never sign gates, tag or publish): `docs/plans/2026-12-01-release-roadmap.md` lists every blocker to the `v3.0.0b1` tag, the `3.0.0` tag and publication as (a) agent-doable now, (b) agent-doable after a dependency, (c) user-only, refreshed against `origin/main` `6b6ede32`. `docs/plans/2026-12-01-owner-steps.md` pre-fills the owner text: candidate authors (REL-15), exception sign-off text for 8 OSV and 9 grype entries (REL-11), the image-audit dispatch command, the `pypi` environment and Trusted Publisher steps (RC-02) and the b1 tag commands. Findings: all eight OSV entries have a fixed version today and the `uv.lock` tornado entry is stale (the lock pins 6.6); `main` has no branch protection; no `pypi` environment exists. The hybrid default `host-conservative-em-cell-af` is covered by the global `run_safety.DEFAULTS_STATUS = "provisional"`; CHANGELOG, `docs/migration.md`, `limitations.md`, `v3_counting_contract.md`, `output_reference.md` and `results.md` now say it stays provisional until G5 and the `D-MM` approval (two of them still said "3.0.0.devN" and "final from the release candidate"). Nothing was tagged, signed or published.
- [x] `EMAF-SMALL-01` (2026-12-01, `codex/emaf-small-cell`; explore, user-approved 2026-12-01; opt-in, default unchanged, no output change, run fingerprint unchanged when unset): `--multimap-af-small-thresh N` (`run`, `rerun multimap`; RunConfig `multimap_af_small_thresh`, config.yaml, manifest only when set) mirrors alevin-fry `quant --small-thresh` (`src/quant.rs` `c.reads.len() < tiny_cell_thresh`, default 100, fast path winner-take-all; commit 36a7ec3 and v0.19.0). `em_cell_af_abundances(..., small_thresh=)` returns zeros for a cell under N molecules and the caller splits its ambiguous molecules equally (ViralScan conserves molecules; alevin-fry drops ties). The compared simpleaf arm (repro `scripts/cmp_simpleaf/quant.sh`) passed no `--small-thresh`, so alevin-fry's default 100 was active there. Honoured by the hybrid `host-conservative-em-cell-af` through `build_multimap_layers(af_small_thresh=)`. `tests/test_em_cell_af.py`. Review fixes: 0 is treated as unset in the fingerprint and rerun restamp; `rerun multimap` records N in the manifest; a warning fires for methods outside `AF_SMALL_THRESH_METHODS`. Rebased on PR #273 (2026-12-01): `AF_SMALL_THRESH_METHODS` now holds the hybrid default too; for it the molecule count is unique plus the fitted (virus-virus, host-host) classes, host-virus molecules are not counted, and a small cell's host-virus class still gives viral genes zero. **Measurement still open:** yardstick is the EBV-2 share on SRR12682296 (em-cell-af 4.1 % vs simpleaf `parsimony-em` 2.6 %), then planted truth at G5; knee cells rarely sit under 100 reads, so the effect may be small.

- [x] `EMAF-PARSIMONY-01` (2026-12-01, `codex/emaf-parsimony`, explore, user-approved; lever 2 of the EBV-2 gap on SRR12682296: `em-cell-af` 4.1 % of EBV molecules vs simpleaf `parsimony-em` 2.6 %): opt-in `--multimap-af-resolution {cb-umi,parsimony}` (`run` and `rerun multimap`; unset = `cb-umi`, outputs, `config.yaml` and the run fingerprint unchanged; `em-cell-af` and, since the 2026-12-01 rebase on PR #273, the hybrid `host-conservative-em-cell-af` via `AF_RESOLUTION_METHODS`). `viralscan/umi_parsimony.py` ports alevin-fry v0.19.0 `pugutils.rs` on sorted BUS text (transcript-level nodes with summed read counts, Hamming-0/1 edges, 2x direction rule, weakly connected components, greedy largest monochromatic arborescence, cr-like fallback above 1000 vertices); it feeds the existing per-cell EM through the molecule iterator, `em_cell_af_abundances` untouched. Design note with file:line citations: `docs/plans/2026-12-01-emaf-parsimony.md`. Deviations: ties in sorted vertex order (alevin-fry's depend on a hash), no tiny-cell path, unique layer and audit change too. Tests `tests/test_umi_parsimony.py`. Yardstick still open and repro-side: EBV-2 share on SRR12682296 vs simpleaf 2.6 %, then planted truth at G5. Cost: about 20 us per BUS record (13x `cb-umi`) in a synthetic 12-mer benchmark.
- [x] `DOCS-DRIFT-02` (2026-11-30, `codex/docs-drift-02`; package audit of 2026-11-30, plan `~/.claude/plans/thorouhgly-review-this-package-shiny-waterfall-of-28b4a71e-069f-4ba7-8b40-1bd8a3f9835a.md`; user decision 2026-11-30: `--kb-params auto` keeps its rule, docs only): README, `docs/quickstart.md`, `docs/happy_path.md` and `docs/installation.md` now say `--kb-params auto` accepts a value only when two signals agree and always stops without tchem (`kbparams._technology` returns `review`, `menu._kb_params_require` refuses it); `installation.md` says tchem v0.1.0 was tested, not validated. Fixed drift: `docs/output_reference.md` anello-align "(the default)" (the default is off, `defaults.py`), the `scripts/super_expressors.py` reference (in the repro since REPO-SPLIT-01), and the hand-written `docs/cli_reference.md` `-x` default `10xv3` (it is detected from the reads). Tracker: closed `DOCS-PAGES-01`, `DOC-07`, `CAT-21`, `KBPARAMS-01` with evidence; `REL-06` unblocked; Critical path row 10 names b1. Hash-pinned in the repro (re-pin): `README.md`, `docs/cli_reference.md`, `docs/output_reference.md`. Rescope candidates for the user (not moved here): `MECH-F`, `PANEL-01`, `CAT-25`, `CAT-26` (3.1 or superseded by the cat42d freeze); `TIER-02` driver, `VAL-01..09`, `CAT-12/20/22/23/24` (repro work by the 2026-11-02 rule); `W3-11`/`SW-09` (consolidated by `CMDGROUP-01`, `WORKER-SHAPE-01`).
- [x] `LANE1-FIXUP-01` (2026-11-30, `codex/lane1-fixup`; from a 19-agent adversarial review of the four lane-1 units, one confirmed defect, one minor, one critic gap): (1) README, quickstart and happy_path said `--kb-params auto` stops with exit code 2; `_kb_params_require` calls `_die` with the default code 1, and the strand is refused after the output directory exists, so 1 is right by the `docs/cli_reference.md` exit-code table. Docs now say 1. (2) `fmtnum` printed `nan` for a NaN; it prints `NA`. (3) Every other row or stat number in `report.html.j2` (rates, multimap evidence, enrichment OR/p/padj, capture) now goes through `fmtnum`, so a `"NA"` string in any of them prints `NA` instead of stopping the report; numbers render as before. A test pins that only the two integer-checked headline percentages keep a raw format. Tests: unit suite 1609 + 3320 + 1193 passed. Hash-pinned in the repro (re-pin): `README.md`.
- [x] `KBPARAMS-02` (2026-11-30, `codex/kbparams-02`, package audit): **resume fix.** `recorded_strand_inference` reused the recorded pilot only when `options.strand == "auto"`; `--kb-params auto` leaves `--strand` unset, so `--resume` re-ran the pilot and tchem and could choose another strand, which neither the fingerprint nor the record pinned. It now also reuses the record when `kb_params` is `auto` and `--strand` is unset. New `menu._kb_params_strand` writes `KbRecommendation.as_block()` to `run_manifest.json` under `kb_params` (per sample, outside the fingerprint) before `_kb_params_require` can stop the run, and reuses the run's `chemistry_detection` block through `_advice_kwargs` (shared with `_strand_advice`), so the per-sample step no longer re-reads the reads or re-runs tchem. The `run_safety.py` comment now says the strand is pinned by the recorded pilot, not hashed. Left as is: the resolved strand stays out of the fingerprint (hashing it would refuse `--resume` on every existing `--kb-params auto` run; a CONTRACT-FP-01 change for the user); `_kb_params_technology` still runs the detector and tchem once before `_resolve_chemistry` (by design, it fills `-x`); the pilot record written before a refusal is provenance. Tests: 5 new in `tests/test_kbparams.py` (2 resume cases and the record test fail on main). No real `--kb-params auto` run here: tchem is not installed in `viralscan_test_full` (`FIRSTRUN-KB`).
- [x] `CI-TOOLS-01` (closed 2026-11-30 after PR #270's CI: integration 129 passed and 0 skipped, against 107 passed and 22 skipped on main; the new tool-gated unit step 6114 passed and 24 skipped, every skip gitignored local data, `sctk` (covered by the unit job) or the real-tchem test; DEF-08 job 37 passed with its dry-runs; R env reports DropletUtils 1.30.0) (2026-11-30, `codex/ci-tools-01`, package audit): the integration job's micromamba env now has `kallisto`, `bustools` and `cd-hit`, unpinned like the rest of that env (the `environment.yml` pins kallisto 0.52.0 and bustools 0.45.1 did not solve next to python 3.11, matplotlib and pygenometracks). `r-base=4.5.3` and `bioconductor-dropletutils=1.30.0` go in a separate env (`viralscan-r`) with only `R` and `Rscript` linked onto PATH, because they did not solve next to the unpinned tools, pinned or not (two CI runs, 2026-11-30). It runs a second step, `pytest tests/ -q -rs`, so the unit tests gated on samtools, minimap2, STAR, R or `ngs_tools` run there. Before this, 22 integration tests skipped in CI (full profile: `Rscript`, `cd-hit-est`; discovery: `bustools`). The DEF-08 Snakemake 9 job runs `tests/test_snakefile_dag.py -m "not network"`, so its integration-marked dry-run tests run (addopts deselected them). New `TestRerunMultimapEmCellAf` in `tests/test_rerun_multimap.py`: the parser accepts the hidden `em-cell-af`, and the three EM methods take the full rerun path and write the method to the copy's `config.yaml`. `[~]` until the first CI run of this branch shows the new tests ran: read the `-rs` skip list and close or fix what still skips. Not covered: `network`/`research` markers and the real-tchem test (need network or a tchem binary).
- [~] `FIRSTRUN-KB` (2026-11-30, from the unified plan row 61; updated 2026-12-12, `codex/firstrun-kb-record`, code `552df863`, dir `/exports/archive/hg-funcgenom-research/mdmanurung/firstrun_kb_2026-12-03`): re-time a full-host 372-accession `build-ref` after `KMER-SCREEN-SPEED-01` and finish one end-to-end `run --kb-params auto` on real data.
  - `build-ref` (Slurm job `26204891`, 2026-12-03..04, 8 cores, human Ensembl 116 + 393 local-GTF accessions because no 372 list exists and `REF-11` blocks `data fetch`; NCBI email unset): exit 0, wall **9:50:22** (35,622.75 s user, 108.12 s sys, 100% CPU), peak RSS **45.8 GiB** (`48,033,208 KB`, Slurm MaxRSS `50,375,300 K`). Breakdown: concat ~5 min, `write_reference_manifest` ~6 h 33 m (pure-Python `low_complexity_kmer_counts` over 465,769 host transcripts + `near_duplicate_pairs`, addressed in `BUILDREF-SPEED-01`; wrote 611 MB `reference_manifest.json`), `kb ref` ~3 h 12 m (`Splitting genome` ~3 h 02 m, `kallisto index` ~9 min). Index: 482 MB, 469,931 targets, 81.8M k-mers, `index.idx.build_manifest.json` (41,145 host / 4,162 viral genes).
  - `run --kb-params auto` on EBV `SRR12682296` (Slurm job `26288910`, 2026-12-12, 8 cores, `--emptydrops-seed 42`, reusing `ref/` with build manifest after removing an unquoted `--gtf` glob in the wrapper Snakefile that broke job `26204891`): exit 0, wall **1:00:32** (Slurm `01:01:10`), peak RSS **10.5 GiB** (`11,002,616 KB`). `--kb-params auto` accepted `-x 10xv2` (97.3% on-list + `tchem 0.1.0` `10x 3' v2`, high confidence, `agree`) and `--strand forward` (`tchem: forward` + 1M-pair pilot `{forward: 72.3%, reverse: 2.7%, unstranded: 73.6%}`, `tau=0.8`). `kb count`: 72.0% pseudoaligned, 68,408,390 BUS records; EM (`host-conservative-em-cell-af`): 2,510/192,901 cell models hit `--multimap-em-max-iter 100`; `emptyDrops` (seed 42, host-only): 2,720/404,048 called cells. Detection: Epstein-Barr virus (593,919 allocated / 268,750 unique, 2,091/2,720 = 76.9% called cells, breadth 1.0, 95/96 features) + Human gammaherpesvirus 4 type 2 (118,428 allocated / 314 unique, flagged `possible_em_bleed`, 856:1 ratio); `completion_marker: true`.
  - Still open (stays `[~]`): `data fetch` leg is blocked on `REF-11`, and the 393 local-GTF accessions are not directly comparable to the earlier 372-accession build.
- [x] `VERIFY-MERGED` (2026-11-30, from the unified plan; done 2026-12-02, `codex/verify-merged-b1`): full suite on fresh `main` over the merged b1 units before the tag. Candidate `0bd82c468112affded97a9153362adc643dd7104` (origin/main at run time, `viralscan 3.0.0b1`), conda env `viralscan_test_full` with samtools, kb, kallisto, bustools, STAR and snakemake on PATH, three foreground chunks by test file (`PYTHONPATH=src pytest -q`, default `addopts`): chunk 1 (74 files) 1747 passed, 2 skipped, 8 deselected; chunk 2 (69 files) 3427 passed, 2 skipped, 21 deselected; chunk 3 (76 files) 1272 passed, 10 skipped, 33 deselected; total 6446 passed, 0 failed, 14 skipped, 62 deselected. All 14 skips are gitignored GTF corpus, NCBI cache, real t2g files or the real tchem binary. `menu.create_help()` smoke OK; `python -m viralscan --version` prints `viralscan 3.0.0b1`; `ruff check .` clean; `ruff format --check .` 319 files formatted. Real data: `viralscan validate-run --no-verify-inputs` (read-only, no `--json`) on the three `round_2026-11-26_b1_functional_r2/<id>/run` dirs (SRR12682296 EBV, SRR20710641 HHV-6B, GSM5725695 KSHV) returned `ok: true`, no issues, schema 3.0.0; input hashes were not verified. Not covered: deselected `network`, `integration` and `research` markers (CI runs them; PR #270 reports integration 129 passed), `local_only` tests (self-skip here; need the GTF corpus, flatfile cache, absolute-path panels, sdust, real tchem), no new Slurm run and no `kb count` end to end.
- [x] `SDIST-DOCS` (2026-11-30, from `PKG-01`; done 2026-12-02, `codex/rel11-bump-sdist-docs`): `docs/migration.md` and `docs/evidence_unit.md` are now in the sdist allowlist in `config/public_ship_scope.json` (STB-03 lists the migration guide as a release artifact). Both link only to files the sdist already ships (`changelog.md`, `faq.md`, `output_reference.md`). Decision: `docs/release_policy.md` stays out, because it links `reference_maintenance.md`, which links `reference_licences.md`; none of the three ships, and shipping the chain is a separate call. The three files were not added to `public_docs` (the claim-reviewed set).
- [x] `HYG-14` (2026-12-02, `codex/hyg-14-15`): audited every skip marker in `tests/`. Dead guard removed: `requires_catalogue` in `test_virus_catalog.py` (`virus_catalog.tsv` is tracked and packaged). Made to run: the two Dengue GTF tests in `test_analysis.py` now parse a synthetic GTF in `tmp_path` instead of the gitignored `Denguevirus_NC_001477.gtf`. New registered marker `local_only` (selected with `pytest -m local_only` on a prepared machine) on the tests that need machine-local inputs no CI job provides: gitignored GTF corpus (`test_analysis` corpus tests, `test_gene_programs` marker check, `test_write_gtf_manifest` real data, `test_repeat_merges`, `test_anellovirus_reference` panel counts, `test_virus_grouping` x2, `test_gtf_normalise` x2, `test_gene_programs_staleness`), absolute-path golden t2g panels (`TestGoldenIndexes`), the NCBI HPV cache, `sdust`, and a real `tchem` binary. The inline skips stay as the guard, so behaviour is unchanged. Tool-gated skips (samtools, minimap2, STAR, dustmasker, kallisto, bustools, pyGenomeTracks, Bio via kb-python, Rscript) stay: the `integration` CI job installs them and runs the whole suite with `-rs`. No CI job selects `local_only`; that is deliberate.
- [x] `HYG-15` (2026-12-02, `codex/hyg-14-15`): `scripts/gen_cli_reference.py --check` now also checks the hand-written flag tables of each `## viralscan ...` section of `docs/cli_reference.md` against argparse (`check_prose`): every flag must exist on that command's parser, and a single-literal Default cell must equal the parser default (when the parser default is `None`, the flag's help must state the value). Tests in `tests/test_cli_reference_parity.py`. Drift fixed: `run` documented the default method as `conservative`/`host-conservative` (it is `conservative-em`, canonical `host-conservative-em-cell-af`, since 2026-12-01) in the prose and the table, the `rerun multimap` tip repeated it, and the `rerun hostresponse` table named `--min-umi` (the flag is `--min-molecules`). Prose "default N" sentences outside tables are still unchecked.
- [x] `DOC-CONSIST-01` (2026-12-02, `codex/doc09-coverage`; DOC-09/DOC-10 package side, docs only, no behaviour change): `tests/test_docs_cli_drift.py` checks README and every public doc (not `migration.md`, plans or the manuscript draft) against the code, beyond the `cli_reference.md` tables of HYG-15: (1) each `viralscan ...` command line in a fence or code span names real subcommands and flags (235 lines at this commit); (2) every `--flag` in the docs is a parser flag or sits in a reasoned allow-list of other tools' flags (`NOT_VIRALSCAN_FLAGS`); (3) prose `` `--flag` ... (default X) `` equals the parser default; (4) every `--multimap-method` value is valid and no method but `host-conservative-em-cell-af` is called "the default" unless the line says "before", "earlier" or "until"; (5) each documented output file name appears in the package code, or sits in `NOT_PACKAGE_OUTPUTS` with a reason; (6) tchem version and sha256 digests in `installation.md`, `quickstart.md`, `Dockerfile` and `install_tchem.py`, and the `release_policy.md` pin table (toolchain, CI matrix, schema and layout versions) match their sources. Each check has a self-test with a wrong sentence. Found and fixed: `docs/output_reference.md` named `run --hostresponse` twice, a flag that does not exist (the run stage is switched on by `--host-h5ad`); `docs/cli_reference.md` said the package's DSR post-processing writes `molecule_read_verdicts.tsv.gz` and `molecule_read_verdict_summary.tsv`, but no package code writes them (they come from the repro). The `--kb-params auto` and tchem statements (exit codes 1 and 2, three-signal rule, pin v0.1.0) and the multimap default wording were already right. **DOC-09 left (repro):** `scripts/validate_claim_registry.py`, `claims/registry.json` and the inventory exist only in ViralScan-reproducibility (no copy in this repo), so a failing `--coverage` mode and the manuscript scope are repro changes; nothing here can make that gate fail.
- [x] `BR-STALE` (2026-11-30, from the unified plan IMM-04; done 2026-12-12 on user approval): pruned merged/superseded `codex/*` and `tmp/*` branches (local and remote; keeping `main` plus open G3-sequenced PRs #195 and #275) and stale local worktrees under `.claude/worktrees/` and `vs_work/` (keeping `pin-hsv1`, `pin-sens`, `vs_pinned`, `firstrun_kb_2026-12-03/code`, and repro `pkg` checkouts); ported the two genuinely unmerged items (`codex/plan-note-covmap-2026-11-08`, `codex/knowledge-transfer-2026-11-04`).
- [ ] `REPRO-REPIN` (2026-11-30, `docs/ROADMAP.md` section 3.3): repro pins point at c441749 (local), 3728a96 and 6106d65 (branches); package `main` moved on, and README, `cli_reference`, `output_reference`, `faq`, `results`, `api`, `v3_counting_contract` changed since. Repro commit, needs the user's OK.
- [ ] `D-DISCOVER` and `D-CC-seed` (2026-11-30, impactful, user's call at G5): Kraken2 `--confidence` 0.05 and `--minimum-hit-groups` 4 are literals in `cli/parsers.py:910-924`, outside `DEFAULTS`; `emptydrops_seed` = 100 ships as a default (`defaults.py:96`) although the unified plan gives seeds no recommended value. Both belong in the D-* table before `DEF-FREEZE-01`, which must also update `tests/test_run_complete_marker.py:104`.
- [ ] `PARAM-CONSENSUS-01` pointer (2026-11-30): the consensus model of decision D-22 (Dawid-Skene family over per-molecule calls) lives on the unpushed repro branch `codex/param-consensus`; built, never fitted. The ViralScan sweep (job 26153220) logged `python: command not found` in every method but reports COMPLETED. Repro work; explore only, no default before G5.
- [x] `MULTIMAP-DEFAULT-01` (2026-12-01, `codex/multimap-default-hybrid`; **user decision 2026-12-01**, overriding the 2026-11-26 "no default change before G5" decision; **output-changing**): new canonical method `host-conservative-em-cell-af` (alias `conservative-em`) is the `--multimap-method` default. Host-virus ambiguous classes follow `host-conservative` (viral genes get no mass); every other ambiguous class is allocated by the `em-cell-af` per-cell EM (`em_cell_af_abundances`, unchanged), fitted per cell on those classes only, unique molecules as fixed mass (`multimapping.build_multimap_layers`). Why: EBV SRR12682296 EBV-2 is 16.1 % of EBV molecules under `host-conservative` (equal sibling split) against a 396:1 unique ratio, 4.1 % under `em-cell-af`, which shares host-virus mass into viral genes. `host-conservative` and `em-cell-af` are unchanged and selectable; G5 still compares methods on planted truth. Touches `defaults.py`, parser help, `run_manifest.schema.json`, `rerun multimap` (full rerun, no layer swap), `evidence.py` host-virus weight, docs, CHANGELOG, migration; tests in `tests/test_host_conservative_em_cell_af.py`. Protocol amended (user decision 2026-12-01, "amend protocol"; PR #275, rebuilt on main 2026-12-01): `validation_protocol.schema.json` is a byte copy of the repro G3 chain tip (`codex/dev-infected-min2`, tip 07f3f12b, file sha256 `7332788c...`; PR #195 carries the same copy, so merge order is free): `primary_allocation` and both `allocation_method` consts name `host-conservative-em-cell-af` (DEV-044), and the harmonization digests are re-pinned (`contract_sha256` 5f5597e3..., `dependent_fields_sha256` ab6f98df...). Merge only after the G3 signature; a squash-merge of the repro stack needs a re-pin check. Review fixes: the EM-flag "ignored" warning now knows the hybrid (`defaults.EM_MULTIMAP_METHODS`); stale default text fixed in the CLI reference, output reference, quickstart, ROADMAP and quickstart notebook; CHANGELOG states what `--resume` of an old-default run does. Golden and demo digests refreshed 2026-12-01 (`tests/integration/golden/tiny_run.json`, `src/viralscan/data/demo/expected_digests.json`): `multimap_evidence.tsv`, `viral_summary_by_genus.tsv` and `viral_summary_by_species.tsv` change only in the `multimap_method` label (`host-conservative` -> `host-conservative-em-cell-af`); `viral_summary.tsv` and every count are identical to `--multimap-method conservative`.
- [x] `REPORT-NA-01` (2026-11-30, `codex/report-na-01`; found by the 2026-11-30 package audit and repro array 25989320, 11 of 11 two-step tasks failed): `report.html.j2` applied `"%.5g"|format` / `"%.4f"|format` to `lod95_per_10k` and `p_detect_at_1_per_10k`, which `LOD95-DEPTH-01` sets to `"NA"` on a virus-only or identity-unavailable run, so the `detection` rule raised `TypeError: must be real number, not str`; `'✓' if row.depth_sufficient` also ticked the truthy string `"NA"`. New Jinja filters in `scripts/detection.py` (`install_report_filters`: `fmtnum` prints `NA` for any non-number, `tristate` prints ✓/✗/NA); the number cells of the sensitivity table use them. No table output changes. Tests: `tests/test_report_na_depth.py` (fails on main with the repro TypeError); `test_panel_integrity_contract.py` registers the filters on its own environment. Check on real data: the 11 `sensitivity.tsv` tables of repro `round_2026-11-10_stage12` (230 rows each, all NA) render with the fix. The stage-12 reruns still need resubmitting in the repro on a build that has this fix.
- [x] `R35-REOPEN-01` (2026-11-26, `codex/r35-reopen`; docs only; **reopened decision**, source: user, 2026-11-26): the `3.0.0` software tag ships after G3, G4 and G5 (with G6a, G7 and the STB rows that build the release). The G6 manuscript and Bioconda (STB-04) do **not** block the tag. **Superseded text, kept for the record:** repro tracker R3.5 (`RPLAN:2545`: the manuscript blocks 3.0.0), the Critical path row 11 (`Depends on G6, G7`) and `docs/ROADMAP.md` section 2 (`3.0.0` gate: `G3, G4, G5 and G6 closed; ... manuscript audited`). The Critical path row 11 and `docs/ROADMAP.md` now carry a dated note; repro R3.5 does not yet (see the open item below); nothing was deleted. G8 (archives, DOIs, Bioconda, manuscript submission) stays an open gate that follows the tag. STB-02 still reserves the software DOI before the tag because `CITATION.cff` needs it (STB-03). **Open for the repro repo (a repro commit, needs the user's OK):** reword R3.5 in the repro tracker. Also reconciled: the RC-01 and RC-03 rows now say that `3.0.0b1` is the first tag and `3.0.0rc1` the second (`ROADMAP-01`, `RELEASE-B1-01`).
- [x] `EM-CELL-AF-01` (2026-11-26, `codex/em-cell-af`; user decision 2026-11-26: offer an alevin-fry-style reallocation; opt-in, default unchanged, no output change for existing runs): new canonical method `em-cell-af` (`multimapping.em_cell_af_abundances`, mirrors alevin-fry `src/em.rs` `SparseCellCounts::em`, commit 36a7ec3: per-cell EM over all classes, informative start `(unique+0.5)*1e-3`, no prior, no equal-split rule, 0.01 cut-off; `--multimap-em-tol` is its per-gene absolute limit). Hidden from `--help` like `em-global`; schema enum, `rerun multimap`, docs and `tests/test_em_cell_af.py` done. Not mirrored: alevin-fry's UMI-graph molecule resolution and its tiny-cell winner-take-all path. Open: the simpleaf backend itself is not started.
- [x] `HOSTRESP-CALLED-01` (2026-11-26, `codex/hostresp-called`; user: "Rerun hostresponse must only use called cells"; **output-changing** for runs whose host h5ad held uncalled barcodes): `run_hostresponse(called_cells_file=)` keeps only host barcodes in `results/called_cells.tsv` before alignment; `rerun hostresponse` and the Snakemake rule both pass it (the in-run rule read the same host h5ad with no restriction, so both paths were affected). Manifest gains a `called_cells` block, one INFO line, `ViralScanError` when the file is missing; `--cell-calling none` keeps every barcode. Library callers passing no file get `source: not_given`. EBV `SRR12682296` rerun with the unfiltered host h5ad (399957 barcodes) OOM-killed at 64 GB before this. Review fixes: two-step and external-host runs write `results/host_called_cells.tsv` (the full host-called set; `called_cells.tsv` lists viral-matrix barcodes only), so the restriction prefers that sibling file (manifest source `host_called_cells_tsv`) and keeps host-called cells with no viral read as true negatives; the `python -m viralscan.scripts.hostresponse` entry point gains a required `--called-cells` (no opt-out, user rule). Tests: `tests/test_hostresponse_called_cells.py`.
- [x] `PREFLIGHT-GTF-01` (2026-11-26, `codex/preflight-gtf`): `run` calls `ensure_viral_data` before the output directory, kb or snakemake when there is no `--gtf`, `--reference`, `--ncbi-accession` or index build manifest, so a missing `viralscan data fetch` cache fails in seconds, not after kb count (found on EBV SRR12682296, HHV-6B SRR20710641, KSHV GSM5725695). `check env` warns (never fails) via `viral_annotations`. Rerun verbs keep the existing analysis output, so they need no check.
- [x] `RELEASE-B1-01` (2026-11-26, `codex/version-3.0.0b1`; supersedes PR #197): version strings moved to `3.0.0b1` (`src/viralscan/__init__.py`, `Dockerfile`, `Singularity.def`, `conda-recipe/meta.yaml`, `CITATION.cff` both fields, `docs/release_policy.md`, regenerated `docs/cli_reference.md`); CHANGELOG `Unreleased` becomes the b1 section; `scripts/check_versions.py --tag v3.0.0b1` passes. PEP 440 sorts `3.0.0b1` below `3.0.0rc1`; the old `v3.0.0rc1` tag never published. **User steps before the tag (RC-02, RC-03, REL-15):** create the `pypi` environment and the trusted publishers, give the REL-15 author list, delete the stale `v3.0.0rc1` tag, then push `v3.0.0b1` on a green `main` merge commit (b1 publishes to TestPyPI only). Repro re-pin of the hash-pinned docs is needed (`README.md`, `docs/cli_reference.md`, `docs/output_reference.md`).
- [~] `IMAGE-CVE-01` (2026-11-26, `codex/image-cve-01`): clears four of the five new high image findings. `Dockerfile` now also runs `apt-get install --only-upgrade apt libapt-pkg6.0t64` (CVE-2026-109518, Ubuntu base layer, fixed 2.8.4ubuntu0.1). `soupsieve` 2.10 -> 4.0.1 in `environment.explicit.txt` and `environment.full.explicit.txt` (GHSA-mmhr-3c5m-f64f, GHSA-6655-6qjp-jx7x; noarch pure Python, pulled in by `beautifulsoup4` 4.15.0, which needs only `soupsieve >=1.2`; no scientific-stack pin moved). Remains: CVE-2026-119170 `python` 3.14.10 is the Miniforge base-env interpreter (`conda install python>=3.14.10`), not the python 3.11 of the viralscan env; conda-forge has no 3.14.11 yet, so it waits for a fixed build or owner sign-off (REL-11).
- [x] `PKG-GAPS-01` (2026-11-26, `codex/pkg-gaps-01`, unified plan row PKG-GAPS; docs only): `docs/installation.md` now says Python 3.13 is untested and unsupported for 3.0 (D-PY settled: floor `>=3.10`, no 3.13 job). The other gaps were already covered on main: `kb-python` from conda and the pyBigWig conda command (`docs/installation.md` full tier), and the Snakemake extra skipping Python 3.10 (same paragraph). Unpinned core dependencies stay as they are; the pinned toolchain is `environment.yml` and the conda lock.
- [~] `RELEASE-PLAN-01` (2026-11-25, `codex/release-plan-2026-11-25`, user: "ok"): one unified plan to 3.0.0 stable in `docs/plans/2026-11-25-release-3.0.0-unified-plan.md` (read-only 10-agent sweep of this tracker, the repro tracker, the RC2 workplan, the 2026-11-16 review, CHANGELOG/docs, open PRs; two critics against origin/main). **User decision 2026-11-25 (U1):** the target is 3.0.0 (the request said "2.0.0"; the 2.x line ended at 2.7.0), and the `3.0.0b1` tag may go out before the science gates pass (it makes no validation claim; ROADMAP-01 line b1 -> rc1 -> 3.0.0). The local `RC2-PLAN-01` row ("rc2 then 3.0.0", never on main) is superseded by ROADMAP-01. Plan line numbers cite the 9f12b93 checkout for PLAN/CHANGELOG/`run_safety.py`; re-cite against main when a row is worked. **Next up (2026-11-26):** package work for `3.0.0b1` is done (consolidation A-F, docs, version bump). Owner steps before the tag: `REL-15` author list, `RC-02` `pypi` environment and trusted publishers, `REL-11` sign-off (one open finding, CVE-2026-119170 in the base-image Python, no conda-forge fix yet; reviewed `.grype.yaml` exception merged in PR #259, review-by 2027-01-15, owner sign-off pending), delete the stale `v3.0.0rc1` tag, push `v3.0.0b1` on a green `main` merge commit (`RC-03`), the reproducibility re-pin, then recruit three laboratories (`RC-04`). Gate order for the `3.0.0` tag (user, 2026-11-26, `R35-REOPEN-01`): G3, G4, G5, then G6a and G7, then the tag; G6 (manuscript), G8 (archives, DOIs, Bioconda, submission) and STB-04/STB-05 follow it and do not block it. The long pole to the tag is G3-G5 (only G1 passed); the impactful defaults (D-INF, D-MINCELL, D-MM, D-CC, seeds, D-PROG, D-TIER, D-HOM, D-DISCOVER) stay the user's and close from G5 output.
  - User decisions 2026-11-26 (AskUserQuestion): (1) Claude squash-merges each package PR into main once CI is green, in order (no direct push to main). (2) U14: keep both GTF `gene_id` rules for 3.0 and merge SEQIO-01 (#229) as is; the split is a known item for 3.1. (3) U17 FLAGS-01: hard-remove `--f1`, `--multimap-primary-call`, `--se-threshold` and `--positive-control-scope virus_key` in the b1 window, with no deprecated alias (overrides the DEPRECATE-01 alias path for these four only). (4) U15b: the whitelist preflight and `chemistry._barcode` both use `utils.strip_gem_group` (row `WHITELIST-RULE-01`).
- [x] `WHITELIST-RULE-01` (2026-11-26, `codex/whitelist-rule-01`, user decision U15b): `load_whitelist` (drops a trailing `-N`) and `chemistry._barcode` (splits at the first `-`) disagree on `GGGG-1-2` and suffixes such as `-T`. Both now call `utils.strip_gem_group`. **Can change the `check-whitelist` match rate** and so its pass or fail; counts are not touched. `-0` is now stripped too (the old preflight regex kept it; `test_aud3_09a_input_robustness` re-pinned). Tests: `tests/test_whitelist_preflight.py::TestOneGemGroupRule`.
- [x] `HAPPYPATH-01` (2026-11-26, `codex/happypath-01`; unit of `API-CONSOLIDATE-01`, Phase F; docs only): `docs/happy_path.md` is one page from install to the report (conda install and tchem, `build ref`, `check chemistry`, `run --kb-params auto`, `check run`, open first); it is in the toctree and `tests/test_docs_sources.py` parses every `viralscan` command in it against the CLI and compiles its Python block. A `build-ref` preset for the shipped panel would be a new option, so none was added: `build ref` has no panel-selecting flag (only `--anellovirus`, `--profile broad-discovery`, `--reference-panel anellovirus`), the page documents `--host human --virus-accessions ...` and says the accessions are the user's choice. The bundled-cache wording of the 2026-11-04 decision is unchanged.
- [x] `OPENFIRST-01` (same branch): the answer is `report.html`, then `results/viral_summary_core.tsv`, then `results/sensitivity.tsv`, plus `viralscan status --run-dir RUN` and `open_run(path).summary(core=True)`. Evidence: `outputs.SAMPLE_LAYOUT` calls `report.html` "start here" and the run README says "open report.html first"; `viral_summary_core.tsv` is the 12-column table (COLNAMES-01); the generated sample README points to `sensitivity.tsv` for reading a negative. Stated in `docs/happy_path.md` (`#6-what-to-open-first`), README "Output", `docs/results.md` and `docs/output_reference.md`; `tests/test_docs_sources.py` checks the three paths exist in `SAMPLE_LAYOUT`/`RESULT_FILES`.
- [x] `PROGRAMS-EMPTY-01` (2026-11-27, `codex/programs-empty`; bug on real data, closes the TABLE-SCHEMA-02 gap "empty `gene_program_summary.tsv`"): `rerun programs` and the in-run `gene_programs` rule (one `gene_programs.main`) crashed with `KeyError: 'virus_name'` when layer 1 detected no virus (mock airway libraries GSM10139033, GSM10139029; `viral_summary.tsv` held only `detected=False` rows). Cause: `summarise_programs` built `pd.DataFrame(rows)` from an empty list, so the frame had no columns. Fix: `columns=SUMMARY_COLUMNS`, `_attach_layer1_totals` adds its two columns on an empty frame, and a header-only or empty `viral_summary.tsv` now means zero viruses instead of a `ValueError`. Both tables keep their registered header and exit is 0 with an INFO line. Rerun on both real runs passes; `status`, `open_run` and the other `viral_summary` readers do not index a column of an empty frame. `tests/test_programs_empty.py`.
- [x] `FIRSTRUN-01` (2026-11-26, `codex/firstrun-01`; unit of `API-CONSOLIDATE-01`, Phase F): the first-run path installs and reports tchem and uses `--kb-params auto`. tchem is pinned and installed per `TCHEM-SOURCE-01` (Dockerfile, both Singularity definitions, `install_tchem.py`, `pixi.toml`, `environment.yml` comment); `check env` (doctor) gains a `tchem` block (path, version, expected, whitelists, warning). README and quickstart examples use `--kb-params auto` (every flag checked against `viralscan run --help`); the README `rerun hostresponse` example states that `--run-dir` is the run root and when `--sample` is needed; the `building_a_reference` vignette builds one `ref_human/` reference (it built `ref_toy/` and checked `ref_human/`, and said `build-ref`) and the quickstart vignette reads that same `ref_human/` with `--kb-params auto` instead of `-x 10xv2` alone. No pipeline output change; defaults and the STRAND-EXPLICIT-01 rules are untouched. Deviation: the user asked for a download in both Singularity definitions, but `tests/test_release_static.py` requires `Singularity.def` to have no `%post` (release SIF derives from the tested OCI digest), so it gets a version `%test` only. Docker builds could not run here.
- [~] `REVIEW-RELEASE-01` (2026-11-16, read-only review, no code change; **closed 2026-11-26 by `DOCS-RELEASE-01`, `codex/docs-release-01`**: CHANGELOG entries for LOD95-DEPTH-01, PROG-ZEROEV-01 (column rename, migration row too), PROG-KSHV-ORF50-IE-01, EVID-ONLIST-01, EVID-DECISIONS-01, MULTIMAP-ALIGN-01, REF-CACHE-HASH-01 and HOSTRESP-RAW-01 are under "since 3.0.0rc1"; the `docs/PUBLICATION_READINESS*.md` move to the repro is not done and stays open here): release and science readiness review of 9f12b93; findings in `.living/findings/2026-11-16-release-readiness-review.md` (in the shared checkout, uncommitted). Mostly covered by PKG-01/DOCS-RC2-01; still open per the unified plan: CHANGELOG/migration entries for LOD95-DEPTH-01, PROG-ZEROEV-01 (column rename, no alias), PROG-KSHV-ORF50-IE-01, EVID-ONLIST-01, EVID-DECISIONS-01, MULTIMAP-ALIGN-01, REF-CACHE-HASH-01, HOSTRESP-RAW-01; moving `docs/PUBLICATION_READINESS*.md` to the repro. Folded into `DOCS-RELEASE-01`. 2026-11-26 follow-up (`codex/docs-evidence-hpv16`): Figure 2, a real coverage map of HPV16 `SRR19537341` (`docs/_static/evidence/coverage_map_hpv16_SRR19537341.png`), drawn with `evidence-plot --coverage-map` from a scratch copy of the reproducibility evidence folder and opened before use; the page text gives no development-data numbers.
- [x] `DOCS-RELEASE-01` (2026-11-25, `codex/docs-release-01`, done 2026-11-26: audit of every user-facing doc against the 3.0 CLI and column names (stale spellings fixed in `docs/cli_reference.md` hand-written tables, `docs/output_reference.md` post-hoc prose and table, `docs/vignettes/README.md` and four notebooks; generated blocks and migration tables untouched); new `docs/read_level_evidence.md` in the toctree, with `docs/_static/evidence/coverage_map_synthetic.png` (real `evidence-plot --coverage-map` output of a synthetic 4 kb three-gene example, opened and checked) and `docs/_static/evidence/make_example_fixture.py`; README "What's new in 3.0" and a Features line; `docs/conf.py` `html_static_path = ["_static"]`; `docs/migration.md` and CHANGELOG entries. The igv.js page (1 MB) is described, not shipped. Hash-pinned files changed (re-pin needed in the repro): `README.md`, `docs/cli_reference.md`, `docs/output_reference.md`. `docs/faq.md` unchanged. Original scope: user request: "update the documentation to reflect the features/functionalities of the latest release, including but not limited to visualization of read-level evidence"): bring README, quickstart, vignettes, `cli_reference.md`, `output_reference.md`, FAQ, migration, CHANGELOG and the Pages site to the release. Covers the read-level evidence views (`evidence --html` igv.js page, `evidence-plot --coverage-map` gene track, `--splice` outputs, `strand_qc.tsv`), `--kb-params auto`, explicit `--strand`, and the Phase E command groups and run-root layout. Each doc page that shows a figure uses a rendered example that was opened and checked. After Phase E/F freeze the CLI; before the repro re-pin and the b1 tag (hash-pinned docs need the re-pin). About 2-3 days.
- [x] `TABLE-SCHEMA-02` (2026-11-25, `codex/table-schema-02`; from `docs/ROADMAP.md` Phase A; tests, docs and the registry only, no output change): `table_columns.json` gains `optional_tables`, pinning the column order of 11 tables that only an optional arm or a post-hoc verb writes: `gene_program_summary.tsv` (33 columns) and `gene_program_cells.tsv` (11), `strand_qc.tsv` (38), `molecule_support.tsv` (27), `read_support_summary.tsv` and `read_support_calls.tsv` (15 each), and the evidence tables `evidence_kb.tsv`, `evidence_star.tsv`, `evidence_read_support.tsv`, `evidence.tsv` (7 each) and `evidence_review.tsv` (10). PROG-ZEROEV-01 names (`n_cells_with_evidence`, `n_cells_indeterminate_with_evidence`) are pinned as they are. `tests/test_optional_table_columns.py` writes each table with its real writer on a fixture an existing test uses (`samtools` for `strand_qc`, `molecule_support` and the read-support summaries; the programme script's `main()` on one EBV cell; stubbed aligners for the evidence tables), compares headers with the registry and with the writers' field constants, and checks every column against `docs/output_reference.md`. `tests/integration/test_table_headers.py` also checks any optional table a tiny run writes. The docs gain a section for the 54 distinct columns that no page described. No two writers disagree. Not pinned (later unit): other optional-arm tables (`splice/*`, `anello_*`, `star_*`, `host_filter_audit`, `hostresponse/*`, `candidate_states.tsv`, `cell_type_enrichment.tsv`); an empty `gene_program_summary.tsv` (no detected virus) has no `layer1_*` columns because `_attach_layer1_totals` returns early. `docs/output_reference.md` is hash-pinned in the reproducibility repo: re-pin after merge.
- [x] `DEMO-01` (2026-11-25, from `docs/ROADMAP.md` Phase F, no row before): tester packet for the outside labs (RC-04). b1/rc tags publish to TestPyPI only (`release.yml`), so the packet and install docs give the test.pypi.org route. Done 2026-11-26, `codex/demo-01`: `viralscan demo [--output DIR] [--cores N] [--keep] [--force]` (`src/viralscan/demo.py`, top-level in `cli/parsers.py`, dispatch in `menu.py`). Bundles 2.3 KB under `src/viralscan/data/demo/` (`R1.fastq`, `R2.fastq`, `transcripts.fasta`, `t2g.txt`, `viral.gtf` from `tests/data/evidence_tiny`, plus `expected_digests.json`, a copy of `tests/integration/golden/tiny_run.json`). It builds the index with kallisto, runs the real `viralscan run` with the integration run's options (`--strand unstranded --tchem off --infected-min-molecules 1`; no default changed), runs `check run` and prints PASS or FAIL per digest (16 files). Exit 0, 1, or 2 (tool missing, hint `check env --profile full`; non-empty output refused, `--force` to reuse). `tests/integration/_golden.py` now calls `demo.output_digests`, so the demo and the golden test share one function; golden digests unchanged. Deviation: the FASTQ is plain, not gz, because the sample ID is the file name and `R1.fastq.gz` would rename the sample and change summary digests. `config/public_ship_scope.json` (wheel, sdist, `public_docs`), `MANIFEST.in`, `pyproject.toml` package data, `docs/tester_packet.md` (test.pypi.org install, `check env`, demo, what to send back; in the `docs/index.md` toctree), `docs/cli_reference.md` regenerated, CHANGELOG. Tests: `tests/test_demo.py`, `tests/integration/test_demo.py`. Open: the b1 version string in the packet is the candidate named in the plan; confirm it at the version bump.
- [x] `TCHEM-SOURCE-01` (2026-11-25): tchem (Apache-2.0 Rust binary) has no declared install source here (`environment.yml` has no tchem line), yet STRAND-EXPLICIT-01 makes every run without tchem need `--strand`. Decide the source, the pinned version (impactful: it decides which runs auto-confirm 3'; the user's call), its barcode lists and its licence notice in the licence report and SBOM. Blocks Phase F closure.
  - User decisions 2026-11-26 (AskUserQuestion), done in `codex/firstrun-01`: (1) pin **tchem v0.1.0** (upstream Tussl-Co/TusslChemistry, Apache-2.0; the only release; the version CHEM-02 was validated against). (2) Delivery is the GitHub release asset checked against its sha256, with the digest hard-coded in the repo (never one downloaded at build time): `Dockerfile` and `Singularity.pixi.def` download `tchem-v0.1.0-x86_64-unknown-linux-musl.tar.gz` (`9112e501...fe488e`); `Singularity.def` (template from the OCI digest, no `%post` by the REL-08 test) inherits it and its `%test` fails on another version; `scripts/install_tchem.py` and `pixi run install-tchem` cover all four assets; `docs/installation.md` gives conda and pip users the curl commands for Linux x86_64 and macOS. (3) `viralscan check env` reports the tchem path and version and warns, never fails, when it is not 0.1.0 or missing. (4) Barcode lists are not bundled: `docs/installation.md` says how to fetch them with tchem's `scripts/fetch_whitelists.sh` and where `--tchem-whitelists` and `VIRALSCAN_TCHEM_WHITELISTS` point. (5) No conda package exists, so `environment.yml` carries a comment and `pixi.toml` the `install-tchem` task (the pixi route). (6) Apache-2.0 notice: `docs/reference_licences.md` (new tools table) and the binary sha256 in `environment.tools.lock.txt`; the images keep tchem's `LICENSE` and `NOTICE` in `/opt/tchem`. Open: the REL-11 release licence report and image SBOM must list tchem (the image SBOM scanner may not detect a plain binary).
- [ ] `DEF-FREEZE-01` (2026-11-25): flip `defaults_status` from `provisional` to `final` in `run_safety.py` once the user approves every D-* row from G5 output. Outside the fingerprint.
- [x] `PKG-01` (2026-11-17, `codex/phase3-packaging`; unit of `RC2-PLAN-01`; user decision D-PY: keep `requires-python >=3.10`): the missing-tool error names conda/`environment.yml` and says the full tier needs Python 3.11; `evidence-plot` coverage raises a clear ImportError without `pyBigWig`; `conda-recipe/meta.yaml` fixed (entry point `viralscan.__main__:main` was `viralscan.menu:main`; python `>=3.10`; tool bounds from `environment.yml`; `snakemake-minimal >=9,<10`; `jsonschema`); `Operating System :: MacOS` classifier (CI runs the pip tier on macOS); `tests/test_release_static.py` reads `__version__`; `docs/installation.md` states the Snakemake 9 / Python 3.11 limit. Guard: `tests/test_recipe_matches_pyproject.py`. Not done: 3.13 stays undeclared and untested; `docs/migration.md`, `release_policy.md` and `evidence_unit.md` stay out of the sdist because the sdist allowlist in `config/public_ship_scope.json` would need them first.
- [x] `DOCS-RC2-01` (same branch): CHANGELOG "Breaking since 3.0.0rc1" and "Added since 3.0.0rc1" under `Unreleased` (the heading becomes `3.0.0rc2` at the version bump, Phase 4); stale infected default noted; `docs/migration.md` "Migrating from 3.0.0rc1"; `--strand` step in README and `docs/quickstart.md`; new `docs/limitations.md` in the index and linked from the README; "Superseded" banners on `docs/PUBLICATION_READINESS*.md`. Left alone on purpose: the "195 pre-bundled" and bundled-cache wording is the 2026-11-04 user decision (`GRILL-DECISIONS-01`, `REF-11`) and CLAUDE.md says not to infer the panel size from the local GTF count. Open (needs the user): moving `docs/PUBLICATION_READINESS*.md` to the reproducibility repo is a commit in that repo; `README.md` is hash-pinned there, so re-pin after merge.
- [x] `DEPRECATE-01` (2026-11-17, `codex/phase2-interfaces`; unit of `RC2-PLAN-01`): `utils.deprecation_message` / `warn_deprecated` and `DEPRECATION_REMOVAL` (3.1.0, one MINOR after 3.0 per `release_policy.md`). The bare `viralscan [OPTIONS]` form and `sensitivity.fragment_capture` now name the replacement and the earliest removal release. `tests/test_deprecation.py`.
- [x] `CLI-EXITS-01` (same branch): `docs/cli_reference.md` "Exit codes" table (0, 1, 2, 130, 143); `tests/test_exit_code_table.py` pins the code list and the two signal sites.
- [x] `API-BOUNDARY-01` (same branch): `docs/api.md` "Stability" section; the documented names are each module's `__all__` (`enrichment`, `data_fetch`, `utils`, `constants`, `scripts.ncbi_fetch`, `scripts.build_reference`); removed the non-existent `load_config` and the private `_bh_adjust` from the page. `tests/test_api_boundary.py`.
- [x] `POLICY-01` (same branch): `docs/release_policy.md` documents the deprecation mechanism, the run-contract version row and a "Resuming a run across versions" section (same version only). Owner placeholders for `REL-15` are untouched. The 3.0 support-line table and the package-version row stay as they are until the rc2 bump (Phase 4). Phase 2 shipped as one PR, not four (deviation from the plan's one-PR-per-unit).
- [x] `CONTRACT-DEFAULTS-01` (2026-11-17, `codex/contract-defaults-01`, stacked on `codex/kbparams-guide`; unit of `RC2-PLAN-01`; no output change): `defaults.py` gains `cores` (6), `kb_params` (off) and the four hostresponse evaluation defaults; the `run` parser, `RunConfig`, `menu.errorhandler`, `scripts/gene_programs.py` and `scripts/cellcalling.py` read them instead of literals. `--multimap-method` parser default is now the canonical `host-conservative` (same method as the `conservative` alias; the manifest already recorded the canonical name). New guard `tests/test_defaults_single_source.py`. Left alone: utility subcommands keep their own smaller `--cores` defaults (4); `menu._build_run_config` getattr fallbacks (they never fire for flags that exist) move in `CONTRACT-FP-01`. `docs/cli_reference.md` regenerated.
- [x] `CONTRACT-FP-01` (2026-11-17, `codex/contract-fp-01`, stacked on `codex/kbparams-guide`; unit of `RC2-PLAN-01`; **BREAKING for `--resume`**, user decision 2026-11-16: refuse across versions): one fingerprint rule in `run_safety.py`. Options hash at their resolved value (an unset option with a `DEFAULTS` entry takes it, so `--detection-min-cells 1` and no flag hash the same); an unset option with no entry adds no key. `viralscan_version` stays hashed, so a run from another version never resumes (the refusal now says so). `cores` and `kb_params` are recorded, not hashed. Deleted: `_OMIT_AT_DEFAULT`, `_OMIT_AT_LEGACY`, `_omittable_values`, `omit_when_unset`, the pre-C-12 and stored-default branches of `_fingerprint_matches`, and the null `ncbi_*` keys. Fixes the `kb_params` gap found in `REVIEW-RELEASE-01`. Tests: `test_fingerprint_baseline.py` and `test_resume_fingerprint_unset_keys.py` rewritten; `test_run_safety.py` legacy-hash tests replaced by a pinned golden hash. Deviations from the plan: (1) the discovery fingerprint keeps `build_sha256`, because `DISC-FP-BUILD-01` added it on purpose so a same-version code fix cannot return stale outputs, and released installs have one build per version; (2) `rerun-multimap` keeps its own derived-run hash (so a derived directory never resumes as the parent) and now also updates `options.multimap_method`. Migration/CHANGELOG text lands in `DOCS-RC2-01`.
- [x] `CONTRACT-DIAG-01` (2026-11-17, `codex/contract-diag-01`; unit of `RC2-PLAN-01`; no count change): EM non-convergence reaches the user. `multimapping.em_nonconvergence_note` reads `adata.uns["multimap_diagnostics"]` (global model `converged` False, or cell models that hit `max_iter`); `scripts/multimap.py` logs it as a WARNING and `scripts/detection.py` writes `Warning: ...` into `summary.txt`. `h5ad_contract.json` `required_uns` gains `multimap_diagnostics` (always written since early 3.0). Deferred, with reasons: (1) no `viral_summary.tsv` column, because a new column in a shipped table is a schema change that needs its own decision; (2) no partial-barcode-overlap warning, because the plan names no threshold and a fixed fraction would be an invented cutoff; the user decides what overlap is a problem (B-10 still warns on zero overlap); (3) the hostresponse `detection_threshold` rename, a cosmetic change to a public dataclass field in `scripts/hostresponse.py`. Tests: `tests/test_em_nonconvergence_note.py`.
- [x] `CONTRACT-VERSIONS-01` (2026-11-17, `codex/contract-versions-01`, stacked on `codex/kbparams-guide`; unit of `RC2-PLAN-01`; no output change): new `src/viralscan/contract.py` holds `SCHEMA_VERSION`, `COUNT_SCHEMA_VERSION`, `LAYOUT_VERSION`, `SUPPORTED_LAYOUT_VERSIONS` and `INVENTORY_SCHEMA_VERSION`; the literals in `run_safety`, `validation`, `menu`, `scripts/{detection,multimap,umap,evidence_run}` and `artifact_inventory` read them (`outputs` re-exports the layout pair; `artifact_inventory.COUNTING_VERSION` is now `COUNT_SCHEMA_VERSION`). `run_manifest.schema.json` now requires `run_fingerprint` and `options` and declares `layout_version` (1-3), `input_paths`. `additionalProperties` stays true so a 3.x minor can add fields. Not required (older trees lack them): `layout_version`, `defaults_status`, `software_identity`. Guard: `tests/test_contract_versions.py`. Schema versions stay `3.0.0`; they freeze at the stable tag.
- [x] `API-CONSOLIDATE-01` (closed 2026-11-26: every unit A-F is `[x]`, PRs #228-#254; 2026-11-17, plan `~/.claude/plans/draft-a-thorough-workplan-delegated-pebble.md`, user approved; supersedes the rc2 workplan's Phases 1-3 scope, which are done): every function serves a purpose, parts fit together, nothing is redundant, simple API for new users. Units: A `GOLDEN-01`, `TABLE-SCHEMA-01`; B `DEAD-01`, `CURATION-MOVE-01`; C `ONLIST-01`, `BARCODE-01` (ASK), `SAM-01`, `SEQIO-01`, `TOOLCHECK-01`, `WHITELIST-FOLD-01`; D `VALIDATE-ONCE-01`, `CONFIG-KEYS-01`, `CONFIG-LOAD-01`, `WORKER-SHAPE-01`, `ERRORS-01`, `LAYERS-01`; E `RUNDIR-01`, `CMDGROUP-01`, `FLAGS-01`; F `FIRSTRUN-01`, `HAPPYPATH-01`, `OPENFIRST-01`, `COLNAMES-01` (ASK), `API-FACADE-01`. User decisions 2026-11-17: run root + `--sample` for every post-hoc verb; commands grouped by job; curation code leaves the shipped package; tchem into the environment and `doctor`, quickstart uses `--kb-params auto`. A refactor must leave the golden digests unchanged.
- [x] `FLAGS-01` (2026-11-26, `codex/flags-01`; unit of `API-CONSOLIDATE-01`, Phase E; **BREAKING** (aliases until 3.1.0); **output: none**): `viralscan run --help` lists 16 essential options (`--output --r1 --r2 --transcripts --index --cores --technology --strand --kb-params --whitelist --reference --gtf --fasta --ncbi-accession --cell-calling --resume`); `--help-all` lists all 105 (`build_parser(essential_help=True)` is what `parse_args` uses; the default parser and `scripts/gen_cli_reference.py` still list every option). Hard-removed with no alias (user decision 2026-11-26, `REMOVED_NO_EFFECT` / `REMOVED_VALUES` in `cli/parsers.py`, exit 2 with a reason): `--f1`/`-f1` (nothing read it; also dropped from the run manifest's reference inputs), `--multimap-primary-call`, `--se-threshold` and the `--positive-control-scope virus_key` choice (`RunConfig` still refuses it). The two config-level options keep their default on the namespace (`set_defaults`), so they stay in the run manifest `options` and a run that used only kept flags keeps its `run_fingerprint` (`tests/test_flags_removed.py` pins a digest taken on main). `--se-threshold` did set the exploratory high-burden plot cut-off (not a call or count); it is now fixed at the default 10, so outputs at defaults are unchanged. Renamed with the old spelling as a hidden deprecated alias (rewritten in `parse_args`, `utils.deprecation_message`, removal 3.1.0, dest unchanged): `--programme-min-umi` -> `--programme-min-molecules` (`run`, `rerun programs`), `--hostresponse-min-umi` -> `--hostresponse-min-molecules`, `rerun hostresponse --min-umi` -> `--min-molecules`, `discover run --host-subtract` -> `--host-filter`, `discover run --called-cells` and `translated --cells` -> `--called-cells-file`. List syntax: comma is the one form that works everywhere; `build ref --virus-accessions` now also takes commas (space still works) and `translated --expected-taxa` help names the comma (`;` still works). `--evidence-dir` (paths) stays space-separated. The `--hostresponse-*` and `--programme-*` prefixes already match; no further renames. Defaults unchanged. `docs/cli_reference.md` regenerated; `docs/migration.md` and the CHANGELOG list the removals and the rename table.
- [x] `CMDGROUP-01` (2026-11-26, `codex/cmdgroup-01`; unit of `API-CONSOLIDATE-01`, Phase E; **BREAKING** (aliases until 3.1.0); **output: none**): verbs sit in groups. `check {chemistry,whitelist,run,env}`, `discover {run,collapse,states}`, `rerun {multimap,programs,hostresponse}`, `build {ref,star-index,translated-index}` and a hidden `dev host-loss` (hidden: no help entry; not a supported interface). `run`, `data fetch`, `translated`, `evidence`, `evidence-plot` and `status` stay top-level. Old names (`check-chemistry`, `check-whitelist`, `validate-run`, `doctor`, `discover`, `discover-collapse`, `discover-states`, `rerun-multimap`, `rerun-programs`, `hostresponse`, `build-ref`, `star-index`, `translated-index`, `host-loss`) stay as hidden aliases, print `viralscan: warning: <old> is deprecated; use <new>. It may be removed in 3.1.0 or later.` (`utils.deprecation_message`) and run the same handler. `cli/parsers.py` `COMMAND_GROUPS` is the one table; each builder registers twice (group path and alias). Every handler, `rundir.SAMPLE_VERBS` and `posthoc_record.VERBS` key on the canonical (old) verb name in `args._subcommand`, so post-hoc records keep the old name in `verb`. Judgement calls: `check whitelist` added to the `check` group (the unit text lists three words); `check run` = `validate-run`, `check env` = `doctor`, `check chemistry` = `check-chemistry`, `discover run` = bare `discover` (its own argv fallback keeps `viralscan discover --run-dir ...` working). `docs/cli_reference.md` (generator skips aliases), README, quickstart, `docs/migration.md` (old -> new table), CHANGELOG, vignettes, CI and scripts use the new names; `tests/test_command_groups.py` covers every path and alias.
- [x] `LAYERS-01` (2026-11-26, `codex/layers-01`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): `V3Outputs.viral_summary` is the one path to `results/viral_summary.tsv`; 9 code sites build it from the layout now (`menu` rerun-programs, `run_safety` combined summary, `run.Run.summary`, `scripts/{detection,auto_evidence,evidence_run,gene_programs,umap}`; `run.SUMMARY_TSV` is gone). The rest of the 25 hits in `src` are docs, comments, the output listing and the table-columns schema. Import cycles broken (full module graph: one 23-module strongly connected component before, none of that size after): `virus_grouping` <-> `virus_identity` (`virus_name_for_gene` moved to `virus_catalog`, re-exported by `virus_grouping`); `run_safety` <-> `virus_identity` (new leaf `manifest_io.py` holds `RUN_MANIFEST`, `sha256_file`, `sha256_path`, `write_manifest_atomic`, `record_manifest_block`; `run_safety` re-exports them and imports `virus_identity` at module level); `validation` <-> `translated` (`kallisto_translated_ok`, `MIN_KALLISTO` moved to `validation`, re-exported by `translated`); `anellovirus` <-> `scripts.build_reference` (`genome_as_transcript_gtf` moved to `gtf_reader`; `build_reference` keeps the `_genome_as_transcript_gtf` alias). **Left on purpose:** `artifact_inventory` <-> `run_safety` (`software_identity` is patched on `run_safety` by tests; moving it changes the seam), `reference_gates` main -> `build_reference.measure_host_homology` (a CLI gate calling the build script), `scripts.auto_evidence` <-> `scripts.evidence_run` (worker pair, `WORKER-SHAPE-01` area), and the lazy imports that keep `import viralscan` light (`scripts.*` pulling scanpy/matplotlib, `anndata`/`pandas` in `run`, `menu` verbs). `import viralscan` loads no scanpy, matplotlib, anndata, numpy or pandas, before and after. Golden digests unchanged.
- [x] `COLNAMES-01` (2026-11-26, `codex/colnames-01`; unit of `API-CONSOLIDATE-01`, Phase F; **BREAKING, output column names**; user decision 2026-11-26): six `viral_summary.tsv` columns renamed, no alias possible in a TSV: `background_umis` -> `background_molecules`, `infected_called` -> `infected_called_cells`, `infected_cells` -> `infected_barcodes`, `total_cells` -> `n_barcodes`, `pct_infected` -> `pct_infected_barcodes`, `molecules_unique_to_virus` -> `molecules_unique`. Meaning checked first: `total_cells` is `adata.n_obs` (all barcodes), `infected_cells` counts all barcodes over the threshold, `background_umis` is allocated molecules outside called cells, `molecules_unique_to_virus` equals `molecules_unique` of the virus level in `viral_summary_by_virus`. Renamed in the writer (`scripts/detection.py`), the `compute_stats` keys and their readers (report template, `reference_gates`, `virus_rollup`), `table_columns.json` (`viral_summary.tsv`, `combined_summary.tsv`), the `--detection-threshold` help and `docs/cli_reference.md`, docs, vignettes and tests; local variables keep their names. Left: `docs/plans/*` and old CHANGELOG entries (dated records). New `results/viral_summary_core.tsv` (12 columns, same values, written by the same step; `V3Outputs.viral_summary_core`, `RESULT_FILES`, `table_columns.json`, `Run.summary(core=True)`). `docs/output_reference.md` gains a "Column vocabulary" section; `docs/migration.md` has the old -> new table and a pandas rename; CHANGELOG "Breaking since 3.0.0rc1". **Golden digests** (`tests/integration/golden/tiny_run.json`, regenerated for this rename only): `results/viral_summary.tsv` bce56c15...cdd5 -> 3e417e9c...04c7 and `combined_summary.tsv` 1949274b...05f3 -> 041bb74e...6896 (header only: with the old header restored both hash to the old digest); new file `results/viral_summary_core.tsv` 3199acf2...e4d7; every other digest unchanged. **Needs from the user:** re-pin `docs/output_reference.md` in ViralScan-reproducibility (hash-pinned there; not edited here). Tests: `tests/test_viral_summary_core.py`.
- [x] `RUNDIR-01` (2026-11-26, `codex/rundir-01`; unit of `API-CONSOLIDATE-01`, Phase E; **BREAKING** (aliases until 3.1.0); **output: none**): every post-hoc verb that reads one sample takes `--run-dir <run root>` and an optional `--sample`. Before: `evidence`, `rerun-programs`, `hostresponse` and `host-loss` took one sample directory as `--run-dir`; `rerun-multimap`, `discover`, `discover-states`, `translated` and `validate-run` already took the run root (`discover`, `discover-states`, `translated` with `--sample`); `status` took either. New `src/viralscan/rundir.py` (both ship-scope lists): `resolve_sample(run_dir, sample, sample_dir_ok=)` is the one resolver and reuses `discovery.resolve_sample_dir` (so an unfinished run, no `run_complete.json`, is refused, and several samples need `--sample`); `menu._run_subcommand` calls `use_sample_dir(args)` for `rundir.SAMPLE_VERBS` and the handlers still receive the sample directory in `args.run_dir`, so `scripts/evidence_run.py` and the other bodies are unchanged. Alias: a sample directory as `--run-dir` (those four verbs and `status`) still works and prints `viralscan: warning: --run-dir pointing at a sample directory is deprecated; use --run-dir RUN --sample NAME. It may be removed in 3.1.0 or later.` (`utils.deprecation_message`); a conflicting `--sample` is refused. One freshness guard: `run_safety.require_fresh_output` / `refuse_primary_tree` (REVIEW-FIX-E, no `--output` inside a primary run or sample tree outside `posthoc/`, `--force` included); `discovery.check_output_dir` now delegates its primary-tree rule to it (the message changes to the shared `... is inside the ViralScan run ...`; the empty-or-published rule stays), `menu._require_fresh` and `translated` already used it. Post-hoc records: a root-form call records the resolved sample and hashes its `config.yaml` (as the sample-directory form did). Default outputs are unchanged (`<sample>/posthoc/<verb>/`). Docs: `docs/cli_reference.md` regenerated plus a "Where a post-hoc command finds its run" section, `docs/migration.md`, CHANGELOG, `docs/output_reference.md`, README, three docs examples and two vignettes (the `evidence` examples used an `--output` inside the run, which the guard refuses). **Not done, on purpose:** `rerun-multimap`, `validate-run` and `status` act on the whole run and take no `--sample`; `evidence-plot` and `discover-collapse` read published post-hoc directories, not a run; `open_run` keeps its own sample-or-root rule (stable API). `docs/output_reference.md` is hash-pinned in the reproducibility repo: re-pin after merge. Tests: `tests/test_rundir.py`; `tests/test_evidence_subcommand.py` and `tests/test_discovery.py` adjusted.
- [x] `WORKER-SHAPE-01` (2026-11-26, `codex/worker-shape-01`, finished on `codex/worker-shape-02`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): one worker shape, `run(ctx: RunContext, <rule inputs>, done_file)`; `RunContext` already existed (config + kb layout, `with_cores(threads)` for the rule's threads). Converted: `read_filter`, `host_filter`, `anello_align`, `star_confirm` (their `main(config, ..., n_threads, ...)` became `run(ctx, ...)`, threads read from `ctx.config.cores`) and `hostresponse` (its module-level Snakemake block became `run(ctx, done_file)`); `analysis`, `scautoqc`, `auto_evidence` already had the shape; `fastq_pair_check` is now `run(r1, r2, done_file)` (no run config: it reads the two sample paths from Snakemake's `config`). **Deferred at first, finished below (they had `run(ctx, ...)` at the entry, but the body reads module globals `config`, `output`, `kb`, `identity`, `file`):** `detection`, `multimap`, `umap`, `gene_programs`. `gene_programs.main` is also called by the `rerun-programs` verb in `menu.py`, which sets `gp_script.config` and `gp_script.output`; that verb belongs to `CONFIG-LOAD-01`, so convert it with that unit. Removed 48 `getattr` fallbacks on a typed `RunConfig` (`cellcalling` 14, `detection` 14 (one is the `result_files` lookup, which keeps a plain `getattr` for the dynamic option name), `gene_programs` 13, `sensitivity` 3, `analysis` 1, `evidence_run` 2, `enrichment` 1), each where `RunConfig` has the field with the same default (`DEFAULTS` equals the dataclass default). **Kept, needs the user:** `detection` `getattr(config, "multimap_method", "unknown")` (RunConfig default is `host-conservative`, so removing it would change the manifest value for a config without the key); `getattr(config, "sample", "")` and `getattr(config, "cell_caller_matrix_dir", None)` (`RunConfig` has neither field, so both always take the fallback: dead reads, left for a decision). Tests: `tests/test_worker_shape.py`; `test_anello_star139` and `test_star_confirm` call `run`. Golden digests unchanged. **Finished 2026-11-26 (`codex/worker-shape-02`):** `detection`, `multimap`, `umap` and `gene_programs` keep no module-level run state and no `global` statement. `run(ctx, ...)` unpacks the context and passes `config`, `kb`, `identity` and the accessions path as arguments: `detection.main(config, kb, viral_accessions_file)` (`preprocessing` also returns the identity table; `histogram`, `super_expressor` and `generate_html_report` take `config`, `super_expressor` takes `identity=`), `multimap.define_paths(config, kb)`, `stamp_gene_identity(..., output)`, `final_results(..., config, kb, drop_audit)`, `umap.main(config, kb, identity)` and `umap.umap(adata, genes, config, identity)`, `gene_programs.main(config, output, adata_path, summary_path, done_path, results_root)`. `rerun programs` now calls `gp_script.main(config, str(run_dir), ...)`; it no longer sets module attributes. The once-per-process legacy-control warning in `detection` is a `functools.cache`d function, not a `global` flag. `measure_positive_control` falls back to no identity table (not a module global) when `config.output` is empty; tests that relied on a patched `D.identity` now write `results/virus_identity.tsv` under the run output. The three `getattr` fallbacks stay as decided. Tests: `tests/test_worker_shape.py` covers all 12 workers (no `global`, no module-level `config`/`output`/`kb`/`identity`/`file`). Golden digests unchanged.
- [x] `CONFIG-LOAD-01` (2026-11-26, `codex/config-load-01`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): `RunConfig.load(path)` is the one reader of a run's `config.yaml` (the former `from_yaml`, trusted typed load, same `virus_key` refusal and `output` separator rule); `RunConfig.with_overrides(**kw)` returns a copy through `dataclasses.replace` and then `from_snakemake_config(to_dict())`, so it coerces legacy string booleans and raises the constructor's `ValueError` (an unknown field raises `TypeError`). Switched: `menu._run_rerun_programs` (was raw `yaml.safe_load` plus a dict patch plus `from_snakemake_config`; the `multimap_primary_call` override and the six `--programme-*` flags are now overrides), `menu._run_rerun_multimap` (validation pass and per-sample load; `_apply_rerun_overrides` became `_rerun_overrides`, which returns keywords; it still validates every merged config before copying and exits 2 on a bad override), `menu._run_hostresponse_subcommand`, `discovery` (2 sites), `translated._sample_config` and `RunContext.from_yaml`. Rewritten without an output change: a typed config round-trips through `from_snakemake_config` (every key it reads is a field; `tests/test_config_load.py`). Only difference: a `config.yaml` that is empty or not a mapping now fails with `Config file ... did not contain a YAML mapping.` (exit 2 in rerun-multimap, an error in rerun-programs) where the raw path raised `TypeError` or a missing-key error. **Left on purpose:** `RunConfig.from_yaml` stays as a one-line alias because the Snakemake worker scripts (`scripts/*.py`, 15 sites incl. `evidence_run`) call it and `WORKER-SHAPE-01` owns those bodies; switch them and delete the alias there or after it lands. `menu._write_run_config` (the one writer) is unchanged. Two `tests/test_discovery.py` patches now target `load`. Tests: `tests/test_config_load.py`.
- [x] `API-FACADE-01` (2026-11-26, `codex/api-facade-01`; unit of `API-CONSOLIDATE-01`, Phase F; **output: none**): new `viralscan/run.py` with `open_run(path, sample=None)` and `Run` (`.manifest()`, `.summary()`, `.cells(called_only=)`, `.adata()`), exported from `viralscan`, stable per `docs/api.md` (`tests/test_api_boundary.py`). It resolves a run root or a sample directory through `discovery.resolve_sample_dir` (so an unfinished run is refused) and reads through `pd.read_csv`, `KbCountOutputs` and `anndata.read_h5ad`; it writes nothing (test hashes the tree before and after). `ValueError` wraps `DiscoveryError`; `ERRORS-01` may fold that into one base class. **Vignettes: no import replaced.** The `scripts.*` imports in the CI vignettes are compute helpers on synthetic matrices (`detection.compute_stats`, `detection.check_sibling_crossmapping`, `cellcalling.external_cells` and `CellCallingError`, `hostresponse._virus_presence_label` and two private depth helpers), not run-directory readers, so the facade does not cover them. **Open:** a stable home for `compute_stats` and `external_cells` (and a decision on the private `hostresponse` helpers) before the vignettes can drop `scripts.*`; open as `API-FACADE-02` if wanted. Tests: `tests/test_run_facade.py`.
- [x] `API-FACADE-02` (2026-11-26, split from API-FACADE-01): the six CI vignettes still import `scripts.detection.compute_stats` / `check_sibling_crossmapping`, `scripts.cellcalling.external_cells` / `CellCallingError` and private `scripts.hostresponse` helpers. Give `compute_stats` and `external_cells` a stable public home (re-export, no copy) and decide whether the vignette keeps the private hostresponse helpers; then switch the notebooks. **Done (2026-11-26, `codex/api-facade-02`; output: none):** new `viralscan/compute.py` re-exports the four names (no copy, test asserts identity; `__all__`, `docs/api.md` section, `tests/test_api_boundary.py`). It is a new module because `viralscan.run` reads finished runs and importing `scripts.detection` loads scanpy, which `import viralscan` must not. Vignettes switched: `cell_calling_denominators`, `qc_and_read_evidence`, `specificity_true_negative`. `cell_type_enrichment` and `multimapping_correction` already used public modules. **`host_response_depth_control` keeps `scripts.hostresponse._virus_presence_label`, `_depth_match_indices` and `_depth_alone_auc`:** no public hostresponse entry point returns the label, matching or depth-alone AUROC on a synthetic matrix (the public surface is the CV and null drivers on an `AnnData`), and promoting three private helpers would freeze their signatures. The notebook stays the only caller outside the module. CI notebooks are committed without outputs; unchanged. Tests: `tests/test_api_boundary.py`.
- [x] `SIBLING-UNIQUE-01` (2026-11-26, `codex/sibling-unique`; user decision 2026-11-26; **output: `sibling_crossmap_note` only**): `check_sibling_crossmapping` computes its ratio on `molecules_unique` (from `assignment_columns`) instead of `viral_molecules_total_est`; zero-unique weaker sibling with allocated molecules is flagged as having no unique support; dominant chosen by unique; both zero gives no note; threshold 50 unchanged; note names unique and allocated counts. Without unique counts (no multimap step) it falls back to allocated totals and says so. EBV SRR12682296: 594328 vs 111538 allocated (5:1, no note before) vs 448380 vs 1132 unique (396:1, now flagged). Tests: `tests/test_detection.py`, `tests/test_mech_a_consumers.py`.
- [x] `GOLDEN-01` (2026-11-17, `codex/golden-01`; unit of `API-CONSOLIDATE-01`; test only): `tests/integration/test_golden_outputs.py` compares the deterministic outputs of the tiny run (`completed_run`) with `tests/integration/golden/tiny_run.json`: 14 result tables and gene lists, `combined_summary.tsv`, and `summary.txt` without its `Runtime:` line, by sha256. JSON provenance files carry paths and timestamps and are left out. Two identical runs gave identical digests; a perturbed digest fails the test with the file name. A unit that changes an output on purpose regenerates the file (`VIRALSCAN_UPDATE_GOLDEN=1`) and says so in its row.
- [x] `ROADMAP-01` (2026-11-17, `codex/roadmap-2026-11-17`; docs only): `docs/ROADMAP.md` now opens with the roadmap to 3.0.0 stable: status, the release line (user decision 2026-11-17: `3.0.0b1` for outside laboratories, then `3.0.0rc1`, then `3.0.0`), the consolidation phases A to F (`API-CONSOLIDATE-01`) with acceptance per unit, the beta checklist and owner-only steps, laboratory testing, the science gates G3 to G6 with the default decision rows, the stable release, post-3.0 items, the decisions only the maintainer can make, and risks. The 2026-07 research backlog is kept unchanged as an appendix. Read `RC2-PLAN-01` as the beta line. Pull request triage (recommendation only, nothing closed): #206 is already on `main` (no `strong` tier, `GRILL-DECISIONS-01` exists), so close as superseded; #197 conflicts with `main`, keep for the beta bump; #195 is mergeable, keep until its companion in the reproducibility repo lands.
- [x] `TABLE-SCHEMA-01` (2026-11-17, `codex/table-schema-01`; unit of `API-CONSOLIDATE-01`; docs and tests only, no output change): `src/viralscan/schemas/v3/table_columns.json` pins the column order of the 12 tables a default run writes (11 result tables plus `combined_summary.tsv`). `tests/test_table_columns.py` checks the registry against `docs/output_reference.md` (the `*_called` shorthand counts as documentation); `tests/integration/test_table_headers.py` checks it against the tiny run and fails on an unregistered new table. It found one undocumented column: `viral_loci.tsv` `seqname`, so the page gains a `viral_loci.tsv` section. Not covered: tables only written by an optional arm or a post-hoc verb (`molecule_support`, `gene_program_*`, `strand_qc`, evidence tables); each needs its own run in a later unit. `docs/output_reference.md` is hash-pinned in the reproducibility repo: re-pin after merge. CI found the new `table_columns.json` missing from `config/public_ship_scope.json` (wheel and sdist lists); added. A new packaged file always needs that entry, and `tests/test_ship_scope_tracked_tree.py` catches it only with `PYTHONPATH=.`.
- [x] `CURATION-MOVE-01` (2026-11-17, `codex/curation-move-01`; unit of `API-CONSOLIDATE-01`, Phase B; no runtime change): `hpv_genes.py`, `repeat_merges.py` and their data (`hpv_genes.tsv`, `repeat_gene_merges.tsv`) moved from `src/viralscan` to `extras/viralscan_curation/` (not shipped; data found next to the module instead of through `importlib.resources`). No runtime code imported either module; their only users are the maintainer scripts (`scripts/build_bundled_panel_ref.py`, `scripts/apply_repeat_gene_merges.py`, `extras/build_gene_programs.py`, `extras/build_hpv_reference.py`) and two test files, all repointed to `extras.viralscan_curation` (repo root on `sys.path`). Removed from `pyproject.toml` package data, `MANIFEST.in` and both lists in `config/public_ship_scope.json`; a wheel built from this branch contains neither module. **Open (reproducibility repo):** `analysis/audit_2026-10/repro_A/a08_ebv_chain.py` imports `viralscan.repeat_merges`; it keeps working against the pinned snapshot and needs the new path at the next re-pin. **Not moved, deliberately:** the curation functions inside shared modules (`build_reference.{screen_near_duplicates,reconcile_reference_panel,format_reconciliation_summary,reconciliation_failure}`, `reference_gates.{run_scale_gate,run_build_gates}`, `anello_align.write_star_reference`, `ncbi_fetch.fetch_taxonomy`, `virus_catalog.accession_metadata`): they share private helpers with `build-ref`, and `reconcile_*` have frozen-oracle tests, so each needs its own unit (`CURATION-MOVE-02`) with the golden digests as the guard.
- [x] `DEAD-01` (2026-11-17, `codex/dead-01`; unit of `API-CONSOLIDATE-01`, Phase B; no output change): deleted production code that only tests reached, with the tests that tested only it: `evidence.{extract_viral_reads,viral_equivalence_classes,viral_assigned_keys,coverage_plot_points}`, `multimapping.resolve_cb_umi_molecules`, `chemistry_check.sanity_gate_from_dir`, the `host_filter.filter_fastq_pairs` tombstone and the `host_filter._plain_whitelist` alias (its test now calls `star_run.plain_whitelist`). Checked first: no importer in the reproducibility repo's code (`data/pkg_*` are snapshot copies). **Kept on purpose**, which the audit listed as dead: `molecule_verdict.molecule_rows` (used by repro `scripts/dsr02_validate_call.py` and `tests/test_generate_truth_panel.py`); `anello_align._star_version` (called by production code, not a shim); `sensitivity.negative_result_statement` (documented scalar form with 12 wording tests; delete only with `sensitivity_statement` coverage of the same wording); `detection.build_sensitivity_table` and `certified_viruses` (several gate tests are built on them); `molecule_verdict.best_scores` and `run_safety.restamp_run_complete` (frozen oracles pin them). Those four groups need their tests rewritten first; open as `DEAD-02` if wanted.
- [x] `SAM-01` (2026-11-18, `codex/sam-01`; unit of `API-CONSOLIDATE-01`, Phase C; no output change): new `viralscan/sam.py` holds the one CIGAR parser (`cigar_ops`; replaces six `_CIGAR` regexes in `splice`, `strand_qc`, `competitive_plot`, `anello_align`, `molecule_verdict`, `read_support`), the tag readers (`int_tag`, `tag_value`; replace the `AS:i:` parses in `discovery`, `strand_qc`, `competitive_plot`, `molecule_verdict` and the `evidence`/`star_hostvirus` helpers) and the `samtools view` stream (`view_lines`, `view_fields`; replace the Popen loops in `evidence`, `star_hostvirus`, `splice`, `strand_qc`, `competitive_plot`, `scripts/anello_align`). Only failure types change: `strand_qc` and `competitive_plot` now raise `CalledProcessError`, not `RuntimeError`, when samtools fails; `splice` still raises `SpliceError`. Not merged: the two representative-read rankings (`molecule_verdict.select_representatives` versus the evidence ranking) because that needs a golden-run comparison first; left open as `SAM-02`. Tests: `tests/test_sam_layer.py`.
- [x] `BARCODE-01` (2026-11-17, `codex/barcode-01`; unit of `API-CONSOLIDATE-01`, Phase C; **OUTPUT-CHANGING for `-2` and above, user decision 2026-11-17**): one rule, `utils.strip_gem_group`, drops one trailing `-N` gem-group suffix. Before, `cellcalling._strip_suffix`, `detection`, `discovery` and `translated.normalize_barcode` dropped any `-N`, while `scripts/multimap.strip_10x_suffix`, `multimapping` (two sites) and `enrichment` (two sites) dropped only `-1`. Recorded on `ACGT-2`, `ACGT-10`, `ACGT-1-2`: the two groups differ; on `ACGT-1`, `ACGT` and an inner `-1` they agree, so single-lane 10x runs (and the golden digests) are unchanged. Multi-lane `-2+` runs: multimap and enrichment now join to cell calling by the same key. Tests: `tests/test_gem_group_strip.py`.
- [x] `WHITELIST-FOLD-01` (2026-11-18, `codex/whitelist-fold-01`; unit of `API-CONSOLIDATE-01`, Phase C; **output: none**): the barcode-whitelist preflight (`load_whitelist`, `whitelist_match_rate`, `WhitelistCheck`, `check_whitelist`, `DEFAULT_SAMPLE`, `DEFAULT_MIN_MATCH_RATE`) moved from `whitelist_preflight.py` into `chemistry.py`; `menu._run_check_whitelist_subcommand`, the specificity vignette and the tests import it from there. `viralscan check-whitelist` output recorded before and after on 5 technologies (plain and gzip R1, empty list, bad technology): byte-identical. `whitelist_preflight.py` stays as a 20-line re-export because `tests/_frozen_oracles/frozen_menu_faf5667.py` (frozen) imports it; ship-scope allowlist unchanged. **Not merged:** the preflight `-N` rule (`load_whitelist`: trailing `-N` only) and `chemistry._barcode` (split at the first `-`) disagree on `GGGG-1-2` (and on a suffix like `-T`); they agree on `-1` and bare barcodes. Pinned in `tests/test_whitelist_preflight.py`; the maintainer picks the rule (candidate: `utils.strip_gem_group`). Tests: `tests/test_whitelist_preflight.py`.
- [x] `ERRORS-01` (2026-11-26, `codex/errors-01`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): new `src/viralscan/errors.py` (public, `__all__ = ["ViralScanError"]`, in `docs/api.md`). All 19 package exception classes (the roadmap said 14; the count was stale) inherit it and keep their `ValueError` or `RuntimeError` base. `menu._dispatch` now has one `except ViralScanError` (`_die(str(exc))`, exit 1) around `_run_subcommand`; it replaces the plain `_die(str(exc))` catches for `ViralScanDataError`, `TranslatedError`, `DiscoveryError` (x4) and `RunSafetyError` (x2) in the dispatcher. Kept where raised because their code or message differs: the `evidence-plot` `ValueError` (exit 2), `CalledProcessError` in `translated`, the prefixed `--discover:`, `NCBI download failed:` and `discovery failed for sample` messages, and the helper-level catches outside `_dispatch`. Side effect: a package exception no `_dispatch` path caught before (for example `FoldDesignError`, `CoverageMapError`) now ends as one `ERROR` line and exit 1 instead of a traceback and exit 1 (same code). Tests: `tests/test_errors.py`; `tests/test_api_boundary.py` lists the new stable name. Golden digests unchanged.
- [x] `ONLIST-01` (2026-11-17, `codex/onlist-01`; unit of `API-CONSOLIDATE-01`, Phase C; **bug fix**): `chemistry.onlist_path_or_none` is the one rule for a chemistry's on-list: `None` for Drop-seq and explicit `bc:umi:seq` geometries, and a `ChemistryError` (no `ngs_tools`) always propagates. `anello_align` (`_onlist`, removed) and `discovery.resolve_onlist` caught `ValueError`, which `ChemistryError` subclasses, so without kb-python's `ngs_tools` those two arms silently ran without barcode correction; they now stop with the error. `star_hostvirus.resolve_whitelist` already behaved this way and now calls the helper. Output change only on a broken install (an error instead of uncorrected barcodes); the golden digests are unchanged. Tests: `tests/test_onlist_resolution.py`; `tests/test_star_hostvirus.py` patches `chemistry.onlist_path`.
- [x] `SEQIO-01` (2026-11-18, `codex/seqio-01`; unit of `API-CONSOLIDATE-01`, Phase C; **no output change**, golden digests unchanged): one FASTA reader (`fasta_reader.iter_fasta` / `read_fasta(upper=, unique=)`: plain or `.gz`, blank lines skipped, identifier is the first header token, repeated ids are the caller's rule; `read_fasta(only=)` keeps the old `igv_html` / `splice` rule, where a repeated id outside the wanted contigs is not an error) and one GTF reader (`gtf_reader`: `iter_gtf_fields(exact=)`, `parse_attributes`, `gene_id_of`, `gene_ids`, `gtf_gene_ids`). FASTA merged: `anello_align.iter_fasta` (now re-exported), `reads.read_fasta` (re-exported), `competitive_plot._read_fasta`, `reference_gates.fasta_lengths`, `igv_html.read_genome`, `splice._write_target_genome`, `build_reference._fasta_records`. GTF merged: `analysis.extract_gene_ids` and `virus_identity.gtf_gene_ids` (both now the shared function), `viral_loci.gene_intervals`, `reference_gates.gtf_scale`, `coverage_gene_track.read_gtf_rows`, `igv_html.bed12`, `splice.annotated_introns`, `gtf_normalise._parse`. Characterised on 15 FASTA and 13 GTF edge cases, plain and gz: outputs equal except on malformed input (a `>` line with no identifier now raises `FastaError`, wrapped as `IgvError` / `SpliceError` there, where it raised `IndexError`; a header with leading whitespace is read as a header; leading and trailing whitespace on an `anello` sequence line is dropped; `competitive_plot` and `reference_gates` no longer split a FASTA line on form-feed or Unicode line separators inside a sequence) and `.gz` FASTA now opens in every merged copy. **Not merged, user decision needed:** (1) two GTF attribute rules disagree on real inputs: `gene_id "x"` search (first match; `ref_gene_id "x"` matches; empty and double-space values give no id) in `analysis`, `virus_identity`, `viral_loci`, against the `key "value"` dict parse (last repeat wins; `ref_gene_id` is a separate key; empty and double-space values count) in `reference_gates`, `coverage_gene_track`, `igv_html`, `splice`, `gtf_normalise`; both are kept as `gene_id_of` and `parse_attributes`. (2) A GTF row with ten columns (trailing tab) is kept by the first group and dropped by the second (`exact=`). (3) `strand_qc.load_features` has a third rule (`gene_id\s+"([^"]*)"`, search, empty allowed, a `seqname:start` fallback) and is left alone. Left alone by design: `translated.read_fasta` (raises on a duplicate id, on sequence before a header and on an empty sequence), `ncbi_fetch` and `build_reference` text-based FASTA checks and `_genome_as_transcript_gtf` (keep the whole header line), `discovery._prefixed_fasta`, `star_hostvirus._prefixed_gtf` and `build_reference.index_gtf_by_seqname` (write or regroup lines, no parse), and maintainer scripts outside the package. No FASTA copy hashed its file, so `run_safety.sha256_file` was not needed. New modules are in `config/public_ship_scope.json`. Tests: `tests/test_seqio.py`.
- [x] `EVID-ONLIST-01` (2026-11-10, `codex/ci-fix-after-207`, found by the EVID-COUNTED-01 replay check in the tiny integration run): `_replay_whitelist` read only `kb-python/whitelist.txt`, but kb 0.30 leaves the packaged on-list under its own name (`10x_version3_whitelist.txt`, `10x_version2_whitelist.txt`). So every evidence replay of a named-10x run silently skipped barcode correction while the primary kb count corrected: in the repro `round_2026-11-02`, 59 of 66 kb outputs hold a named on-list and none a `whitelist.txt`, and 107 evidence logs say "Replay barcode correction: disabled". Fix: also read a single `*_whitelist.txt` (two are refused, pass `--whitelist`). **OUTPUT-CHANGING** for every finished evidence replay of a corrected run; covered by the post-hoc evidence rerun stage. Same branch: CI fixes after PR #207 (integration tests pass `--strand unstranded` and `--tchem off`, use external cell calling with `--host-index`, the headline fixture keeps `--infected-min-molecules 1` by user choice 2026-11-10; three host-filter unit tests skip without `ngs_tools`). Tests: `tests/test_evidence_replay_onlist.py`.
- [x] `TOOLCHECK-01` (2026-11-18, `codex/toolcheck-01`; unit of `API-CONSOLIDATE-01`, Phase C; no output change): `validation.missing_tools` is the one `shutil.which` preflight; `star_run.starsolo_barcode_args` is the one STARsolo barcode/UMI argument builder. The builder was `host_filter.starsolo_barcode_args` plus a pasted copy inside `star_hostvirus.align_cmd`; both now call it (`host_filter` and `anello_align` keep the name as a re-export). Recorded on `10xv2`, `10xv3`, `dropseq` with whitelist `None`, `""`, a str and a `Path`: the two copies give the same arguments in the same order; only a `Path` whitelist differed in type (`Path` vs `str`), and the shared builder always gives `str`. Tool check migrated: `host_filter.check_host_filter_tools`, `menu` (`--auto-evidence`, `--star-confirm`, `--host-filter`, `star-index`, `_check_required_tools`), `star_hostvirus` CLI. Every error message is unchanged. Tests: `tests/test_toolcheck_shared.py`. **Not merged:** the message texts (each names its own flag and advice, so one message function would change them); `discovery.check_tools`, `discovery` samtools lookup and `build_reference` `which` checks (not host-filter, own messages and tool sets; open as `TOOLCHECK-02` if wanted); `menu._check_host_filter_tools` and `host_filter.check_host_filter_tools` stay two functions because one calls `_die` (exit) and the other raises `RuntimeError`. `anello_align.align_cmd` and the `scripts/anello_align` arm already take the shared args. No Snakemake script module gains a `__future__` import.
- [x] `CHEM-R1LEN-01` (2026-11-27, `codex/chem-r1len`, found on BC-1 GSE154900, 10x v2 with a 28-cycle R1): `chemistry.classify` read a bare R1 length of 28 as a 12 bp UMI and refused a v2 on-list match. A named on-list now fixes the chemistry; only a TSO/poly-T at a conflicting offset or an R1 shorter than barcode + UMI refuses; `Detection.trailing_bases` records the ignored bases. Real BC-1 R1 now resolves to 10xv2 (94.9 % on-list, 2 trailing). HHV-6B (150 bp, TSO at 26) passed before and after because the adapter fixes the UMI. 10xv3 with R1 >= 28 was never affected. Tests in `tests/test_chemistry.py::TestR1Length`. Review fix: the stricter refusal of any R1 shorter than barcode + UMI (27 bp v3, 24/25 bp v2) and the `trailing_bases`/`umi_len` block change are in the CHANGELOG. Not covered: a `-w` user list still infers 10/12 UMI from a trimmed R1 length alone.
- [x] `VALIDATE-ONCE-01` (2026-11-26, `codex/validate-once-01`, finished 2026-11-26 on `codex/validate-once-02`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): `menu.validate_run_request` is the one pre-output validation of `run` (`errorhandler`, then the typed `RunConfig` probe), and `_dispatch` calls only it. `errorhandler` no longer repeats the RunConfig rules: its `check_numeric_ranges` call and `_check_hostresponse_evaluation` (deleted) were the same functions RunConfig runs, with the same messages and exit 2, so a numeric or host-response fault is now refused once, by `RunConfig`. The per-sample `_build_run_config` in the loop is construction only (it adds the two checks that need the built index: `anello_align` index and the `auto_evidence` viral FASTA) (first pass: it ran the flag rules again; fixed below). `_build_run_config` now passes `emptydrops_fdr` and `knee_min_umi` from `args` when set (the `run` parser has no flag for either, so a CLI run gets the defaults as before; a programmatic caller that sets them is still range-checked, which `errorhandler` used to do). The ordering "stop before the output directory is touched" holds (`STRAND-EXPLICIT-01`). Two visible differences only for inputs with two faults at once or a RunConfig-only fault: the numeric and host-response messages now come after the path, flag-pair and tool checks of `errorhandler`, and the line "All input data has been checked and is correct." is logged only after the RunConfig pass succeeds. Tests: `tests/test_validate_once.py`; `test_config_zero_and_cores`, `test_errorhandler`, `test_hr_entrypoint_contract` and `test_cli_mature` call `validate_run_request` for the rules that moved. **Finished (`codex/validate-once-02`, 2026-11-26):** `RunConfig.from_snakemake_config` is split into `RunConfig.check_options(cfg)` (every rule that depends only on the options; returns the checked typed values as `CheckedOptions`) and the build, which takes `checked=` and skips the rules. `_precheck_run_config` runs `check_options` once and `validate_run_request` returns the result; the per-sample `_build_run_config(..., checked=...)` reuses it, so the flag rules run once per `run`, and the two index-dependent checks (`anello_align` index, `auto_evidence` viral FASTA) stay in the per-sample build. No parsing is copied: the values the rules parsed are the values the build uses. `from_snakemake_config(cfg)` without `checked` (so `with_overrides`, `_build_run_config` without it) still runs all rules. Only visible difference: a direct constructor call with both an `auto_evidence` fault and a numeric fault now reports the numeric one first. Test: `tests/test_validate_once.py` (one `check_options` call for a two-sample `run`).
- [x] `CONFIG-KEYS-01` (2026-11-26, `codex/config-keys-01`; unit of `API-CONSOLIDATE-01`, Phase D; **output: none**): `viralscan run` gains `--emptydrops-fdr`, `--emptydrops-lower`, `--knee-min-umi` and `--cell-caller-rscript`. Each default is read from `viralscan.defaults.DEFAULTS` (0.01, 100, 10.0, `Rscript`; decision row D-CC, no value changed), and `_build_run_config` passes all four from `args` (it already did for fdr and knee). The run manifest records them at their resolved value like every other defaulted option, so an explicit default and an unset flag hash the same and a non-default value changes the fingerprint (`tests/test_config_keys.py`); the ViralScan version is hashed, so no run resumes across versions anyway (CONTRACT-FP-01). `_warn_ignored_flags` names the three emptyDrops flags when cell calling is not emptydrops and `--knee-min-umi` when it is not knee. Deleted `RunConfig.overwrite`, `RunConfig.f1` and `RunConfig.reference`: no reader in `src`, the Snakefile, `scripts`, `tests`, `docs`, `extras` or the reproducibility repo (the only hits are the CLI args, `build_run_manifest` and `_build_kb_ref`, which read `args`, not the config); `from_yaml` drops unknown keys, so an old `config.yaml` still loads, and `_build_run_config` lost its unused `f1` argument. A new `config.yaml` no longer has those three keys. The CLI flags `--f1`, `--overwrite` and `--reference` stay: `--f1` is hashed as a reference input and removed in Phase E (`FLAGS-01`, U17). `emptydrops_lower` has no range check (same as before; `RunConfig` accepts any int); add one only if wanted. `docs/cli_reference.md` regenerated with `scripts/gen_cli_reference.py`. Tests: `tests/test_config_keys.py`.
- [x] `DOC10-DEVNUM-01` (2026-11-10, `codex/doc10-soften-dev-numbers`, user decision 2026-11-10: soften, do not allow-list or register): the repro DOC-10 unmarked-claim gate flagged development-data numbers added by #207 in `CHANGELOG.md` (`PROG-MINMOL-01` BC-1 mixed cut) and `docs/output_reference.md` (`mixed` state: KSHV GSE190558 mixed share by load, beta-binomial result). Both now state the effect without numbers and point at the PLAN rows that hold them. The two strand-QC parameter lines (200 host blocks, 80 % agreement) are allow-listed in the repro instead.
- [x] `FP-BASELINE-01` (2026-11-09, `codex/integration-2026-11-09`, user decision): one mechanism in `run_safety.py` (`_OMIT_AT_DEFAULT`, `_omit_at_default`) leaves 20 options out of the run fingerprint when unset or equal to their `viralscan run` parser default (`programme_min_breadth`, `programme_min_umi`, `programme_latent_min_breadth`, `emptydrops_niters`, `emptydrops_seed`, `multimap_molecule_assignments`, `anello_align`, `anellovirus_gene_ids`, `discover`, `kraken2_db`, `star_confirm`, `star_hostvirus_index`, `tchem`, `tchem_bin`, `tchem_whitelists`, `gene_programs`, `positive_control_gene`, `positive_control_molecules`, `require_positive_control`, `programme_productive_min_molecules`), and leaves `infected_min_molecules` out when it is 1.0 (the pre-INFECTED-MINMOL-02 value, the only hard-coded value; 2.0 is hashed). It replaces `omit_when_default` (RESUME-FP-01) and `omit_at_default` (DISC-FP-BUILD-01). **Finding:** the rc1 manifests on disk stored most of these options at their default, so omitting alone would break them. `_fingerprint_matches` therefore also drops default-valued options from the stored manifest, after checking that the stored hash reproduces. Check on the reproducibility `data/runs` (read-only script running the real `_fingerprint_matches`, stored inputs kept, current version 3.0.0rc1): with `--infected-min-molecules 1`, 79 of 79 manifests at 3.0.0rc1 resume (78 in `round_2026-11-02`, 1 in `round_2026-11-04_target_verdicts`); under the default 2.0, none. The 17 other non-`work` manifests and the 571 `work` manifests are `3.0.0.dev*` and refuse on the hashed `viralscan_version` whatever the options (546 of the `work` ones match on options alone). The task's figure of 125 finished manifests was not reproduced: no count by manifest, sample directory or `run_complete.json` gave it. Tests: `tests/test_fingerprint_baseline.py`. User confirmed 2026-11-09 the `_fingerprint_matches` extension (drop default-valued stored options after the stored hash reproduces).
- [x] `STRAND-EXPLICIT-01` (2026-11-09, `codex/strand-explicit-5p`, user decisions Q1/Q1a 2026-11-09; builds on `KBPARAMS-01`): **BEHAVIOUR-CHANGING.** `run` without `--strand` now stops (exit 2) before the output directory is touched unless tchem confirms a 3' chemistry: status `agree`, verdict `match`, layout starting `10x 3'` or `Drop-seq` (`kbparams.is_confirmed_three_prime`; `-x 10xv2` names 3' and 5' libraries alike, so the name cannot decide). 5' layouts, tchem off or unavailable, tchem `disagree`, and a missing detection block all need an explicit flag. The error prints the `kbparams.recommend_kb_parameters` strand advice per sample (reuses the recorded detection and tchem call; no pilot, so a lone tchem strand reads `review`). Confirmed 3' keeps today's behaviour (no flag = unstranded under pinned kallisto); `--strand auto` stays opt-in and unaffected. `--resume` rule: skipped when the manifest records a strand (the fingerprint check then reports any mismatch) or when `log/kb.done` exists for every unconfirmed sample; refused only when kb would rerun. No counts change for runs that pass the flag; finished runs record their strand in the manifest, so they are unaffected. The non-forward-stays-`review` rule of `KBPARAMS-01` is unchanged. Pending `DEF-02`. Tests `tests/test_strand_explicit.py` (12); help and `docs/cli_reference.md` updated. **User to confirm:** Drop-seq is treated as 3' (assumption); a forced `-x` whose detector failed has no block, so it also needs the flag.
- [x] `KMER-SCREEN-SPEED-01` (2026-11-10, `codex/kmer-screen-speed`, found by the KBPARAMS-01 trial): `build-ref`'s near-duplicate screen (`kmer_sharing.near_duplicate_pairs`) called `np.isin(host, viral_union)` once per host record, and each call re-sorts the whole viral k-mer union, so the cost grew with host records times union size. A full-host build with 372 viral accessions ran 3 h with no end; EBV + human (465,770 records) did not finish in 31 min. It now uses a binary search (`_shares_any`) against the sorted union; the result is identical (`tests/test_panel_kmer_sharing.py::test_shares_any_matches_np_isin`; 2,000 real host records agreed). Measured after the change: EBV + human, 465,770 records, screen 912 s, 0 pairs; most of that time is `canonical_kmers` over the 1.4 GB FASTA, not changed here. Not measured: the 372-accession build after the change, and the gain on EBV alone (the old run never finished). No default or output changed.
- [x] `KBPARAMS-01` (closed 2026-11-30, DOCS-DRIFT-02 audit 2026-11-30: the last "Open:" note, the slow near-duplicate screen, was fixed by `KMER-SCREEN-SPEED-01`; the full-host re-timing is `FIRSTRUN-KB`, the manifest and fingerprint gaps are `KBPARAMS-02`) (2026-11-09, `codex/kbparams-guide`, user request: "make function that can guide parameters for kb python automatically"): `src/viralscan/kbparams.py::recommend_kb_parameters(r1, r2, pilot_rates=None)` returns `-x`, `-w` and `--strand` for one sample, each with a status (`accepted`, `review`, `needs_flag`, `conflict`), notes and the evidence. Sources: the built-in detector (`chemistry.detect`), `tchem` (`tchem.second_opinion`) and optional strand pilot rates (`strand.infer_strand`). A value is `accepted` only when every available signal agrees; a chemistry disagreement gives no `-x`/`-w`; a strand disagreement falls back to `unstranded`. **Default `run` behaviour and fingerprint keys are unchanged; `run --kb-params auto` (opt-in, default `off`) uses the advice (2026-11-10).** Tests: `tests/test_kbparams.py` (12). Real-data trial (read only, tchem 0.1.0, 4 libraries): EBV 3' v2 with its recorded pilot, all three accepted; KSHV 3' v3, HHV-6B 5' v1/v2 and HSV-1 Drop-seq agree on `-x`/`-w` between detector and tchem; their strand is `review` for lack of a pilot (HHV-6B: tchem `reverse`). tchem `--emit kb` refused HHV-6B (reads as an immune-receptor library) and Drop-seq (confidence medium), so the geometry comes from the JSON report, not the emit command.
  - User decisions 2026-11-10 (AskUserQuestion): (1) a non-forward strand is `accepted` when pilot and tchem agree (the reverse-lost-57% warning is dropped from the status; repro F-020 stays a known risk); (2) `tau` 0.8 confirmed from `src/viralscan/strand.py:17`; (3) wired as opt-in `--kb-params auto`: fills `-x` when absent, and `--strand` when absent or `auto`, running the pilot per sample; (4) any status except `accepted` stops the run with the notes. Tests: `tests/test_kbparams.py` (14). Trial 2026-11-10 (scratchpad, not committed): EBV SRR12682296, first 2M read pairs, EBV-only kallisto index (a host+EBV `build-ref` stalled 3 h in the near-duplicate k-mer screen, and a direct host `kb ref` ran over 1 h in `Splitting genome`; both stopped). `run --kb-params auto` set `-x 10xv2` (97.3 % on the list), piloted strand (forward 1.0, reverse 0.1, unstranded 1.1 %; host reads unmapped, so rates are low), chose `forward`, and `kb count` ran with them. The trial found and fixed one bug (`_resolve_auto_strand` now returns the rates). The run then stopped in `analysis` for lack of the bundled viral annotations (`viralscan data fetch`), unrelated. Open: the near-duplicate screen scales with the host record count, not the viral count, so `build-ref` is very slow with a full host.
- [x] `RESUME-FP-01` (2026-11-09, `codex/resume-fingerprint-fix`): `--resume` refused ('run fingerprint does not match') for runs started before `--reference-host-species` and `--programme-productive-min-molecules` existed, because both were hashed into the fingerprint. `reference_host_species` (default None) joins `omit_when_unset`; it is a label, but stays hashed when set so explicit runs keep their fingerprint (excluding it would change theirs). `programme_productive_min_molecules` has default 1, not None, so a new `omit_when_default` drops it at 1 (or None); >= 2 still changes the fingerprint (it changes calls). No output change. Test: `tests/test_resume_fingerprint_unset_keys.py`.
- [x] `HOSTFILTER-ONLIST-01` (2026-11-09, `codex/starsolo-hostfilter-onlist`, user decision 2026-11-09 in the approved plan): **OUTPUT-CHANGING.** In the two-step STAR host filter, named 10x chemistries now pass STAR the bundled barcode on-list instead of `--soloCBwhitelist None`; Drop-seq and custom `bc:umi:seq` geometries keep `None`; an explicit `-w` still wins. Before, `--host-filter starsolo --host-index` with no `-w` gave STAR no list (STAR 2.7.11b: `None` = all cell barcodes allowed), so the raw GeneFull matrix used by two-step cell calling carried uncorrected barcodes. `host_filter._starsolo_filter` now calls `star_hostvirus.resolve_whitelist` (explicit, else `chemistry.onlist_path`, gunzipped by `star_run.plain_whitelist`). Called cells in two-step runs change. The 22 finished runs in repro `round_2026-11-02` that used `--host-filter starsolo` without `-w` need host filter + detection rerun; the rerun needs the user's approval and was not run. The STAR-versus-kb barcode join loss was not measured. Docs: `docs/cli_reference.md` `-w` row. Tests: `tests/test_host_filter.py::TestStarsoloFilterWhitelist`.
- [x] `INFECTED-MINMOL-02` (2026-11-09, `codex/infected-min-molecules-2`, user decision recorded in the approved plan): `infected_min_molecules` default 1.0 -> 2.0, so a cell counts as infected with a virus only with >= 2 summed allocated molecules. `detection_threshold` (1), `detection_min_cells` (1) and `hostresponse_min_umi` (10) are unchanged. **OUTPUT-CHANGING**: `pct_infected`, `infected_cells`, `infected_called`, `infected_subthreshold_*`, enrichment, UMAP, report text and `auto_evidence` rows. Finished runs need a detection rerun (needs the user's approval; not run). The effect on infected-cell counts is NOT measured; only the sample-level effect (36 -> 20 detected rows) was. No post-hoc verb reapplies the rule: `rerun-multimap` copies the stored `config.yaml`.
  - Assumption for the user to confirm (maintainer's assistant): resume is explicit. The `--infected-min-molecules` parser default is now the concrete `DEFAULTS` value (2.0) and the option left `omit_when_unset` in `run_safety.py`, so every new manifest hashes it. A run dir made before this change has no key and refuses `--resume` with the existing "run fingerprint does not match" message (`Options that differ: --infected-min-molecules`). Pass `--infected-min-molecules 1` to keep the old rule, or start a fresh output dir.
  - Tests: old 1-molecule fixtures in `test_detection.py`, `test_cellcalling.py` and `test_headline_denominators.py` pin `infected_min_molecules=1.0` (they test denominators, not the rule); new tests cover 1 vs 2 molecules, the fingerprint and the refused resume. `test_em_global_residue_pinning.py` holds unchanged (residue total about 2.6 passes the sample screen, no cell reaches 1).
  - Docs: `cli_reference.md`, `faq.md`, `results.md`, `api.md`, `output_reference.md` (hash-pinned by the repro repo; re-pin there).

- [x] `PROG-KSHV-ORF50-IE-01` (2026-11-09, `codex/kshv-orf50-ie`, user decision 2026-11-09): KSHV ORF50 (RTA) is `kinetic_class` `immediate_early` (was `early`, PMID 24453964) in `gene_programs.tsv` and `extras/build_gene_programs.py`; the `reactivating` state is labelled exploratory in `docs/output_reference.md` and `docs/faq.md`. Evidence: three abstracts call ORF50/RTA the master regulator of the latency-to-lytic switch; PMID 24453964 (PMC3894221) calls its 8 h stage immediate early and lists ORF50 at 8 h in a Dox-induced RTA system; no source names an ORF50 class. KSHV now has a productive immediate-early marker, so `reactivation_reachable` is true and `n_cells_reactivating` is a number, not `not_applicable`. **OUTPUT-CHANGING for KSHV programme calls** (ORF50-only cells move from `indeterminate` to `reactivating`; other states unchanged); existing runs change only through `rerun-programs`, which needs the user's approval and was not run. TSV edit is the ORF50 row only (the generator needs the NCBI cache and gitignored GTFs, absent here). Weakness: a presence-based `reactivating` call is weak, because lytic cells carry low ORF50 and ORF57 is also an 8 h gene. The held-out gate (repro `PROG-16`) is not part of this change. `docs/output_reference.md` is hash-pinned by the repro repo (re-pin needed). Tests: `tests/test_gene_programs_audit4.py` (`TestKshvOrf50ImmediateEarly`; KSHV moved out of the no-IE and not-applicable cases).
- [x] `MULTIMAP-ALIGN-01` (2026-11-09, `codex/multimap-name-align`, review R1 findings #3 and #10): `scripts/multimap` matched the kb h5ad to `barcodes.txt` / `genes.txt` by position with a length-only check, and `read_ec` dropped transcripts missing from the t2g or `genes.txt` without a trace. New `align_adata_to_text_files` reorders the h5ad by name (barcodes after the `-1` strip) to the text-file order, logs how many rows and genes moved, and raises when the name sets differ. `read_ec` now raises `ValueError` with counts and examples for a transcript index beyond `transcripts.txt`, a transcript missing from the t2g, or a t2g gene missing from `genes.txt`; ECs that list no transcripts are counted in a warning. Not changed: the P1-01 rule that gene-less ECs are skipped in `_resolved_gene_tuple` (pinned by `test_geneless_and_absent_ecs_are_skipped_not_empty_sets`), and no new `molecule_audit` field (the count-audit schema is unchanged). Output effect: none when the h5ad and text files agree (same kb run); runs where they disagree now stop or are reordered, and runs with a t2g or `genes.txt` mismatch now stop. Rerun class: `rerun-multimap` for any run that hits either. Tests: `tests/test_multimap_name_align.py`.
- [x] `CELLCALL-PCT-01` (**decision (a) implemented 2026-11-09, `codex/integration-2026-11-09`**: `run` refuses `--cell-calling none` or `knee` with `--host-index` (exit 2, `menu.errorhandler`); `rerun-*` paths are not guarded; `tests/test_cellcalling_pct_infected.py` now pins the refusal; `docs/cli_reference.md` regenerated (hash-pinned in the repro repo, re-pin there); options (b) and (c) below are dropped) (2026-11-09, `codex/cellcalling-percent-infected`, review R1#2b/#4/#5/#11; blocked on a user decision, no behaviour change): denominators checked in `detection.compute_stats`. **`none`**: every barcode of the kb matrix is a called cell, so `pct_infected_called` = `pct_infected` = infected / all barcodes, empty droplets included. That is the documented, deliberate all-barcode report. **`knee`**: `pct_infected_called` divides by the knee set, which is sensitivity-only and warns; `pct_infected` stays all-barcode. **Bug found:** with `--host-index` and `none` or `knee`, `host_cells` stays None (it is set only for emptydrops or external), so the AUD3-03 NA guard does not fire. The kb matrix of a two-step run holds only barcodes with a non-host read, so `pct_infected`, `pct_infected_called` and `viral_molecules_per_10k_est` read 100 % / 10000 with no `denominator_note` (test `test_two_step_none_has_no_host_denominator_note_today`). Fix options (user choice, the headline rate changes): (a) refuse `none`/`knee` when `--host-index` is set, with a message; (b) write NA plus `TWO_STEP_DENOMINATOR_NOTE` for the all-barcode and called rates (the comparable rate is NA too, so the row has no rate); (c) take the denominator from STARsolo `GeneFull/raw` barcodes (millions, a different number from the kb all-barcode one). R1#4 (`evidence_tier` over all barcodes while `detected` uses called cells), R1#5 (comparable floor reads the selected multimap matrix) and R1#11 (`is_cell` = FDR or knee, `lower` 100, floor 200) are not denominators of `none`/`knee`; they stay as policy items for the detection batch. Tests: `tests/test_cellcalling_pct_infected.py` (pins current behaviour; edit it with the decision). Rerun: detection only.
- [x] `HOSTRESP-RAW-01` (2026-11-09, `codex/hostresponse-rawcount`, review R1#6): `hostresponse._detect_and_normalize` decided raw versus normalised from the top-left 100x100 block (integer and max > 10), so raw counts with a quiet corner skipped normalisation with a warning only. It now checks every stored value (sparse `X.data`): negative or nonfinite values raise; all-integer means raw and is normalised (a maximum <= 10 logs a WARNING); any non-integer value means normalised, skipped with a WARNING. The positive threshold (`hostresponse_min_umi` 10), seeds and constants are unchanged. Output-changing only for inputs the old rule misclassified; rerun class: hostresponse only. Tests in `tests/test_hostresponse_warnings.py`.
- [x] `PROG-ZEROEV-01` (2026-11-09, `codex/programme-zero-evidence`, review R3 F6): `run_one` gives no row to a cell that is `indeterminate` with 0 breadth on all four breadth columns, so `gene_program_summary.tsv` `n_cells_total` and `n_cells_indeterminate`, and `selected_productive_breadth_median` / `selected_latent_breadth_median`, are over cells with marker evidence, not over the called cells scored (`n_called_cells`). Per-state counts of `productive`, `latent`, `mixed`, `reactivating` and the selected-layer counts are unaffected. No code computes a fraction from `n_cells_total`, so nothing is wrong, only under-labelled. Real run (GSM5725695 `combined_off`, KSHV): `n_cells_total` 2,574 of 5,690 called cells; productive 1 is 0.039 % of `n_cells_total` but 0.018 % of `n_called_cells`. Pinned by `tests/test_gene_programs.py::test_run_one_prunes_zero_evidence_cells_so_summary_totals_are_evidence_cells`. **User decision 2026-11-09: option 1, keep the evidence cells and rename** (was: which cells belong in: which cells belong in `n_cells_total` / `n_cells_indeterminate` (keep evidence cells and rename; count every scored called cell; or count only cells with virus molecules from layer 1)). Done on `codex/programme-zero-evidence-rename`: `n_cells_total` -> `n_cells_with_evidence`, `n_cells_indeterminate` -> `n_cells_indeterminate_with_evidence`, values unchanged, no alias (the report template and tests were the only readers in the package). `docs/output_reference.md` (hash-pinned in `config/public_ship_scope.json`, needs a re-pin in the repro) now has both rows, the median scope note and `n_called_cells` as the full denominator. Rerun class: programme rerun only (`rerun-programs`), no kb or STAR step.
- [x] `GRILL-DECISIONS-01` (2026-11-04, `codex/grill-decisions-2026-11-04`, user: approve all): the package side of the 2026-11-04 decisions. No `strong` tier in 3.0 (`TIER-01`, `TIER-02`); no-host denominator NA with a reason (`MECH-F`); zero host-barcode overlap warns (`AUD-13` B-10); no demotion before G5 (`REF-08`, `ANDET-02`); licence working position (`REF-05`); bundled-cache wording (`REF-11`, `DOC-01`); OPS drafts accepted (`OPS-01`, `OPS-02`); row notes for `CAT-41`, `ANDET-04`, `ANELLO-15`; `MECH-E` back to `[~]`. Each change is noted in its own row. **Next up:** the user items `REL-15` contacts, the Zenodo DOI and the legal glance.
- [x] `LOD95-DEPTH-01` (2026-11-09, `codex/lod95-depth-na`, user decision 2026-11-09 option a: NA, not a new denominator. For `index_kind` virus_only or `gene_identity_source` unavailable, `lod95_per_10k`, `depth_sufficient`, `depth_only_sufficient` and `lod_interpretation` are `NA` / not certifiable with a note naming the reason, `informative_negative` is false (blocker `depth-not-certifiable`), `lod95_molecules` is unchanged, combined-index runs are unchanged, LOD band constants untouched. Second user decision 2026-11-09: `expected_molecules_at_1_per_10k` and `p_detect_at_1_per_10k` are `NA` under the same reason; `docs/output_reference.md` updated (needs re-pin). Finished virus-only runs need a detection-only rerun to refresh `sensitivity.tsv`). Was: review R1 #2 and R3 F1): `detection.py` passes `sum(adata.X)` over all barcodes as the LOD95 `depth`. Under a virus-only index that is the viral total, so `lod95_per_10k`, `depth_sufficient`, `depth_only_sufficient` and `lod_interpretation` are per 10k viral molecules, not per 10k host molecules (the `sensitivity.py` yardstick). `lod95_molecules` does not depend on depth. Under any index the sum also counts empty droplets. Blocked on a user decision: the correct denominator is impactful (options in the PR report). `tests/test_lod95_depth_gate.py` pins current behaviour and changes with the decision. Detection-only rerun when fixed.
- [~] `PROG-MIXED-VETO-01` (2026-11-03, `codex/prog-mixed-veto`, found by the KSHV GSE190558 repro runs; user decisions Q1-Q12 2026-11-03, below): the `mixed` state is load-driven. `_decide` turns `productive` into `mixed` when any latent marker not flagged `induced_in_lytic` (only K12 is) has >= 1 molecule (`marker_min_umi` 0, `latent_min_breadth` 1). In heavily lytic cells LANA/vCyclin/vFLIP reach one molecule by depth alone, so the mixed share rises with load: GSM5725696/-97 twostep, called cells, 13-20 % mixed at 100-500 KSHV molecules and 66-73 % at >= 2,000 (repro `analysis/round_2026-11-02/kshv_gse190558.md`, `scripts/kshv_programmes_by_load.py`, commit e65db16 on `codex/round-2026-11-02-kshv`). Productive + mixed together is stable (97-99 % of barcodes >= 500 molecules), so the split, not the lytic call, is the problem. BC-1 (PROG-18) shows the same threshold-on-a-continuum effect for PAN + K4. Options for the user: (a) a veto that scales with load (latent markers must carry a minimum share of the cell's KSHV molecules, not 1 molecule); (b) a molecule floor on vetoing latent markers only (`--programme-productive-min-molecules` already exists for productive markers; its >= 2 default failed its gate in `PROG-MINMOL-01`, run on these same libraries); (c) flag more latent markers `induced_in_lytic` (biology-backed for LANA/ORF73 is weaker than for K12; needs a citation per marker); (d) keep the rule and report `productive` + `mixed` together as "lytic programme present" in `gene_program_summary.tsv` and the report. Any change alters KSHV (and possibly EBV) calls, so it needs the held-out check in repro `PROG-16` before it becomes a default.
  - Decisions (user, 2026-11-03 grilling): target = a load-aware veto, a binomial test per cell (veto only when P(X >= k | N, p0) < alpha, k = latent-veto molecules, N = the virus's molecules, alpha 0.01 per cell, p0 = median per-cell latent share in cells with >= 2,000 molecules of GSM5725696/-97, frozen before any held-out run). Catalogue columns `mixed_veto_rule` (`any` default) and `mixed_veto_p0`, run config `programme_mixed_veto_alpha`, override `--programme-mixed-veto {catalogue,any,binomial}`. Ships off for every virus; KSHV opts in only after the held-out gate (repro: GSE184257 Set 3 then Set 2, GSM5725698 early check, GSM5725695 regression only, HSV-1 unchanged; criteria pre-registered in the repro before any run). EBV later, on its own evidence. Release (`v3.0.0rc1`) is not blocked.
  - `[x]` PR A (this branch): `gene_program_summary.tsv` gains `n_cells_lytic_programme` (= `n_cells_productive` + `n_cells_mixed`; productive alone where latency is unobservable) and `gene_program_cells.tsv` gains `lytic_programme` (productive or mixed; blank on no-model placeholder rows), added in `scripts/gene_programs.main` after `run_one` so the B23 frozen oracle is untouched. `docs/output_reference.md` marks `mixed` as load-driven; the report template gains the column (its gene-programme section is still not wired into the render context, a pre-existing gap). No call changes: on GSM5725697 twostep the first 10 cell columns are byte-identical to the 5b419d4 output. Suite 5,350 passed, 16 skipped; mypy clean.
  - `[x]` PR B (`codex/prog-mixed-veto-binomial`): load-aware veto behind `--programme-mixed-veto {catalogue,any,betabinomial}` and `--programme-mixed-veto-alpha` (run and `rerun-programs`; unset keeps the `--resume` fingerprint). Per-virus fit in the new packaged `src/viralscan/data/gene_program_vetoes.tsv` (user choice 2026-11-03: a separate file, because regenerating `gene_programs.tsv` needs panel inputs absent here). N = the cell's unique-layer molecules over every gene of the virus, computed in `run_one` only when the rule is on; the B23 oracle is untouched. **Q6 reopened (user, 2026-11-03):** the approved binomial test (p0 = median share 0.004167) failed the training check: KSHV latent-veto counts are 57.5x overdispersed, so it flagged 42 of 135 heavy lytic cells and the mixed share still rose with load (13-16 point gap). Replaced by a one-sided beta-binomial test; MLE on the same 135 cells (unique N >= 2,000, GSM5725696/-97 twostep): mean 0.007365, rho 0.006506 (repro `scripts/kshv_fit_veto_p0.py`). New gate (Q13a, unique-layer bins [15,100) vs [500,inf), <= 10 points) on the training libraries: `any` gaps 68 and 49 points, `betabinomial` -0.3 and -4.7 (pass); mixed 1,699 -> 99 and 1,993 -> 311, lytic totals and latent calls unchanged, GSM5725695 unchanged (repro `scripts/kshv_veto_training_gate.py`, `_kshv/veto_training_gate/`). KSHV ships the fit with rule `any`. Summary gains `mixed_veto_rule`, `mixed_veto_mean`, `mixed_veto_rho`, `mixed_veto_alpha`.
  - `[ ]` Held-out gate (repro): pre-registration note, then GSE184257 Set 3 (then Set 2) and GSM5725698 with `--programme-mixed-veto betabinomial`; KSHV opts in only if it passes.
- [x] `EVID-COUNTED-01` (2026-11-09, `codex/evidence-counted-filter`, review R2 findings #1 and #3): `molecule_support.tsv` and `read_support_summary.tsv` covered every extracted molecule, so host/virus-ambiguous reads (weight 0 under `host-conservative`) entered `n_molecules`, `fraction_pass_all_gates`, `n_human_equal_or_better` and `known_artefact`, while `molecule_verdict`, strand QC and splice count only `counted` molecules. Now `counted` is a column (any member read with `assigned_weight > 0`) and the summary scores counted rows only (new `n_molecules_not_counted`). Replay whitelist was inferred from file presence; `run_evidence` now calls `check_replay_matches_matrix` and stops when the primary left `output.unfiltered.bus` but the replay has no on-list, or when a counted replay barcode is not in the primary matrix barcodes. Rerun class: post-hoc `viralscan evidence` only for `read_support_summary.tsv` and `molecule_support.tsv`; no kb rerun, `molecule_verdicts` unchanged. Not done: R2 #2, #4-#19. Tests: `tests/test_read_support.py::test_uncounted_molecule_is_flagged_and_left_out_of_the_summary`, `tests/test_evidence_replay_check.py`.
- [x] `EVID-DECISIONS-01` (2026-11-09, `codex/evidence-decisions-2026-11-09`, user decisions on review R2 rows 5, 6, 11). (#5) `interpretation_flags` `host_homology` reads `host_best_all` (was `not_assessed`) when the alignment QC has host rows but no virus/target row; `not_assessed` stays for no molecules or nothing aligned; the BLAST sample cannot turn it back into `not_flagged`. (#6a) BLAST fractions (`low_complexity`, `host_homology`, `related_virus_competition`, `within_group_ambiguity`) divide by all queried reads, no-hit reads included (`evidence_run` passes the sampled count from `blast_sampling.json`); `interpretation_flags.tsv` gains `n_queried` and `n_hit`. (#6b) `ambiguous_fraction` keeps weight-0 reads; no change, pinned by a test. (#11a) annotation match stays exact; no change, pinned by a test. (#11b) `spliced_molecules` counts a junction only if its motif is canonical (GT-AG, GC-AG, AT-AC, either strand as `motif_of` defines) or it matches an annotated intron exactly; `splice_summary.tsv` gains `unique_junctions_excluded_noncanonical` and `molecules_excluded_noncanonical`, `junctions.tsv` gains `counted_in_spliced_molecules`. Rerun class: post-hoc evidence rerun only (`viralscan evidence`, `--blast` for the BLAST fractions, `--splice` for splice), no `kb count`. Changes `interpretation_flags.tsv` (`host_homology` status, BLAST fraction values, two columns) and `splice/` outputs (`spliced_molecules`, two summary columns, one junction column). Hash-pinned in the repro: `docs/output_reference.md` needs a re-pin. Tests: `tests/test_evidence_review_batch2.py`, `tests/test_splice.py`.
- [x] `EVID-REVIEW-02` (2026-11-09, `codex/evidence-review-batch2`, review R2 items 2, 4, 5, 6, 8, 10, 11). Fixed: #8 `--dedup` now sets the BAM behind `read_start_profile.tsv` only (`dedup_layers`; the UMI BAM had replaced it, so `markdup` and `none` did nothing); #10 `read_start_entropy`, `read_start_gini` and `max_50bp_window_fraction` use the 5' start (reverse reads: rightmost reference base), as the profile does. No defect: #2 (every method but `host-conservative` gives host/virus-ambiguous reads a share above zero in `multimapping.py`, pseudocount > 0, so `counted` agrees with the primary matrix; pinned by a test; EM and sibling weights are still replayed as `len(target)/len(distinct)`, which only affects the unused weight value). Skipped, user decision needed: #4 (should weight-0 reads' host AS enter the molecule verdict? changes S), #5 (what `host_homology` should read when no target-reference alignment exists, a new flag rule), #6 (BLAST fraction denominators and which reads enter `ambiguous_fraction`), #11 (junction match tolerance and whether non-canonical junctions count as `spliced_molecules`). Rerun class: post-hoc evidence rerun only (`viralscan evidence`), no `kb count`; changes `alignment_qc.tsv` (three columns, reverse-strand references), `interpretation_flags.tsv` (`coverage_hotspot`, `eve_or_integration_like_hotspot`) and, for `--dedup markdup|none`, `read_start_profile.tsv`. Tests: `tests/test_evidence_review_batch2.py`.
- [x] `REF-CACHE-HASH-01` (2026-11-09, `codex/refcache-hash`, review R4#2): `fetch_host_cdna` reused a cached Ensembl cDNA or GTF on `.exists()` alone, so a truncated download was reused silently. Now reuse calls `_verify_cached_download`: it compares the file with the sha256 in its `.retrieval.json` (written at first fetch) and raises `RuntimeError` on a mismatch or a missing receipt. It never re-downloads over an existing file. `_download` writes to `<name>.part` and renames, so a broken stream leaves no file at the cache path. Affects future rebuilds only: finished runs and built indexes are untouched. Old caches without a receipt now fail with a delete-to-refetch message. Tests: `tests/test_refcache_hash.py`. Repro re-pin needed for `src/viralscan/scripts/build_reference.py`.
- [x] `PLAN-HYGIENE-02` (2026-11-04, `codex/plan-hygiene-2026-11-04`, user: "finish all those in parallel, gate off"): stale
  pointers fixed before the parallel lanes start. `DISC` umbrella closed; `EVID` next pointer updated; nine backlog-reconciliation
  pointer rows closed (their open members keep their own rows); `REL-06` blocker text updated. No code change.
- [~] `EVID` (2026-11-03, user approved Milestone A after a Codex + Biomni plan review): move the repro read-level checks into
  `viralscan evidence` as post-hoc outputs that never change a completed run. Rows in `WP4M` below. EVID-00..05 merged
  (PRs #188, #189, #191, #192, #194, #196); EVID-06..08 blocked on the held-out set; EVID-09 later.
- [x] `DISC-FP-BUILD-01` (2026-11-09, `codex/discovery-fingerprint-build`, review R3 F2 and R4 fingerprint audit): the discovery fingerprint hashed the static `__version__`, so after a code fix a same-argument rerun returned "nothing to do" with the old outputs. `fingerprint_inputs` now also holds `build_sha256` (from `software_identity()`), which changes with any package file; `viralscan_version` stays. **This invalidates every existing discovery fingerprint**: all 185 finished discovery outputs in the repro (182 in `data/runs/work/disc12_run_2026-10-23/out`, 3 in `discovery_ebv_2026-10-21/r10`; provenance records 3.0.0rc1 builds and 3.0.0.dev1) now refuse a same-output rerun without `--force`. Their files stay valid. Run-fingerprint audit: `reference_host_species` (None default) joined `omit_when_unset` and `programme_productive_min_molecules` is omitted at its default 1, so no run dir on disk (125 manifests checked, none holds either key) is refused by `--resume`; a set value still changes the fingerprint. Left alone (not clear cases): 17 other options hash a default and are absent from 10-56 of the 125 manifests (older run dirs that already fail `--resume`): `programme_min_breadth` 2, `programme_min_umi` 0.0, `programme_latent_min_breadth` 1, `emptydrops_niters`, `emptydrops_seed`, `multimap_molecule_assignments`, `anello_align`, `anellovirus_gene_ids`, `discover`, `kraken2_db`, `star_confirm`, `star_hostvirus_index`, `tchem`, `tchem_bin`, `tchem_whitelists`, `gene_programs`, `positive_control_gene`/`_molecules`, `require_positive_control`. Omitting them at default would reopen resume only for dirs written before each option, and would break dirs written after it. The hashed `viralscan_version` is a version-bump hazard. Both need a user call. Tests: `test_fingerprint_follows_the_package_build_not_the_static_version`, `test_reference_host_species_and_default_min_molecules_keep_the_plain_fingerprint`.
- [x] `PROG-MINMOL-01` (2026-11-03, `codex/prog-minmol`, user decision: count a productive marker only at >= 2 molecules, validate before default): new `programme_productive_min_molecules` (`--programme-productive-min-molecules`, also `rerun-programs`; `call_cell_programme(productive_min_molecules=)`) gates productive breadth only; latent breadth and `min_umi` unchanged; 1 = any nonzero (so fractional allocated values still count). `min_umi` was not reusable: it floors every marker, latent included. **Default stays 1**: the gate failed. Read-only evaluation at 1 -> 2 (cells; states prod/latent/mixed/reactivating/indeterminate; indeterminate counts are not comparable because cells with zero breadth after the floor are pruned): KSHV GSM5725695 latent 1/2478/0/-/48 -> 0/2479/0/-/2 (stays latent); KSHV GSM5725696 lytic 4709/1043/1699/-/187 -> 2384/3599/1379/-/265 (productive+mixed 84% -> 49% of 7638 called cells); GSM5725697 lytic 3065/1231/1993/-/196 -> 1497/3189/1536/-/262 (productive+mixed 84% -> 47%); BC-1 GSM4682311 twostep 0/2357/605/-/15 -> 0/2857/105/-/7 and combined_off 0/2889/288/-/88 -> 0/3138/39/-/28 (mixed cut 83-86%, as wanted); EBV SRR12682296 81/431/135/7/1382 -> 36/482/84/0/1172; HSV-1 SRR8315713 9/0/0/-/436 -> 0/0/0/-/341 (all productive calls lost); HPV16 HN18 has no programme model (all zero). Fails the lytic-majority and HSV-1 checks: lytic KSHV cells with a single-molecule marker become `latent`. Revisit only with a depth-aware or marker-specific threshold (PAN/K4 only) validated on a lytic control; eval script in scratch only, rerun with `rerun-programs --programme-productive-min-molecules 2`.
- [x] `PROG-KSHV-MARKERS-01` (2026-11-03, `codex/kshv-markers`, user approved; found by the KSHV GSE190558 repro runs): KSHV productive set gains PAN (`HHV8_gs01`, misc_RNA, no CDS), K4, K3, ORF52 (class and time from PMID 24453964 Table 1; PAN also PMID 8876232) and drops ORF37 (0 unique molecules even in lytic libraries; `polya_capture=unknown` was rejected because it makes `latent` unreachable for the whole virus). New optional catalogue column `induced_in_lytic` (true for K12): flagged markers still count for `latent` but no longer veto `productive` into `mixed` (`_decide(lat_veto=)`). Catalogue regenerated; only KSHV rows and the new column change (KSHV group labels renumber). Held-out validation is tracked in the repro under `PROG-16`. 2026-11-03 follow-up: `curation/panel/cat28_panviral_marker_check.tsv` regenerated from the new catalogue (CAT-28 script, 77 markers: 41 matched, 16 unmatched, 20 accession_mismatch); #181 left it stale and the repro staleness test failed on the re-pin. PAN (`HHV8_gs01`) reports unmatched because panviral has no such gene.
- [x] `TCHEM-5P-01` (2026-11-03, `codex/tchem-5p`, found by the HHV-6B SRR20710641 repro run): `tchem.compare` returned `no_call` for 10x 5' v1/v2 (no kb command, name does not match `10xv2`), so default `--tchem auto` stopped every 5' run. It now compares the report's `layout.geometry` (R1 `b[N]u[M]`) with `chemistry.cb_umi_geometry(-x)`: equal is `agree`, different is `disagree`. Without a geometry it keeps the by-name rule, else `no_call`. Strand is not compared (`compare` has no run strand). Test: `tests/test_tchem.py::TestCompare::test_layout_without_kb_command_compares_report_geometry`.
- [x] `BUILDREF-HOSTDUP-01` (2026-11-03, `codex/buildref-hostdup`, found by repro run `cat08_hpv11`): `build-ref --host human` on Ensembl 116 cDNA failed with `Exact duplicate sequences ... ENST00000604066.1 and ENST00000630556.1`. `_check_reference_structure` now takes `viral_identifiers`; with it, exact duplicates among host records pass and are logged as a count (kallisto 0.51.1 indexes identical targets as one equivalence class, checked on a 3-target FASTA). Viral-viral and viral-host exact duplicates still fail. Without the set (viral-only FASTAs, low-complexity gate) behaviour is unchanged. Test: `test_exact_duplicates_among_host_records_pass_but_viral_ones_fail`.
- [x] `TCHEM-DROPSEQ-01` (2026-11-02, `codex/tchem-dropseq`, user decision, found by the HSV-1 SRR8315713 run): `tchem.compare` returned `no_call` for Drop-seq (tchem layout `Drop-seq` has no kb command), so the default `--tchem auto` stopped a run with `-x dropseq`. It now returns `agree` when the layout name and `-x` match after lower-casing and dropping punctuation. Every other layout without a kb technology stays `no_call`. Test: `tests/test_tchem.py::TestCompare::test_layout_without_kb_command_agrees_only_by_name`.
- [x] `PLAN-SPLIT-EXP-01` (2026-11-02, `codex/plan-split-experiments`, user decision: experiment work lives only in the reproducibility repo): 64 open experiment rows
  (64 row blocks, 62 IDs) moved to the repro `PLAN.md`; the list is in "Moved to the reproducibility tracker". `SCAUTOQC-01` split: code stays, its real-data gate is repro `SCAUTOQC-01-RUN`.
  `CLAUDE.md` "Sibling repository" now names these rows. No code or test change.
- [x] `PLAN-RECON-01` (2026-11-02, `codex/plan-recon`, user: finish the package before analysis): open rows checked against the code. Closed: `SENS-CORR-02`, `ANDET-04` (opt-in). Stale notes corrected: `CAT-41`, `DOC-01`, `DEF-08`, `MECH-E`. Package code still open without a user decision: `AUD3-02-OPEN` (closed in `codex/aud3-02-calibration`). Open on a user decision: `REF-13` CDS normaliser, `DEF-04`, `SCAUTOQC-01` defaults, `DLIST-02`, `CAT-30`, `DOC-10`, `PATHS-01`, and `CAT-04` (the `iciHHV6_possible` flag is name-based by design and pinned in `test_panel_integrity_contract.py`; a real test needs a ciHHV-6 carrier library or a new data-driven rule). Every other open row needs real data, the cluster, the network or maintainer infrastructure. Decision batch (user, 2026-11-02): `DEF-04`, `CAT-04`, `PATHS-01` (#164), `REF-13` (#165), `DLIST-02` (#167) and `CAT-30` closed; `DOC-10` docs pass done (#166), gate goes in the repro at the next re-pin; `SCAUTOQC-01` waits on the user's SRR8315713 run.
- [x] `HOSTLOSS-IT-01` (2026-11-02, `codex/hostloss-starsolo-it`, HANDOFF open item from `REVIEW-FIX-E`; test only): `tests/integration/test_host_filter_star.py::test_host_loss_on_a_real_starsolo_run_and_its_primary_tree_guard` runs `viralscan run --host-filter starsolo` on the tiny fixture (STAR genome from `host.fasta`, `--tchem off`), then `host-loss` on that sample: the default output lands in `posthoc/host_loss/` (D15 0/1), and `--output` under `<sample>/results/` or the run root is refused, `--force` included, with nothing created. Disabling `refuse_primary_tree` makes it fail. The STAR genome build moved to a `_star_genome` helper shared with the SW-07 test.
- [x] `SIGTERM-GROUP-01` (2026-11-02, `codex/sigterm-group`, HANDOFF open item from `REVIEW-FIX-D`): the process-group forwarding in `menu._run_snakemake` moved to `run_safety.run_in_group` (own session, SIGINT/SIGTERM forwarded to the group, SIGTERM exits 143, `check`/`capture_output` like `subprocess.run`). `kb ref` (`build_reference._run_kb_ref`) and the `--strand auto` pilot (`strand._kb_pilot`) now use it, so a SIGTERM during the index build or pilot no longer orphans kb/kallisto. STAR and other native tools still use `subprocess.run`. Tests: `tests/test_run_lifecycle.py` (existing SIGTERM test now runs through the helper, plus a capture/raise test); kb-ref test patches moved from `subprocess.run` to `run_in_group`.
- [x] `CORES-AFFINITY-01` (2026-11-02, `codex/cores-affinity`, HANDOFF open item): the `--cores` clamp in `errorhandler` uses `len(os.sched_getaffinity(0))` (the CPUs this process may use, e.g. a Slurm allocation) and falls back to `os.cpu_count()` where the call is missing (macOS). Before, a job given 8 of 24 CPUs kept `--cores 24`. Test: `tests/test_config_zero_and_cores.py::test_cores_clamped_to_affinity_not_node`.
- [x] `REVIEW-FIX-E` (2026-11-02, `codex/posthoc-safety`, review follow-up; no analysis-output change): `rerun-multimap` validates the merged config (`RunConfig.from_snakemake_config`) before copying, exits 2 on a bad override, and `--multimap-em-tol` / `--multimap-em-max-iter` are checked at parse time; right after the copy it restamps the READMEs NOT FINISHED and deletes the copied `artifact_inventory.json` / `combined_summary.tsv`; on a v1/v2 source it drops `log/analysis.txt`, `log/found_genes.txt` and `plots/SuperExpressor_*` from the copy. `run_safety.refuse_primary_tree` (called by `require_fresh_output`, so every post-hoc verb, `--force` included) refuses an `--output` inside a run (a `run_manifest.json`) or sample tree (`config.yaml` plus `kb-python/`, so a bare project `config.yaml` does not count) outside `posthoc/`; `evidence` calls it too, except under `results/evidence/` (auto-evidence's home). `hostresponse --force` copies the old tree to `.<out>.prev` and restores it if the run raises; `too_few_shared_barcodes` now exits 1 (status row kept; the old outputs are not restored in that case). `auto_evidence` removes `results/evidence/<genus>/` folders (those with `evidence_manifest.json`) of genera no longer detected. Tests: `tests/test_posthoc_safety.py` (8, all fail on main); `tests/test_evidence_subcommand.py` outputs moved under `posthoc/`.
- [x] `REVIEW-FIX-D` (2026-11-02, `codex/run-lifecycle`, adversarial-review fixes, no analysis output changed): `run` takes `<out>/.viralscan.lock` (O_EXCL, pid+host; stale same-host pid replaced with a warning; atexit release) before the output dir is touched, so a second `--resume`/`--overwrite` is refused; READMEs are stamped NOT FINISHED right after `prepare_output_directory` (before chemistry blocks, NCBI fetch, index build, strand pilot); `--resume` runs `snakemake --unlock` first; `_run_snakemake` starts snakemake in its own session and forwards SIGINT/SIGTERM to its group (SIGTERM exits 143); `.<name>.tmp` crash litter and the lock do not count as content or inventory; a file as `--output` or an unwritable parent is a `RunSafetyError`; `summary.txt` Runtime is cumulative over finished attempts; `--resume` keeps the first `chemistry_detection`/`tool_binaries` and appends `resume_attempts`; README log hint fixed; unreachable `resume and overwrite` check deleted. Tests: `tests/test_run_lifecycle.py`; `menu.subprocess.run` patches in `test_posthoc_layout.py`/`test_rerun_multimap.py` became `_run_snakemake` patches. Not done: a stale lock from another host needs a manual delete; a symlink-loop `--output` still raises from `Path.resolve`.
- [x] `REVIEW-FIX-G` (2026-11-02, `codex/cli-errors`): `menu.main()` catches `OSError`/`EOFError` (truncated gz, directory given as a file, unwritable path) and prints one `ERROR  <msg>` line, exit 1; the traceback shows only with `--verbose`. `translated-index` checks `--proteins-dir` and `--host-mask` before the PalmDB download. Tests in `tests/test_cli_mature.py` (3 of 5 CLI cases and the translated check failed on main; `-o <file>` and `-t <dir>` already exit cleanly there, covered by another fix).
- [x] `REVIEW-FIX-F` (2026-11-02, `codex/validate-inventory`): `validate-run` reads every `results/artifact_inventory.json` it finds (outside `posthoc/`) and checks each listed file against the sample directory: missing is `inventory_artifact_missing`, a different sha256 is `inventory_hash_mismatch`. Before, a deleted `count_audit.tsv` or a truncated `per_cell_viral.tsv` still gave ok=true. Runs with no inventory (layout v1/v2) are not flagged. Test: `tests/test_validation.py::test_validate_run_checks_inventory_artifacts`.
- [x] `REVIEW-FIX-A` (2026-11-02, `codex/allocation-science`, user approved the output changes): (1) `em-cell` falls back to the equal split per EC: an EC whose genes have no cell-local unique support stays out of the cell fit and is split equally even when the cell has support elsewhere (before, any support elsewhere let the sample prior decide it); a cell with no support anywhere is unchanged. (2) `host_viral_ambig_fraction` = mixed / (unique viral + mixed) from `counts_unique` and `counts_host_viral_ambiguous`, no clamp, NA only at a zero denominator. (3) `_headline_totals` reads `counts_unique` through `get_layer`. (4) `rerun-multimap` swap rewrites `uns["multimap_diagnostics"]` `method`, `model_scope`, `max_iter`, `tolerance` and drops EM-only blocks. (5) `load_barcodes` raises on a `-1` collision; new `count_audit.tsv` column `offlist_barcode_molecules`. Tests: `tests/test_allocation_science.py`.
- [x] `REVIEW-FIX-C` (2026-11-02, `codex/verdict-consumers`): `read_support_summary.tsv` `n_human_equal_or_better` now counts molecules carrying the `human_equal_or_better` flag (was `not gate_competitive`, which also counted host-only and unaligned molecules); `cell_type_enrichment` raises `ValueError` when two distinct obs barcodes collide after the `-1` strip; `support_fraction` builds `set(obs_names)` once. S unchanged by user decision (frozen protocol): host-only and unaligned molecules stay outside S, now stated in the `tier_measures` docstring and `docs/results.md`, pinned by a test (S=0.5, 99 host-only, 1 unaligned). Tests in `test_read_support.py`, `test_detection.py`, `test_tier_measures.py`.
- [x] `REVIEW-FIX-B` (2026-11-02, `codex/config-zero-and-cores`): an explicit 0 for `emptydrops_lower` / `hostresponse_stab_min_prob` is kept (`x or DEFAULT` became an absent-test in `RunConfig` and in `hostresponse`'s menu defaults). `check_numeric_ranges` (CLI `errorhandler` and RunConfig) now rejects `emptydrops_fdr` outside (0,1), `emptydrops_niters`, `hostresponse_n_stab_iter`, `hostresponse_top_n_genes` < 1, and `knee_min_umi` <= 0 (`knee_cells` takes log10 of every barcode at the floor, so 0 would give log10(0)). `emptydrops_lower=0` and `stab_min_prob=0` stay valid. `--cores` above `os.cpu_count()` logs a WARNING and is clamped. Tests: `tests/test_config_zero_and_cores.py`.
- [x] `REVIEW-FIX-H` (2026-11-02, `codex/deps-and-pair-check`): dependency drift. `scanpy>=1.10` (base and `scautoqc` extra; `umap.py` uses `mask_var=`, which needs it) and `use_highly_variable=True` replaced by `mask_var="highly_variable"`; scAutoQC UMAP flag columns fill NaN with `"None"` on any pandas; `scautoqc.py` copies the QC array sctk may mutate; `cellcalling.py` wraps `mmread` in `csc_matrix`/`coo_matrix` (scipy 1.20 returns `coo_array`); `sctk` only for `python_version < '3.12'` (numpy-groupies build fails on 3.12; `--scautoqc` already dies with an install hint when sctk is missing); `uv.lock` regenerated (scanpy 1.9.8 -> 1.11/1.12). Same PR: `fastq_pair_check` rule (`scripts/fastq_pair_check.py`, parallel to `kb_count`, no dependency on it) counts R1 and R2 reads, fails the run with `R1 has N reads, R2 has M` when they differ (kallisto exits 0 and drops reads when R2 is shorter), and writes `log/fastq_pair_check.json`; it is a `rule all` target, not a `multimap` input, so an old run resumes without rerunning multimap; with its raw FASTQs deleted it writes `"pairs": null` instead of failing. One R1/R2 pair per sample, so no multi-file handling. Checks the raw `sample1`/`sample2`.

- [x] `ALIAS-LAYERS-01` (2026-11-01, `codex/drop-alias-layers`, user approved the output change): the four duplicate layers `counts_original` (= `counts_unique`), `counts_corrected` (= `counts_ambiguous_allocated`), `counts_combined` (= `X`) and `counts_host_viral_selected_sibling_weighted` (= `..._equal`) are no longer written by `scripts/multimap.py` or the `rerun-multimap` swap (the swap also deletes stale copies in an old h5ad). One helper, `utils.get_layer`, returns the canonical layer and falls back to the old name; `multimapping.summarize_multimap_evidence` (was the only reader of `counts_corrected`) and `menu._swap_multimap_layer` use it, and `sibling-weighted` now maps to the `_equal` host-viral layer. `X` and every other layer are value-identical. Docs: layer table, `v3_counting_contract.md`, `migration.md`, CHANGELOG. Tests: swap and evidence readers on an old-style h5ad, a new run writes none of the four; `tests/_frozen_oracles/*` untouched. Ten scripts in the reproducibility repo read these names from h5ads that already exist and keep them, so they are unaffected until they read a new run.

- [x] `FINDABILITY-01` (2026-11-01, `codex/output-findability`, on top of `codex/layout-v3`): run `README.txt` and each sample `README.txt` are written at run start (NOT FINISHED) and rewritten at completion, with version, fingerprint, enabled-option files only, how to read a negative and a safe-to-delete list (`outputs.RESULT_FILES`, `safe_to_delete()`); `report.html` file table generated from the same registry; `docs/output_reference.md` has a full multimap-h5ad layer table; `summary.txt` runtime footer idempotent on `--resume`; `run_safety.require_fresh_output` guards `host-loss`, `rerun-programs`, `hostresponse` (new `--force`), `rerun-multimap`, `translated`; `--run-dir` help says run root vs sample dir. Not changed: `discover`/`evidence` (own publication-aware guards). No layer dropped. **Open (user):** alias layers `counts_original` and `counts_combined` are never read and could go; `counts_corrected` is read by `multimapping.py` and the `rerun-multimap` swap (switch them to `counts_ambiguous_allocated` first); `counts_host_viral_selected_sibling_weighted` is a copy of `..._equal`.

- [x] `CLI-EXIT-02` (2026-11-01, `codex/cli-exit-codes`, adversarial-review follow-up to `CLI-MATURE-01`; no analysis-output change):
  malformed `run_manifest.json` (non-object top level, wrong-typed `options`/`input_fingerprints`/`input_paths`, bad
  `field:index` keys) is now a `validate-run` issue, not a traceback; an unwritable `--json PATH` (`doctor`, `validate-run`,
  `check-chemistry`) and a missing `evidence-plot` directory print one error and exit 2. Flag errors that were exit 1 now exit 2
  (`--cores 0` and the other numeric ranges, `--cell-calling external` without its file, the `--star-confirm`/`--discover`/
  `--auto-evidence` combinations, `--r1`/`--r2` count mismatch, `build-ref` without `--host`/`--virus-accessions`, now checked
  before the tool preflight). `run` now applies RunConfig's own validation (`_precheck_run_config`) right after `errorhandler`,
  before the chemistry sniff, the output directory and any NCBI download; it used to raise a traceback after them.
  `--ncbi-accession` with `-i`/`-t`/`-f1` exits 2. New `_warn_ignored_flags`: one WARNING for `--ncbi-email`/`--ncbi-api-key`
  without `--ncbi-accession`, `--host-fasta`/`--viral-fasta` without `--auto-evidence`, `--multimap-*` with
  `--no-multimapping`, `--multimap-em-*` with a non-`em-*` method, `--emptydrops-*` when cell calling is not emptydrops.
  Not flagged: `--umap-n-neighbors`/`--hvg-*` without `--umap` (the QC step uses them regardless). Tests: `tests/test_cli_mature.py`.

- [x] `RUN-CORRECT-01` (2026-11-01, `codex/run-correctness`, adversarial-review fixes, no analysis output changed): cell-type enrichment
  strips a one-sided `-1` barcode suffix instead of dropping cells; `--gene-programs` with `--no-multimapping` is a usage error (exit 2);
  `write_loci` and `write_cell_type_enrichment` delete a stale `viral_loci.tsv` / `cell_type_enrichment.tsv` when a rerun yields none;
  `rerun-multimap` skips `<sample>/posthoc/` and stamps `layout_version` = `LAYOUT_VERSION`; `kb_count` prints the tail of
  `kb_count.log` when kb exits non-zero; the `.snakemake/log` hint names the working directory's `.snakemake` (snakemake runs in the cwd).

- [x] `MOLVERDICT-01` (2026-11-01, `codex/molecule-verdict-unaligned`, user approved the output change): `molecule_verdict._parse_molecules`
  skipped unmapped records before keying the molecule, so `unaligned` was never emitted and unmapped reads were missing from
  `reads`/`counted`. Unmapped records (flag 0x4 or RNAME `*`, not supplementary) now create or join their molecule without a
  score. Output change: `molecule_verdicts.tsv.gz` gains `unaligned` rows and row order follows the first scored-or-unmapped
  record; `tier_measures` `n_excluded_unaligned` becomes non-zero and the support fraction can move (a molecule counted only
  through an unmapped read). The B18 frozen oracle (faf5667) still holds on every case without unmapped reads; the three
  unmapped cases are pinned to explicit rows. Tests `test_a_counted_unmapped_read_is_an_unaligned_molecule`,
  `test_unmapped_cases_keep_unaligned_molecules`. **Open (user):** pinned repro evidence dirs stay self-consistent (per-dir
  manifest hash), but any evidence re-run changes these bytes; re-pin after.

- [x] `LAYOUT-V3-01` (2026-11-01, `codex/layout-v3`, user-approved breaking moves before 3.0.0 stable): `LAYOUT_VERSION` 3
  (supported 1, 2, 3). `log/analysis.txt` -> `results/analysis_genes.txt`, `log/found_genes.txt` -> `results/found_genes.txt`,
  `plots/SuperExpressor_*.{tsv,json}` -> `results/superexpressor/`, in-run `hostresponse/` -> `results/hostresponse/`;
  `discover`/`translated` default to `<sample>/posthoc/<verb>/` (rerun-multimap stays run-level: it copies the whole run).
  Paths are defined once in `outputs.py` (`SAMPLE_LAYOUT`, `V3Outputs`, `analysis_genes_path`/`found_genes_path` with v1/v2
  fallback); `rerun-multimap`/`--resume` copy the old gene list forward. New `<sample>/README.txt`, run `README.txt` and
  `results/artifact_inventory.json` (`artifact_inventory.py`, written by `write_run_complete`). Docs tree synced.
  Decision: `kb-python/`, `read_filtered/`, `host_filtered/`, `star_hostvirus/` stay at the sample root, not
  `intermediate/` (~200 path strings, frozen oracles, kb staging shell block; `kb-python/` holds the matrix users load).
  **Open (user):** the `output-reference-doc` row of `analysis/v3_artifact_inventory.tsv` in the reproducibility repo pins
  `docs/output_reference.md` to a commit; re-pin it there after this merges (three fields: commit, sha256, `git show` command).
  Note: CI integration `TestManifestRunWithoutGtf` still read `log/analysis.txt`; it now uses `analysis_genes_path`.

- [x] `CLI-MATURE-01` (2026-11-01, `codex/cli-mature`, PR A of the CLI maturity batch; user approved scope): `main()` maps Ctrl-C to exit 130;
  declining the `--reference` prompt and post-parse flag-combination errors exit 1 and 2 (usage errors); `--cores/-c` is the
  primary thread flag on `star-index`, `translated-index`, `translated`, `discover` (`--threads` kept as alias, same dest);
  `translated-index --output/-o` (`--out-dir` alias); `--verbose/--quiet` mutually exclusive everywhere; `--version` and the
  Python >= 3.10 guard run before heavy imports (entry point is now `viralscan.__main__:main`); plain usage off a TTY or with
  `NO_COLOR`; bare `viralscan` prints help to stderr, exit 2; `docs/cli_reference.md` subcommand list is generated. Skipped:
  `evidence_run._die` (own copy, exit 1), grouped subcommand help. No analysis output changed.

- [x] `HELPERS-01` (2026-11-01, user-approved scope; `codex/shared-helpers`): one definition of the shared helpers, no output change.
  `utils.open_maybe_gzip` / `to_int` / `to_float` (`evidence` re-exports them); nine inline gzip-or-open copies and the
  `evidence`/`discovery`/`whitelist_preflight`/`read_filter`/`host_filter` imports now use it; `star_run.plain_whitelist` gains
  `name=` and replaces the copies in `discovery` and `scripts/multimap` (same bytes and file names); `hostresponse` uses
  `run_safety.sha256_file`. Deleted: `utils.load_config`, `anello_align.read_accession_tsv`. Left alone: `evidence` replay
  whitelist copy (text mode, so CRLF would change), `evidence._fasta_digests` (a sequence digest, not a file hash),
  `gzip.open(..., "rt")` calls on always-gzip files. The `write_json` duplicate left with `reference_strategy`.
  `reference_strategy.py` and its three test files left the package (user decision) for the reproducibility repo
  (PR `codex/reference-strategy-move`); the package keeps no importer of it.

- [x] `REPO-SPLIT-4E` (2026-10-27, batch 4e of REPO-SPLIT-01, tracker §18 D61-D77): the package tree keeps package work only.
  Removed here after a byte compare with the reproducibility repo (D65): `.living/findings` (31), `.living/log` (92),
  `.living/HANDOFF_*`, `last-session.md`, `outputs/reviews` (11), 12 `docs/plans` (the 4 cited plans stay), `docs/handoffs`,
  `docs/superpowers`, `PUBLICATION_READINESS_EXECUTION.md`, `skillpacks`, `.github/prompts`. `.living/decisions.md` and
  `learnings.md` keep package and shared entries (experiment entries live in the repro copy). This file keeps open rows,
  section headers, the shared sections and `CAT-31`; the full pre-4e file is frozen at
  `provenance/PLAN_archive_2026-10.md` in the repro. Rehearsed with `audit/rehearse.sh 4e` (0 vanished / 0 regressed).

- [x] `DISC-17` (2026-10-27, repro PR #12 `codex/disc17-metrics`): `scripts/disc12_metrics.py` run on the published DISC-12
  outputs, 182/182 arms ok. The user ratified the five docstring ambiguities ("do all above"). Truth came from each primary
  run's `adata_multimap.h5ad` `counts_unique` layer (= the `unique` rows of `molecule_assignments.tsv.gz`), not from
  `rerun-multimap`, which has no `--multimap-molecule-assignments` flag and cannot run on the pre-`multimap.done` primary
  runs (the earlier row text was wrong). Outcome: rule 2 `none` for every DB/configuration (the covid positive is capture-only
  and its panel is never reached), rule 1 `not_assessed`, rule 3 `not_assessed` (spike-in only), rule 4 reported; no default
  changes proposed. DISC-13 constants stay `calibrated: false`. Tables: repro `docs/plans/disc12/{truth,metrics_2026-10-27}/`.
- [x] `DISC-18` dropped (user, 2026-10-27 grilling Q2): re-rendering `report.html` after discovery would break layout v2,
  and `candidates.tsv` / `candidate_states.tsv` already carry the content; no discovery report page.
- [x] `DISC-19` (2026-10-27, user grilling Q1/Q3/Q5): DISC-12 closed under its frozen rules. Rule 2 found no `k` (the
  capture-only covid positive never reaches its panel), so by the protocol `prioritized` stays unbuilt: the state,
  `PRIORITIZED_MIN_GROUPS` and `discover-states --k` are removed (unreleased since rc1), and Kraken2-only taxa stay
  `observation`. Rule 1 `not_assessed`: the 0.05/4 defaults stay, labelled not calibrated. Test
  `test_kraken2_alone_is_always_observation`. Results note with the fenced no-covid preview (k = 1648 at 0.05/4): repro
  `.living/findings/disc12-benchmark-result-2026-10-27.md`.
- [x] `DISC` Kraken2 cell-resolved taxonomic discovery: plan approved 2026-10-21 (all nine §16 decisions). **Closed 2026-11-04 (PLAN-HYGIENE-02):** package work done; DISC-12 closed under DISC-17/DISC-19; `DISC-12-HH` and `DISC-13` continue in the repro tracker. The "Next" note below is historical.
  `DISC-R1` (grouping perf) done. `DISC-09` (R2: provenance, fingerprint, publish, resume) done. `DISC-R5` (per-UMI rule: deepest-consistent) done. `DISC-R6` (polyA/T trim before Kraken2) done. `DISC-R7b` (Kraken2 defaults 0.05 / 4) done. `DISC-01` (R3: discovery env, doctor profile) done. `DISC-10` (R4: real-Kraken2 integration test) done. `DISC-11` (R7: `discover-collapse` rank views) done. `DISC-R8` (minimal `candidates.tsv`) done. `DISC-R9` (docs: `docs/discovery.md`) done. `DISC-R10` (EBV real-data validation, 3 arms) done. `DISC-R11` (close-out) done. Defaults 0.05 / 4 confirmed by the user after R10 (2026-10-22). Next: push and PR (user); then `DISC-12`.
- [~] REVIEW-C (WP-3): coverage-map code/fixtures pass; real-directory qualification pending.
  - 2026-11-02 split: the package code and fixtures are done; the real-directory qualification moved to the repro tracker as `REVIEW-C-RUN`. Flip this row to `[x]` when that row closes.
  - Note: real Track A BAMs (`VIRUS|U31784.1`) vs a bare-accession GTF gave `annotation_mismatch`;
    `resolve_reference_annotation` now also accepts `ACC` for viral-class references only and
    records `annotation_seqid` / `annotation_seqid_normalised` in the coverage-map JSON.
- [~] `COVMAP-01` (2026-10-21, `codex/spq-coverage-map`): the evidence step's `coverage.raw_vs_deduplicated.png` is replaced by
  scPathoQuant-style coverage maps (`plot_coverage_maps` in `src/viralscan/evidence.py`, following
  `spq.visualization.viz.generate_coverage_maps`): per viral reference and BAM layer (`raw`, `deduplicated`) a `bamCoverage` bigWig,
  the GTF `gene` rows converted by BEDOPS `gtf2bed`, `make_tracks_file`, the same ini edit (labels on, grey becomes green) and
  `pyGenomeTracks` at 200 dpi, written as `<ref>_coveragemap.<layer>.{png,pdf}`. Two extras per layer: `<ref>_coveragemap_competition.<layer>`
  (one coverage track each for `unique`, `other_virus` and `host_competing` reads, classified from each read's `SA` partners, since the
  competitive BAM keeps no secondary alignments) and `<ref>_coverage_stacked.<layer>` (matplotlib stacked histogram, sqrt y-axis, packed
  gene track). New tools: `pygenometracks`, `deeptools`, `bedops` in the optional `environment.coverage.yml` (doctor `--profile coverage`, not `FULL_TOOLS`: CI libmamba could not co-solve them with `bustools=0.45.1` (hdf5 1.14.3 vs mpich/mvapich) and `r-base=4.5.3` in `environment.yml`, so they were moved out, as discovery did); the plot is diagnostic and a
  failure only logs a warning. Cross-virus multimapping is not drawn: Track A evidence BAMs have 0 secondaries because the pinned code
  (97a64f6) predates `AUD3-04` (`--secondary=yes`); see `AUD3-G3-EVIDENCE`. Interactive multimap functions (option C) are deferred.
  STAR/STARsolo BAMs (`codex/spq-coverage-map-star`, option A): STAR writes no `SA`; when the target's records have `NH`>1 and no `SA`,
  the target's multimapper QNAMEs go to a file, one `samtools view -N` pass collects their other records, and the same precedence
  applies (any `HOST|` partner, else another `VIRUS|` contig, else unique; same-contig hits stay unique). Streams records; memory is the
  multimapper QNAME set. Tested on a synthetic NH/HI BAM.
  **Open (package):** layout review by the user, a `environment.coverage.yml` solve in CI.
  2026-11-04 (`codex/lane-p2-docs`): the CI solve is added as `.github/workflows/coverage-env.yml` (micromamba solve of `environment.coverage.yml`, then `pyGenomeTracks`, `bamCoverage`, `samtools` and `gtf2bed` start; runs on PRs that touch the file, weekly, and by hand). Not triggered here. Open (package): the user's layout review only.
  **Moved 2026-11-02 to the reproducibility tracker as `COVMAP-01-RUN`:** a pyGenomeTracks run on a real library beyond HHV-6B AF157706.1. Flip this row to `[x]` when the package items and that row close.
  2026-11-08 (`codex/plan-note-covmap-2026-11-08`, merged 2026-12-12): repro `COVMAP-01-RUN` closed (job 25956750, EBV GSM4796271, package 13ea776; three raw-layer PNG panels inspected, PDFs present; repro `analysis/round_2026-11-08/reconciliation.md`). Raw layer only: the deduplicated layer and host competition are not shown. Still open here: the user's layout review and the first green `coverage-env.yml` run.
- [~] `REF-11-PREP` (2026-10-23, `codex/panel-archive-script`, user: keep the script): `scripts/make_panel_archive.py` builds the
  deterministic viral-annotation panel archive for Zenodo (zip in the `viralscan data fetch` layout + `PANEL_MANIFEST.json`,
  `SHA256SUMS`, DRAFT `zenodo_metadata.draft.json` with TODO values). Preparation only: nothing uploaded, no DOI reserved.
  Checked: two builds of the local 393-GTF panel at 3.0.0rc1 gave byte-identical zips (sha256 5c5b5fea...49d9), corpus
  check passed; `tests/test_make_panel_archive.py`. **Open (user):** Zenodo deposit and the TODO metadata.
- [x] `RC1-01` (2026-10-23, `codex/release-3.0.0rc1`, decision Q15): version `3.0.0.dev1` -> `3.0.0rc1` in every file
  `scripts/check_versions.py` compares (`__init__`, Dockerfile, Singularity.def, conda recipe, CITATION.cff x2) plus the
  cli_reference and release_policy pins; CHANGELOG section renamed. Historical receipts (release_checks, PLAN history) unchanged.
  **Open (user):** merge after #109 + green main, then push tag `v3.0.0rc1` (TestPyPI per release.yml; not PyPI).
  - 2026-10-23: tag `v3.0.0rc1` (on `87591c4`) pushed; release run 40000132978 built and `twine check`ed both
    distributions, then failed at `check_ship_scope.py` (`jsonschema` missing in the release job; nothing published).
    Fix: release.yml installs `jsonschema`. Re-tag needed (the release runs only on a tag push of a CI-green commit).
  - 2026-11-02 (`codex/rc1-freeze`): closed; the freeze continues as `RC-01`. All versions already read `3.0.0rc1` on main (`check_versions.py` clean, also with `--tag v3.0.0rc1`).
- [x] `PATHS-01` (2026-10-22, `codex/strip-institutional-paths`): `PLAN.md` site paths replaced by `$SITE_ROOT` (archive work root), `$SITE_SCRATCH` (scratch checkout root) and `$COLLAB_ROOT` (collaborator root); 10 lines. **Open:** about 190 more hits in `.living/` and about 300 in tracked analysis outputs, manifests, docs and Slurm scripts (`git grep -c -E "/exports/|lumc"`); scope of a repo-wide scrub is the user's call. **Done (2026-10-22, `codex/strip-paths-docs-scripts`):** tracked `docs/`, `scripts/` and `covid_viralscan/` now use `$SITE_ROOT`/`$SITE_SCRATCH`/`$COLLAB_ROOT` placeholders in prose and the fail-fast env vars `VIRALSCAN_SITE_ROOT`, `VIRALSCAN_SITE_SCRATCH`, `VIRALSCAN_COLLAB_ROOT` in scripts (`#SBATCH` log paths are now relative; `--chdir` lines dropped, submit from the repo root). `.living/`, `analysis/`, `results/` and other outputs deliberately untouched; no history rewrite. **Closed 2026-11-02 (user decision):** no repo-wide scrub. Shipped code and docs are already clean; `.living/` and analysis outputs do not ship.
- [x] `DOCS-PAGES-01` (closed 2026-11-30, DOCS-DRIFT-02 audit 2026-11-30: `gh api repos/.../pages` reports https://mdmanurung.github.io/ViralScan/ live with build_type `workflow`, and the Docs workflow passed on `main` 2026-11-27) (2026-10-20, `codex/docs-pages`): publish the Sphinx docs on GitHub Pages (user choice over
  Read the Docs). `.github/workflows/docs.yml` builds on push to `main` (and by hand), installs pandoc for nbsphinx
  and `.[docs]`, and deploys with `actions/upload-pages-artifact` v5.0.0 / `actions/deploy-pages` v5.0.1 (SHA-pinned,
  `check_actions_pinned.py` clean). Not built locally (no env has `scanpydoc`). Left for the user: Settings -> Pages ->
  Source "GitHub Actions", push, merge; `[x]` once the first deploy is live. `.readthedocs.yaml` is kept.
- [x] `SCAUTOQC-01` *(2026-11-03 done: real-data gate PASSED on a4ca989, repro row `SCAUTOQC-01-RUN`, job 25949687, `ViralScan-reproducibility/data/runs/round_2026-11-02/hsv1_SRR8315713/scautoqc_gate_a4ca989/`: rule ran after detection, n_cells_scored 3767 = called cells of 1,432,678 barcodes, NA flags outside called cells, QC UMAPs written. Annotations were pre-seeded after two BioMart ParseErrors on the cluster (likely Ensembl outage pages, not the 308 redirect: a live default-host query returned 86,411 rows); still untested: clusterwise multi-resolution QC, ribo/globin sensitivity.)* *(2026-11-03 fix: one transient BioMart error (pybiomart ParseError: mismatched tag) aborted a 28 min HSV-1 run. `query_gene_annotations` now makes 3 attempts with 5/15 s waits (`BIOMART_RETRY_DELAYS_S`) before the same RuntimeError, which now says how many attempts failed; the pre-seed `scautoqc_gene_annotations.tsv` hint is kept. Tests: `test_biomart_transient_error_is_retried`, `test_biomart_persistent_error_raises_after_all_attempts`.)* *(2026-11-03 fix: the called-cell write-back copied every `obsm` key into a dense NaN array; multimap H5ADs carry sparse `viral_groups_*` obsm, so the HSV-1 gate run (job 25942165) died with `setting an array element with a sequence`. Only `scautoqc_*` keys are copied now; the test plants a sparse obsm.)* *(2026-11-02 fix: sctk 0.2.0 `fit_gaussian` retries a non-converged GMM with `gmm.fit(x, warm_start=True)`, which sklearn rejects (TypeError; main CI red at de55424). `viralscan.scautoqc._patch_sctk_gmm` swaps in a GMM whose `fit` honours it; `test_sctk_gmm_retry_accepts_warm_start` fails without the shim.)* (2026-10-19, branch `codex/scautoqc`, ported from `codex/scautoqc-wip` 92dd88e): optional 2026-10-22: rebased onto origin/main via tmp/wave2-base-2026-10-22; tests adapted to the `run` subcommand.
  `--scautoqc` SCTK cell/cluster QC flags added in place to the count H5ADs and UMAP outputs; cells are flagged,
  never removed. Opt-in rule/flag/config key are absent when off. Design questions decided by the user 2026-11-02:
  (a) the legacy n_counts/n_genes filter in `umap.py` is UNCHANGED with the flag; (b) the rule now runs AFTER
  detection (which calls the cells and writes `results/called_cells.tsv`) and BEFORE umap, and scores only called
  cells (`add_scautoqc(cells=mask)`); other barcodes keep NA flags and NaN coordinates, and the called-cell count
  is recorded in `adata.uns['scautoqc']` and `log/scautoqc.done` (JSON).
  SCTK ships as the optional extra `viralscan[scautoqc]`, not in `full`. Tests: flag-off, all-cells-fail guard,
  flags-only, missing-sctk error, DAG rule graph (detection -> scautoqc -> umap), called-only scoring. **Package code is done. The real-data gate** (FASTQ-to-UMAP on SRR8315713, clusterwise multi-resolution QC, ribo/globin marker sensitivity)
  **moved 2026-11-02 to the reproducibility tracker as `SCAUTOQC-01-RUN`; flip this row to `[x]` when that row closes.**
  Rebased onto origin/main + shifted-log + tchem (wave-2 prep stack, not upstream): `viralscan.scautoqc` is under mypy
  strict and `viralscan.scripts.scautoqc` under the relaxed Snakemake-script override; legacy filter kept.
  Review follow-up: scoring all barcodes (empty droplets included) was a known flaw; fixed 2026-11-02 by moving the
  rule after cell calling (see the decision above). Added BioMart failure handling + low-mapping warning, case-insensitive `MT-`, extra tests;
  virus-only/no-host index still hard-fails (documented). Clustering path needs `scanpy[leiden]` (the extra).
  - Note (2026-11-02, user decision a + b): legacy filter kept; rule moved after detection, called cells only. Only
    the real-data gate (SRR8315713 FASTQ-to-UMAP, user's run) remains. Detection no longer waits for scautoqc.
  - Note (2026-10-22, PR #100 review): globin markers matched human symbols only, so every mouse `--scautoqc` run
    aborted on the mandatory hb check; `GLOBIN_PATTERN` now also covers mouse (Hba-a1/a2, Hba-x, Hbb-bs/bt/b1/b2,
    Hbb-bh1, Hbb-y, Hbq1a/b), with a regex test that needs no SCTK.
  - Note (2026-10-22, grilling Q8): CI now installs `scanpy[leiden]`, `sctk==0.2.0` and `pybiomart` in the py3.11 Ubuntu
    pytest job only, so `tests/test_scautoqc.py` runs in CI instead of skipping. Not py3.12: sctk 0.2.0's numpy-groupies
    pin fails to build there (`configparser.SafeConfigParser` removed), so the `[scautoqc]` extra is py<=3.11 in practice.
- [x] `PERF-EXEC-02` (2026-10-18, branch `codex/perf-wave1-b24-b23-b04-b06`): wave-1 B24
  (reference low-complexity counters once), B23 (blocked programme calls), B04 (local
  CSR column view) and B06 (row-blocked dense reduction) implemented byte-identical and
  qualified together (C00, component level). Combined vs baseline `file_manifest`
  identical (148 artifacts), ruff/mypy clean. Benefit in one session on a loaded host: B24 gate ~0.36x time;
  B06 0.09-0.42x isolated RSS on wide inputs, time neutral; B23 sparse-negative 0.20x traced
  peak, time inconclusive; B04 time inconclusive, +4 MB view cost. **Rebased onto `main`**
  (`6910c2d`; the original base was 188 files behind) and landed there: one real source conflict in
  `build_reference.py` (AUD3-05 x B24), the tracker/governance conflicts, and both governance
  digests recomputed at the merged bytes (`6c8cb96`, `f852214`). That rebase surfaced a
  **merge-induced defect**: `main`'s Q123 positive-cell count indexed the layer that B05/B07/B20's
  budget-gated view had rebound to a narrow span, which raised `IndexError` on any real run (the
  reference puts host genes first, so viral genes always trail) — fixed in `5d7de93`, with the
  frozen evidence oracles re-pinned onto `main` in `b6bec78` (user-approved; nothing loosened).
  Rebased-tip suite **5,512 passed, 41 skipped, 139 deselected, 6 failed**; the six are the
  pre-existing, environmental `test_release_static.py` failures that also fail on a pure
  `origin/main` checkout. Not done: real
  dustmasker/`kb ref`/R integration, a second timing session, whole-run measurement,
  remaining cards. Tracker and evidence:
  `docs/plans/2026-10-17-remaining-performance-candidates.md`,
  `analysis/computational_bottlenecks_2026-10-17/followups/20261017-122240-G00/c00/C00_REPORT.md`.
  **Closed 2026-11-01:** wave-1 code is on `main` (`cf84b36`, `2f4e2be`); the timing session and whole-run
  measurement are benchmarking, parked with `PERF-EXEC-04`'s 2026-10-20 deferral. Historical: B08 is
  deferred on its gate and B10 plus wave 2 (B25, B27, B18) are in flight in the
  `20261018-112322-wave2-g00` packet, on `codex/perf-wave2-b25-b27-b18`; that session must re-check
  B18's oracle against `main`'s post-merge `molecule_verdict.py` before trusting it.
- [x] `AUD3-FLAKY` (2026-10-27): not reproduced. `tests/test_cellcalling.py::test_real_r_frozen_protocol_seed_runs_and_is_reduced_modulo_int_max`
  ran 40 times, 8 copies at once in 5 rounds (viralscan_test_full, R/DropletUtils): 40/40 passed in 117-138 s each. The test uses
  per-test `tmp_path` outputs and R's per-process `tempdir()`, so no shared state was found; no code change. Reopen with the failing
  output if it recurs.
- [ ] `AUD3-REF08-DIVERGED` — audit P2-01 residual: the build-time near-duplicate screen (`AUD3-05`) reuses the curation twin cut (>= 95% shared canonical 31-mers), so a host homologue diverged by about 8% (about 90% of its k-mers unshared at k=31) is not screened; `host_homology_status=not_measured` stays the honest label. A homology threshold or alignment-identity cut belongs to `REF-08` (CAT-14 deliberately has none); do not invent one here.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): unchanged: the homology threshold is set at G5 from the truth-panel training arm; no demotion in 3.0.
- [~] `PERF-EXEC-04` (2026-10-19) — authorized performance code delivery:
  B21/B13/B28/B16 accepted and combined on frozen baseline d056986 (tree6e70eda).
  Each has independent exactness and two seven-pair benefit sessions. Combined:
  154 new oracle tests,53 real offline native integration tests,12/12 retained
  reducer raw files against pre-performance main6910c2d; bounded fitted cell/group/
  strata outputs27/30raw equal, three precise source-provenance manifests. Source
  freeze326files; original oracle function bodies match baseline raw source and AST.
  Ruff/format275files, mypy60 and data governance pass. G01 historical mutation
  receipt recovered without golden edits; all17 legacy component timing rows now
  repeated in two7pair sessions.
  PR #75 merged as9f0c397 after all12CI checks passed; code delivery complete.
  Total13accepted/15deferred cards; rejected edit grids stay unchecked. G02 production
  attribution/whole-run measurement and B11/B30 total-admission policy retain
  separate authorization gates; local legacy qualification is approved above, with concrete proposals in docs/plans/2026-10-19-
  performance-{whole-run-proposal,resource-policy}.md. No scheduler jobs, downloads,
  scientific/worker changes or retained-data deletion. Qualification report and raw
  receipts retain all failed runner/prototype attempts. This row remains partial
  until the gated plan work is resolved; code delivery is a separate completion claim.
  **Deferred 2026-10-20:** G02 production attribution/whole-run measurement and the B11/B30 CPU-budget follow-ups (manifest worker fields, total-admission policy) are closed as deferred: the user parked performance work behind Track A on 2026-10-19, and the Slurm measurement needs approval before any job is submitted. Row stays `[~]` for the delivered code.
- [x] `PERF-EXEC-03` (2026-10-18, original branch `codex/perf-wave2-b25-b27-b18`,
  historical baseline `faf5667`; finalized on `codex/perf-wave2-final` over merged main
  `5e05a27` after PR #73): wave-2 B08/B10 gate decisions (B08 deferred, B10 no compliant fast path — no
  source edits), B27 negative (whitelist I/O dominates — no source edit), B25 (bounded
  reference-input concatenation) and B18 (fused molecule reducer + streaming writer)
  implemented byte-identical, all qualified together as C00-wave2. Combined vs a `faf5667`
  git checkout: 147/148 harness artifacts byte-identical, the 148th differing only in its
  own `build_receipt.software_identity.git_commit` (equal after scrubbing that field), tip
  A/A identical; B25/B18 card harnesses re-run identical at the tip; 5,028 tests pass (19
  skipped, 138 deselected), governance pins consistent on both arms (no re-pin needed),
  ruff/mypy clean. Component benefits: B25 peak flat at 2.01 MB vs 7.96x/31.84x/63.68x
  higher at 8/32/64 MiB inputs and 0.71-0.83x wall (0.49x at 64 MiB); B18 traced peak
  0.728x/0.641x/0.571x/0.526x at 1/2/4/8 reads per molecule (0.468x at 1M reads), wall 0.925x
  median over 7 pairs, 7/7 faster. Both timed in one loud window (load 11.5-19.1); no
  whole-run claim. Not done: a quiet-host second timing session, whole-run measurement,
  wave-3 B29/B17 and the remaining cards. Landing authorized by the user's merge/finalize
  request. Reconciled source preserves main's newer deduplication helpers and both
  unchanged frozen oracles; focused tests 97 passed, one sdust skip; lint/format/mypy
  pass. Final full-suite and CI results are recorded on the finalization PR. Historical evidence:
  `analysis/computational_bottlenecks_2026-10-17/followups/20261018-112322-wave2-g00/c00/C00_WAVE2_REPORT.md`
  and the branch's `docs/plans/2026-10-17-remaining-performance-candidates.md` card rows.
  **Closed 2026-11-01:** wave-2 code is on `main` (`5dacb4d`); timing and wave-3 cards are parked with `PERF-EXEC-04`.
- [~] W3-11 SW-09: the 13 parser builders moved verbatim to `src/viralscan/cli/parsers.py` (menu.py 2,530 -> 1,196 lines; `gen_cli_reference.py --check` byte-identical; `menu` re-exports every name). Handlers stay in `menu.py`: they call names the tests patch on `menu` (`_check_required_tools`, `_swap_multimap_layer`, ...), so moving them would break those patches for no gain.
  - [~] M1.3 test tool skips: no change needed. The triage showed
    `test_anellovirus_chain` fails on a stale fixture, not a missing
    dustmasker (ANELLO-14). The 22 tool skips wait on the user's full env.

## Software backlog reconciliation (2026-10-09)

- [x] `QA-02` — `ruff format` the 16 files and fix the 166 mypy errors without blanket ignores. **Format done
  2026-10-09** (15 files; `tests/test_dsr02_enumerate_calls.py` is the user's dirty file and is left
  unformatted; 1,930 unit passes after). **Left:** 166 mypy errors (`evidence.py` 81, `anello_align.py` 30,
  `chemistry.py` 25, `multimap.py` 13, ...), assigned per file to the agent that owns that file.
  **Closed:** mypy errors cleared in `9aacbeb`, `a50eb5c`, `2d66e93`; CI gates `ruff format --check .` and
  `mypy src/viralscan` (green on `main` 2d15473, 2026-11-01).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `CHEM-01` (closed 2026-10-10: the bulk path stays advice-only), `DEF-05` (done: reader's matrix verified, missing host matrix rejected),
  `DEF-06`, `DSR-08`, `SW-07`, `MECH-F` (index-aware denominators, gene-role contract).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `REL-04`/`REL-05` repeat on the finished source (clean installs, `doctor`, `validate-run`): **done 2026-10-27 on main
  bf8214b** from a `git archive` export (uv build on local disk): wheel 945,340 B, sdist 1,064,397 B, `twine check` passes both;
  clean uv venvs (Python 3.11) for each, `pip check` clean, `viralscan --version` 3.0.0rc1, `scripts/release_package_smoke.py`
  exits 0 from both (doctor `ok: true`, `validate-run` `ok: true`, `issues: []`, `viralscan` imported from site-packages).
  Still open in this row:
  `REL-03`/`DEF-08`/`CAT-25` (`uv.lock` committed and CI-checked since #141; conda lock replay open); `CAT-06` (index carries its GTF and
  catalogue); `REF-11` and `PANEL-01` WP4 bundling (deferred; the DOI stays external).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `REF-03` (2026-10-10: `prepare_reference_inputs` now rejects a reference with no viral records when masking
  is requested, with a test; the gtf-manifest check in the NCBI-fetching builder run is network-pending),
  `REF-02`/
  `REF-05`/`REF-07` (real provenance, retrieval vs build time), `REF-04` (deterministic rebuild).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `PANEL-01` WP2 **done 2026-10-10** (SV40 `NC_001669.1`, AAV1/7/8 `NC_002077.1`/`NC_006260.1`/`NC_006261.1` fetched from NCBI,
  catalogued as `shipped` + `contaminant`, GTFs generated locally and listed in `gtf_corpus_manifest.tsv`; 2,272 tests pass) and **WP3 gates**
  (self-consistency matrix, EC-size gate, `CAT-40` `kallisto inspect`); iciHHV-6 flag and CAR-T vector
  filter under `CAT-04`. B19 genotype 2 stays deferred (no complete reference).
  - 2026-11-04 (`codex/lane-p3-reference`, user decision G4): cat42d is frozen, so the WP2-WP5 promotions move to **3.1**. Nothing here changes the cat42d index inputs (FASTA, GTF, t2g, panel membership).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `REF-13` (done 2026-11-02), `CAT-36`, `CAT-38`/`39` (done 2026-10-10), `DEF-04` (done 2026-11-02: kept and warned) (annotation integrity); stale `AB303562.1` rows in
  `anellovirus_genes.tsv` (removed in `f4320d2`, 2026-10-10); GTF-manifest check in the build lifecycle
  (done: `build_bundled_panel_ref.py:_check_gtf_manifest` runs `write_gtf_manifest.py --check` before any fetch;
  only the network-backed builder run is left).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* Added from the survey, not in the user's list: DSR tooling that is code (`DSR-02`, `DOSSIER-01..03`,
  `VERDICT-01`, `SENS-07`), `ANDET-07`, `TONSIL-02`, `CAT-19`, `DEF-07`,
  `CAT-14`/`15`/`16`. (2026-11-02: the run rows among these moved to the reproducibility tracker, see "Moved to the reproducibility tracker".)
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `REL-06..14`, `RC-01..03` (one OCI artifact, SIF from its digest, parity, product-environment audit,
  SHA-pinned Actions, exact-revision gating); `DOC-01` (Sphinx `-W`), `DOC-05`, `DOC-07`, `OPS-01`/
  `OPS-02`, `REL-15`, `STB-04`. Maintainer credentials, `REL-15` and `REF-11` stay user-owned (`[!]`).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `SW-03` (done 2026-10-10), `MECH-C` (done), `SW-09` (parsers done, handlers deferred), `MECH-E` (open), `CAT-18` (closed, not adopted);
  `EMC-01` (done 2026-10-10; the cluster re-measure is the user's); optional chunked BUS ingestion (`QA-03`, **closed 2026-10-12 without a chunked mode**: ingestion is already one streaming pass over `bustools text` rows (SW-03), so no chunk boundary can split a CB-UMI molecule; the acceptance proof is `tests/test_qa03_bus_ingestion.py` (46 seeded property tests: 7 read-buffer sizes incl. mid-row cuts x every multimap method give identical layers and audit, unsorted text is refused, in-memory row order is irrelevant) on top of the DEF-06 properties in `tests/test_multimapping_properties.py`; a real chunked reader is only worth building if a deep-sample RSS measurement shows the stream is not enough).
- [x] *(pointer row, PLAN-HYGIENE-02: open members tracked in their own rows)* `VAL-01`, `VAL-02`, `VAL-03`, `VAL-06`/`VAL-07`, `VAL-08`/`VAL-09` (audited 2026-10-12: `VAL-07` closed, the rest `[~]` with what needs data, the cluster or a user decision, see the WP5 rows); conditional `VAL-RA-01..04` and
  `VAL-RA-CAL` (keep `virus_key` certification rejected until matching evidence exists).
  - **`VAL-RA-01..04` / `VAL-RA-CAL` audit 2026-10-12 (`codex/val-software-audit`):** these ids have no row text beyond this line and
    `VAL-RA-DECISION-01`; they are conditional on measured transfer evidence (`SENS-CAL-01`, cluster, and the user's protocol
    amendment), so nothing is implemented and they stay `[ ]`. The guard is verified and one bypass is closed: `virus_key` was refused
    by `RunConfig.from_snakemake_config` but accepted by `RunConfig.from_yaml`, which detection and the `rerun-*` commands use, so a
    hand-edited `config.yaml` with `positive_control_scope: virus_key` would have let `control_claim`/`scoped_capture` certify the
    target. `from_yaml` now raises the same `VIRUS_KEY_REJECTED` error. Tests `tests/test_val_ra_guard.py` (the YAML test fails on the
    old code) and `tests/test_positive_control.py::TestScopeConfig::test_virus_key_scope_rejected_without_transfer_calibration`.
    `sensitivity.scoped_capture` stays a pure function (its `VIRUS_KEY` branch is tested for the future calibrated case); the gate is
    config-level. Lift the guard only together with an approved calibration and a reviewed amendment.
## Moved to the reproducibility tracker (2026-11-02)

User decision 2026-11-02: experiment work (runs on real or public data, planted benchmark panels, comparator tools, results) is tracked only in
the reproducibility repo's [`PLAN.md`](https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/PLAN.md). The open rows below moved there with their history. This file keeps package code, tests, docs,
packaging, release and CI. An ID in this list that appears elsewhere in this file now lives in the repro tracker.

- Public-data and dataset runs: `RUN-01`..`RUN-05`, `DSR-02`, `DSR-03`, `DSR-04`, `DSR-06`, `DSR-07`, `DSR-10`, `DSR-12`, `DSR-13`, `DSR-16`, `TONSIL-02`, `DISC-01`, `T2-AMEND-01`.
- Comparators: `CMP-00`..`CMP-06`.
- Validation and calibration: `AUD3-G3-EVIDENCE`, `REF-08`, `REF-09`, `REF-10`, `VAL-04`, `VAL-08`, `VAL-10`, `HOST-05`, `SENS-06`, `SENS-07`, `SENS-CAL-01`, `CAL-13`, `VERDICT-01`, `CARD-01`, `ADJ-01`, `DLIST-01`.
- Anellovirus detection: `ANELLO-PRIOR` (with `.1`..`.4`), `ANELLO-12`, `ANELLO-13`, `ANDET-07`, `ANDET-08`, `ANDET-09`, `ANDET-09f`, `HPV-11`.
- Catalogue and reference measurements: `CAT-07`, `CAT-08`, `CAT-10`, `CAT-14`, `CAT-15`, `CAT-16`, `CAT-19`, `CAT-40`.
- Gene programmes: `PROG-15`, `PROG-16`, `PROG-18`.
- Translated search (arm P): `AA-02`, `AA-04`, `AA-05`.
- Split rows: `SCAUTOQC-01` stays here (code done); its real-data gate is `SCAUTOQC-01-RUN` in the repro tracker. Likewise `COVMAP-01` (real-library pyGenomeTracks run: `COVMAP-01-RUN`) and `REVIEW-C` (real-directory qualification: `REVIEW-C-RUN`).
- Checked and not split: `AUD3-REF08-DIVERGED` has no run part. It is a deferral of the homology threshold to `REF-08` (already in the repro tracker), so it stays here as written.

## How to use this tracker

1. Take the first unchecked item whose dependencies are all `[x]`.
2. Add or update its test before changing production behavior.
3. Run the stated acceptance command and save the named artifact.
4. Mark `[x]` only with dated evidence; use `[~]` for partial and `[!]` for an
   external blocker.
5. Update **Next action**, the work-package row, and the claim registry in the
   same commit.

Status legend: `[x]` verified; `[~]` partial; `[ ]` ready/not started; `[!]`
blocked on a person, credential, private datum, external service, or unavailable
compute.

## Critical path

| Order | Work package | Status | Depends on | Exit gate |
|---:|---|:---:|---|---|
| 0 | Governance and legacy freeze | `[~]` | none | `G0` |
| 1 | Core software contracts | `[~]` | `G0` | `G1` |
| 2 | Install, lock, and artifact parity | `[~]` | `G1` | `G2` |
| 3 | Preregister scientific validation | `[~]` | `G0` | `G3` |
| 4 | Freeze production references | `[~]` | `G3` | `G4` |
| 5 | Build and validate the truth panel | `[ ]` | `G3`, `G4` | `G5a` |
| 6 | Run public positives and comparators | `[ ]` | `G2`, `G4`, `G5a` | `G5b` |
| 7 | Score, audit, and freeze results | `[ ]` | `G5b` | `G5` |
| 8 | Regenerate docs and claims | `[~]` | `G1`; numbers require `G5` | `G6a` |
| 9 | Regenerate and review manuscript | `[ ]` | `G5`, `G6a` | `G6` |
| 10 | Publish and test `3.0.0b1` (TestPyPI), then `3.0.0rc1` (b1 first since 2026-11-25, `RELEASE-PLAN-01` U1) | `[ ]` | `G2`, `G5`, `G6a` | `G7` |
| 11 | Publish stable `3.0.0` and submit | `[ ]` | `G5`, `G6a`, `G7` (was `G6`, `G7`; superseded 2026-11-26, user, `R35-REOPEN-01`) | `G8` |
| 12 | Observe and maintain | `[ ]` | `G8` | ongoing |

Work packages 1-4 may proceed in parallel. Do not start truth-panel outcome
analysis before `G3`, regenerate quantitative documentation before `G5`, or tag
a release before its gate.

## Verified baseline

No open rows; done rows are in the PLAN archive (see Next action).

## WP0 — Governance and legacy freeze

No open rows; done rows are in the PLAN archive (see Next action).

## WP1 — Core software contracts

### WP1B — Workflow safety and architecture

- [~] `SW-09` — **parsers done 2026-10-10 (`src/viralscan/cli/parsers.py`); handlers deliberately left in `menu.py`, see W3-11.** Split the oversized CLI into thin parsers plus importable service
  functions; convert Snakemake scripts to minimal wrappers without changing
  outputs.
### WP1D — Mechanism consolidation (architecture review, new 2026-09-29)

- [~] `CAT-41` — catalogue display names that contradict their genome
  - 2026-10-04: the three real errors are fixed.
    - Influenza D: 7 rows.
    - NC_001664.4 → "Human herpesvirus 6A". The gene_programs.tsv HHV-6A
      markers and the 6A/6B sibling map were renamed with it, so no marker
      silently unresolved.
    - KC138720.1 → HPV type XS2.

    Pinned by `test_cat41_display_names_match_their_genome`. Smaller exemplar
    names (HPV61/2/14/68/6, Enterovirus D) were not reviewed.
  (found 2026-10-01 from the HPV16 "16,18" label, which is fixed). Still
  open:
  - all 7 Influenza D segments (NC_036615–21) display as "Influenza D virus
    segment 7";
  - HHV-6A (NC_001664.4) displays as "Human herpesvirus 6" (changing it
    changes sibling-note text);
  - XS2 (KC138720.1) displays as "Human papillomavirus 78";
  - smaller species/type mismatches: HPV61 for Alphapapillomavirus 3, HPV2
    for Alphapapillomavirus 4, HPV14 for 14D, HPV68 for 68a, HPV6 for 6b,
    "Human enterovirus 68, 70" for Enterovirus D.
  Re-run the scan in `CAT-41` after any catalogue merge.
  - 2026-11-02 (`PLAN-RECON-01`): the first three "Still open" items are stale. The catalogue now shows Influenza D per segment, NC_001664 "Human herpesvirus 6A" and KC138720 "Human papillomavirus type XS2". Only the smaller exemplar-name mismatches remain unreviewed.
  - 2026-11-04 (`codex/lane-p3-reference`): the catalogue `common_name` is not an index input (the panel is built from the GTFs; the build only reads the catalogue for the `CAT-31` reconciliation), but the catalogue sha256 is pinned in run manifests and governance, so nothing was edited. Remaining exemplar names checked against NCBI titles: NC_001694.1 ("Human papillomavirus - 61") and NC_001352.1 ("- 2") are correct; X74467.1 is HPV 14D, shown as "14" (a type-level name, acceptable); NC_001430.1 is "Human enterovirus D" (EV-D70), shown as "Human enterovirus 68, 70", which over-names it. HPV68a and HPV6b rows not checked. **Question (user):** edit `NC_001430` common_name to "Enterovirus D70" now (changes the catalogue sha256, needs a re-pin) or batch it with the next catalogue change?
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): the `NC_001430` rename is batched with the next catalogue change, because the catalogue sha256 is pinned in run manifests and governance and one re-pin should cover all renames. No edit now.
- [~] `MECH-D` — **tracked under `DEF-02` (reconciled 2026-10-04): one module, one row;
  this closes with DEF-02.** (module landed 2026-10-03) Chemistry module: one geometry for kb, STARsolo and the
  preflight, plus an R1-length / polyT check. The 10x v2 run as `-x 10xv3`
  gave 1.78M "cells" with no error.
- [~] `MECH-E` — the reference pipeline: source adapters → one gate module →
  masking → GTF emitter → index with a recorded D-list. The prototype is
  `viral_panel_max_2026-09-28/01–04`.
  Software side done under `AUD-15` (2026-10-11/12): source adapters, `_prepare_viral_fasta` masking gate, `_emit_viral_gtf` emitter, `_finish_reference_build` index boundary with `genome_dlist_applied` in the manifest. Left: governance re-pin and a real (non-mock) index build.
  - 2026-11-02 (`PLAN-RECON-01`): the governance re-pin is done (repro PR #19 pins package 9e31c65, `reference-manifest-schema` included). Only the real (non-mock) index build is left.
  - 2026-11-04 (`codex/lane-p3-reference`): real (non-mock) index build done at small scale. `menu._build_kb_ref` (the `--reference` path: real `dustmasker` mask, gate, `kb ref`, manifest, `record_reference_build`) on three cached anellovirus genomes, run twice into fresh dirs: index built, `t2g`/`cdna.fa`/prepared FASTA/GTF identical, audit identical, `host_species` recorded. The full 465k-transcript panel rebuild is `REF-04` (job 25954275).
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): back to `[~]` until the full-panel rebuild (`REF-04`, job 25954275) passes. The small real build stands; the 465k-transcript panel is the open check.
- [~] `MECH-F` — the corrected-BUS boundary, index-aware denominators, and one
  - 2026-10-04 (1203250): **off-list drops are now counted.** The count audit gains:
    - `barcode_correction`;
    - `bus_records_raw` / `bus_records_after_correction` /
      `offlist_dropped_records`, and the matching reads fields;
    - `bus_totals_source`.

    Computed from `bustools inspect`, for both the ViralScan and the kb
    correction paths. The fields are optional in schemas/v3 (both copies
    identical). Index-aware denominators and the single gene-role catalogue
    stay open as architecture. Not yet run against real bustools; the tests
    fake the inspect JSON.
  gene-role catalogue for every family.
  - 2026-11-04 (`codex/lane-p4-truth-panel`): **one host-mask reading.** `utils.host_gene_mask(var)` is now the only place that
    turns `gene_role` / `is_viral` / legacy `viral` into a host-gene mask; `scripts/detection._host_gene_mask` and `scautoqc` call it
    (`gene_role` first, as both did). Test `tests/test_host_gene_mask.py`. **Left (needs a design decision, not invented):** (1) index-aware
    denominators: for a virus-only index or an unavailable gene identity the host depth is absent, and which denominator the per-10k
    burden and the ambient screen should report instead (absolute molecules only, per the protocol's `secondary_total_expression_rule`, or a
    named external depth) is a user choice; (2) the full gene-role catalogue for every viral family: today only `unknown` and the
    curated roles in the identity table exist, and the role vocabulary per family (latent/lytic/capsid/oncogene/...) is a curation decision.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): item (1) decided, **no-host denominator is NA with a reason**. `compute_stats` writes `viral_molecules_per_10k_est` as NA and `denominator_note = NO_HOST_DENOMINATOR_NOTE` when `_host_gene_mask` is None (virus-only index or gene identity unavailable); never a silent virus-only fallback. `pct_infected` keeps its barcode denominator. The ambient screen and the super-expressor null were already NA with a reason. Item (2) decided, **no per-family role vocabulary in 3.0**: roles stay `unknown` plus the curated identity-table roles. Docs: `docs/output_reference.md`. Tests: `tests/test_headline_denominators.py`. The row stays `[~]` only for the full gene-role catalogue, which is now out of 3.0 scope.

### WP1E — Grill decisions for 3.0 (user-confirmed 2026-09-29)

- [~] `DEF-00` — amend `analysis/v3_validation/protocol.yaml`:
  - add the `defaults_selection` section (R2.1, R3.1, R3.2);
  - add 5′ to the chemistry scope (Q5);
  - add the within-sibling D3 variant (R2.5);
  - add the per-chemistry defaults (R2.7);
  - add the both-background generator (R2.9);
  - add the blinding layout (R3.4);
  - decide the knee sensitivity arm: `sensitivity_only_callers` requires
    `knee`, whose estimator is defective (SW-23, 2026-10-01). Fix it or
    replace it in the amendment.

  Then an independent review, user sign-off, and the freeze (G3).
  - 2026-10-05: **written**, protocol v0.3.0, ledger `DEV-020` (all 25 rows
    plus §F; row-to-location map in
    `docs/plans/2026-10-05-def00-protocol-amendment.md` §G). Every factor and
    section stays `pending`.
    - §F: `host_virus_homology` = `none`/`repeat_homology`. Decided by Claude at
      the user's instruction, because REF-07 found the homology is
      low-complexity (F-023).
    - Knee: removed from `sensitivity_only_callers`, not fixed (SW-23).
    - B2: real-background datasets split by donor library within chemistry,
      with the full 7 × 2 grid nested in each library. Synthetic-background
      datasets keep the generated sample as the unit.
    - Schema, validator and packaged schema now know D25, `five_prime` and
      `defaults_selection`. `defaults_selection` is digested under
      `frozen_inputs`.
    - Gates: draft valid; `--phase training` shows only freeze blockers;
      ledger append-only; 150/150 protocol tests pass.
    - Two governance tests still fail until commit: they pin the sha256 of
      `protocol.yaml` and `deviations.yaml`, so these need a re-pin commit.
    - Remaining for G3:
      - [x] fill the empty `defaults_selection` grids. Three are written
        (DEV-021, 2026-10-05): host_strategy, multimap_allocation, and
        cell_calling (one point). `star_alignment` is `[pinned, star-default]`
        (DEV-022, 2026-10-05), with star-default named the conservative point
        except on multimapping (user confirmed 2026-10-05).
        `read_artefact_filter` is `[off, artefact]` (DEV-023, 2026-10-05; user).
        artefact is the strictest point;
        - [x] STAR-parameter knob: `--host-filter-star-params {pinned,star-default}`
          (`host_filter.py` `STAR_FILTER_PARAM_SETS`, 2026-10-05). `star-default`
          passes STAR 2.7.11b's defaults explicitly. Unset leaves the run manifest
          unchanged (`omit_when_unset`), and the audit records `star_param_set`;
      - [x] reconcile D18's "exact truth-labelled" population with twin-difference
        specificity. **Done 2026-10-06 (DEV-025, user-confirmed).** On a real
        background, D18 and D19 drop every anchor cell the unplanted twin calls
        for the same virus, at any tier, and report those cells separately as
        background signal. This is the same per-cell exclusion as D25. D19 is
        included because E9 scores both endpoints on one population.
        Synthetic GRCh38 backgrounds have no twin and are unchanged;
        - [x] DEV-026 (2026-10-06): the `datasets` planting_rule no longer says
          "planted-minus-twin difference" (it read as rate subtraction); the
          DEF-00 amendment doc marks D18 resolved;
      - [x] 2026-12-02 (`codex/g3-amend-schema-copy`, PR #195): `src/viralscan/schemas/v3/validation_protocol.schema.json` is a byte copy of the repro G3 chain tip schema (`schemas/v3/validation_protocol.schema.json` at `codex/dev-infected-min2` 07f3f12b; file sha256 `7332788c5115eb6195bf666944f06f38492c5cbe44c1b3a3331248d8b2e7835d`; the protocol pin `frozen_inputs.schema_sha256` 9f33e690... is the canonical digest of that schema). It carries the amendment (DEV-034..DEV-044: W10a/W10b and VIRTUS removed, `host-conservative-em-cell-af` allocation, harmonization digests `5f5597e3...` / `ab6f98df...`). `docs/workflow_comparison.md` already matches the repro generator (`gen_workflow_comparison.py --check` exits 0). PR #275 carries the same three allocation constants and two digest lines, so the two PRs merge in either order without conflict. Merge together with the user's G3 sign-off; then move the repro `provenance/PACKAGE_BASE_SHA`. Nothing is frozen; the protocol stays `draft`.
      - run SCI-05 (round 13: Codex + Biomni max on the amendment, then user sign-off).
- [~] `DEF-02` — **priority after F-020**, because every 5′ run so far used
  about 7–9 % of its reads. The Chemistry module (`MECH-D`), covering:
  - auto-detection and fail-closed checks (Q6);
  - `--strand` and the pilot inference (R2.6, strand test job 25672276);
  - per-chemistry defaults, including SW-21 barcode correction (R2.7).
  - [x] `--strand {forward,reverse,unstranded}` plumbing: 2026-09-30, branch
    `v3/strand` (d8bf730). The option reaches `kb count` through
    `params.strand`; unset omits the flag, so kb keeps its per-technology
    default. The default stays unset until DEF-01, because unstranded
    re-admits the forward-only poly-G artefact (F-019).
    - `run_manifest.json` records `options.strand` only when it is set. So an
      old manifest still resumes when `--strand` is not given. An old manifest
      with `--strand X`, or a different explicit strand, refuses with a
      reason. Tiny e2e asserts that `kb_info.json` records `--strand
      unstranded`.
    - `reverse` fails on the 2-read fixture (kallisto exit 1), which is why
      the e2e uses `unstranded`.
  - [ ] Strand pilot inference and the per-chemistry default (the rest of
    DEF-02, MECH-D). Next: rerun the 5′ positives with `--strand reverse` and
    `unstranded`. These reruns are exploratory; they do not set the default.
    - **Reruns done (2026-10-03; full runs, emptyDrops, code d01043c;
      results in F-020's update).**
      - Covid x213/x216, reverse vs unstranded: 47.8/53.6 % and 46.2/54.4 %
        pseudoaligned, against 6.4/8.9 % with no strand.
      - HHV-6B: 2,405 molecules reverse vs 5,596 unstranded.
      - **Correction:** the HHV-6B baseline already ran unstranded in effect
        (60.2 %; kallisto 0.52.0, `-x 10xv2`, no strand flag). The covid
        baseline behaved as forward (kallisto 0.51.1, `-x 10xv3`, no flag).
        Whether version or chemistry sets the default is not separated. So
        the pilot must pass all three strands explicitly.
      - **Resolved by `EXPL-TTMDV` [x] (artefact) (reconciled 2026-10-04).** Original note:
        under reverse, covid x213 puts 55k + 25k
        molecules on two TTMDV placeholders (AB303552.1, AB303557.1), in
        64.9 % of called cells. These genomes have no homopolymer over 12 nt.
        Needs a read-level check before any claim. Logged, not started (no
        new tasks in this pass).
      - `--strand auto` check: reverse/unstranded = 0.85–0.89 on all three
        5′ libraries, forward/unstranded = 0.11–0.16. So τ = 0.8 picks
        reverse. For HHV-6B, reverse is the choice that loses 57 % of viral
        molecules.
    - **`--strand auto` landed (2026-10-03, 8ff6bec, opt-in; the default
      stays unset).**
      - `src/viralscan/strand.py`: the pilot runs on the first 1M pairs, with
        three **explicit** strands, and reads `p_pseudoaligned`.
      - Rule `infer_strand`, τ = 0.8: the larger qualifying ratio wins; a tie
        or unstranded ≤ 0 gives unstranded.
      - The manifest keeps `options.strand="auto"` and adds a per-sample
        `strand_inference` block (choice, rates, pilot_reads, tau) outside the
        fingerprint. Resume reuses the recorded choice; auto vs an explicit
        strand refuses.
      - Tests: `tests/test_strand_auto.py`. The three measured F-020 rate sets
        pick reverse; the forward and unstranded branches are synthetic only.
      - Still open: a measured 3′ ratio (done 2026-10-03, see (d) below) and
        a real-`kb` end-to-end pilot run.
  - **Chemistry module, 2026-10-03 (user decisions the same day).**
    - Decisions: SW-21 → bypass kb's barcode correction for a technology with
      no official on-list, so ViralScan's cell calling is the only caller.
      Drop-seq is inferred when no 10x on-list matches and R1 is 20 bp.
      Per-chemistry default *values* stay with DEF-00 (R2.7 preregistration);
      today's behaviour (strand unset) ships as provisional.
    - [x] (a) `src/viralscan/chemistry.py`: one table (`CHEMISTRIES`, kb name,
      CB/UMI length, ngs_tools on-list); `evidence.cb_umi_geometry` re-exports
      it (the unused `10xv3_5p` entry is gone). `detect()` samples 100k R1
      reads, streams each on-list once, and reads the UMI length from the
      TSO/poly-T start (26/28) or a trimmed R1 length. `resolve()` fails on
      ambiguity, on samples that disagree, or on a mismatch with `-x`;
      `--force-technology` keeps an explicit `-x`. Tests:
      `tests/test_chemistry.py`.
      Real libraries (19 s for all four): EBV SRR12682296 → 10xv2 (97.3 % v2
      list); HHV-6B SRR20710641 → 10xv2, 5′ (88.2 %, TSO at 26); covid x213
      → refused without `-w` (best bundled list v4 4.4 %), 10xv3 geometry
      with Cell Ranger's list (67.2 %); HSV-1 SRR8315713 → dropseq. EBV run
      as `-x 10xv3` is refused (the MECH-D failure). No bundled list covers
      GEM-X 5′. No local 10xv3 3′ library exists to check v3/v4 overlap;
      two lists above 0.5 fail closed. Bounded from the lists instead: v3 ∩ v4
      = 68,254 barcodes (1.0 % of v3), v2 ∩ v3 = 77,142 (10.5 % of v2), so a
      10xv3 library cannot clear 0.5 on two lists.
      Fix (same day): Drop-seq with its own `-w` list resolves to dropseq
      (a 20 bp R1 gives no UMI length, so it used to be refused).
    - [x] (b) run preflight, 2026-10-03: `-x` defaults to detection,
      `--force-technology` keeps an explicit `-x` (excluded from the
      fingerprint). Per-sample `chemistry_detection` blocks go into
      `run_manifest.json` outside the fingerprint (`record_manifest_block`,
      shared with `strand_inference`). The advisory `_whitelist_preflight`
      is gone; `check-whitelist` stays. Resume: the resolved `-x` is what is
      fingerprinted, so an old run made with the old `10xv3` default resumes
      when its reads are 10xv3, and refuses (with the reason) when they are
      not. Docs: `docs/faq.md`, `docs/cli_reference.md`. Tests:
      `TestResolveChemistry`, `test_force_technology_does_not_change_the_fingerprint`.
      Note: slurm scripts that run HHV-6B as `-x 10xv3` now stop; it is 10xv2.
    - [x] (c) SW-21 bypass, 2026-10-03: `chemistry.kb_whitelist_arg` gives
      `kb count -w None` for a chemistry with no on-list and no `-w`. kb 0.29.5
      then skips `bustools correct` and writes no `output.unfiltered.bus`, so
      multimap starts from the raw BUS (`correction="none"`, already logged).
      Tests: `TestKbWhitelistArg`, a Snakemake dry-run render. Not yet rerun
      on HSV-1 SRR8315713; expect ~1.8M barcodes and ~32k HSV-1 molecules.
    - [x] (d) measured 3′ ratio, 2026-10-03 (job 25695946,
      `scripts/slurm_strand_pilot_3p.sh`): EBV SRR12682296, 10xv2 3′, cat42b
      host+viral index, first 1M pairs, real `kb`. Pseudoaligned: forward
      72.6 %, reverse 2.8 %, unstranded 73.8 %. forward/unstranded = 0.98,
      so τ = 0.8 picks **forward**, as a 3′ library should. The forward
      branch is no longer synthetic-only.
    - [~] End-to-end check of (b)+(c): HSV-1 SRR8315713 run with **no `-x`**
      (job 25695959, `scripts/slurm_quant_sw21_hsv1.sh`, output
      `runs/combined_sw21/`). Pass: detection → dropseq, kb log shows
      `-w None`, and barcodes/HSV-1 molecules return to ~1.8M / ~32k (vs
      5,468 / 23,170 with the knee allowlist, job 25666447).
- [x] `DEF-04` — *(2026-10-10: no shipped GTF carries a `whole_genome` gene any more, `panel_integrity.py` reports 0; the gene-level exclusion code is deferred: it only affects FASTA-only user references where the whole-genome gene is the virus's only unit, so it needs a design call, not plumbing.)* `whole_genome` tag in the catalogue and its exclusions (Q12). **Closed 2026-11-02 (user decision: keep + warn, `codex/def04-warn`):** the whole-genome gene is kept, since it can be the virus's only unit and excluding it would hide the virus. `prepare_reference_inputs` now logs one warning naming accessions that have only a whole-genome unit; their counts are whole-genome, not per-gene. Pinned by `test_whole_genome_only_virus_is_kept_and_warned`.
  - 2026-10-12 (grill, user-confirmed): deferred past the exploratory public-dataset runs; no shipped reference is affected.
- [x] `DEF-08` — lock `env_full`, and add a snakemake 9 dry-run to CI (Q9).
  - 2026-10-04: CI gains a `snakemake9-dryrun` job (`snakemake>=9,<10` +
    `test_snakefile_dag.py`). It has not run on a runner yet; watch for the
    `connection_pool` build issue. Locking env_full is still open.
  - 2026-10-10 (wave 4): the lock target is `viralscan_test_full`, not
    `benchmark_runs/legacy_v2_v3/env_full` (a stale kb 0.28.2 env). The explicit
    lock is `environment.explicit.txt` (see REL-03). `tests/test_snakefile_dag.py`
    passes 13/13 (incl. the 9 integration-marked dry-runs) with that env's
    snakemake 9.23.1. The CI-runner result of `snakemake9-dryrun` stays the user's.
  - 2026-11-02 (`PLAN-RECON-01`): the CI job `Snakemake 9 dry-run (DEF-08)` runs and passes on every PR. Only the `viralscan_test_full` lock is left.
  - 2026-11-04 (`codex/lane-p1-release`): closed. `environment.full.explicit.txt` (619 rows) locks `viralscan_test_full`: `scripts/write_explicit_lock.py` from its `conda-meta`, plus the two REL-03-PIPCHECK corrections taken from `environment.explicit.txt` (`snakemake-interface-common` 1.23.0, `cython`), because that env still holds 1.23.1 and no `cython`. `environment.explicit.txt` is now the runtime-only image lock (441 rows). The dev lock is not replay-verified (no install here) and pins older versions than the image lock (pillow 12.0.0, filelock 4.0.10, nbconvert 7.17.1, virtualenv 21.14.5); `tests/test_conda_lock.py` checks its shape offline, and a `micromamba create --dry-run` test runs under `-m network` where micromamba exists. Refresh it from a rebuilt env when the test env is rebuilt.
## WP2 — Install, lock, and artifact parity

### WP2A — Pip and locked environment

- [~] `REL-03` — generate and commit reproducible runtime/development lockfiles
  - 2026-10-10: `uv.lock` committed (`c5c4f9c`); `uv lock --check` passes. Runtime conda lock still open.
  - 2026-10-28 (`codex/lock-refresh`): `uv.lock` was stale since the 2026-10-20/22 `pyproject.toml` changes
    (scautoqc extra, taxonomy); CI never checked it. Regenerated with uv 0.11.14 `uv lock --python 3.11` on local
    disk: 64 packages added (docs and scautoqc extras), none removed, no existing pin moved. The lint job now runs
    `uv lock --check`, so a `pyproject.toml` change without a lock refresh fails CI.
  - 2026-10-10 (wave 4): runtime conda lock `environment.explicit.txt` committed: 487
    conda packages (URL + md5, sorted), from `viralscan_test_full` (matches `environment.yml`:
    kb-python 0.30.2, snakemake 9.23.1, STAR 2.7.11b), written by
    `scripts/write_explicit_lock.py` from `conda-meta` because no conda binary is on PATH.
    Equivalent to `conda list --explicit --md5`; pip-only packages are not listed (as there).
    The file name follows the command already documented in `environment.tools.lock.txt`.
    `environment.tools.lock.txt` has no generator in the repo (hand-written sha256 rows) and was
    left as is. Not done: no `conda create --file` replay test (needs the network); the
    `environment-file` CI job still builds from `environment.yml` (proposed: switch it to
    `environment-file: environment.explicit.txt` once the user has replayed the lock). Status
    stays `[~]` until that replay and REL-06.
  - 2026-10-23 (REL-03-PIPCHECK): the first replay was the v3.0.0rc1 release Docker build (run 40007587542), and its
    `pip check` failed. The lock (and `viralscan_test_full`) held `snakemake-interface-common` 1.23.1, which needs
    `packaging>=26.1`, while snakemake 9.23.1 needs `packaging<26`; `pyseq-align` 1.0.2 needs `cython`, which was absent.
    Fix: pin `snakemake-interface-common-1.23.0-pyh84498cf_0` (`packaging>=24,<26`; satisfies every
    snakemake-interface-* dependent) and add `cython-3.3.0-py311h781f220_0` (deps already locked). Lock is now 488 rows;
    both md5s were checked against the downloaded files. No env replay was done here (installs are the user's job); the
    release Docker job is the replay.
  - 2026-10-04 prep: `environment.tools.lock.txt` lists the verified binaries
    (version, build, sha256) and the user's lock commands (conda-lock or
    pixi, `uv lock`). Resolving the locks needs the network (user).
  and an exact external-tool version manifest.
  - 2026-11-04 (`codex/lane-p1-release`): replay coverage added. `tests/test_conda_lock.py` checks both locks offline (`@EXPLICIT`, URL + md5 on every row, no duplicate names, sorted, the PIPCHECK pins) and has a `micromamba create --dry-run --file` test (marker `network`, skipped without micromamba). New CI job `environment-lock` builds from `environment.explicit.txt` with `setup-micromamba` (`environment-file:` accepts an `@EXPLICIT` file), installs the package, runs `pip check` and the tool smoke test. The `environment-file` job is kept, not switched: it validates the documented `environment.yml` install that the README tells users to run. Left (user): read the first CI result of `environment-lock` (never run on a runner; `pip check` there is the real replay), and `REL-06`.
- [~] `REL-04` — build wheel and sdist once, run `twine check`, inspect packaged
  assets, install each in a clean environment, and write `SHA256SUMS`.
  - 2026-10-02: built once from a `git archive` export with the codex
    env (`build --no-isolation --skip-dependency-check`, no network).
    - Outputs: wheel 587,519 B and sdist 663,361 B. `twine check` passes
      both.
    - Both install offline into a `--system-site-packages` venv and report
      `viralscan 3.0.0.dev0`.
    - `SHA256SUMS`: whl `9061229c…`, sdist `d718456a…`; `sha256sum -c` is OK.
    - The first `check_ship_scope` run failed: 9 members were missing from
      `config/public_ship_scope.json` (`virus_identity.py`, `sensitivity.py`,
      `index_exclusions.tsv`, `run_complete.schema.json`). They were added in
      this merge; the re-check is recorded below.
    - Still open: clean installs from an index (needs the network; REL-05)
      and the `release.yml` steps (REL-13).
  - Re-check after the allowlist fix (2026-10-02, HEAD a968a63 export):
    the build succeeds, `twine check` passes on both artifacts,
    "ship-scope validation passed", and `sha256sum -c` is OK.
  - 2026-10-12 repeat (HEAD `4cd916f`, `git archive` export in a clean temp dir): isolated `python -m build`
    (build 1.5.1; the network was available, so no `--no-isolation`) -> `viralscan-3.0.0.dev1` wheel 770,724 B and
    sdist 895,952 B. `twine check` PASSED both; `check_dist_size.py --max-mb 60` exit 0; `check_ship_scope.py`
    "ship-scope validation passed"; no `*.gtf`/`*.fa`/`*.fastq` member; `sha256sum -c` OK (wheel `f27f17c2...`,
    sdist `c582af61...`). Both install into separate Python 3.11 venvs (no system site packages, deps from PyPI;
    `pip check` clean, `viralscan --version` 3.0.0.dev1). Evidence: `analysis/release_checks/2026-10-12/`
    (`SHA256SUMS`, member lists, `rel04_build_and_venvs.txt`). Still `[~]`: to be repeated on the finished source
    (these hashes belong to `4cd916f`, not the release), and the `release.yml` steps are REL-13.
- [~] `REL-05` — run `doctor --profile pip` and `validate-run` against a packaged
  v3 fixture from both clean installations.
  - 2026-10-12: `scripts/release_package_smoke.py` (packaged-asset check, synthetic conserved v3 fixture, then
    `viralscan.menu doctor --profile pip` and `validate-run`) exits 0 from both clean installs (wheel venv and sdist
    venv, `viralscan` imported from site-packages): doctor `ok: true`, 11/11 schemas load, `validate-run`
    `ok: true`, `issues: []`. Log: `analysis/release_checks/2026-10-12/rel05_doctor_validate_run.log`. Source was
    `4cd916f`; repeat on the finished source. Not covered: the bundled-panel run from a clean install is still
    blocked by `REF-11`, and `doctor` (pip profile) checks no external tools by design.
### WP2B — Containers and parity

- [~] `REL-06` (2026-11-30, DOCS-DRIFT-02 audit 2026-11-30: no longer blocked; lock and wheel exist and the `Dockerfile` builds from `environment.explicit.txt` plus the wheel; left: the release workflow's image build on a tag) — Miniforge is digest-pinned; rebuild Docker from the committed
  lock and the exact tested wheel rather than from a mutable source install.
  - Blocked (2026-10-02): needs the committed lock (`REL-03`, `[ ]`) and the tested wheel (`REL-04`). (2026-11-04: `uv.lock` is committed and CI-checked since #141 and REL-04 passed on 2026-10-27; the remaining blocker is a CI docker build, which the release workflow's image job now does on a tag.) No docker daemon here, and verification needs a CI build job.
  - 2026-11-02: Miniforge pin moved from a 2024-06 Ubuntu 20.04 single-arch manifest (`sha256:1bfb5a53...`) to the
    `26.9.4-0` multi-arch index (`sha256:63d72ead...`, Ubuntu 24.04, built 2026-10-24); see `REL-11`. Not yet built in CI.
- [~] `REL-07` — publish a versioned OCI candidate, record its digest and tool
  manifest, and never assign `latest` to an RC.
  - 2026-11-04 (`codex/rel-07-14-plumbing`, code half): already held, `release.yml` `container` job: pushes the scanned
    image under the version tag, writes the digest to `release-assets/OCI_DIGEST` (the `Publish the scanned image` step),
    and `latest` is added only for `^v[0-9]+\.[0-9]+\.[0-9]+$` (the `meta` step; run for `dev1`, `a1`, `b1`, `rc1`, `rc2`
    and stable in `test_actual_release_tag_step_preserves_latest_for_prereleases`). New: step `Record the tool manifest`
    runs `scripts/release_parity.py versions` inside the pushed image and ships `tool-manifest.json` (kb-python, kallisto,
    bustools, minimap2, samtools, snakemake, STAR, viralscan + digest). `kb --version` prints usage and `kb info` exits
    non-zero, so kb-python is read from distribution metadata. Static tests: `tests/test_release_static.py`.
    Needs a tag run: the first push, the digest and the manifest content. Not verified (no docker here).
  - 2026-11-04 (`codex/lane-p1-release`): re-read `release.yml` `container` job against the row; no gap found. Nothing here can run before a tag.
- [~] `REL-08` — build Apptainer/SIF from that OCI digest rather than performing
  a separate dependency solve; record the SIF SHA-256.
  - 2026-11-04 (code half): `scripts/release_sif_definition.py` (refuses mutable tags; `Bootstrap: docker`, `From:
    <repo>@sha256:...`, no `%post`) was already called by the `container` job. New `sif` job (`needs: container`):
    checks the def's `From:` equals `OCI_DIGEST`, `apptainer build`, `apptainer test`, then ships
    `viralscan.sif.sha256` (release asset) and the SIF itself as a 7-day workflow artifact (`sif`). Apptainer
    1.5.4 via `eWaterCycle/setup-apptainer` v3.0.0 (SHA-pinned; `1.5.4` is the README's example version, not tried here).
    Decision for the user: the SIF is not a release asset (size, and a SIF rebuild is not byte-identical); to host it
    push it to GHCR with `apptainer push oras://`, not added. Needs a tag run.
  - 2026-11-04 (`codex/lane-p1-release`): re-read the `sif` job against the row; no gap found (def built from `OCI_DIGEST`, `From:` check, SHA-256 recorded). Cannot run before a tag.
- [~] `REL-09` — run the identical tiny workflow in locked conda, Docker, and
  Apptainer and compare validated molecule counts and deterministic output hashes.
  - 2026-11-04 (code half): `scripts/release_parity.py run` runs `tests/data/evidence_tiny` (kallisto index, then
    `viralscan run --tchem off --cell-calling none`, then `validate-run`) behind a `--runner` command prefix and
    writes per-environment molecule totals, the validate-run verdict and a SHA-256 per output file. New `parity` job
    runs it three times: `micromamba create --file environment.explicit.txt` + the tested wheel, the image digest by
    `docker run`, and the SIF by `apptainer exec`. `publish` now needs `parity` and `sif`. `--tchem off` because
    `auto` depends on whether a tchem binary exists in the environment and the fixture reads are not a real kit
    (`auto` stops the fixture run with `no_match`). Local conda leg run twice (`viralscan_test_full`, kb-python 0.30.2, kallisto 0.52.0 used by
    `kb count`, bustools 0.45.1, `viralscan 3.0.0rc1`, separate work dirs): `validate-run` ok, 1 molecule of
    `VIRUS_TARGET`, 27 files hash-identical (the BUS files, `cells_x_genes.mtx`, every `results/*.tsv`), 21 explained
    differences, `compare` ok. It found three more path-dependent files (`README.txt`, `chemistry_sanity.json`,
    `artifact_inventory.json`), now on the explained list, and that the fixture index must be built with the kallisto
    that `kb count` uses (`tool_path`), not the one on PATH (0.51.1: "Corrupted index"). Docker and Apptainer legs not run.
    Known wart: the docker leg fixes the container cwd to the workspace (`-w $PWD`), so `.snakemake/` lands in the
    workspace root, not in `parity-work/docker`; hashing covers `out/` only, so parity is unaffected. The `parity` job
    builds the 487-package env, pulls the image and holds the SIF on one runner: disk may be tight. `setup-micromamba`
    is called with no environment inputs (its README: it then installs only the executable); the env is made by
    `micromamba create --file environment.explicit.txt`. Local runs were conda against conda, so they show same-environment
    determinism, not cross-environment parity. Needs a tag run for the docker and apptainer legs and the workflow YAML itself.
  - 2026-11-04 (`codex/lane-p1-release`): re-read the `parity` job against the row; no gap found (same command in three runners, `publish` needs it). Cannot run before a tag.
- [~] `REL-10` — save `analysis/release_parity/parity_report.json` with commands,
  versions, digests, hashes, and explained nondeterministic files.
  - 2026-11-04 (code half): `release_parity.py compare` writes the report (reference environment, per-environment
    kind/digest/versions/commands/molecules, `deterministic_files` with hashes, `explained_nondeterministic_files` with
    per-environment hashes and a reason, the rule list) and exits 1 on any molecule, validation or unexplained hash
    difference. The explained list is `EXPLAINED_NONDETERMINISTIC` in the script (run manifest/completion marker,
    config, summary, report, kb/run info JSON, `.h5ad`, `*.done`, `log/`, `.snakemake/`). Unit tests with fake
    per-environment results: `tests/test_release_parity.py`. The `release-parity` artifact (results + report) is a
    release asset. Needs a tag run to produce the real report.
  - 2026-11-04 (`codex/lane-p1-release`): re-read `release_parity.py compare` and the `release-parity` artifact path against the row; no gap found. The real report exists only after a tag run.
### WP2C — Supply chain and release workflow

- [~] `REL-11-BUMP` (2026-12-02, `codex/rel11-bump-sdist-docs`; user directive: bump what has a fix, never sign): `uv lock --upgrade-package` per package, nothing else moved. Done: certifi 2026.7.22 -> 2026.11.20, gitpython 3.2.0 -> 3.2.1, filelock 3.32.2 -> 4.1.0 (python < 3.11) and 4.3.2 (>= 3.11), pillow 12.3.0 -> 13.0.0 (>= 3.11), tornado 6.6 -> 6.6.1 (>= 3.11). `uv.lock` now forks pillow and filelock by python version. **Not fixable in `uv.lock`:** (a) pillow 13 and tornado 6.6 need python >= 3.11, so the python 3.10 branch keeps pillow 12.3.0, tornado 6.5.10 and filelock 4.1.0 (filelock 4.2.1+ needs >= 3.11); only dropping 3.10 or an exception clears them. Owner-steps entry 7 (tornado) is stale for >= 3.11 only, not for 3.10: keep it, narrowed to the 3.10 branch. (b) virtualenv 21.14.5 -> 21.14.9 forces packaging >= 26.4, which forces snakemake 9.25.1 -> 9.15.0 and drops sqlmodel; reverted, left at 21.14.5 (dev only, via `pre-commit`; exception or accept). `scripts/audit_locks.py` after the bump: 5 packages with advisories (filelock 4.1.0, pillow 12.3.0, soupsieve 2.9.2, tornado 6.5.10, virtualenv 21.14.5); soupsieve has new advisories and a newer release, but it is not one of the eight entries, so it was not bumped. **Still the owner's:** rebuild `environment.explicit.txt` (setuptools 84.1.0, tornado 6.6), sign `security/reviewed_exceptions.yaml` (not edited here), re-run the image audit. **Follow-up (2026-12-02, `codex/rel11-pillow-imagecve`, IMAGE-CVE-01 remainder; still never signed):** pillow 13.0.0 is already locked with matplotlib 3.11.1 on python >= 3.11 and nothing there conflicts; the 3.10 branch cannot take it (pillow 13 and matplotlib 3.11 need >= 3.11). soupsieve 2.9.2 -> 2.10 (python < 3.11.5) and 4.1.4 (>= 3.11.5, no advisories) with `uv lock --upgrade-package soupsieve`; this adds a lock fork at 3.11.5, nothing else moved (soupsieve is a beautifulsoup4 dependency). `security/reviewed_exceptions.yaml`: stale uv.lock entries (certifi, gitpython, filelock 3.32.2) dropped; precise entries added for filelock 4.1.0, pillow 12.3.0 and tornado 6.5.10 (python 3.10 branch), soupsieve 2.10 (python < 3.11.5) and virtualenv 21.14.5, each with reason, scope, fixed version and a `removal_condition`; all stay `status: pending maintainer review`. Image: `Dockerfile` and `.grype.yaml` unchanged; the only open image finding is python 3.14.10 (CVE-2026-119170, grype-ignored), and conda-forge still tops out at 3.14.10 on 2026-12-02. **Owner:** sign the pending entries; the conda-lock rebuild (setuptools 84.1.0, tornado 6.6) stays open; dropping python 3.10 would clear the 3.10 leftovers.
- [~] `REL-11` — security CI exists; audit the locked product environment rather
  than the scanner job, add OCI scanning, a full SBOM, dependency/data licence
  report, and reviewed vulnerability exceptions.
  - 2026-12-01 (docs only): the image audit workflow ("Image audit (no publish)", run 46705162932, `main` @ 6b6ede32) **passed**: job "Build and scan the product image" concluded success. It is the first pass since 2026-11-04, and the first run after `IMAGE-CVE-01` (#259) merged. Cleared for the owner's REL-11 sign-off on the OSV and grype exceptions (`docs/plans/2026-12-01-owner-steps.md`); the exceptions themselves stay the owner's call. Re-run it after any Dockerfile or lock change.
  - 2026-10-12 (software part): `scripts/audit_locks.py` audits the locked environments against OSV
    (network, no credentials); output in `analysis/release_checks/2026-10-12/rel11_lock_audit.txt`.
    `uv.lock`: 201 PyPI-registry packages, all hashed, no git/url/path sources, `uv lock --check` passes.
    Found 10 vulnerable pins; bumped the three fixable ones (`urllib3` 2.7.0 -> 2.8.0, `gitpython` 3.1.59 -> 3.2.0,
    `virtualenv` 21.7.4 -> 21.14.5, dev/transitive only; `uv lock --upgrade-package`, no other pin moved).
    **Left for a maintainer decision (reviewed exceptions):** seven pins on the `python < 3.10` branch have no fixed
    release that supports 3.9 (pillow 11.3.0, requests 2.32.5, urllib3 2.6.3, setuptools 82.0.1, pytest 8.4.2,
    filelock 3.19.1, soupsieve 2.8.4; pillow/requests/urllib3 are runtime). Either drop Python 3.9 from
    `requires-python`/CI (3.9 is end-of-life) or record each as a reviewed exception; not decided here.
    `environment.explicit.txt` (487 conda packages, 429 conda-forge + 58 bioconda, md5 on every row, no duplicate
    names) has no name-matched OSV advisory (approximate: OSV has no conda ecosystem; urllib3 2.8.0, requests 2.34.2,
    pillow 12.3.0 are in it). Still open: OCI scan/full SBOM/licence report run only on a tagged release
    (needs docker), no exception file exists, and no scan was wired into CI as a gate because the 3.9 branch
    would turn it permanently red until the decision above is made.
  - 2026-11-02 (image-audit triage, run 40038144113): the `v3.0.0rc1` release run failed at "Audit the product image
    before publication" (grype 0.118.0, `--fail-on high`, 545 packages, distro `ubuntu 20.04`, "EOL distro: data may be
    incomplete") before any push. **The per-CVE list is not recoverable**: the scan wrote only
    `release-assets/oci-vulnerabilities.json`, which was never uploaded, and the run's logs are not printed. Done:
    (1) Dockerfile base moved off the EOL Ubuntu 20.04 image (see `REL-06`), the likeliest source of OS-package findings;
    (2) `release.yml` now prints every High/Critical match (id, package, version, fixed-in, path) and uploads
    `oci-vulnerabilities.json` as artifact `oci-vulnerabilities` even when the scan fails, so the next run is triageable.
    **Not done, needs a CI run:** no `.grype.yaml` exception was written, because an entry needs a real CVE, package
    and review date and none is known; an unevidenced ignore file would only hide findings. Local re-scan was not possible
    (no docker; running a downloaded grype binary was refused). Next: re-run the release job on a moved tag
    (`RC-03`, maintainer), read the printed list, bump conda pins in `environment.explicit.txt` where a fix exists, and
    list the rest in `.grype.yaml` (one `vulnerability:` entry per CVE, with `reason` and a review date in a comment).
  - 2026-11-03: new `image-audit.yml` (PR paths filter + `workflow_dispatch`, no login/push/tag) builds the image and runs
    the same grype gate. First scan on Miniforge 26.9.4-0 (Ubuntu 24.04, 1055 packages): 76 High/Critical rows. Pins bumped
    in `environment.explicit.txt` (md5 from conda-forge repodata; dependencies checked against the lock by script, no
    solver run): pillow 12.3.0 -> 13.0.0, curl/libcurl 8.22.0 -> 8.23.0, python 3.11.16 -> 3.11.18 (+libpython, libsqlite),
    brotli family 1.2.0 -> 1.2.1, certifi 2026.10.18, nbconvert 7.17.2, filelock 4.2.1, gitpython 3.2.1. Not fixable by a pin:
    krb5 1.22.2 (no fixed release), gcc 4.8.5 (3 CVEs), virtualenv 21.14.5 (21.14.9 not on conda-forge), rust `zip` 8.6.0 (inside a
    locked binary), base-env python 3.14.9, deb libbrotli1. No ignore entries yet (user decision).
  - 2026-11-03 (user-approved bundle): (1) the image lock is now solved from `environment.image.yml` (runtime only: no
    pytest, ruff, mypy, pre-commit, virtualenv, sphinx, jupyter front ends; 440 packages, was 487) with micromamba on local
    disk (`R4_51` env, strict conda-forge > bioconda, every other package pinned to its old version, so only the security
    bumps moved); `environment.yml` is unchanged and still serves CI and dev. `gget` and `pyfiglet` stay (optional runtime
    features). `kb-python` requires `nbconvert` and `snakemake` requires `gitpython`, so both stay at fixed versions.
    (2) Dockerfile: `apt-get install --only-upgrade libbrotli1` and `mamba update -n base python>=3.14.10`.
    (3) `.grype.yaml`: 8 reviewed exceptions, review date 2027-02-01: krb5 1.22.2 (5 CVEs, no fixed release) and "gcc 4.8.5"
    (3 CVEs; grype misread the version of the conda gcc 16.2.0 driver, `libexec/gcc/.../16.2.0/gcc`, per the SBOM).
  - 2026-11-04 (`codex/lane-p1-release`): (1) `security/reviewed_exceptions.yaml` scaffold: 8 entries (the OSV name matches the audit finds today: setuptools and tornado in the image lock; certifi, filelock, gitpython, pillow, tornado, virtualenv in `uv.lock`), each with scope, advisory ids and a reason, all `pending maintainer review`. `scripts/audit_locks.py` reads it: a pending entry only labels, a `reviewed` entry silences exactly its listed ids (`tests/test_conda_lock.py`). The seven Python 3.9 pins in the 2026-10-12 note are gone (3.9 dropped, `requires-python >=3.10`). Container exceptions stay in `.grype.yaml` (8 entries, user-reviewed 2026-11-03). (2) The locked product environment is audited in `release.yml` (`container` job, non-gating step, output `lock-audit.txt`) and the locks plus the exception file ship as release assets; the weekly `lock-audit.yml` already audits `environment.explicit.txt`, which is the product lock. (3) `image-audit.yml` run 41771584074 (2026-11-04) passes on main-line pins. Left (user): review each exception entry; the OCI scan, SBOM and licence report run on a tag.
  - 2026-11-26 (`codex/firstrun-01`, note only): the image audit on PR #244 failed on new high advisories that are not in `security/reviewed_exceptions.yaml`: CVE-2026-109518 (apt / libapt-pkg6.0t64 2.8.3, fixed in 2.8.4ubuntu0.1), GHSA-mmhr-3c5m-f64f and GHSA-6655-6qjp-jx7x (soupsieve 2.10, fixed in 3.0.2 and 4.0.0), and CVE-2026-119170 (python 3.14.10, fixed in 3.14.11). The image passed on 2026-11-04. Needs owner sign-off as reviewed exceptions or a base-image bump; the Dockerfile base pin (`condaforge/miniforge3@sha256:63d72ead...`) was not changed here.
  - 2026-11-26 (`codex/image-cve-01`, IMAGE-CVE-01): apt and soupsieve findings fixed by pin (see that row); `python` 3.14.10 (CVE-2026-119170) not fixable yet, conda-forge tops out at 3.14.10. No exception file touched.
  - 2026-11-26 (`codex/rel11-cve-exception`): exception drafted; owner sign-off pending. `.grype.yaml` gains one entry, CVE-2026-119170 on `python` 3.14.10 (base env), review by 2027-01-15 (a proposal; the owner may change it). No conda-forge 3.14.11 as of 2026-11-26. Not run locally (no grype here); `image-audit.yml` on this PR is the check. The owner signs; until then the `release.yml` `container` gate stays a draft fix, not an accepted risk.
- [~] `REL-12` — pin GitHub Actions by commit SHA and generate provenance/
  attestations for wheel, sdist, OCI, SIF, locks, and checksums.
  - 2026-10-10: `check_actions_pinned.py` and the prerelease-keeps-`latest` rule are verified by mutation
    (`tests/test_release_static.py`). Pending (user): resolve action SHAs (network), review `uv.lock`, docker
    build, wire `check_versions`/`check_actions_pinned` into CI and `release_sif_definition.py` into `release.yml`.
  - 2026-10-12 (software part): every `uses:` in `ci.yml` and `release.yml` (40) is now a 40-hex commit SHA with a
    `# vX.Y.Z` comment, resolved with `gh api repos/<action>/commits/<tag>` (`scripts/check_actions_pinned.py`
    passes). `checkout` v7.0.1, `setup-python` v7.0.0, `upload-artifact` v7.0.2 and `download-artifact` v8.0.2 are
    first-party Node 24 majors (`action.yml` `using: node24` verified); the third-party actions keep their current
    major at its latest release (codecov v4.6.0, setup-micromamba v1.11.0, docker/setup-buildx v3.12.0,
    build-push v6.19.2, login v3.7.0, anchore sbom v0.24.3 / scan v7.4.2, pypi-publish v1.14.2; the `release/v1`
    branch is now an immutable SHA). The docker, codecov and micromamba actions at those majors are still Node 20:
    moving them to their Node 24 majors (codecov 7, micromamba 3, buildx 4, build-push 7, login 4) changes inputs and
    defaults, cannot be exercised without a CI run or a tag, and is left to the maintainer. `check_actions_pinned`
    and `check_versions` now run in the `ci.yml` lint job. Provenance: `pypa/gh-action-pypi-publish` v1.14.2 has
    PEP 740 `attestations` defaulting to true under trusted publishing, so wheel and sdist are attested at
    publication. GitHub artifact attestations for OCI/SIF/locks/checksums were NOT added (need `id-token` and
    `attestations: write` plus a tag run to verify). Still `[~]`.
  - 2026-10-12 CI hygiene: `ubuntu-latest` becomes Ubuntu 26.04 on 2026-10-19. `actions/python-versions` has no
    `linux26.04` build of Python 3.9 (3.10-3.12 have one), so the `pytest` matrix now runs on `ubuntu-24.04`
    (codecov condition updated). No apt packages, hard-coded tool paths or Python versions elsewhere in
    `ci.yml`/`release.yml`; the other jobs stay on `ubuntu-latest` (3.11/3.12 and micromamba/docker on 26.04 cannot
    be verified before the migration; watch the first run after 2026-10-19).
  - 2026-11-02 (`codex/rel12-13-ci`): re-checked, all 48 `uses:` (incl. the new attest step) in `ci.yml`, `release.yml`, `docs.yml` and
    `lock-audit.yml` are 40-hex SHAs with `# vX.Y.Z` (`check_actions_pinned.py` clean; `ci-gate` also runs it).
    Added GitHub build-provenance attestations for the wheel, sdist and `SHA256SUMS` in the `publish` job
    (`actions/attest-build-provenance` v4.2.2, `attestations: write`; workflow permissions only, no repo setting).
    Still `[~]`: OCI image, SIF and lock attestations are not added (the image digest exists only in the `container`
    job; needs a tag run to verify), and the attest step is untested until a tag run. Maintainer: verify with
    `gh attestation verify` after the first release; the Node 20 action majors stay as noted above.
  - 2026-11-04 (`codex/rel-12-13-actions`): re-resolved all 15 distinct pins in `.github/workflows/*.yml` against their release tags (annotated tags dereferenced); every SHA matches its `# vX.Y.Z` comment. New `tests/test_workflows_pinned.py` parses all five workflows (pin + version comment). Nothing else code-only is left; still `[~]` for the OCI/SIF/lock attestations and the Node 24 majors (maintainer, need a tag run).
  - 2026-11-04 (`codex/lane-p1-release`): not touched. SHA resolution stays user-owned; the OCI, SIF and lock attestations still need a tag run.
- [x] `REL-13` — make release publication depend on green CI for the exact tagged
  SHA; build distributions once and make all downstream jobs consume them.
  - 2026-11-02 (`codex/rel12-13-ci`): already in `release.yml` (landed with the release-CI work; row was stale). `ci-gate`
    runs `scripts/check_release_ci.py` (latest `ci.yml` push run on `main` for `git rev-parse HEAD` must be
    completed/success, run id uploaded as `release-ci.json`); `build` builds and tests wheel+sdist once; `container`,
    `publish` and `release-assets` consume the `dist` artifact after `sha256sum -c`. Pinned by
    `tests/test_release_static.py`. Limit: the gate needs a CI run on the tagged SHA, so tag a commit already on `main`.
  - 2026-11-04: `tests/test_workflows_pinned.py` also asserts that every `release.yml` job reaches `ci-gate` through `needs` and that `container` and `publish` need it directly.
- [~] `REL-14` — add protected TestPyPI/PyPI environments, stable approval, GitHub
  release assets, and separate RC/stable container tag behavior.
  - 2026-11-04 (code half): already held in `release.yml`: `build` picks `pypi` for `^v[0-9]+\.[0-9]+\.[0-9]+$` and
    `testpypi` for every other tag (`b`, `rc`, `a`, `dev`); `container` and `publish` use that environment; stable
    goes to PyPI, the rest to `test.pypi.org/legacy/`; `latest` is stable-only; prereleases are marked on the GitHub
    release. New static tests run the channel step for `b1`/`rc1`/`dev1`/stable and pin the publish steps. The release
    asset list is now tested: wheel, sdist, `SHA256SUMS`, `release-ci.json`, OCI SBOM, vulnerability report, licence
    metadata, `OCI_DIGEST`, `tool-manifest.json`, `Singularity.release.def`, `viralscan.sif.sha256`, parity results
    and `parity_report.json`.
  - **User steps (repo settings, not done here):** (1) Settings, Environments: create `testpypi` (deployment
    tags `v*`, no reviewers) and `pypi` (required reviewers, deployment tags `v*`). (2) On test.pypi.org and pypi.org add
    a pending trusted publisher: owner `mdmanurung`, repo `ViralScan`, workflow `release.yml`, environment `testpypi` /
    `pypi` (`RC-02`). (3) Make the GHCR package `viralscan` public so outside labs can pull. (4) Bump the version to
    `3.0.0b1` in `src/viralscan/__init__.py`, `Dockerfile`, `Singularity.def`, `conda-recipe/meta.yaml`,
    `CITATION.cff` (`scripts/check_versions.py --tag v3.0.0b1` must pass), merge, wait for CI on `main`, tag the
    merged commit. Same steps are in `MAINTAINER_CHECKLIST.md`. Open: the first tag run exercises `sif` and `parity`,
    which have never run; a failure there blocks `publish`, so expect to move the tag (as `RC-03` already plans).
  - 2026-11-04 (`codex/lane-p1-release`): re-read the channel, environment and asset steps against the row; no gap found. The release now also carries `uv.lock`, both conda locks, `reviewed_exceptions.yaml` and `lock-audit.txt`. Cannot run before a tag; the repo-settings steps above stay with the user.
- [!] `REL-15` — maintainers must provide final author, licence-holder,
  maintainer/contact, ORCID, affiliation, support-window, and trusted-publisher
  metadata.
## WP3 — Preregister scientific validation

No open rows; done rows are in the PLAN archive (see Next action).

## WP4 — Freeze production references

### WP4A — Profiles and provenance

- [~] `REF-02` — fail-closed fetches and manifests exist; complete accession
  version, taxonomy, snapshot, retrieval date, SHA-256, length, licence, cluster,
  representative status, rationale, and missing-accession fields.
  - Blocked (2026-10-02): the licence fields need `REF-05`. Wiring the manifest into the production builder is `REF-03` (`[ ]`).
  - 2026-11-04 (`codex/lane-p3-reference`): the licence field is no longer empty. Manifest rows now carry a draft `source_licence.terms` (prefix `DRAFT, needs maintainer/legal review`) from `src/viralscan/source_licences.py` for `NCBI nuccore`, `Ensembl cDNA` and `local_input`; `status` stays `unreviewed`. **Left (user):** the reviewed sign-off in `REF-05`; cluster and representative fields for the production panel come with the `REF-07` curated manifest.
- [x] `REF-03` — apply identical masking, duplicate-ID/sequence validation, and
  manifest generation to dedicated and combined build paths.
  - **Masking and gate done 2026-10-07.** `build_combined_reference` takes `mask=True` and runs
    `mask_low_complexity` (`MASK-01`) on the viral FASTA, then the same `_enforce_low_complexity_gate`
    the dedicated builder uses (extracted; limit 0 masked, 2 / 5 % with `--no-mask`). Host cDNA is not
    masked or gated (it is full of poly-A); N keeps lengths, so GTF coordinates are unchanged.
    `build-ref` preflights `dustmasker` before any download unless `--no-mask`; `--no-mask` now applies
    to every build path. **Default `build-ref` therefore needs BLAST+ and produces an N-masked viral
    panel.** Duplicate-ID/sequence validation and `write_reference_manifest` were already shared.
  - 2026-10-10 (wave 4): the old "Still open" note is stale. Since `f4320d2`, `menu._build_kb_ref` calls
    `prepare_reference_inputs(mask=True)` (dustmasker, gate, per-sequence `reference_manifest.json`). Remaining
    limitation: that manifest records `host_species="unspecified"` for `--reference`, because a user-supplied
    FASTA/GTF carries no species.
  - 2026-11-04 (`codex/lane-p3-reference`): **done.** `viralscan run --reference --reference-host-species NAME` (also `prepare_reference_inputs(host_species=)`, `menu._build_kb_ref(host_species=)`) records the species in `reference_manifest.json` (`host_species` and host-row `taxonomy.organism`). Default stays `unspecified`. A label only: the prepared FASTA is byte-identical either way (`test_reference_host_species_is_recorded_and_defaults_to_unspecified`). Passing it without `--reference` is an error. `docs/cli_reference.md` regenerated.
- [~] `REF-04` — make frozen inputs rebuild byte-identical panel FASTA/GTF/t2g
  contents and save a reproducibility audit.
  - 2026-10-10 (wave 4): comparison tooling done. `scripts/compare_reference_reproducibility.py A.json B.json`
    (function `compare_reproducibility`) exits 0 when two `reference_reproducibility.json` files agree on
    `content_sha256` and every per-file digest, else 1 with one `field: a != b` line per difference. The
    binary `.idx` is not claimed. Test: `tests/test_compare_reference_reproducibility.py`. **Left (cluster
    task):** rebuild the real frozen-input panel twice and save the comparison as the audit.
  - 2026-11-04 (`codex/lane-p3-reference`): no job submitted from this lane. The user's G4 byte-rebuild of cat42d is already queued (Slurm job 25954275, `g4_cat42d_rebuild`, repro `scripts/slurm_g4_cat42d_rebuild.sh`, writes a fresh `rebuild_g4_2026-11-04/`); a second copy would only repeat it. New: `scripts/make_panel_reference_manifest.py` turns any finished panel build dir into `reference_reproducibility.json`, so the frozen build and the rebuild compare with `scripts/compare_reference_reproducibility.py`. Tests `tests/test_make_panel_reference_manifest.py`.
  - Small real check (3 anellovirus genomes, real `dustmasker` and `kb ref`, `menu._build_kb_ref` twice, fresh dirs): `content_sha256` and every file digest identical, but the two `index.idx` files differ (sha256 `b629bdeb...` vs `fa32a861...`). So the binary index is not byte-reproducible, which is why it stays out of the audit. **Left (cluster, after job 25954275):** run `make_panel_reference_manifest.py` on `viral_ref_cat42d/build` and on `rebuild_g4_2026-11-04/build`, then compare the two audits.
- [~] `REF-05` — replace vague source-data licence text with reviewed terms for
  every redistributed or fetched reference source.
  - 2026-11-04 (`codex/lane-p3-reference`): **draft table written**, `docs/reference_licences.md` (NCBI GenBank/RefSeq, NCBI Taxonomy, Ensembl 116, 10x GRCh38-2024-A genome D-list, the Clareau-lab accession list, igv.js, user input), each with the published terms, URL and an open question. Marked draft; no row is `reviewed`. **Left (user):** maintainer/legal review and sign-off. Questions: which licence for the ViralScan-authored GTF archive; do derived GTFs need a per-record claim check; what are the 10x reference-bundle terms; is an index built from Ensembl cDNA a redistribution.
  - 2026-11-04 (`codex/docs-orphan-licences`): `docs/reference_licences.md` marked `orphan` so Sphinx `-W` passes on main; it joins a toctree after the licence review.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **working position adopted** (`docs/reference_licences.md`, now titled 'working position'): ViralScan GTF archive CC BY 4.0; derived GTFs get no per-record claim check, with an NCBI attribution and disclaimer; the 10x GRCh38-2024-A bundle is never redistributed; an Ensembl-derived index is redistributable. **Left:** a legal glance before the Zenodo deposit; the manifest stays `unreviewed` until then. The page stays `orphan` (not added to a toctree).
- [!] `REF-11` — publish the viral annotation panel archive and register its
  Zenodo DOI. `src/viralscan/data_fetch.py` pins
  `VIRAL_DATA_DOI = "10.5281/zenodo.20112332"`, but that identifier is **not
  registered**: `https://zenodo.org/api/records/20112332` returns
  `{"status": 404, "message": "The persistent identifier is not registered."}`
  and `https://doi.org/10.5281/zenodo.20112332` also returns 404, while an
  unrelated third-party DOI referenced elsewhere in the repo resolves normally.
  The 195 GTFs remain in `src/viralscan/data/` in the source tree but are absent
  from the installed package, so `viralscan data fetch` — and therefore every
  bundled-panel run from a clean install — fails for all users. Blocks `REL-05`,
  `DOC-05`, and `G2`; currently blocking the `GOV-06` attempt-3 cache pin.
  Owner action: publish the archive and register the DOI, or correct the pinned
  record identifier.
  - 2026-10-20: `scripts/make_panel_archive.py` prepared (not run, not shipped; not in
    `MANIFEST.in` or ship scope). Builds a deterministic zip + `PANEL_MANIFEST.json` +
    `SHA256SUMS` + draft Zenodo metadata after checking the GTFs against
    `analysis/panel_expansion/gtf_corpus_manifest.tsv`. Publishing stays the user's.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **docs wording decided:** docs describe the bundled cache now (`docs/reference_panel.md`, `docs/installation.md`, `docs/cli_reference.md`, `README.md` carry a distribution-status note) and switch to `viralscan data fetch` once the Zenodo DOI is live. DOI `10.5281/zenodo.20112332` is still not registered, so the row stays `[!]`.
### WP4B — Full-genome competition and anellovirus

- [~] `REF-06` — the public `--genome-dlist` path and raw annotations exist;
  build the production curated human-plus-virus index with a checksum-pinned
  GRCh38 D-list.
  - **2026-10-03: grill approved, build and measure.**
    - Finding: the shipped cat42b has no genome D-list. kb's default D-list
      is the positional `combined.fa`, which is 465,769 host cDNA records
      plus the 2,343 viral genomes; that gives 632,261 D-list k-mers.
    - Literature: Sullivan et al., NAR 2025 (PMID 39657125) for the
      distinguishing flanking k-mer mechanism; Luebbert et al., Nat
      Biotechnol 2026 (PMID 40263451) use a host genome + transcriptome
      D-list, but for translated search.
    - Biomni review stalled with no output, so an internal review was used.
  - **Design (single variable):** `viral_ref_cat42d/` is cat42b's inputs
    and pinned code d01043c, with D-list = cat42b `combined.fa` + GRCh38-2024-A
    `genome.fa`, sha256 pinned in `dlist.sha256`.
    - Gates are one-sided: HPV16 may lose at most 1 %, EBV/HSV-1 at most
      5 %, HHV-2 must still be flagged as bleed, and per-gene losses are
      checked. Any increase is investigated.
    - Swap rule (default): cat42d replaces cat42b if every gate passes.
  - **2026-10-05: gates assessed. All pass, so the swap rule applies and
    cat42d replaces cat42b as the latest reference.**
    - Script: `scripts/ref06_compare_cat42b_d.py`, run over
      `multimap_evidence.tsv`.
    - The index has 3,094,720 D-list k-mers, against 632,261 before.
      `combined.fa` is byte-identical to cat42b's.

    | run | cat42b unique / est | cat42d unique / est | gate |
    |---|---|---|---|
    | HPV16 SRR19537341 | 4,769 / 7,725 | 4,771 / 7,726 | ≤ 1 % loss: pass, per-gene order unchanged |
    | EBV SRR12682296 | 184,485 / 747,532 | 184,825 / 749,314 (+0.2 %) | ≤ 5 % loss: pass |
    | HSV-1 SRR8315713 | 14,275 / 23,187 | 14,413 / 23,419 (+1.0 %) | ≤ 5 % loss: pass; HHV-2 still `possible_em_bleed` |
    | covid x213, `--strand reverse` | 74 / 110 across 12 viruses | 4 / 15 | specificity, not a gate |

    - **Per-gene, genes with ≥ 20 unique molecules:**
      - EBV, 46 genes: median 0.0 %. The worst gene is `BaRF1.1`, 1,001 →
        950 (−5.1 %). It is already dropped as a marker, and RRM2 homology is
        a plausible cause, though not checked.
      - HSV-1, 20 genes: worst −1.4 %.
    - **Host-derived background removed.** Spurious low-level unique calls
      went to 0: HHV-6 `p23` (11 → 0 in HPV16 rafts; 18 → 0 in covid), plus
      Monkeypox, MOCV, HPV9, HHV-1 and EBV `EBNA-2` in non-EBV data.
    - **The increases were investigated.** Unresolved molecules fall on
      every run (EBV 1.55 M → 1.39 M, HSV-1 1.10 M → 0.96 M). This is
      consistent with UMIs whose reads conflicted between host-genome and
      viral ECs now resolving to viral, once the host-genome reads are
      D-listed out. Consistent, not proven per molecule.
    - **Side effect: the called cells move.** emptyDrops, with the same
      seed, calls fewer cells:
      - HPV16 rafts: 15,615 → 12,186 (−22 %) and 12,251 → 10,165;
      - EBV and HSV-1: about −1 %.

      The lost barcodes are low-count: median 130 UMIs, against 2,608 in
      the kept barcodes. Kept barcodes lose about 8.5 % of their host UMIs,
      because intronic and intergenic reads are now discarded. HPV16
      infected-called cells fall only 2,006 → 1,964, so `pct_infected` rises
      from 12.8 % to 16.1 %. A protocol consequence: a reference swap moves a
      kb-derived cell anchor. The anchor must therefore be frozen *after* the
      reference (G4), or come from a reference-independent source.
    - Still open for `[x]`: the curated reference manifest (`REF-07`) and
      the G4 freeze. cat42d is the latest reference, not yet the frozen
      production one.
  - **Jobs:**
    - build 25695872;
    - regressions 25695873 (GSE189670) and 25695874 (EBV/HSV-1), both
      afterok;
    - covid x213 `--strand reverse` on cat42b (25695875) vs cat42d
      (25695876).
  - **Side check, tiny HPV16 index (kallisto 0.50.1):**
    - 90-nt reads crossing a CDS end into unmodelled sequence: 0/21
      aligned with the whole-viral-genome D-list (11 D-list k-mers), 1/21
      without it. Fully-inside controls: 18/21 both ways.
    - So these reads are lost by pseudoalignment itself, not by the D-list.
      Removing viral sequence from the D-list is not needed.
    - This supports F-022: gene models must reach the mRNA ends.
  - 2026-11-04 (`codex/lane-p3-reference`): G4 (user, 2026-11-04) freezes cat42d. No cat42d input changed in this lane. The curated manifest is `scripts/make_panel_reference_manifest.py` (see `REF-07`); the freeze itself stays the user's.
- [~] `REF-07` — save the reference manifest, host-homology/low-complexity table,
  index/t2g/GTF, commands, versions, checksums, and build resource accounting.
  - **2026-10-05: the host-homology table is in progress** (only that part; the
    manifest and accounting are untouched). It exists to freeze VAL-01's
    `host_virus_homology` levels, which VAL-01 D7 put ahead of generator code.
    - Script: `scripts/ref07_host_homology_table.py`, output
      `viral_ref_cat42d/ref07/host_homology_loci.tsv`.
    - **Per locus, not per genome.** `build_reference.measure_host_homology`
      keeps the single longest hit per viral record, which answers "is this
      genome host-homologous". VAL-03 needs every host locus, because each is a
      *source* of challenge reads.
    - **Dead end: genome as the minimap2 reference.** `-x asm10/asm20` against
      GRCh38 returns **zero** alignments for all 2,343 genomes — the asm presets
      want long colinear blocks, while viral/host homology is short diverged
      patches — and costs 78 s plus 13 GB just to index. Indexing the 11 MB
      viral panel and streaming the genome as the query uses 0.5 GB, runs ~70x
      faster, and finds the real signal (chr21 alone: 743 hits, HHV-6A/6B
      telomeric and HSV-2).
    - Levels are chosen from **training** clusters only, with low-complexity
      hits excluded, because `low_complexity` is its own VAL-01 factor. Hits are
      clustered by their *viral* interval and whole clusters are assigned, so a
      multi-copy family cannot straddle the split (D4).
    - Sensitivity control: the genomes whose spurious calls the REF-06 D-list
      removed must each appear in the table
      (`scripts/ref07_level_proposal.py`).
  - **2026-10-05: the table is built, and the result changes `VAL-01`
    (finding F-023).** 5,971 alignments over 51 of 2,343 genomes, in 89
    clusters (union-find over viral and host intervals; 70 training, 19
    holdout). An earlier draft said 112, which was the count before the union-find
    fix.
    - The sensitivity control passes 8/8, so the result is not an alignment
      failure.
    - **98.8 % of the viral bases that align to GRCh38 are low-complexity**,
      while dustmasker covers only **4.50 %** of the panel's bases. Exactly
      **1** of 89 clusters carries a 31-mer outside low-complexity, and **0**
      of those are also exonic. Only **12** hits touch a transcript 3' window,
      which is what a 3' chemistry samples.
    - **The sensitivity control is synthetic, not the genome-level one.**
      Dust-free human exons mutated to a known identity and run through the
      same command recover 20/20 at 0.95 and 0.90, 16/20 at 0.85, 12/20 at
      0.80 (`scripts/ref07_recovery_control.py`). Genuine non-repeat homology
      at 90-95 % would have been found without exception. The earlier 8/8
      genome-level check is too weak to carry this: HHV-6 passes on 1,439
      telomeric hits whatever happens at `p23`.
    - Clusters join on a shared viral segment **or** a shared host locus. The
      first version merged viral intervals per record only, which put
      `chr9:109765432-109765517` (MPXV and Cowpox) and the HHV-6A/6B/7
      telomeres into both partitions. After the fix: 89 clusters and 0 of
      1,721 1-kb host windows in both partitions; realized holdout share
      0.213 against a nominal 0.30, recorded rather than corrected because
      these are templates, not samples.
    - The top contributors are repeat-driven: HHV-6B (1,751 hits, 100 %
      low-complexity), HHV-6A (1,439), Cowpox (690), HPV19 (388), MPXV (364).
      HHV-6's are its telomeric `TTAGGG` arrays against human telomeres.
    - **Consequence:** `host_virus_homology` and `low_complexity` are not
      separable factors, and the identity/aligned-length bands the factor
      describes have no material. `DEF-00` section F puts three options to the
      user; the recommendation is two levels, `none` and `repeat_homology`,
      with each challenge read carrying its own low-complexity fraction in the
      truth manifest. That makes the strata 7 x 2 x 3 = 42 and the floor 168
      samples plus twins.
    - `REF-09` consequently tests mostly low-complexity reads, which `DEF-01`'s
      filter already targets. The protocol should say so rather than let the
      row read as independent evidence.
    - Still open for `[x]`: the reference manifest, the index/t2g/GTF copies,
      and the build resource accounting.
  - 2026-10-10 (wave 4): the dead end above is now fixed in the package too: `build_reference.measure_host_homology`
    uses the viral-panel-as-reference orientation (see `ANDET-02`).
  - 2026-10-10 (wave 4): resource accounting and tool versions are now in `build_receipt`. `_run_kb_ref` records
    `peak_rss_kib` (`getrusage(RUSAGE_CHILDREN).ru_maxrss`, KiB on Linux) with `peak_rss_scope`: it is the
    high-water mark over **every** child process the build has reaped (dustmasker, minimap2 ... as well as kb),
    not kb alone. `record_reference_build` writes `build_receipt.tools` (path, version, SHA-256 for kb, kallisto,
    bustools, dustmasker, cd-hit-est; `null` when absent) via `validation.tool_provenance` plus version probes for
    the three tools `kb info` does not report. `menu._build_kb_ref` now passes `resources=` and `index=` (it
    previously discarded both). Left for `[x]`: the curated-panel manifest itself, the index/t2g/GTF copies, and
    the real build.
  - 2026-11-04 (`codex/lane-p3-reference`): code for the curated manifest done. `scripts/make_panel_reference_manifest.py --build-dir <build> --out-dir <fresh>` reads a finished panel build (read only) and writes `reference_manifest.json` (one row per viral record: accession version, taxonomy, snapshot, retrieval date from the cache receipt or `unknown_legacy_cache`, SHA-256, length, draft licence, low-complexity metrics; D-list path and SHA-256; digests of viral/combined FASTA and GTF, `cdna.fa`, `panel.t2g`, the mask table; index digest and size) and `reference_reproducibility.json`. Run on the frozen cat42d build (login node, 6 min, output to a scratch dir): 2,343 viral rows, `content_sha256` `97193cb0...`, D-list SHA-256 `e368c0e5...` matches `dlist.sha256`; every row has retrieval status `unknown_legacy_cache` because the old NCBI cache entries have no retrieval receipt (no date is invented). **Left (user):** copy the outputs into the repro `viral_ref_cat42d/` at the G4 freeze; resource accounting for the original build is not recoverable (the job predates `build_receipt.resources`).
- [~] `TIER-02` — **new, 2026-10-14 (Q135, Q141; `codex/tier-measures`).** The three measures behind the frozen `probable`
  grid, per `calibration.freeze_scope`. Software only; no data read, no calibration run, `protocol.yaml` untouched (so no
  digest, no DEV record, no collision with `DEV-032` on `codex/sci05-r15-fixes`).
  - `[x]` `src/viralscan/tier_measures.py` (in both lists of `config/public_ship_scope.json`): `molecules_per_cell` (m,
    summed `adata.X` over the index genes, fractions kept), `features_supported` (F over called cells, >= 1 molecule, with
    `n_index_genes`; `cutoff_unattainable`), `support_fraction` (S from an evidence directory), `measure_virus` and
    `probable_cells` (m >= M and F >= f and S >= s*, inclusive, F and S broadcast). `evidence_tiers.TierEvidence` takes a
    float molecule count and `_meets` uses the same relative slack as `utils.infected_masks`.
  - `[x]` F wired into `detection.compute_stats` and `viral_summary.tsv` (`n_features_supported`, `n_index_genes`, called
    cells only, `adata.X`); documented in `docs/output_reference.md`. m is already `viral_molecules_total_est` /
    `per_cell_df` (`is_called_cell`).
  - `[x]` S input is explicit: `support_fraction(evidence_dir, virus, called_barcodes)` reads `molecule_verdicts.tsv.gz`
    from a `viralscan evidence` directory. Population: counted molecules in called cells with a viral alignment (host-only
    molecules excluded and counted); a repeated `(cb, ub)` collapses; zero denominator is `no_counted_molecules`; missing
    directory, missing verdict file and competitor mode are separate reason codes. A manifest naming another target, a hash
    mismatch, or no counted barcode in the matrix raise `EvidenceMismatch` (never a guess).
  - Dependencies, read-only: `molecule_verdict.py` file format as on `main`; the `(cb, ub)` key is the corrected CB-UMI
    that `codex/umi-dedup-q137` audits. The verdicts carry no per-gene coordinates, so "aligned to an index gene" is the
    evidence run's extraction plus a present viral alignment score.
  - Decision: the F >= 1 and m >= M comparisons carry `INFECTED_RELATIVE_TOLERANCE` (1/3 + 1/3 + 1/3 in float32 counts as
    one molecule); sums are float64.
  - `[ ]` Blocker `tier_cutoff_measures` stays: nothing runs `viralscan evidence` for every sample x scored virus
    including negatives (S would be not-estimable on every negative, so the zero-false-call constraint would pass
    vacuously), and competitor mode writes no verdicts. Lifting needs that driver plus a ledgered amendment (next free
    number after `DEV-032`: `DEV-033`), digest refresh and pin chain (r15 has merged; rebase on its digests). Blocker text is partly stale
    (the measure code now exists; the driver does not).
  - **Answered (user decision 2026-11-04): option (c), no `strong` tier in 3.0.** Was the open question: the `strong` grid. Which of (a) a second 45-point grid nested above
    `probable` with its own zero-false-call constraint, (b) a fixed multiple of the `probable` cutoffs, or (c) no `strong` tier in 3.0
    (so H6 and E9 stay candidate against probable)? Until answered, `evidence_tiers` emits no `strong` without a caller-supplied
    point, and the S-measure driver (run `viralscan evidence` for every sample x scored virus, negatives included) is not started
    because its output set depends on the choice.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **no `strong` tier in 3.0** (option (c)); H6 and E9 stay candidate against `probable`. The `strong` path is removed from the code (`TIER-01`), so the grid is one set of cutoffs and the S-measure driver has a fixed output set: run `viralscan evidence` for every sample x scored virus, negatives included, then `tier_measures.support_fraction` on each evidence directory. That driver loops over datasets and writes run outputs, so it belongs in the reproducibility repo (run-and-result work stays there), not in the package; the package side (`support_fraction`, `measure_virus`, `probable_cells`) is complete. The `tier_cutoff_measures` blocker is now only that driver plus the ledgered amendment (`DEV-033`), both repro/user items.
- [~] `TIER-01` — **new, 2026-10-13 (Q96, Q104).** `src/viralscan/evidence_tiers.py`: probable/strong tier code built to
  the frozen `calibration.threshold_search` contract (UC-C1: the 45-point grid is a contract on this code; UC-C6: no
  eligible grid point = `no_tier`). Software only; no calibration was run and no data read.
  - Done (`codex/evidence-tiers`): `grid_from_protocol` parses the grid prose (strict; exactly the three sets in
    order; `protocol.yaml` is untouched, so no digest moves); `select_cutoffs` takes each grid point's training F1, its
    resampling-unit bootstrap SE and the host-only / planted-homology false-call counts and applies the contract
    (eligible = zero calls in both classes; within one SE of the best F1 pick the lexicographic maximum of
    `(molecules, features, support)`; none eligible = `failed`); `calibration_from_dict` refuses an off-grid point and a
    `strong` that is not >= `probable` on every cutoff; `assign_tier` returns `uncalibrated` (no result), `no_tier`
    (failed), else `not_detected`/`candidate`/`probable`/`strong`. `validate_v3_protocol.FROZEN_KEY_CONSUMERS` now lists
    the grid as `consumed: viralscan.evidence_tiers.grid_from_protocol` (was `not_yet_consumed`); the module is in both
    wheel and sdist lists of `config/public_ship_scope.json`. Pins refreshed in the same PR (`output-reference-doc`,
    `validation-protocol-command`, the registry artifact and claim, then the `claim-registry` row).
    Q104 mapping table (`STUDY_LEVEL_TO_PACKAGE_TIER`, documented in `docs/output_reference.md#evidence-tiers`): `L0`
    candidate, `L1` probable, `L2` strong, `L3` strong; `scripts/adjudicate_candidates.py` appends one column,
    `package_tier_analogue` (an analogue by position, not an equivalence and not a package-assigned tier). The two
    scales stay separate: the study adds read-level evidence on top.
  - **Left / needs the user (contract gaps, nothing invented):** (1) the grid and objective define only
    *probable-or-stronger*; `strong` is an optional caller-supplied grid point nested above `probable`, never emitted
    without one; (2) "exact-fragment support fraction" and "distinct supporting molecules per cell / features per
    sample" are inputs (`TierEvidence`) that nothing in the package measures yet; comparisons are inclusive (`>=`);
    (3) the tie-breaker's "one standard error" is read as the SE of the best eligible point; (4) the grid is a prose
    string, so a structured form is a freeze-time item (it would change `calibration.contract_sha256`); (5) not wired
    into `detection`, the Snakefile or any output column (`evidence_tier` keeps its `candidate_*` vocabulary); (6) the
    F1/SE computation and the bootstrap run belong to the `SCI-03`/`SCI-04` executor.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **no `strong` tier in 3.0.** Removed: `TIER_STRONG`, `Calibration.strong`, the nesting check and the `strong` branch of `assign_tier`; `calibration_from_dict` refuses a result that carries a `strong` point; `STUDY_LEVEL_TO_PACKAGE_TIER` maps `L2` and `L3` to `probable` (the highest package tier). Contract gap (1) above is closed. Docs: `docs/output_reference.md#evidence-tiers`. Tests: `tests/test_evidence_tiers.py`. The pinned output-reference doc changed, so the repro pin chain needs a refresh.
- [x] `REF-13` — **new, 2026-09-26.** Detection-side reference visibility and
  - 2026-10-10 (wave 4 audit): a fresh `scripts/panel_integrity.py` run reports **2,626** errors (2,469 transcripts with no exon,
    103 HHV-6B CDS rows with no `transcript_id`, 54 reused `unassigned_transcript_N`) plus 47 catalogue gaps; the drop from 2,629 is the
    removed duplicate `NC_002076.2` GTF. **5** genes (not 6) have neither CDS nor exon (`TTV3_gp6`, `D1P65_gp2`, `EPSTEIN_HHV4_BARF0`,
    `HUM_ADENO_HAdVC_gp12`, `HUM_PARVO_B19V_gp4`). kb-python 0.30.2 (ngs_tools 1.8.6) ignores CDS rows, so each CDS-only gene is
    indexed as one gene-span transcript. The normaliser design (build-time, intron removal only for single-protein spliced CDS,
    flatfile joins for the 13 collapsed HHV-6B joins) is in `~/.claude/plans/thoroughly-plan-to-finish-mellow-starlight.md`.
  - 2026-10-10 (wave 4): **normaliser implemented, branch `codex/wave4-ref13`** (user decision: build-time, shipped GTFs untouched).
    `src/viralscan/gtf_normalise.py::normalise_viral_gtf` (idempotent) is called from `scripts/build_bundled_panel_ref.py` (the
    `combined.gtf` assembly), `scripts/panel_integrity.py` (default view; `--raw` gates on the shipped files) and
    `extras/build_gene_programs.py::parse_gtf`. Rules: gene span = one transcript (ID = `gene_id`) so cDNA is byte-identical; introns
    removed only for one-protein CDS and only for gaps >= 11 bp (the influenza A PA-X 1 nt gap is a frameshift); the 13 collapsed HHV-6B
    joins come from the cached `.gb`; adenovirus-style multi-protein genes keep the span; HHV-6B terminal-repeat copies get one
    transcript each (`G`, `G-c2`); HBV P/S origin-wrapping genes keep ngs_tools' last-gene-row behaviour (`wrap_last_row`, cDNA
    unchanged, because `ngs_tools` concatenates exons in genomic order); UL111A also keeps its span transcript (`-span`).
    **Deviation from the brief:** B19V `HUM_PARVO_unassigned_gene_1` is not given a new gene row; its 11 kDa CDS rows span exactly
    the gene-only gene `HUM_PARVO_B19V_gp4` (4890-5174), so the locus is already indexed and a second gene row would duplicate it.
    The CDS rows are re-keyed onto `gp4`. Tests: `tests/test_gtf_normalise.py`. QC artefact and counts: next commit.
  - 2026-10-10 (wave 4, QC): `scripts/ref13_normaliser_qc.py` -> `analysis/panel_expansion/ref13_normaliser_qc.tsv` (4,147 genes: 4,040
    cDNA-identical, 107 changed: 101 spliced incl. UL111A, 6 HHV-6B repeat-copy genes). `panel_integrity` on the normalised view:
    **7** errors (was 2,626 raw; 7 are CDS transcript IDs with no exon row in genes that already have exons), `docs/panel_integrity.md` updated.
    viral-only kallisto index: targets 4,206 -> 4,213, k-mers 4,653,849 -> 4,638,071, max EC 17 -> 17, 0 discarded.
    UL111A intron retention not verified (Jenkins 2004 abstract says only "different splicing pattern"): span transcript kept.
    **Open:** `gene_programs.tsv` not regenerated (overlap groups change: EBV 5 -> 2 independent groups); HBV P/S first part still
    unindexed; the unpinned `build-reference` path was not wired.
  - 2026-11-02 (user decision, `codex/ref13-build-reference`): **wired into `build-reference`.** `build_reference._emit_viral_gtf` now runs
    `normalise_gtf_file` on the viral GTF it writes (combined-reference and anellovirus builds), so `kb ref` sees exon rows for CDS-only
    genes. Test: `test_emitted_viral_gtf_is_normalised_for_kb`. Shipped GTFs untouched. `gene_programs.tsv` regenerated from the 393 local
    GTFs with `extras/build_gene_programs.py`: output byte-identical to the committed file (it already carries the REF-13 groups, so the
    10-10 "not regenerated" note was stale).
  - 2026-11-02 (user decision, same PR): **`viralscan --reference <fasta> <gtf>` wired too.** `menu._normalise_kb_ref_gtf` writes
    `index/reference.normalised.gtf` and kb indexes that; the user's file is never modified. Host cDNA rows (seqname == transcript_id !=
    gene_id) are copied verbatim; only the other rows are normalised. `content_files.gtf` still hashes the user's GTF; new
    `content_files.normalised_gtf` hashes the indexed copy (schema allows extra keys, so no schema change; a changed user GTF still changes
    both hashes and `content_sha256`). Test: `test_reference_path_indexes_a_normalised_gtf_copy`; mutation check (normalise call removed)
    fails both new tests. **Remaining:** HBV P/S origin-wrapping first part stays unindexed (ngs_tools limit, no package fix).
  - 2026-10-10 (wave 3): astrovirus `NC_001943.1` column-3 `Non structural gene` fixed to `CDS`
    (`scripts/fix_thin_gtfs.py`; integrity count 2,628 -> 2,629 because those two CDS rows are now visible and
    exon-less like the other legacy records). **Duplicate `NC_002076.2` resolved (user decision, 2026-10-10):** the builder consumes
    `Alphatorquevirus homin1.gtf` (gene IDs `TTVgp1..`); the local gitignored `Torque_teno_virus_NC_002076.gtf` (`TTV_TTVgp1..`) was removed
    and its row dropped from `gtf_corpus_manifest.tsv` (393 GTFs). `anellovirus_genes.tsv` keeps `NC_002076.2_TTVgp1..` (accession-prefixed;
    not checked against the builder's GTF gene-ID handling, so confirm at the WP5 build). **Not done, needs the user:** the exon-less CDS normaliser (changes counts); the 6 genes with neither CDS nor exon; the `curated` list.
  - 2026-10-04 (1166f42): duplicate FASTA IDs now fail loudly in
    `package_starsolo_viral_references.validate_pair` and in
    `evidence.write_competitive_fasta`, before samtools/STAR; this was the
    July `NC_002076.2` crash.
    - The packaged `references/starsolo/.../viral_genome.fa` on disk still
      carries the duplicate and must be rebuilt.
    - GTF-side dedup in `copy_many` is not implemented.
  name resolution. Two defects made most of the panel inert while the runs
  still looked clean:
  - `SENS-01` (**fixed**) `scripts/analysis.py` globbed only the packaged panel
    directory, but the expanded anellovirus GTFs are materialized into the
    *built index* by `build-reference`, so 2,022 of 2,042 genomes (91 %) were
    countable and never reportable. `anellovirus.candidate_gene_ids()` now
    derives the `{accession}_geneN` IDs the builder emits, and
    `--anellovirus-gene-ids` (default on) controls it. Over-inclusion is the
    safe direction: `detect_genes` only reports IDs that are real columns.
  - `SENS-02` (**fixed**) 49.2 % of gene IDs in the panel the covid runs
    actually used (`references/starsolo/.../viral_genome.gtf`, 4,650 genes)
    resolved to no virus name, so each became its own row in
    `viral_summary.tsv` — the covid run published 9 of 17 rows as bare gene IDs
    (`HHV1gp00p39`, `CeHV2gUL24`, `MPXV_gp132`), which silently broke
    `accession_breadth` (1.0 by construction), sibling cross-mapping and
    `eve_risk` for exactly the herpesvirus calls. Fixed by adding the
    underscore-delimited tokens to `VIRUS_NAME_MAP` and a new
    `VIRUS_GENE_ID_ALIASES` tier for concatenated schemes. 49.2 % -> 13.5 %,
    **0 regressions** across 7,443 real gene IDs. The boundary rule was *not*
    weakened (the `AICHIX`/`BORF1`/`BUNYAMW` guards are now regression tests).
  - Still open under this row: `curated`/`broad-discovery` accession lists;
    per-GTF SHA-256 + retrieval dates for the 195 packaged GTFs (no manifest
    row exists for any of them; *2026-10-03:* `scripts/write_gtf_manifest.py
    [-o OUT] [--check OUT]` now writes and checks a per-GTF sha256/size
    manifest. It hashes 324 GTFs on this machine. `source_date` is always
    `unknown`, because retrieval dates are not recoverable. No manifest is
    committed, since the GTFs are gitignored, and the check is not wired into
    CI); the 6 genes with neither CDS nor exon; the
    duplicated `NC_002076.2`; the malformed astrovirus feature column; and the
    2,520/2,692 gene IDs (93.6 %) with no `exon` record, which STARsolo
    comparators cannot count at all.
### WP4B2 — Host-filtering design and reporting (new 2026-09-26)

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

## WP4C — Detection sensitivity and negative-result claims (new 2026-09-26)

- [x] `SENS-CORR-02` — exact substitution-only model. **Done (2026-10-06):**
  `sensitivity.fragment_capture_exact` (O(Lk) DP, absorbing-state mass, validated
  inputs) now *is* the capture model: `fragment_capture` is a thin deprecated alias
  that delegates to it, so every caller moved to the corrected curve (90 bp, k=31:
  5 % -> 0.708, 10 % -> 0.254, 15 % -> 0.063, 20 % -> 0.013; the retired
  overlapping-window formula gave 1.0 / 0.903 / 0.323 / 0.058). It is labelled a
  "substitution-only heuristic" in docstrings, notes, log text and
  `positive_control.json` (`implied_divergence_note`) and never feeds
  `capture_measured`. `detection._implied_divergence` is now
  `substitution_model_implied_divergence` (no alias kept: no other consumer; the
  JSON key `implied_divergence` is unchanged). The "0.32 at 15 %, 0.06 at 20 %"
  prose in `sensitivity.py`/`detection.py` is now computed from the exact model
  (`sensitivity.capture_cliff_text`), and `faq.md`/`CHANGELOG.md` are updated.
  Pinned tests were re-pinned with a comment saying why (0.9031 -> 0.2537 etc.;
  the old formula is kept as a test-only reference to document the overstatement).
  **Left:** `docs/output_reference.md` still says "0.32 at 15 % divergence and 0.06
  at 20 %" (replace with the exact values + heuristic label, and document the new
  `positive_control.json` fields). It is pinned by `analysis/v3_artifact_inventory.tsv`
  row 16 (git blob at `2ceea6b`), so editing it needs the governance re-pin after a
  commit; I did not edit it, to keep `test_artifact_inventory` green. Also stale:
  `SESSION_RESUME.md:230` (not mine). `substitution_only_kmer_survival` alias name
  from the audit was not added (no consumer).
  - 2026-11-02 (`PLAN-RECON-01`): done. `docs/output_reference.md:502` gives the exact values (0.708 / 0.254 / 0.063 / 0.013) and `:515-540` documents the `positive_control.json` fields.
- [x] `SENS-CORR-01` — scoped capture. **Done (2026-10-06):** `CaptureScope`,
  `PositiveControl`, `scoped_capture` are wired. `build_sensitivity_table` applies
  the control's capture only to rows in scope (`detection.row_capture`); every other
  row, including undetected indexed viruses, gets no capture term, so
  `capture_measured` is False and the LOD is the labelled depth-only floor (the
  `capture` column is empty, user decision 2026-10-06; the internal 1.0 is only the depth-only floor).
  A control is built from the raw ratio and only when `status == "measured"`, so the
  clamped over-recovered 1.0 certifies nothing. `positive_control.json` gains
  `scope`, `target`, `certified_targets`; `certifies_negatives` is true only when
  `certified_targets` is non-empty, and `summary.txt`/the negative statement now
  name only those targets. The report is written before the `--require-positive-control`
  raise, so a withheld run keeps its diagnostics. CLI `--positive-control-scope
  {exact_sequence,virus_key,panel_mechanics}` and `--positive-control-virus-key`
  flow through `menu.py` -> `RunConfig` (so `createconfig`/`config.yaml`) and are in
  `run_safety.omit_when_unset`, so the fingerprint of runs that do not set them is
  unchanged. A legacy control with no scope maps to `panel_mechanics` and warns once;
  it no longer certifies any virus (tests that asserted the old behaviour were
  changed with a comment). **Decision:** `virus_key` is accepted by the parser but
  rejected by `RunConfig` until VAL-RA-CAL provides an approved transfer calibration
  (audit acceptance: "virus_key without valid calibration is rejected").
  **Closed 2026-11-04 (`codex/lane-p4-truth-panel`, audit only):** the old "Left" list was stale. Commit 488a73c already
  verifies `exact_sequence` against a checksum-bound receipt (`sensitivity.verify_exact_control`: accession-version and
  sequence sha256 in the sequence manifest, manifest bound to the binary index, reference FASTA digest, pinned evidence file,
  count layer and strategy), resolves the target through `VirusIdentityTable`, archives the measurement immutably, and the
  report/receipt schemas cover verified, failed and unavailable controls. A flag alone certifies nothing. Evidence:
  `tests/test_positive_control_receipt.py`, `test_positive_control.py`, `test_sensitivity.py` (210 passed). SENS-CORR-03 rendering
  is its own row.
## WP4D — Gene-programme inference, layer 2 (new 2026-09-26)

- [x] `PROG-INDEXKIND-01` — **done 2026-11-09** (`codex/programme-index-kind`, review R3 F5). `gene_program_summary.tsv`
  gains two appended columns, `index_kind` (`combined`, `virus_only`, `host_only`, or `unknown` for an H5AD without the
  multimap stamp) and `host_filter` (the host-filter aligner or `none`), so a reader can tell whether productive
  evidence (`counts_unique_viral`) competed with host. Columns only: no existing value or call changes. Rerun class:
  PROG only, no kb/STAR rerun. `docs/output_reference.md` is not edited here (hash-pinned in the repro repo); it needs
  two rows in the `gene_program_summary.tsv` column table when the pin is next refreshed.

- [x] `PROG-09` — **done 2026-11-04** (partial scope by design). The catalogue is now 10 viruses: HPV16
  added as productive-only (L1, L2; both `late`, PMID 15187189, differentiation-dependent late-gene
  expression), `partial`, `latency_observable_in_rna=false`, so `latent` is unreachable and breadth 2
  needs both capsid genes. Gene ids `HUM_PAP_1618_HpV16gp8` / `gp7` are in the cat42d panel; panel
  inputs unchanged. Regenerated `gene_programs.tsv` with `extras/build_gene_programs.py` (existing
  rows byte-identical) and the CAT-28 report (+2 `unmatched` rows: HPV16 is not in the panviral table).
  Left out, with reason:
  - JC/BK/MCPyV: no RNA latent marker (LT/sT are also early productive genes; MCC tumour LT/sT-only is
    a transformed state, not latency). VP1 is a verified late gene (MCPyV PMID 21799863; BK PMID
    24145549) but no verified source gives a second independent late gene, and a productive call needs
    breadth 2.
  - KI/WU polyomavirus: no retrieved transcript-kinetics source for either.
  - HPV E1^E4: only "implicated in late functions" (PMID 15187189), not a verified kinetic class.
  - HBV, HDV: HBV transcripts all come from cccDNA (DNA-level latency, invisible to RNA); HDV has no
    latency and one ORF with two editing isoforms.
  - GBV-C: one polyprotein ORF, no split.
  - HIV-1: single promoter and multiply spliced transcripts that gene-level counts cannot separate;
    latency is proviral (DNA-level).
  - HTLV-1: the only latent anchor is HBZ and `NC_001436` has no HBZ annotation (panel frozen, G4).
## WP4E — Named HPV ORFs for the oncogene-versus-capsid contrast (new 2026-09-26)

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

## WP4F — Real gene structure for the Anelloviridae panel (new 2026-09-26)

### Measured CDS coverage (full panel, 2,042 accessions)

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

## WP4G — Anellovirus detection you can trust (new 2026-09-27)

- [~] `ANELLO-15` — (2026-10-07, user request) use `clareaulab/human_anellovirus_pangenome` correctly.
  - **Provenance corrected 2026-10-07.** The repo is the renamed `anellovirus_reference` (GitHub 301,
    repo id 1072468567), HEAD `3ed77e1`, FASTA blob `173f981` unchanged since 2025-10-09. All 2,020
    `clareaulab` rows are version-identical members of its 2,023 representatives; the other three are
    `AB303562.1` (we dropped it, CAT-05), `NC_038337.1` and `NC_038359.1` (our RefSeq rows). It has **no
    licence, paper or DOI**, so docs now cite URL + commit, claim "accession list only" and drop the
    unverifiable "Lareau 2023". Its clustering is vclust (95 % ANI, 85 % qcov), not `cd-hit-est`.
    We keep fetching sequence and CDS from NCBI: its FASTA is pre-masked (dustmasker level 20, no way
    back to the raw bases, so it would bypass `MASK-01`), its GTF is one whole-genome feature per genome
    (its `anello_t2g.txt` uses `X_transcript` IDs that do not match its FASTA/GTF), and it has no host
    screen.
  - Open: (1) ask the lab for a LICENSE, a citable release and permission to ship `orf1_genus`
    (resolves 171 of our 185 generic "Anelloviridae" rows; it also disagrees on 9 Beta and 3 Gamma rows,
    so reconcile before use); (2) optional integrity check of NCBI-fetched sequence against its FASTA
    on non-N bases; (3) its `cdhit_clusters.tsv` membership as the redundancy map for `CAT-07`.
  - **Count drift fixed 2026-10-07.** Current counts: 2,041 table accessions (2,020 `clareaulab` + 21
    RefSeq); 2,021 of them have no bundled GTF (was "2,022 of 2,042"; the "91 % of the panel" beside it
    was wrong arithmetic, it is 99 %); `anellovirus_genes.tsv` has 2,515 data rows over 1,995
    accessions, of which `AB303562.1` (4 rows, the dropped duplicate) is not in the table, so 2,511 rows
    over 1,994 accessions are live. Docs, help text and docstrings now quote these; dated measurements
    on the 2,042-genome panel (k-mer capture, CDS census) are left as measured. A test pins the numbers.
    2026-11-04 (`codex/lane-p5-homology`): **upstream now has an MIT `LICENSE`** (commit `517c264`, 2026-10-08, "Copyright (c) 2026 Lareau Lab, Memorial Sloan Kettering"), so the "no licence" claim above is stale and docs that repeat it need a pass. Still no paper, DOI or citation text. Request to the authors drafted, **not sent**: `docs/plans/anello15-clareaulab-request-draft.md` (citable release, permission to ship `orf1_genus`, method of the 15 conflicts). Disagreement table measured against `517c264`: 15 conflicts of 3,422 joined rows (9 Beta to Hetero, 2 Sade to Hetero, 1 Yod to Hetero, 1 Gamma to Beta, 1 "Small anellovirus" to Gamma, 1 Lamed to Unclassified). The "9 Beta" reproduces; the "3 Gamma" does not. 576 of 702 generic rows carry an `orf1_genus`. No panel input changed (cat42d frozen, G4). Open for the user: send the request; adopt `orf1_genus` or not (needs a new panel version); which genus wins on the 15; item (2) integrity check and item (3) `CAT-07` map unchanged.
    The 4 stale `AB303562.1` gene rows were removed in `f4320d2` (2026-10-10; `tests/test_anellovirus_reference.py` pins 2,511 rows / 1,994 accessions). `reference_strategy` template `anellovirus_expected_count` 2022 -> 2021.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): the user sends the request to the authors (`docs/plans/anello15-clareaulab-request-draft.md`) asking for a citable release. `orf1_genus` and the 15 genus conflicts move to 3.1.
- [~] `ANDET-01` — `accession_breadth` is always 1.0: it is computed over
  - 2026-10-04: gene-level `accession_breadth` now uses the virus's **index** genes
    (`compute_stats(index_genes_by_virus=...)`). The per-accession
    genome-coverage breadth (F-005's ≤3.41 % gate) needs read positions; it
    belongs to the evidence route and stays open.
  - 2026-10-10 (wave 4): the alignment branch's per-accession `breadth` /
    `breadth_unique` (already in `anello_alignment_by_accession.tsv`) are now
    aggregated, read-weighted, into virus-level `alignment_breadth` and
    `alignment_breadth_unique` in `anello_alignment_by_virus.tsv` and
    `viral_summary.tsv` (via `SUMMARY_COLUMNS`). A label only, never a gate:
    5′ capture concentrates reads (see the TTV decision rules). The branch is off
    by default. Still open: the default kallisto route has no read positions, so
    no breadth for non-alignment rows; `output_reference.md` rows pending
    (hash-pinned, owner adds and re-pins; `test_emitted_columns_are_documented`
    fails until then).
  - 2026-10-12 (`codex/aud13-andet-followups`): reconciled. The per-accession breadth exists wherever read
    positions do: `breadth`/`breadth_unique` in `anello_alignment_by_accession.tsv`, the per-virus
    `alignment_breadth*` (incl. `_max`, 2026-10-11, documented in `output_reference.md`), and `breadth_1x/3x/10x`
    per reference in the evidence route's `alignment_qc.tsv`. Blocked by design, not built: the default
    kallisto route has no read positions, and the F-005 gate (<= 3.41 %) is a threshold (REF-08/user).
  - 2026-11-04 (`codex/lane-p5-homology`): nothing left to build on the alignment route (per-accession `breadth`,
    per-virus `alignment_breadth*` incl. `_max`, evidence `breadth_1x/3x/10x` all exist). **Impossible on the default
    kallisto route by design:** pseudoalignment output carries no read positions, so genome-coverage breadth cannot be
    computed there; the gene-level `accession_breadth` stays the only default-route figure. Not built, needs a user
    decision: the F-005 gate (<= 3.41 %) as a threshold on `alignment_breadth_max` (REF-08). Row stays `[~]` until that call.
  `found_genes`, which are already detected (`detection.py:166`, `:501-506`).
  Compute it over every index gene of the virus and add per-accession
  genome-coverage breadth, F-005's deciding gate (≤3.41 %).
- [~] `ANDET-02` — read `host_homology_annotations.tsv` (written at
  `build_reference.py:768`, read by nothing) in detection; demote calls
  concentrated in host-homologous regions; surface `eve_risk` in the report.
  - **Measurement surfaced 2026-10-07; demotion NOT done (decision: advisor + user default narrowed).**
    `viral_summary.tsv` gains `host_homology_status` (`measured`/`partial`/`not_measured`) and
    `host_homology_max_identity`/`_max_query_coverage`/`_max_aligned_bases` (maximum over the virus's
    genomes), read by `virus_grouping.host_homology_by_virus` from `reference_manifest.json` beside the
    index (the per-sequence copy of the TSV; `not_measured` is never reported as 0). No threshold, no
    change to any call or `eve_risk`: a cut chosen now would alter round-1 calls before the calibration
    gate, and the cut belongs to `REF-08`.
  - Still open: (1) demotion, once `REF-08` freezes a threshold; (2) "concentrated in" needs per-gene or
    per-interval homology, which `_parse_host_homology_paf` discards (it keeps one maximum per genome), so
    the writer must keep coordinates (candidate source: the `REF-07` per-locus table, now untracked
    `scripts/ref07_host_homology_table.py`); (3) no shipped reference has the measurement yet
    (`viral_ref_final` has no `host_homology_annotations.tsv`), so every current run reports
    `not_measured` until a `--genome-dlist` rebuild.
  - 2026-10-10 (wave 4): **measurement defect fixed.** `measure_host_homology` ran
    `minimap2 -x asm10 <host_genome> <viral_fasta>`, which `REF-07` showed returns zero alignments for all
    2,343 genomes, so every `--genome-dlist` rebuild would have recorded `max_aligned_bases = 0` ("measured",
    no homology) for the whole panel. It now indexes the viral panel and streams the host genome as the query,
    with the flags of `scripts/ref07_host_homology_table.py` (`-c -k 15 -w 10 -N 200 -p 0.01 -s 40 -m 20`).
    `_parse_host_homology_paf` reads the swapped columns: identity, coverage and aligned bases stay per
    **viral** genome (coverage is of the viral genome; `host_homology_best_target` is the host contig).
    Tests: swapped-column PAF unit test and a real-minimap2 test with a synthetic host carrying a diverged
    viral fragment (`tests/test_build_reference.py`). Output columns are unchanged, so
    `docs/output_reference.md` needs no edit. The demotion stays blocked on `REF-08` (threshold) and the
    per-locus coordinates (2); the row stays `[~]`.
  - 2026-10-12 (`codex/aud13-andet-followups`): item (2) was closed on 2026-10-11 (see `AUD-16`: loci kept in the
    reference manifest, `results/host_homology_loci.tsv` with `eve_risk`); what was missing was the output
    documentation, now `output_reference.md` section `host_homology_loci.tsv` with a test that every column is
    documented. Still open and **not implemented on purpose**: demotion (blocked on `REF-08`'s threshold).
  - 2026-11-04 (`codex/lane-p5-homology`): re-checked. Per-locus coordinates (`host_homology_loci` in the manifest,
    `results/host_homology_loci.tsv`) and the `eve_risk` column (`virus_grouping.py`, `detection.py` summary) are in
    `main`; nothing further to build until `REF-08`. Demotion stays unbuilt. Question for the user: which `REF-08`
    threshold (identity, query coverage, aligned bases per locus) should demote a call?
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **no demotion in 3.0.** The `REF-08` threshold is set at G5 from the truth-panel training arm (answers the 2026-11-04 question above); `eve_risk` stays an annotation. Nothing to build until then.
- [x] `ANDET-04` — evidence replay reads the raw FASTQs (`evidence_run.py:154-155`,
  `:176`) instead of the host-filtered `kb_r1`/`kb_r2`; `--virus ttv` resolves to
  the 185 unclassified genomes only (`evidence.py:64`). Fix both; auto-run
  read-level host confirmation for detected anellovirus genera.
  Both bugs fixed 2026-09-27. `replay_fastqs()` returns the pair `kb count`
  quantified (and reconstructs `host_filtered/` for configs that predate
  `kb_r1`), both the replay and the extraction use it, and a missing input now
  fails closed instead of silently replaying different reads. `ttv` (or
  `Anelloviridae`) now selects every genus plus the unclassified group and the
  bundled "Torque teno virus" label; reproduced before the fix as
  `('Anelloviridae', ['AB303555.1_ORF1'])` on a three-genus fixture. Still open:
  the auto-run Snakemake rule.
  - Blocked (2026-10-02): the auto-run gate depends on `ANELLO-PRIOR.3` (`[ ]`). Default on vs opt-in is a user decision.
  - 2026-11-04 (`codex/lane-p5-homology`): both bugs re-confirmed fixed; the auto-run rule stays unbuilt. AUD-16 recorded
    the user decision "auto-evidence stays opt-in" (2026-10-11), so no rule is added. Question for the user: should
    detected anellovirus genera ever trigger the read-level confirmation by default, or does `evidence` stay a manual step?
  - 2026-10-10 (wave 4): both bug fixes ticked (`[x]`: `replay_fastqs()` in
    `scripts/evidence_run.py`; family resolution in `evidence.resolve_viral_target`). Auto-run rule done,
    `[~]`: opt-in `auto_evidence` rule (`--auto-evidence`, `RunConfig.auto_evidence`/`host_fasta`/`viral_fasta`,
    `scripts/auto_evidence.py`). OFF by default and stays opt-in until `ANELLO-PRIOR.3` closes (user decision).
    - Trigger: Anelloviridae genera (identity table) in `viral_summary.tsv`, minus `alignment_only` rows
      (the replay only sees kallisto ECs). Each runs `viralscan.reads.extract_virus_reads`, which gained
      optional `viral_fasta`/`host_fasta` and calls `run_evidence`; output `results/evidence/<genus>/`,
      `log/auto_evidence.done` lists the genera or `none`.
    - Fail closed, in `errorhandler` before any work: `--auto-evidence` needs `--host-fasta`, a viral-only
      FASTA, multimapping (the resolved BUS text), minimap2 and samtools. `RunConfig` re-checks it.
    - Viral-only FASTA: `--viral-fasta`, else `<index dir>/viral.fa`, which only
      `scripts/build_bundled_panel_ref.py` writes. `build-ref` writes none, so the flag works only with
      panel-built references or an explicit file; `combined.fa`/`reference.prepared.fa` hold host sequence and are never
      used. The new args default to None so default runs keep their `--resume` fingerprint.
    - Cost: one `evidence` run per genus (host FASTA copied, FASTQs re-read); `ponytail:` comment in the script.
    - Tests: `tests/test_auto_evidence.py`, `test_cli.py::TestBuildRunConfig`, `test_snakefile_dag.py::TestAutoEvidenceDag`.
      Proposed `output_reference.md` text (hash-pinned, not edited) is in the wave 4 report.
  - 2026-11-02 (`PLAN-RECON-01`): done as an opt-in rule (`--auto-evidence`, Snakefile `rule auto_evidence`). Default-on stays the user's call under `ANELLO-PRIOR.3`.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): auto-evidence stays opt-in (user decision); no default change.
## WP4H — Comprehensive human-virus catalogue (new 2026-09-27)

- [x] `CAT-04` — risk classes: exclude human endogenous retroviruses; flag
  integrated ciHHV-6, `EVE_RISK_GENERA`, and vector/reagent contaminants.
  - 2026-10-10 (wave 4 reconcile): the **flags are done** in `f4320d2`: catalogue `role` (`contaminant` AAV1-8 and SV40,
    `decoy` MLV/XMRV, `endogenous` HERV-K113) and `risk_class` feed `reference_risk_flags`
    (`virus_grouping.py:261-270`: `endogenous_reference`, `vector_reagent_reference`, `endogenous_overlap_possible`,
    `iciHHV6_possible`) into `viral_summary.tsv` and the report. **Open, needs a decision/data:** HERV exclusion (HERV-K113 is
    `broad`, not shipped, so nothing to exclude yet), a CAR-T/lentiviral vector filter (no vector sequences in the repo), and a
    real ciHHV-6 integration test (today the flag is name-based).
  - Closed as deferred (user, 2026-11-02): reopen when a ciHHV-6 carrier library / vector sequences exist. No data-driven rule now; the name-based `iciHHV6_possible` flag stays (pinned in `tests/test_panel_integrity_contract.py`). HERV exclusion and the vector filter wait for data too.
### WP4H expansion — breadth and measured diversity (new 2026-09-27)

- [ ] `CAT-12` — *Scope (reconciled 2026-10-04): the SARS-CoV-2 and influenza bullets are
  superseded by `CAT-21`/`CAT-22`; an experiment, deferred under the package
  plan.* Set isolate counts greedily against a stated bar: **measured**
  leave-one-out P(90 bp fragment captured) ≥ 0.95 **and** zero-coverage genome
  fraction ≤ 5 %. Use the measured `p_fragment`, never the analytic
  `1-(1-c)^60` — see `CAT-11` and F-011. Measured baseline for the current
  anellovirus panel (2026-09-27): overall P = 0.5097, and per genus
  Alpha 0.788, Het 0.838, Beta 0.498, Gamma 0.332, Samek 0.255, Mem 0.247,
  Gyro 0.064 — so every genus is below the bar today and Gyrovirus is far below.
  - SARS-CoV-2: RefSeq plus one per WHO variant lineage.
  - Influenza A: one strain per relevant subtype, **all 8 segments each**, modern
    isolates beside the 1934 reference; influenza B both lineages; C and D one each.
  - Anellovirus: the 2,042 already clear P = 1.0, so the target here is the
    zero-coverage fraction and genus resolution. Add genomes for the
    under-represented genera — the 2026-09-27 held-out test put Gammatorquevirus
    at 8–40 % read recovery with no near neighbour, against 73–88 % for a
    Betatorquevirus with one at ~94 % identity.
  - HIV-1 per group/subtype; HPV, HBV, HCV, enterovirus, adenovirus by the same rule.
- [~] `PANEL-01` — (2026-10-08, user request) promote as many human-relevant viruses as possible into the shipped
  panel; plan approved 2026-10-08. Decisions: relevance = catalogue host field plus a curated list; new GTFs are
  **bundled** (tracked, gzipped, size-gated; note 0 of the 324 current GTFs are tracked and the wheel ships
  only TSVs, so bundling needs a `package-data` entry and a `.gitignore` exception); vector/reagent viruses
  (AAV, SV40, MMLV) ship labelled as contaminants; an NCBI `Homo sapiens[Host]` census is a gap check.
  - **WP1 done 2026-10-08 (candidate table).** `scripts/panel_candidates.py` writes
    `analysis/panel_expansion/candidates.tsv`: 2,349 candidates (2,052 catalogue `max`/`broad`/`legacy` rows plus
    297 accessions of `evonk_candidates.tsv`); 1,491 excluded (1,406 anellovirus `max` rows, 76 HPV RefSeq
    aliases, 9 sequence twins) and 858 left: H1 380, H2_species 51, H2_name 47, proposed 37, unreviewed 343.
    Nothing is promoted; `unreviewed` is never added automatically. Deterministic output.
  - **WP1 census done 2026-10-08.** `scripts/panel_census.py` (cached; offline rerun): NCBI has 401 RefSeq viral
    records with a Homo sapiens `/host`: 28 shipped, 86 `max`, 163 `broad`, 1 `legacy` and **123 not in the
    catalogue** (8 also in the colleague list; 115 census-only: human parvovirus 4, polyomavirus 9, Astrovirus
    VA1, Zika `NC_035889`, HCV genotype 7, Marburg, enterovirus A114, Coxsackievirus B3, Norovirus GIV and more,
    plus phage/bacterial records from wrong host qualifiers). The table is now 2,464 candidates, 973 not
    excluded: H1 380, H2_species 80, H2_name 50, census_host 83, proposed 37, unreviewed 343. 4 tests.
  - **External review done 2026-10-08** (Biomni; dispositions in `analysis/panel_expansion/biomni_review_2026-10-08.md`).
    Changes the order: a separability check on the candidate superset (WP1b) comes before curation; adds a
    per-family redundancy cap, a host-virus mixed-EC budget, an explicit reagent set (phiX174, AAV, SV40, MMLV,
    Ad5...), machine-actionable `role` values, a top-down pool (ICTV VMR + Virus-Host DB + the census), and a
    frozen manifest with a before/after count diff. Unverified in code: origin-spanning k-mers of circular genomes.
  - **WP1b done 2026-10-08.** `scripts/panel_kmer_sharing.py` (+ `tests/test_panel_kmer_sharing.py`, 2 pass): canonical k=31
    sharing of each not-excluded candidate against the panel, writes `analysis/panel_expansion/kmer_sharing.tsv`
    (`frac_unique`, `frac_not_in_panel`, `frac_sibling`, `frac_other_group`; "group" = `sibling_group`, else genus,
    else species, with `group_basis` shown). 973 candidates vs the built panel
    (`$SITE_ROOT/viral_ref_final/build/viral.fa`, 2,343 records): median
    `frac_not_in_panel` 1.0 in every source; **37 have <5 % outside the panel** (25 census-new, 11 catalogue-max,
    1 evonk-new; mostly RefSeq NC_ copies of panel GenBank records the twin check could not see without FASTAs)
    and 62 have <50 %. The unmasked NCBI-cache panel gives the same numbers (max difference 0.0009). 349 candidates
    have no genus, so their sibling share is understated. Candidate FASTAs are cached under
    `~/.cache/viralscan/panel_candidates/`. Top-3 partners per low-novelty candidate go to `kmer_partners.tsv`: every
    HPV row's partner is the same-type panel genome, OC43 -> panel OC43 `NC_006213`, Betacoronavirus England 1 -> panel
    MERS-related `NC_019843`, HHV-7/8 -> their RefSeq; the "other group" flags are label differences, not cross-type
    sharing. **The 37 are now excluded as `kmer_twin_of:<panel id>`** in `candidates.tsv` (973 -> 936 not excluded);
    reruns of `panel_kmer_sharing.py` -> `panel_candidates.py` are byte-stable and the table still reproduces without
    the new input. 3 new tests. Grey zone left for curation: 8 more SARS-CoV-2 genomes (5-12 % outside the panel),
    HCMV `NC_001347` (0.31), monkeypox `NC_063383` (0.12, partner `NC_003310` shares 0.84), Micro-TTV, TT virus
    sle1957, ectromelia (mouse pathogen). Max-tier Biomni review (`tsk_0127DgImaFOLeS4lyvuYNoBL`) says: keep k=31 as a
    triage screen only; twin < 0.02, grey zone 0.05-0.5, separable > 0.5; the check lacks the human host reference and
    positional unique-k-mer density (both open); verify the shipped index used k=31; decide whether strain records can
    share one gene ID before fixing thresholds.
  - **WP1b follow-ups from the second Biomni review, 2026-10-08.** `panel_kmer_sharing.py` now adds `length_ratio` and
    `frac_of_partner` to `kmer_partners.tsv` (twin vs fragment) and, with `--baseline`, scores each panel genome against
    the rest of the panel (`kmer_panel_baseline.tsv`; panel `frac_unique` 5/50/95th percentile 0.46/0.82/1.0,
    `frac_other_group` 0/0.07/0.34). All 37 `kmer_twin_of` rows have length ratio 0.9-1.1 and share >= 0.9 of their
    partner, so no fragment reason code was needed; `FR751515` (Micro-TTV, length ratio 0.34 vs `MZ286008`) is the one
    fragment in the grey zone. 105 of 973 candidates exceed the panel's 95th percentile of `frac_other_group`, but
    that number is not trustworthy until groups come from ICTV (open). `candidates.tsv` unchanged by this step.
  - **ICTV-first grouping done 2026-10-08.** `panel_kmer_sharing.py --vmr <VMR_MSL41.v1.20260729.xlsx>` (from
    ictv.global/vmr; stdlib reader, not committed) groups by catalogue `sibling_group`, else ICTV genus (by accession,
    then by cleaned virus/species name; a name that maps to two genera is dropped), else catalogue genus, else species.
    Accession lookup alone resolves 0 of the genus-less candidates (the VMR lists exemplars only), so the name match does
    the work: of 973 candidates 628 get `ictv_genus`, 180 `genus`, 165 stay `species` (HPV types, astrovirus MLB/VA, Jorvi,
    PoSCV...; not guessed). Dry run into the scratchpad: candidates above the panel's 95th-percentile `frac_other_group`
    fall 105 -> 73 (37 of those 73 are still species-basis). `kmer_*.tsv` regenerated with `--vmr` (37 `frac_not_in_panel` < 0.05, unchanged; grouping does not affect it)
    1 new test.
  - **WP2 pool started 2026-10-08.** User: pool top-down from Virus-Host DB (+ ICTV VMR), no redundancy cap. `scripts/panel_pool.py`
    (+ `tests/test_panel_pool.py`, 3 pass) reads the Virus-Host DB table (`viral_panel_max_2026-09-28/work/virushostdb.tsv`, not committed) and
    writes `analysis/panel_expansion/pool_vhdb.tsv`: 1,496 viruses with host taxid 9606 -> 219 in the panel, 339 candidates, 38 excluded
    candidates, **900 gap** (by `tier` hint: 18 disease-named, 480 RefSeq/UniProt-evidence, 402 literature-only). The VMR has no host
    field, so it adds no relevance signal here; family/genus come from the database lineage. Gap is by accession, so GenBank-vs-RefSeq
    aliases (HCV `AJ132997`, poliovirus 1-3, rhinovirus B/C) show up as false gaps, and 236 Caliciviridae + 31 Microviridae + 19 Inoviridae
    gaps are mostly gut-phage/metagenome host noise. Not curated yet: nothing here is promoted.
    Biomni max review started 2026-10-08 (`tsk_0117fBd4IZfPHBa7JCcqtRIa`, project `prj_011fdGq9tp9AeHdJuQxbSZfD`): verdict per gap group plus the
    transplant/immunosuppression reactivation set the user added (herpes-, polyoma-, adeno-, hepatitis, anello-, respiratory and enteric viruses; which are
    missing from both tables). Inputs were two collapsed tables; the 'covered' one was condensed by hand (parenthetical labels are mine).
    **Result 2026-10-08:** of the 170 gap groups 58 alias-of-covered, 53 not human-relevant (phage/metagenome, animal viruses), 24 redundant,
    24 promote-if-distinguishable, 11 promote (La Crosse, Bayou, Toscana, PIV4b, Rocio, KFDV/Alkhumra, B virus, Ravn, Guama/Caraparu); segmented ones
    need all segments. Its "missing" and "inverted" calls were against my two tables only and were wrong against the real panel: HHV-6B is shipped
    (`AF157706`; `NC_000898` is the excluded twin), LCMV is shipped (`NC_004291/4`), West Nile is shipped (`NC_001563`) with `NC_009942` a `max` candidate,
    Puumala and Andes are `proposed` candidates. Still valid: HERV-K113 candidate belongs in an endogenous tier; iciHHV-6 flag; CAR-T lentiviral-vector
    k-mers give false HIV-1 calls; AAV2 should be relabelled contaminant; anellovirus example `NC_043415` is a patent sequence (audit anellovirus
    provenance); KIPyV is the `Betapolyomavirus tertihominis` row; resolve aliases by taxon ID, not accession. Files (`gap_verdicts.tsv`,
    `transplant_relevance.tsv`, `summary.md`) are in the Biomni task, not yet saved in the repo.
    **Curation round 1 drafted:** `analysis/panel_expansion/curation_round1.tsv` (34 rows: 29 ACCEPT, 3 DEFER, 2 REJECT, each with a reason and a
    `before_promoting` step); the user flags disagreements in `your_flag`, then the accepted rows go into the catalogue edit (nothing edited yet).
    **Round 1 accepted without changes (user, 2026-10-08); accessions resolved and k-mer screened 2026-10-08** (`round1_screen.tsv`, 34 new genomes vs the
    built panel with ICTV grouping). The screen reversed 3 rows: La Crosse `NC_077808-10` (84-91 % already in shipped `NC_004108-10`), CVA16 `U05876`
    (identical k-mers to shipped `NC_001612`) and Ravn `DQ447649` (identical to candidate `NC_024781`) are aliases, now REJECT; B19 genotype 2 DEFER (only
    partial references). Sheet is now 26 ACCEPT / 4 REJECT / 4 DEFER. Everything accepted is 84-100 % new vs the panel except Toscana (57-77 %) and the
    KFDV/Alkhumra pair (Alkhumra shares 85 % with the complex, so they need one sibling_group). Resolved: HAdV-52 `NC_006879`, HEV gt4 `LC646471` / gt7
    `KJ496143` / rat `NC_038504`, HDV gt3 `L22063`, Puumala L `NC_005225`, HBV A/B/C/E/F/G/H, Toscana 1812V `PV891900-2`. HCV genotypes 2-7 are already
    candidates.
  - **WP2 catalogue edit done 2026-10-08 (round 1).** 36 accessions added through `extras/build_virus_catalog.py` and 30 more flipped
    `max`/`broad` -> `shipped` (66 in all, 4,397 -> 4,433 rows) by `scripts/panel_promote.py` (+ `tests/test_panel_promote.py`, 2 pass) from
    `analysis/panel_expansion/promotions_round1.tsv` (accession, curation id, who decided); `broad_discovery_accessions.tsv` re-synced (the
    CAT-09 test pins it to the catalogue). Existing rows unchanged. Full suite 1,920 pass. KFDV `NC_039218` and Alkhumra `JN860200` share
    `sibling_group` KFDV in the catalogue. **Correction to the sheet:** the HBV/dengue/PIV4 sibling groups I proposed do not fit
    `SIBLING_VIRUS_PAIRS`, which needs near-identity (HBV genotypes share 12-30 % of k-mers, PIV4a/4b 3.5 %); not added.
    Not done: AAV/SV40/HERV-K113 (`role` values and report plumbing, WP2 item), HHV-6 iciHHV-6 flag and CAR-T vector filter (WP3), GTFs for the
    new accessions (WP4); the shipped index does not contain the 66 until the WP5 build, which is yours.
  - [~] `PANEL-01` WP4 — **GTFs for the 66 promoted accessions** (2026-10-08). Before this, none of the 66 had a GTF in `src/viralscan/data/` (369
    non-anellovirus shipped rows: 302 had one by name). Acceptance: the builder's `--strict-reconciliation` dry run reaches zero unexplained misses; corpus
    manifest regenerated. Blocks the WP5 build.
    - **Step 1 done:** all 66 GTFs generated from the cached flatfiles with `ncbi_fetch._fetch_one` into `~/.cache/viralscan/ncbi/<accession.version>/`:
      503 genome-scoped gene IDs (`HE974370.1_Pol`), none shared across the 66 or with the existing corpus, circular origin-spanning features flagged on HBV.
      **3 are whole-genome placeholders because their GenBank records carry no CDS at all:** Alkhumra `JN860200`, Puumala L `NC_005225`, CVA24 `D90457`
      (the single-`*_gene1` shape of the F-021/F-022 artefacts, cf. `CAT-38/39`). Recommendation, needs the user: exclude those three with a named decider
      until a CDS model exists (longest ORF checked against an annotated sibling). KFDV, Puumala S/M, EV-A71 and EV-D68 already cover the same viruses.
    - **Steps 2-3 done:** the other 63 are in `src/viralscan/data/` as plain `<Species>_<ACCESSION>.gtf` (the existing convention; the builder globs `*.gtf`),
      **untracked like the other 324** (user: keep the GTFs local for now). Tracked/gzipped bundling is deferred: it needs a `package-data` entry, a `.gitignore`
      exception, the `check_dist_size.py` gate and a builder change. The three no-CDS records are not copied. `scripts/write_gtf_manifest.py` re-run: 387 GTFs,
      `--check` passes, manifest sha256 `d0d25efffc2242c7391d1b52670112db439e5913c0a11d943e8d7908be4751f9` (pinned in the study bundle). Offline coverage check:
      of 369 non-anellovirus shipped rows only those three lack a GTF seqname (`AF157706.1` is covered by its legacy pseudo-contig GTF).
      **Side effect fixed:** `tests/test_virus_grouping.py::TestRealPanelResolution` failed with the new GTFs present (521 of 4,125 gene IDs, 12.6 %, unresolved)
      because it measured the legacy token map (`anellovirus.merged_name_map`), which does not know genome-scoped IDs like `HE974370.1_Pol`. It now uses the
      catalogue-aware no-table fallback (`virus_catalog.merged_name_map`, the map the pipeline uses; MECH-A): 21 unresolved (0.5 %, all legacy `D1P*` IDs), under
      the unchanged 2 % floor. Full suite 1,920 pass.
    - **Held three resolved (2026-10-09, user: "model them").** `scripts/model_nocds_gtfs.py` writes one single-exon modelled CDS GTF each:
      Puumala L `NC_005225.1` 37..6507 (longest ORF, 2,156 aa, 69 % identity to Hantaan L `NC_005222.1`), CVA24 `D90457.1` 751..7395 (2,214 aa, 81 % to
      poliovirus `NC_002058.3`), Alkhumra `JN860200.1` 18..10274 (tblastn span of KFDV `NC_039218.1`, 96.7 %). **Alkhumra is not a clean ORF:** the record has
      at least 5 frame changes vs KFDV (longest ATG ORF is only 1,469 aa), so its gene is the aligned span, marked `note "modelled CDS ..."`; fine for read
      quantification, not for protein-level claims. All three carry a `modelled CDS` note. Manifest re-pinned: 390 GTFs, sha256 `4c5277b6…7dd11e9`
      (stdout of `scripts/write_gtf_manifest.py`; the earlier `d0d25eff...` pin in the study bundle is now stale).
    - **Step 4 done, acceptance met (2026-10-09).** Builder run with `--strict-reconciliation` on cached NCBI + Ensembl files: 2,410 viral records, **all 66
      promoted accessions and the 3 modelled ones reach `viral.fa`**, zero unexplained misses. The first run had two, both pre-existing (TTMDV12
      `NC_038359` / `AB303562`): the builder's anellovirus fetch only took the 2,020 clareaulab rows, so the CAT-05 canonical `NC_038359.1` (source
      `viralscan-refseq; CAT-05 canonical`) was never indexed. **Fix (user: "fetch and cache"):** `scripts/build_bundled_panel_ref.py` step 4b now also
      fetches any anellovirus table row no bundled GTF covers (2,021 fetched; `NC_038359.1` cached). `AB303562` is the byte-identical duplicate dropped on
      purpose, so it is the first row in `index_exclusions.tsv` (decided_by `mdmanurung`); `tests/test_index_reconciliation.py` no longer pins the allowlist
      as empty. The dry run was not stopped before `kb ref` and entered it (kb was on PATH); I killed it, nothing was built. Next full build is WP5, yours.
    - **Step 5 done:** every segment is in the panel for Toscana (S/M/L), Bayou, Puumala (S/M/L), Andes.
  - [x] **WP2 role plumbing (2026-10-09):** catalogue roles reach virus facts, the per-virus TSV and
    HTML report, with blank meaning uncurated/unknown. `roles_round1.tsv` labels 5 existing AAV references
    `contaminant` and HERV-K113 `endogenous`; existing MLV/XMRV decoys retain `decoy`. Conflicting
    nonempty roles in one virus are rejected. Focused tests: 95 pass; changed-file lint/format clean.
    Before/after comparison: 4,433 catalogue rows and 593 virus groups retain every non-role field;
    re-rendering the 17/18 saved COVID x213/x216 summary rows retains every old column. This checks
    output invariance, not a new quantification or biological validation. Final unit run: 1,929 passes;
    its sole stale registry-pin failure is repaired and 21 inventory/claim checks pass on the finished
    metadata. Output docs, builder source and claim registry are pinned to exact committed snapshots.
    Missing SV40/AAV1/7/8 records and reference promotion remain open.
  - Open: WP2 remaining curated promotions; WP3 gates (self-consistency matrix,
    EC-size gate); WP4 packaging of the new GTFs, tests, docs; WP5 cluster build and freeze (user-owned).
  - **WP5 build command (2026-10-13, Q53/Q65; prepared, NOT run).** Q65: build now on the current shipped tier (the 66 promotions + SV40/AAV1/7/8 + the
    3 modelled GTFs); the WP3 gates are the acceptance (`--strict-reconciliation`, `--ec-baseline` and the CAT-17 low-complexity gate all exit non-zero); remaining
    WP2 promotions go to protocol v2. Verified against `build_bundled_panel_ref.py --help`: `--out` (required), `--strict-reconciliation`, `--ec-baseline`
    (an `index_inspect.json`; the baseline is the committed `analysis/panel_expansion/index_inspect_viral_ref_final.json`, max EC 9,921, 0 discarded; the
    `viral_ref_final` build directory itself holds no inspect JSON), `--scale-baseline-gtf`, `--ensembl-release`, `--genome-dlist`, `--homopolymer-run-length`,
    `--lowcomplexity-kmer-mask`. Facts the command depends on:
    (a) the 393 GTFs are untracked, so a clean pinned worktree has none: copy them from the main checkout (the builder's `_check_gtf_manifest` then
    verifies them against `gtf_corpus_manifest.tsv`, 393 rows); (b) Ensembl release pinned to 116 as in the cat42d build log; (c) flags copied from the
    cat42d recipe (`--homopolymer-run-length 20 --lowcomplexity-kmer-mask --genome-dlist <GRCh38-2024-A genome.fa>`).
    **Memory and time, reconciled from PLAN evidence:** the builder docstring's `--mem=16G` is stale (it predates the D-list; no measurement backs it). `CAT-13` and
    `build_genome_panel_ref.sh` say ~64 GB / ~8 h / 8 CPUs for the host genome D-list build; the only completed full build with a genome D-list (cat42d, job
    25695872: 8 CPUs, `--mem=180G`) peaked at **49.5 GB** (MaxRSS) in **5 h 08 min** (sacct, 2026-10-13). Request `--mem=96G --time=12:00:00 --cpus-per-task=8`
    (measured peak plus ~2x margin; 64 G would leave under 30 %).
    **D-list (Q77, user 2026-10-13): cat42d parity.** Pass cat42d's exact D-list file `$M/viral_ref_cat42d/dlist.fa` (cat42b `combined.fa` + GRCh38-2024-A
    genome, sha256 `e368c0e57c749a643d51c2ad7d1b7d404b787439d4e4d40a3a82c2a41b092c65`, `viral_ref_cat42d/dlist.sha256`), not the genome alone; the
    D-list is part of what G4 freezes (`REF-08`).
    Run from a clean pinned worktree of merged `main` (the `vs_pinned/<sha>` convention), env `viralscan_test_full`:
    ```bash
    M=$SITE_ROOT
    E=$M/conda/envs/viralscan_test_full
    GENOME=$SITE_SCRATCH/malaria_bcells/data/refgenome/refdata-gex-GRCh38-2024-A/fasta/genome.fa
    git -C $M/ViralScan fetch origin && SHA=$(git -C $M/ViralScan rev-parse --short origin/main)
    CODE=$M/vs_pinned/$SHA && git -C $M/ViralScan worktree add --detach $CODE origin/main
    cp $M/ViralScan/src/viralscan/data/*.gtf $CODE/src/viralscan/data/        # untracked local GTF corpus (393)
    OUT=$M/viral_ref_wp5/build_$SHA && mkdir -p $OUT/logs
    export NCBI_EMAIL=your.name@example.org                                    # PLACEHOLDER: use a real address
    sbatch -J vs_wp5_ref --cpus-per-task=8 --mem=96G --time=12:00:00 --export=ALL,NCBI_EMAIL \
      -o $OUT/logs/%x_%j.log --wrap "set -euo pipefail; export PATH=$E/bin:\$PATH; cd $CODE; \
      PYTHONPATH=src python scripts/build_bundled_panel_ref.py --out $OUT --strict-reconciliation \
      --ec-baseline $CODE/analysis/panel_expansion/index_inspect_viral_ref_final.json \
      --scale-baseline-gtf $M/viral_ref_cat42d/build/viral_panel.gtf \
      --ensembl-release 116 --homopolymer-run-length 20 --lowcomplexity-kmer-mask \
      --genome-dlist $M/viral_ref_cat42d/dlist.fa --threads 8; sha256sum $OUT/panel.idx $OUT/panel.t2g"
    ```
    Afterwards: read `$OUT/index_inspect.json` (9,921 is the baseline; the 66 additions can legitimately exceed it, which is the gate working),
    `$OUT/catalogued_not_indexed.tsv` and `scale_check.json`; then freeze the index hashes and regenerate `gtf_corpus_manifest.tsv`.
### WP4H expansion correction and additions (new 2026-09-27)

- [ ] `CAT-20` — *Scope (reconciled 2026-10-04): the ICTV 37-genus refresh was retracted
  (see "WP4H external-asset adoption"); what remains is the taxid re-pull plus
  SEN/TTMV.* **Anellovirus panel is probably structurally incomplete, and has
  no usable k-mer space.** `Anelloviridae[Organism]` = **42,755** nuccore
  records but genus-name queries reach only **21,283**; the ~21,472 genus-less
  legacy records (`Torque teno virus` 12,382, `Torque teno mini virus` 6,718,
  `Torque teno midi virus` 5,735, `SEN virus` 303) are structurally unreachable
  that way, and Entrez `[Organism]` matches the lineage, so a genus-derived
  collection missed them. **RefSeqViral for this family is 0**; only 178 RefSeq
  records exist and they are exactly the ICTV exemplars — everything else is
  INSDC bulk-submitted, so panel composition is currently dictated by whoever
  submitted last, not by ICTV or prevalence. Re-pull by **family taxid 687329**,
  filtering human host at the flatfile `/host` qualifier (`"Homo sapiens"
  [Organism]` returns 0 for anelloviruses and will mislead); seed with the **243
  ICTV MSL41 exemplars**; cross-check against SCANellome V2 (3,864
  representatives, Zenodo 10.5281/zenodo.7937276); add TTMV, TTMDV, **SEN virus
  (taxid 136966, outside every genus)**, and the 4 human circovirus genomes
  explicitly. Do **not** cluster (`REF-01`/`CAT-11` already showed dedup gives
  back k-mer space). Assign species by ORF1 identity to the exemplars — ICTV
  abolished genogroups, 0/2,042 records carry `/genogroup`, and the 2 that carry
  `/genotype` contradict their own organism. **Genus-level resolution is
  impossible from a nucleotide panel**: measured, **no 31-mer is shared by
  ≥1,000 of the 2,042 genomes** (max 54 k-mers reach 400–999); genera share at
  most ~44 % ORF1 *aa* identity. The only genus-sensitive route is translated
  search on ORF1 protein (kallisto `--aa`, PalmDB precedent; `--parity single`
  mandatory).
- [x] `CAT-21` (closed 2026-11-30, DOCS-DRIFT-02 audit 2026-11-30: option (a) decided 2026-10-12; `curation/panel/census.tsv` has `NC_045512.2` `shipped` and other SARS-CoV-2 genomes as `kmer_twin_of:NC_045512` max-only rows) — **SARS-CoV-2 lineage policy.** RefSeq gives exactly one genome
  - 2026-10-12 (grill, user-confirmed): ship `NC_045512.2` only (option a); multi-lineage set (option b) is not adopted. No longer blocked.
  (§ `CAT-12` correction above). Decide: (a) ship `NC_045512.2` only, or
  (b) 4–6 genomes from INSDC/ENA with lineage assignment done locally
  (pangolin/UShER), which adds a GISAID DUA dependency and a CI
  reproducibility problem. Recommended set under (b): `NC_045512.2` (ancestral,
  carries UTR coverage later lineages lack) + one JN.1 descendant + one
  **BA.3.2** (only non-JN.1 branch in circulation; saltation with ~40 spike
  substitutions) + one XFG + one pre-Omicron VOC for re-analysis of 2021–2025
  data. Current WHO designations: VOI JN.1; VUMs XFG, NB.1.8.1, PQ.16.1.1,
  BA.3.2. **Blocked on a user decision (document §8 Q1).**
- [ ] `CAT-22` — **influenza clade-level budget**, replacing the "one per
  subtype" wording. IAV H1N1pdm09 6 (pre-2009 vs 2009; 3C.3a, 6B, 6B.1, 6B.2);
  H1N1 non-pdm09 2; H3N2 8 (3C.2a, 3C.2a1, 3C.2a1b.1a, 2a, 2a.1, 2a.3,
  2a.3a.1, 2a.3a.1 (J.2.4.1)); H5N1 6 (2.3.4, 2.3.4.4, **2.3.4.4b**, human-case
  genotypes B3.13 and D1.1); H7N9 3; H9N2 4; H1N2 2; H2N2 1; IB Victoria 4;
  **IB Yamagata 1 flagged `retired_from_surveillance`** (no confirmed detection
  since March 2020, dropped from NH 2026-27 CVVs, still in the Sept 2026
  Southern Hemisphere list and an LAIV component); IC and ID 1 each.
  **8 segments per strain, always.** ⚠ **Type by sequence, not organism string** —
  `OP212288` (A/Texas/61/2022, first dairy-cattle human H5N1, clade 2.3.4.4b
  B3.13) is deposited with `(H3N2)` in its organism field. Verified B3.13 =
  `PQ468757`–`PQ468764`; D1.1 = `PQ573551`–`PQ573557`. Clustering:
  **within-subtype only, 95 % nt / 85 % coverage** (`cd-hit-est -c 0.95 -aS
  0.85`) for RNA viruses, 98 % for adenovirus. Note CD-HIT was *excluded* from
  the van Bemmelen benchmark for runtime, so no benchmark-derived CD-HIT
  threshold exists; 95/85 is the closest documented viral-derep default
  (`votuderep` ANI ≥95 % + coverage ≥85 %, the CheckV method). The
  directionally relevant caution is PalmDB *Nat Biotechnol* 2025: 99 % aa
  clustering made **67.4 % of true taxa undetectable** vs 3.3 % unclustered, so
  they grouped by taxonomy instead — which is what `CAT-03` now does.
- [ ] `CAT-23` — **Serratus reactivation panel as an explicit acceptance
  criterion.** The "Serratus activation screen" is **Lareau CA, …, Satpathy AT.
  "Latent human herpesvirus 6 is reactivated in CAR T cells." *Nature*
  623(7987):608–615 (2023), doi:10.1038/s41586-023-06704-2, PMID 37938768,
  code `github.com/caleblareau/serratus-reactivation-screen` — *read*-based
  (Serratus petabase), not host-signature-based. Input panel 129 curated human
  viruses (ViralZone / Hulo 2011); reactivation criterion = DNA-genome-only,
  known latent cycles that reactivate *in vivo* (Traylen et al. *Future Virology*
  6:451, 2011), narrowed to 17 DNA viruses from Herpesviridae,
  Polyomaviridae, Adenoviridae, Parvoviridae; positive call = **≥100 reads AND
  ≥50 % mean mapped identity** per sample–virus. **Corrected 2026-09-27: the
  anchor is 17, not 18.** The in-repo source table settles it —
  `sources/viral_panel/Serratus_hits_all_viruses.tsv` has 129 rows and exactly
  **17** with `reactivation_candidate == TRUE`; **HHV-6B is not among them**
  (only `NC_001664`, HHV-6A). The upstream "17" was right and an earlier note in
  this row that said 18 was an enumeration slip on my part. **All 17 are
  already in the panel** — T2's latent-DNA
  core needs no new accessions, only real gene structure and strain diversity,
  so it becomes the *acceptance criterion* rather than new breadth. Make it a
  checkable row: `A1` in document §7.1. **T2 must be a superset, never a copy:**
  the Serratus panel contains **no SARS-CoV-2**, only 3 HPV genotypes, filed
  HHV-6 as HHV-6A only (needing a separate HHV-6B query), and TTV appears with
  206 incidental hits never flagged reactivation-relevant.
- [ ] `CAT-24` — **expected-negative arithmetic for anelloviruses and other
  low-prevalence latent agents.** TTV in an immunocompetent adult is ~10²–10³
  copies/mL plasma (*Viruses* 17(2):140, 2025, PMID 40143262) with >90 %
  prevalence (PMID 12721794), but scRNA-seq is 3′-biased and polyA-selected,
  TTV is ssDNA, and the panel has no conserved k-mer space. Measured on the EBV
  LCL: **EBV 1.46 % of R2 reads, zero genuine anellovirus reads.** So report
  anellovirus as presence-only, binary, `screening_only` (`REF-10`); attach the
  expected-value calculation to every negative instead of publishing a bare
  zero (the discipline already required for tonsil EBV, `SENS-06`); add a
  `detection_bound` column; and **never publish per-genotype anellovirus
  abundance** — 87 % of annotated genomes (1,740/1,995) still carry a single CDS
  spanning the whole genome and are competition buckets (`ANELLO-12`).
### WP4H external-asset adoption and adversarial corrections (new 2026-09-27)

- [~] `CAT-25` — **pinned environment.** `environment.yml` declares
  - 2026-10-04: environment.yml pins match the tools the G1 gate actually ran
    (kb-python 0.30.2 with bundled kallisto 0.52.0 / bustools 0.45.1,
    STAR 2.7.11b, samtools 1.23.1, snakemake 9.23.1, python 3.11).
    minimap2, blast, cd-hit, r-base and DropletUtils carry
    `# TODO(user): verify on lock`; they are not in viralscan_bench.
  - 2026-10-05: those five were resolved in `viralscan_test_full` and pinned
    to what passed the gate: minimap2 2.31, blast 2.17.0, cd-hit 4.8.1,
    r-base 4.5.3, DropletUtils 1.30.0. The old r-base 4.4.1 pin did not solve
    against the gate pins (icu conflict). `environment.tools.lock.txt` now
    lists them with no UNVERIFIED rows. The real conda-lock/pixi lockfile is
    still REL-03.
  kallisto 0.50.1 / bustools 0.43.2 / kb-python 0.28.2, but the running env is
  **0.51.1 / 0.45.1 / 0.29.5** — so every `CAT-11` number was measured off-pin.
  `blast=2.16.0` is declared (it provides `dustmasker`, **absent from PATH**) but
  `conda-recipe/meta.yaml` declares neither blast nor cd-hit. Decision: pin down
  to the declared versions and re-measure the capture bars and EC sizes.
- [ ] `CAT-26` — **freeze the current reference before the panel moves.**
  `docs/review-clear-execute-plan.md` reruns the EBV and HIV controls *"from
  identical FASTQs and the original combined reference"* and freezes reference
  hashes. A new panel must not perturb that arm; freeze a copy and treat the new
  panel as a third arm.
- [~] `CAT-29` — **HSV-1 latency transcripts → Tier 2** (user decision).
  - 2026-10-12 (grill, user-confirmed): re-cut to the two exons (660 nt + 5,731 nt), drop the 1,956 nt intron record, then re-evaluate HSV-1 `panel_completeness`.
  - 2026-10-12 **re-cut and re-evaluation done; the "Tier 2" label waits on `CAT-10`** (evidence and tables:
    `.living/findings/hsv1-lat-exon-recut.md`):
    - The shipped index **already** holds LAT as exons only: bundled GTF `HHV1gp00s02` has two exon rows, and the built
      panel's transcript is 6,391 nt = 660 + 5,731 (`viral_ref_final/build/cdna.fa`). The 3 vendored records equal the
      NC_001806.2 slices; nothing builds from the file, so it stays byte-identical (manifest hash) and no derived FASTA
      was written. VENDOR_REPORT section 6 records the decision.
    - k-mer check (canonical k=31, 79 HSV-1 genes): exons 5,765 distinct 31-mers, 0 shared with UL9/UL41/UL44/UL54, 32.6 %
      with ICP0 and 12.1 % with ICP34.5 (the known antisense overlap; neither is a marker), 0 of 5,765 in 465,769 human cDNA
      transcripts. The intron adds 1,825 31-mers found in no exon (39.2 % shared with ICP0), which is the false-positive
      surface the user removed. Host check is cDNA only; no genome-wide host screen was run.
    - **HSV-1 `panel_completeness`: `partial` before and after** (`latency_observable_in_rna=false`, `latent` unreachable).
      The exons are still the sole latency anchor, so `gene_programs.tsv`, its generator and the docs are unchanged; new
      pin `test_hsv1_lat_is_exons_only_and_the_sole_latency_anchor`.
    - `virus_catalog.tsv` `tier`/`persistence_class` are empty on all 4,437 rows, so "Tier 2" cannot be set for one virus;
      it follows `CAT-10`. The repeat-merge row below ends "`CAT-29` stays `[!]`", which this row supersedes.
  `HSV1-LATonly.fasta` is the thing `gene_programs.tsv` calls `partial` because
  "HSV-1's latent state is unreachable by construction". **But it is not
  spliced and not contiguous**: 3 separate records — exon 660, **intron 1,956**,
  exon 5,731 — all ICP0/LAT at 118805-127151. The intron is independently
  k-mer-countable, so despite the name this does *not* restrict to LAT mRNA and
  will add false-positive surface. Re-cut the exons before adopting, and
  re-evaluate HSV-1 `panel_completeness` afterwards.
- [x] `CAT-30` — *(2026-11-02, user-approved: retracted in ViralScan-reproducibility PR #20, `covid_viralscan/RETRACTION_NOTICE_CAT-30.md`; registry claim `ttv-biological-signal` was already `rejected`.)* **retract the covid Alphatorquevirus claim.** `main` @ `4fcd748`
  closed F-005 — *"All 8 detected anellovirus accessions appear in Phase A
  (multi-chromosomal GRCh38 alignment) — accession-level artifact confirmation"*,
  *"no genuine viral infection in these COVID PBMC samples"* — but
  `covid_viralscan/results/*/results/viral_summary.tsv` **still publishes**
  `Alphatorquevirus` 1,167,103.0 UMI (x213-g, x216-g.jul2), 1,605,631.0
  (x216-g), 17.63–19.05 % of cells. The science is settled; the retraction never
  happened. **Blocked pending explicit user approval** — do not edit published
  results unilaterally. `CAT-17` makes this more urgent, not less: the shipped
  panel is the one carrying 170 pure-homopolymer k-mers.
## WP4I — Complete latent/lytic state calling (new 2026-09-27)

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

## WP4J — SFL tonsil TTV and HPV screen (new 2026-09-27)

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

## WP4K — Catalogue↔index reconciliation and targeted reference adds (new 2026-09-27)

- [x] `CAT-31` — **catalogue↔index reconciliation guard (highest value).**
  F-015: 13 of 16 catalogued HPV (incl. **HPV18, HPV31**) are absent from
  `viral_genome.dedup.fa`; **all 5 Retroviridae** (both HIV-1 and HIV-2) are
  absent; plus 7/30 influenza, 4/7 coronaviruses, 3/8 polyomaviruses. A
  catalogued-but-unindexed virus is *undetectable*, so this silently caps
  sensitivity. Add a build-time assertion in
  `scripts/build_bundled_panel_ref.py` that every catalogued accession intended
  for detection appears in the emitted FASTA, and emit an explicit
  `catalogued_not_indexed.tsv` rather than failing opaquely. Decide per family
  whether a miss is intentional (e.g. segment-only, partial CDS) and record the
  reason. **Do this before any import** — otherwise `CAT-32`/`CAT-33` reproduce
  the same invisibility at larger scale.
  - **2026-09-29 (`MECH-A`):** the guard's scope is now the catalogue's `panel`
    column. The catalogue grew to 4,128 rows so the Virus Identity table can
    name max-panel genomes. Only the 2,345 `panel=shipped` rows are detection
    targets of the shipped panel, so the 1,783 `max` rows do not turn into
    reported gaps.
  - **2026-09-28: the guard shipped; the 34 decisions did not, and that is the
    point.** `reconcile_reference_panel()` in
    `src/viralscan/scripts/build_reference.py` compares the assembled panel FASTA
    against `virus_catalog.tsv` on the version-stripped, underscore-normalised
    base accession and writes `catalogued_not_indexed.tsv`
    (`accession/family/species/status/reason`) as new Step 7/8, before `kb ref`
    so a low-sensitivity panel fails in seconds rather than after ~64 GB and
    ~8 h. Misses are `intentional` only if listed in the new
    `src/viralscan/data/index_exclusions.tsv` (`accession/reason/decided_by`),
    else `unexplained`. 45 tests in `tests/test_index_reconciliation.py`.
  - **`index_exclusions.tsv` is shipped deliberately empty.** All 34 misses are
    reported `unexplained` and the guard is red. Pre-allowlisting them would
    turn a red build green without adding a genome — the exact laundering this
    row exists to stop — and the 10 GenBank-only HPV in that set are the same
    high-risk types as the 3 RefSeq ones, so "we only index RefSeq" is not a
    real policy (2,027 non-RefSeq anelloviruses are indexed). The allowlist is
    where a reviewer records "we accept this loss"; the report is the work-list.
  - **Strict is opt-in** (`--strict-reconciliation`), off by default: the
    catalogue is 11× the bundled GTF set, so a default-on gate makes the build
    unusable rather than honest, and the report is written either way. CI turns
    it on. Unexpected records (indexed but uncatalogued) and stale allowlist
    entries are reported too, so the allowlist cannot rot into a blind spot.
  - **Gotcha for the follow-up:** `build_reference.py` is a governance-pinned
    artifact, so editing it makes `test_artifact_inventory` /
    `test_claim_registry` fail until the repo's usual 3-commit re-pin chain
    (`fd8cee1` → `be1c196` → `c31742d`) is replayed against the new commit.
  - **Left open:** all 34 rows of `catalogued_not_indexed.tsv` still need a
    genome or a named decision. `CAT-32`/`CAT-33` are the first consumers.
- [x] `CAT-36` — *(2026-10-10: reverse gap is zero, every GTF seqname is catalogued with `source`/`refseq`; the
  `oncogenic_class` ask is dropped because `hpv_genes.HIGH_RISK_GENOTYPES` already carries it; the 96-row
  count is measured on a built index and is not re-checked here.)* **the catalogue is now behind the panel by 96 rows.** The build
  reports 96 genomes indexed but absent from `virus_catalog.tsv` (the INSDC HPV
  set, plus `AF157706.1` HHV-6B). They have no provenance, family or tier, and
  `CAT-31`'s reverse check will keep reporting them. Extend the catalogue, and
  propagate `source` / `refseq` / `oncogenic_class` for the HPV rows.
  - 2026-11-04 (`codex/lane-p3-reference`): re-measured on the frozen cat42d build (`viral.fa`, 2,343 records): every indexed record is in `virus_catalog.tsv` (0 missing; `accession_version` or `accession` match). The 96-row gap is closed. The catalogue holds 2,094 further accession versions that are not in cat42d; that is the forward direction tracked under `CAT-31`, not this row.
## WP4L — Audit 2026-10 findings (new 2026-10-11)

- [~] `AUD-12` — Biomni-raised, not audited (`M-01` strand defaults across count/extract, `M-02` per-marker polyA/capturability, `M-03` ambient/swapping controls, `M-04` real-data sensitivity/specificity, `M-05` competitive host reference).
  M-03 design note written 2026-10-12 (`codex/aud-12b`, design only, no code): `docs/plans/ambient-and-barcode-swapping-controls.md` (soup bound from `background_umis`-style ambient counts, cross-run barcode/key swap tests, controls, flags, calibration, 7 user decisions). Generator gap found: `generate_truth_panel.py` `hop()` does not preserve the barcode.
  M-04 design note written 2026-10-12 (`codex/aud-12b`, design only, no code): `docs/plans/real-data-sensitivity-specificity.md` (truth tiers T1-T5, arms P/D/N/X on `generate_truth_panel.py`/`plant_anello_10x.py` and `VAL-01..10`, `SENS-04/06/07`, `DSR-06/07`; metrics reuse protocol M2-M9/E8; claim limits; library-level bounds; 8 user decisions). Row stays `[~]`: nothing implemented.
  **M-01 done 2026-10-12** (`codex/aud-12a`, write-up `analysis/audit_2026-10/M01_strand_audit.md`): the resolved strand is written to the per-sample `config.yaml` and the evidence replay re-reads it, so count and replay agree on strand (no code change needed there); ViralScan never calls `kb extract`. One real mismatch fixed: replay passed the raw `10xv4` to `kallisto bus` (kb count rewrites it to `10XV3`; kallisto 0.52.0 rejects `10XV4`). Left as design/remaining: unrecorded replay strand in `evidence_manifest.json`, `-x ...%STRAND` suffix, the pilot reading raw FASTQs and a raw `-w`. M-02..M-05 still open, so the row stays `[~]`.
  M-01 remaining item 4 done 2026-10-12 (`codex/aud13-andet-followups`): `chemistry_check.sanity_gate` no longer blames a "forward-strand default" for a low pseudoalignment rate; it takes the run's resolved strand (`sanity_report`/`sanity_gate_from_dir`, wired from `analysis.py`), names `--strand forward` as the F-020 cause only when it was used, and otherwise says no flag is unstranded under kallisto 0.52.0. Tests in `tests/test_chemistry_check.py`.
  M-01 remaining item 1 done 2026-10-12 (same branch): `evidence_manifest.json` gains an optional `replay` block (`strand`, `kallisto_strand_flag`, `technology`, `kallisto_technology`) on both write paths (empty extraction and final); schema `schemas/v3` and its packaged copy updated together (`schema_version` stays 3.0.0, the property is optional and old manifests stay valid); `output_reference.md` one-line hunk on the `evidence_manifest.json` row (pinned: re-pin pending). Still open: `-x ...%STRAND` suffix, strand-auto pilot on raw FASTQs/`-w` (design choices).
  **User decisions 2026-10-12 (grill, all taken as recommended):** *M-03:* flags are descriptive only (`detected` unchanged; gating needs a protocol amendment); first-release flag logic is the calibration-free `rho = 1` bound with a Poisson upper confidence bound, `rho` estimate deferred; the cross-run swap step is a `scripts/` tool reading a user-written pool manifest (no new subcommand); two-step runs carry per-barcode host totals by extending `host_cells`; doublets/uptake out of scope with a claim limit. *M-04:* add a CB-preserving hop option to `generate_truth_panel.py` (default output byte-identical, then re-pin) and the `D1` real-PBMC mode (planted plus unplanted twin), as separate commits; hopped/ambient molecules in a negative are reported three ways with the unconditional count as headline; truth tiers T1-T5 reported separately, never pooled (dataset-to-tier assignment waits for the G3 round); specificity headline is the any-virus sample-level false call with per-virus rates alongside; programme LOD is direction only for the first release. Deferred: tier assignment, acceptance thresholds, which context-only positives become scored rows, wet controls.
  - [x] `M03-IMPL` — descriptive ambient/swap columns and flag in the detection outputs (`rho = 1` bound + Poisson UCB), `host_cells` extended with per-barcode host totals for two-step runs, `scripts/` cross-run swap tool with pool manifest; schema/docs/tests; no change to `detected`.
    Done 2026-10-12 (`worktree-agent-acf799a50ff8fc352`, from `codex/grill-decisions-2026-10-12`). Nine `viral_summary.tsv` columns (`ambient_viral_fraction`, `_ub95`, `n_ambient_barcodes_with_virus`, `soup_expected_cells_max`, `_ge2_max`, `soup_tail_p_cells`, `viral_depth_spearman`, `ambient_assessment`, `ambient_basis`; `detection.soup_screen`, `compute_stats`); `cellcalling.HostCellSets.host_totals` (the `read_host_matrix_totals` result, zero totals omitted) so two-step runs need no `GeneFull/raw` re-read; `scripts/swap_check.py` (tier 1 barcode overlap, hypergeometric, pool manifest `library_id/run_dir/pool_id/whitelist`, schema + example in `docs/output_reference.md`); the `contamination` evidence row carries the screen. `detected`, tiers and denominators unchanged (test). Evidence: full suite 2026-10-12 3,401 passed, 12 skipped, 1 failed (`test_artifact_inventory`, the `docs/output_reference.md` pin, re-pinned in the next commit); `ruff check`, `ruff format --check`, `mypy src/viralscan`, `check_data_governance.py`, `validate_v3_protocol.py` clean.
    Decisions and limits: (1) `ambient_assessment` is `soup_rejected_rho1` when `soup_tail_p_cells` < 0.05, else `soup_sufficient` (also when no called cell is infected); only `E1` drives it, `mu` and top-cell share are not computed. (2) Ambient barcode = not called with total (host + viral molecules) <= `--emptydrops-lower` (default 100, inclusive); two-step totals add STARsolo host molecules to the viral-matrix row total. (3) Blank (not `not_applicable`) where undefined, per `pct_infected_comparable`. (4) `not_assessed` for `--cell-calling none`/`knee`, virus-only index without host totals (a two-step virus-only run IS assessed), no ambient barcode, no called cell, two-step with no `GeneFull/raw`, alignment-only rows. (5) The `contamination` flag status stays `not_assessed` (swapping is never measured in one run), the screen goes in `metric`/`basis`; nothing downstream branches on it. (6) Tier 2 (shared CB-UMI key over BUS) not built, per design section 10. Planted-data validation of the screen waits on `M04-GEN` (CB-preserving hop); calibration of any gate waits on the G3 freeze. Doublets/uptake: claim-limit text only (`docs/output_reference.md`).
  - [x] `M04-GEN` — CB-preserving hop option in `generate_truth_panel.py` (default output byte-identical, pinned-file re-pin) and `D1` real-PBMC mode in `plant_anello_10x.py`/generator, as two commits.
    Commit 1 done 2026-10-12 (`worktree-agent-a495d8c6d6720fda3`): `--hop-preserve-cb` (BooleanOptionalAction, default off); hopped molecules keep the donor `(CB, UMI)`; `truth_manifest.tsv` gains `hop_donor_sample_id`, `hop_donor_molecule_id`, `hop_cb_preserved`, `hop_landing` (cell/empty/other) only when the option is on, and `run_manifest.json` gains `hop_mode`. Default output unchanged (AUD-18 hash test passes). Tests `tests/test_generate_truth_panel_m04.py`. Design: generator design doc section 8b. Decision: no knob steers hops into cells (landing follows the recipient's barcode space; `--onlist` makes coincidence real). Re-pin: `generate_truth_panel.py` is in neither `analysis/v3_artifact_inventory.tsv` nor `claims/registry.json` on this base, so none was needed.
    Commit 2 done 2026-10-12: `D1` mode (`--background-r1/--background-r2`, `--background-chemistry`, `--n-background`). A real 10x FASTQ pair is the background; each planted `synthetic_factorial` sample is the library's reads verbatim (qualities kept, names `p<i>`) plus planted molecules, with an unplanted twin made of the same reads (`twin_sample_id`, shared `background_library_id`). Background reads carry truth `unknown` (a new origin value in generator output); cells are the top barcodes by read count (stand-in for `cell_universe`); `plant_anello_10x.iter_background` is the shared streamer (`copy_background` output unchanged). Design: generator design doc section 8c. Resolved readings (conservative): `low_complexity` forced to 0 and no artefact reads (twin differs by planted molecules only); hops off (one library), so `realised.hopped` is 0 while `requested_hopped` is above 0 in a D1 manifest; always training (one library cannot fill a holdout seat); R1 must be exactly barcode+UMI long; one chemistry, `synthetic_factorial` only; synthetic host templates still written. Not done: streaming for a production-size library, multi-library holdout allocation, the scorer (`M04-SCORE`). Evidence 2026-10-12 on the rebased tree: full suite 3393 passed, 12 skipped, 133 deselected; `tests/test_generate_truth_panel_m04.py` 17 tests; AUD-18 default hash test passes; `ruff check`, `ruff format --check`, `mypy src/viralscan`, `check_data_governance.py`, `validate_v3_protocol.py` clean.
  - [x] `M04-SCORE` — three-number scoring of hopped/ambient molecules in negatives, T1-T5 tier vocabulary in `v3_score.py` and reports (after `M04-GEN`).
    Done 2026-10-12 (`codex/m04-score`, code only, no outcome run): `v3_score.score_negative_libraries` (unconditional any-virus false call = HEADLINE with per-virus rates; libraries excluded with hop/ambient provenance; contamination-attributable share beside the residual; `format_negative_report` prints all three), `TIERS`/`check_tier` (T1-T5 validated, mixed tiers refused, `score_negative_libraries_by_tier` has no pooled entry), `realised_shortfalls` (D1 exempt), `truth_positive_molecules` and `read_truth_manifest` accept `origin=unknown` and refuse it as planted, `hop_*` columns validated. Tests `tests/test_v3_scorer_m04.py` (hop negative, ambient-only, tier pooling, bad tier, D1 exemption, unknown origin, real generator hop/D1 manifests, pre-M04 regression: reader digest on the default panel equals the pre-change reader's). Docs: last section of `docs/plans/real-data-sensitivity-specificity.md`, CHANGELOG. No acceptance threshold; no tier assigned to any dataset; no programme LOD. Resolved readings (most conservative): (ii) excludes a library only if it holds documented hopped/ambient viral molecules and its call, if any, is fully explained by them (a call with one other or no supporting molecule stays a false call); T5 is refused for scoring; the caller supplies each call's supporting `(cb, umi)` molecules because the scorer does not re-run the gate; a negative holding cell-origin planted molecules is refused. Not done: wiring into a run-level report or the VAL-08 adapter (no real negative run exists), reading calls out of ViralScan outputs. Evidence 2026-10-12: full suite exit 0 (3428 collected = 3416 passed + 12 skipped, 133 deselected; baseline 3393 + 12 skipped, plus 23 new in `tests/test_v3_scorer_m04.py`); `ruff check .`, `ruff format --check .`, `mypy src/viralscan`, `check_data_governance.py`, `validate_v3_protocol.py` clean. `scripts/v3_score.py` is in neither `analysis/v3_artifact_inventory.tsv` nor `claims/registry.json`, so no re-pin.
- [~] `AUD-13` — all 94 original and audit-4 findings triaged on 2026-10-11; software fixes and explicit deferred scientific/policy dispositions are being integrated. The parallel close-out also covers A-12 annotation prose, A-15 partition staleness, A-18 catalogue-drift provenance, B-18/B-19 host-response family/population accounting, and the stale legacy execution-freeze regression (GOV-06 tooling only; frozen diagnostic receipts are unchanged).
  **Agent close-out 2026-10-12 (`codex/aud13-andet-followups`).** `findings.tsv` has no disposition column, so "open software fix" was taken as: class not `science`, severity `minor`, not in the 2026-10-11 progress list, and the repro/code still shows the defect. A-12 done: `gtf_normalise` docstring now states the audit's measured figures (2,522 CDS-only genes without an exon row; 101,346 bp over 105 spliced transcripts of 103 genes), labelled as local-corpus numbers (the GTFs are gitignored); `tests/test_gtf_normalise.py` pins them and a `research`-marked test recomputes them from the 393-GTF corpus. The CLAUDE.md figure (393) was already corrected.
  A-18 done: `virus_identity.write_identity_table` records `catalogue_drift` (`match`/`drift`/`not_pinned`/`unavailable`, both sha256) in the run manifest's per-sample block (outside the fingerprint, like `chemistry_sanity`); no strict flag, drift stays advisory (policy); `output_reference.md` gets one separate paragraph (pinned: re-pin pending).
  Left open on purpose (2026-10-12), all remaining non-science minors: B-10, B-11 (`detection.py`/`cellcalling.py`, M03 owns them; B-10 already has a suffix test in `test_cellcalling.py`), B-18, B-20 (host-response code, out of this bundle), C-19 (CI/release, `REL-12` user-owned), C-12 second half (`cores` stays in the fingerprint, user decision recorded under `AUD-10`), B-35 and C-18 (test-gap rows: most named sub-gaps now have a test (cpm ties, NaN BH, gini, umap `plots/`, `input_paths` from another cwd, gene-programme DAG, kb rerun, credential leak, release-keyed cache); a grep found none for `_efetch` 429/5xx retry, and the rest were not re-audited one by one; test-only rows, so no failing-before test is possible). Already landed, not re-done: A-15 (`tests/test_gene_programs_staleness.py`), B-23 (`AUD-06`), B-30 (hash suffix in `reads.py`), C-11 (staged `kb-python` move, `test_kb_count_rerun_preserves_metadata_and_previous_counts`). Science/policy rows (A-02, A-04, A-05, A-16, B-15, B-16, B-19, B-25, B-26, B-29, B-31..B-33, C-13/C-14/C-17 science halves, M-02..M-05) and D-* (`findings_D_remaining.tsv`, closed under `AUD-19`/`AUD-20`) untouched.
  2026-11-04 (`codex/lane-p5-homology`): B-10 was already fixed in `detection._in_barcode_set` (both sides suffix-stripped; test in `test_cellcalling.py`). B-11 fixed: `summary.txt` opens via `Path(config.output) / "summary.txt"` and the `umap.py` plot paths use `os.path.join`, so none depends on a trailing separator. The B-10 "raise on empty intersection" half is left: a zero overlap is a valid outcome for an external host list, so raising is a policy call (question for the user: raise or keep the `None`/blank result?). B-18, B-20, C-19, B-35, C-18 untouched (host-response code, `REL-12`, test-only rows); `AUD-12` M-02..M-05 are science/design items and stay deferred.
  2026-10-12 (`codex/b19-c12`): C-12 fixed (user decision): `cores` is no longer hashed into the run fingerprint (still recorded in `options`); a pre-C-12 manifest whose stored hash reproduces with `cores` included still resumes under any `--cores`; the mismatch error lists differing option names (never `--cores`). The plain-run fingerprint pin in `test_run_safety.py` changed accordingly.
  2026-10-12 (`codex/b19-c12`): B-19 fixed (user decision): `run_hostresponse` aligns on the host h5ad cells; host cells missing from the viral matrix are zero-filled negatives, viral-only barcodes are dropped, and `barcode_alignment` in `hostresponse_manifest.json` records counts and fractions of both (`policy` is now `host_cell_universe_zero_fill`; `n_host_excluded`/`n_viral_excluded` are gone). An empty host h5ad or zero barcode overlap now raises `ValueError` (the old zero-overlap early return would have zero-filled everything). Supersedes the 'user-owned, open' B-19 note under Tier 6.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **B-10 decided:** zero barcode overlap with an external host list logs a WARNING with the counts (matrix barcodes, host-set barcodes) and continues; no raise. `detection._in_barcode_set`; test `tests/test_headline_denominators.py`. The empty mask gives NA rates downstream. (`cellcalling.external_cells` keeps its SW-11 error: that is the called-cell list, a different case.) **REF-08/ANDET-02:** no host-homology demotion in 3.0; the threshold is set at G5 from the truth-panel training arm; `eve_risk` stays an annotation.
- [~] `AUD-15` — `MECH-E` reference pipeline refactor (user-approved for autonomous work 2026-10-11): source adapters, one gate, masking, GTF emitter; touches pinned `build_reference.py`; mock-verified only.
  **Decision (user, 2026-10-11):** refactor plus manifest schema additions allowed (D-list record, source adapters; bump `reference_manifest.schema.json`, governance re-pin, docs); a golden test must prove byte-identical FASTA/GTF/t2g on fixture inputs for everything not intentionally changed; mock-verified only. Also fold in D-13 (the anellovirus origin-wrap gene is transposed in the `kb ref` cDNA).
  Partial 2026-10-11: one `_prepare_viral_fasta` masking gate, `_finish_reference_build` index/receipt boundary, `source_adapters` and `genome_dlist_applied` in the manifest (`reference_manifest.schema.json` now accepts 3.0.0 and 3.0.1; builder writes 3.0.1), golden test `tests/test_reference_pipeline_aud15.py` (13 cases, byte-identical FASTA/GTF/t2g on fixtures). Then ab9d9da: the GTF emitter is one boundary, `build_reference._emit_viral_gtf` (catalogue and combined adapters; `_anellovirus_gtf` and `_gtf_from_merged_fasta` are thin wrappers). **D-13 closed as a documented limitation, 2026-10-12 (`codex/aud-15c`):** `ngs_tools` (the splitter `kb ref` runs) merges exons into a sorted `SegmentCollection`, so `join(2677..2824,1..80)` of KU243129.1 is indexed as `[1:80]+[2677:2824]` whatever order the GTF gives; this cannot be fixed in ViralScan's GTF without rotating the genome or splitting the gene, both of which change coordinates and the transcript model, so it needs an `ngs_tools`/kb-python change. The rows carry `viralscan_norm "wrap_native"` (as EBV LMP-2A/2B do) and `test_origin_wrap_gene_is_tagged_and_kb_splitter_transposes_it` runs the same splitter on a fixture, keeps the GTF in transcript order (ANELLO-05, never re-sorted) and fails if kb-python ever fixes the order. Impact: one gene, junction-spanning reads only. Still open: governance re-pin (user, once at the end).
  - 2026-11-04 (`codex/lane-p3-reference`): the non-mock check now exists (see `MECH-E`: three-genome real build, twice, identical audits). The row stays `[~]` for the full-panel rebuild (`REF-04`, job 25954275) and the end-of-work governance re-pin (`build_reference.py`, `menu.py`, `ncbi_fetch.py` and `parsers.py` changed in this lane), which are the user's.
- [~] `AUD-16` — `ANDET-01/02/04` follow-ups (user-approved 2026-10-11): per-accession genome-coverage breadth, host-homology coordinates kept for later demotion; auto-evidence stays opt-in.
  **Decision (user, 2026-10-11):** ANDET-02 = keep per-locus host-homology coordinates and add an `eve_risk` column, NO demotion until REF-08 calibrates thresholds; ANDET-01 per-accession genome-coverage breadth and ANDET-04 as in the row (auto-evidence stays opt-in).
  Partial 2026-10-11 (`codex/aud-a1`): ANDET-01 per-virus best-genome breadth done (`alignment_breadth_max`, `alignment_breadth_unique_max`, circular-safe; reporting only). Still open: ANDET-02 per-locus host-homology coordinates and `eve_risk` column; ANDET-04 as in the row.
  ANDET-02 coordinates done 2026-10-11: the builder keeps every host-homology locus (`host_homology_loci` in the reference manifest, PAF validated), detection writes `results/host_homology_loci.tsv` with an `eve_risk` column; no demotion (waits for REF-08). Open: ANDET-04 as in the row.
  2026-11-04 (`codex/lane-p5-homology`): ANDET-01/02/04 re-checked, see those rows. Everything buildable is built; the row stays `[~]` only for the `REF-08` demotion threshold, the F-005 breadth gate and the auto-evidence default, all user decisions.
  2026-10-12 (`codex/aud13-andet-followups`): `results/host_homology_loci.tsv` is now documented (pinned `output_reference.md`, re-pin pending) and a test pins that every column is. The row stays `[~]` (ANDET-04 opt-in, demotion on REF-08).
- [x] `AUD3-02-OPEN` — open item: the viral-free test is still not calibrated. On pure-noise host cells with random virus-positive labels the audit saw p < 0.05 in 4/15 runs without viral genes in the embedding (nominal 5%), cause unexplained; shown by `biomni_bundle/plans3/verification/repro/P5-01_viral_in_embedding.py` (the `viral_in_embedding=False` rows). The test is descriptive only until this is understood; do not read p < 0.05 as evidence of anything.
  - 2026-11-02 (`codex/aud3-02-calibration`): cause found and already fixed. The audit's "viral-free" graph (`87c9e35`, PCA patched to drop viral HVGs) still computed size factors over viral counts, so viral load moved positive cells in host PCA space. `host_only_pca` (P5-07) drops viral columns first. Simulation, 200 null seeds per load: old graph rejects at 0.040 / 0.065 / 0.715 (low / moderate / dominant), current graph at 0.050 in every mode. New test `tests/test_umap.py::TestViralFreeTestGraph::test_null_rejection_rate_is_nominal` (60 seeds, <= 8 rejections; 60/60 with the size-factor leak restored). The report caveat "the null is not calibrated" is replaced. A small p stays descriptive about infection (ambient RNA, uptake, doublets).
## WP4M — Read-level evidence in the package (new 2026-11-03)

Plan approved 2026-11-03 (user: "Approve"), revised after a Codex and a Biomni max review of packet `a9b5f00d6367`
(send not byte-bound: no `.mycelium-extra/gate.json` here). Milestone A (`EVID-00`..`05`) is buildable now; Milestone B
(`EVID-06`..`08`) waits for a named held-out set and truth labels set without the gate. Every output goes to a fresh
post-hoc folder; the completed run's files never change. Repro prototypes: `scripts/splice_realign_viral_reads.py`,
`make_igv_loci.py`, `plot_genome_coverage.py` (repro PR #22).

- [x] `EVID-00` evidence unit spec: `docs/evidence_unit.md`. A molecule is a corrected (CB, UMI) of `molecule_verdicts.tsv.gz`;
  checks use counted virus-best molecules and all member reads (joined on `read_number`), never the representative read of
  `viral_reads.umi_dedup.fasta`; competitor mode is `not_assessed`. User approved 2026-11-03 ("Spec ok").
- [x] `EVID-01` post-hoc record (2026-11-03, `codex/evid-01-posthoc-record`): `src/viralscan/posthoc_record.py`. One
  `<attempt_id>.json` per invocation of the ten post-hoc verbs (`evidence`, `evidence-plot`, `rerun-multimap`,
  `rerun-programs`, `host-loss`, `discover`, `discover-collapse`, `discover-states`, `hostresponse`, `translated`), wrapped
  once at the `menu._main` dispatch: `started` before the verb, then `succeeded` / `failed` (exit code; `_die` is a failure)
  / `interrupted` (exit 130 or 143); an abandoned `started` reads as `interrupted` (pid gone, same host) or `unfinished`.
  Written temp-then-rename; `index.json` rebuilt from records after each attempt and by the new `viralscan status`.
  Holds argv, settings, software identity, source root, sample, target, resolved output (each verb sets
  `args._posthoc_output`), `output_preexisting`, input hashes (`run_manifest.json`, `config.yaml`, `evidence_manifest.json`)
  and output files (SHA-256 up to 64 MiB, size and mtime above). Tests `tests/test_posthoc_record.py` (14): success,
  `_die`, exception, Ctrl-C, SIGTERM, abandoned record, external output, large files, index rebuild with a broken record,
  4 concurrent processes, dispatch covers post-hoc verbs only, list-valued source, no record without a run, `status`.
  **Two deviations from the approved row:** (1) records for `--output` outside the run go to `<output>.records/`, because
  `tests/test_posthoc_layout.py:80` makes an external output leave the run untouched (and a run may be read-only);
  `status` lists in-run records only. (2) No per-attempt output folders: that would change every verb's documented
  default path, `--auto-evidence` and repro scripts; the record carries `output_preexisting` instead. A verb whose source
  has no `run_manifest.json` above it leaves no record. `run --discover`, `run --hostresponse`, `--auto-evidence` are not
  recorded (part of the run).
- [x] `EVID-02` `evidence --splice` (off by default): member reads of counted virus-best molecules realigned to the viral
  genome alone with `minimap2 -ax splice:sr` (check >= 2.29, no fallback; `ci.yml` installs minimap2 unpinned); junction rules
  (anchor, mismatch, clip, primary only, intron length) fixed in the spec; per junction molecules and reads, motif in
  transcript orientation, annotated only from exon rows of one transcript (CDS-only = `intron_matching_not_evaluable`);
  receipt `splice_manifest.json` linked from the evidence manifest. Wording: supports viral RNA processing, not origin,
  infection or reactivation (ciHHV-6 expresses U90/U100: Peddu 2019, doi:10.1128/JVI.01418-19).
  Done 2026-11-04 (`codex/evid-02-splice`): `src/viralscan/splice.py`, flag `--splice`, outputs in `<evidence out>/splice/`
  (`splice.bam`, `junctions.tsv`, `splice_summary.tsv`, `target_genome.fa`, `splice_manifest.json`), all listed in
  `evidence_manifest.json` `outputs`. Rules (named constants): anchor >= 8 bp each side of an N, intron 20 bp..100 kb,
  NM/aligned <= 0.08, soft clip <= 0.25 of the read, primary only. Target contigs = viral contigs the member reads hit in the
  competitive BAM. **Deviation:** `splice_manifest.json` has `evidence_manifest_sha256` null, because the evidence manifest
  is written after the check and lists the splice receipt's hash instead (a hash both ways is circular). Tests
  `tests/test_splice.py` (26). The full `run_evidence` path (kallisto replay) is not run in tests; no real data used.
- [x] `EVID-03` gene-relative strand: new `strand_qc.tsv` (aligned blocks against annotated features: sense, antisense,
  ambiguous overlap, outside annotation, with counts); expected orientation calibrated per library on unambiguous host exons;
  unknown chemistry `not_assessed`; `alignment_qc.tsv` unchanged.
  Done 2026-11-04 (`codex/evid-03-strand-qc`, `tests/test_strand_qc.py`): new `src/viralscan/strand_qc.py`, written by
  `evidence_run` after the molecule verdicts; one row per viral reference plus `ALL_VIRAL`. Unit = member reads of counted
  virus-best molecules (lineage join on `read_number`). Calibration = counted host-best molecules' best host record, blocks on
  exons of one gene; minimum 200 blocks and 80 % agreement (constants in the module docstring and `docs/output_reference.md`).
  Deviations: new optional `--host-gtf` (no host GTF reaches `evidence` today; absent = `not_assessed`, `host_gtf_missing`);
  `not_evaluable` when no counted virus-best read aligns to the virus; the table holds no manifest SHA-256 (the manifest is
  written after it and hashes `strand_qc.tsv` instead). Calibration reads are only extracted reads that out-score on host, so
  the set may be small; real-data calibration size is not checked here. The `--strand` default is NOT decided (user Q12:
  after EVID-03 data).
- [x] `EVID-04` `evidence --html`: igv.js 2.15.11 and licence in the wheel; reads, genome, BED genes and splice reads embedded;
  sampling rule and omitted genes stated on the page; no metric from the page sample; size cap. Test: render with networking
  off after moving the file.
  Done 2026-11-04 (`codex/evid-04-html`): `src/viralscan/igv_html.py`, template `templates/igv_browser.html`, vendored
  `vendor/igv/igv.min.js` + `LICENSE` (npm igv@2.15.11, sha256 pinned in `tests/test_igv_html.py`), flag `--html` on
  `evidence`, and on `evidence-plot` for an existing folder (`--viral-fasta`, `--annotation`; replaces the figures in that
  call, does not rewrite the manifest). Output `igv_browser.html`, listed in `evidence_manifest.json` `outputs`. Named
  constants: `MAX_READS` 4000, `MAX_SPLICED` 1500, `SEED` 20261103, `MAX_HTML_BYTES` 25 MB (halve the draw, never below
  `MIN_READS` 100, then refuse), `MAX_FEATURE_BP` 20 kb, `COPY_GAP` 10 kb. Decisions: reads are primary viral records of
  member reads (a member read whose primary is host is counted on the page, not drawn); igv coverage track off
  (`showCoverage: false`) because it would be a metric from the sample; `samtools view --no-PG` so the same inputs give the
  same bytes; competitor mode is refused up front. Own gene-model code (BED12), not shared with EVID-05 (#194). Tests
  `tests/test_igv_html.py` (17). Render check: static in CI (no http(s) outside the vendored script and licence text, after
  moving the file); by hand, Firefox headless with a dead proxy rendered reads, splice reads and genes from the moved file.
  Not run: the full `run_evidence` path (kallisto replay), real data.
- [x] `EVID-05` coverage-map gene track: one coverage track, +/- gene lanes, collision-free labels for the top covered genes,
  genes > 20 kb left out and counted. Done 2026-11-04 in `coverage_map_figure` (`evidence-plot --coverage-map`); pure layout in
  `coverage_gene_track.py`. Kept the deduplicated track (raw stays in the TSV); gene detail went into the JSON, no new table.
  `plot_coverage_maps` (pyGenomeTracks, run-time) is unchanged.
- [!] `EVID-06` (B, blocked: held-out set) evidence verdict in a post-hoc table: origin evidence apart from supporting
  features; each check applicable / not applicable / not evaluable; outcomes supported viral origin, likely host artefact,
  ambiguous, insufficient evidence; splice only adds support; builds on the existing Q137 `molecule_support.tsv` gates.
  Pre-registered on round 2026-11-02 as development data; held-out studies named before inspection.
- [!] `EVID-07` (B) competitive realignment with `splice:sr` against host plus virus (Biomni C4: `-ax sr` cannot give a
  host intron-spanning read to the host).
- [!] `EVID-08` (B) chemistry-specific TSO / poly-A trimming of R2 (F-028), fingerprinted, replayed by evidence; compared
  none / TSO / poly-A / both on identical inputs with per-call limits set before the runs.
- [ ] `EVID-09` (later) `followup.yaml` + `viralscan followup`, skipping steps that match a succeeded `EVID-01` record.

## WP5 — Build and validate the truth panel

### WP5A — Generator

- [~] `VAL-01` — implement a seeded generator spanning viral abundance, infected-
  cell fraction, host homology, sibling viruses, low complexity, PCR duplication,
  CB/UMI collisions, ambient/index hopping, and 10x v2/v3/Drop-seq geometry.
  - **2026-09-26:** `VAL-01` also unblocks `SENS-06` (WP4C). A generator that
    plants a target at a known abundance is exactly the positive control
    `SENS-04` consumes, so the two should be built together: it turns
    `informative_negative` from always-false into a measured quantity, and
    supplies the `E8`/`D17` probit input at the same time.
  - **2026-10-05:** design draft for review at
    `docs/plans/2026-10-05-val01-generator-design.md`. It covers proposed
    levels for all nine factors and the generation order (opaque IDs → split →
    covariates → partitioned barcode pools → seeds). It also lists seven
    protocol contradictions (D1–D7) as `DEF-00` inputs:
    - the R2.9 real-PBMC background against sample independence;
    - sibling "absent";
    - per-cell vs per-sample abundance;
    - the template-leakage rule;
    - scale: 50 M pairs/sample, with a per-read truth manifest of ~2.5 TB;
    - the location of holdout truth;
    - the REF-08 dependency.

    No code until the user decides on D1–D7.
  - **2026-10-05, D1 decided (user):** real PBMC is the primary background,
    so R2.9 stands. This brings in planted/unplanted twins, partitioning by
    donor library, and the exclusion of `pbmc_10x_healthy_v3` as a
    background. D1.1 is decided too: ≥ 10 donor libraries per chemistry
    (about 30), with a donor-level cluster bootstrap. DEF-00 amends
    `partitions.unit` and `uncertainty.resampling_unit` to match.
  - **2026-10-05, D3 and D5 decided (user):**
    - D3: abundance is total molecules per virus per sample, at levels 1, 3,
      10, 30, 100, 300 and 1000.
    - D5: keep 25 k reads per cell, with truth recorded per read for non-host
      reads and per molecule for host molecules. The compute risk is
      accepted; measure the real per-sample cost before sizing the grid.

  - **2026-10-05, D2/D4/D6/D7 decided (user); all seven are now closed.**
    - D2 adds `one_member_only`; DEF-00 adds the absent-sibling metric.
    - D4 scopes the leakage rule to host and challenge loci.
    - D6: secret holdout salt, opaque read names, shuffled order.
    - D7: REF-06 then REF-07 come first, and VAL-01 coding pauses until the
      homology levels are frozen.

    The decisions feed the DEF-00 amendment.
  - **2026-10-12 audit (`codex/val-software-audit`, code only, no outcome run):** all nine factor families are implemented at tiny
    scale (abundance, infected-cell fraction, host homology via `host_homology_manifest`, sibling regimes, low complexity, PCR
    duplication, CB/UMI collisions, ambient/index hopping, 10xv2/10xv3/Drop-seq geometry; `tests/test_generate_truth_panel.py`, 30
    tests). New `tests/test_val_generator_audit.py::test_abundance_grid_plants_every_target_at_every_level_in_every_chemistry`
    pins the protocol's identifiability requirement: levels 1/3/10/30/100/300/1000 x 6 targets x 3 chemistries, and with
    collisions and ambient/hopping off a sample at level N holds exactly N distinct planted `(cb, umi)` per virus. **Left:** the
    factor levels stay `pending` until G3 and `seeds.generation` is pending (both the user's); the production-scale streaming
    rewrite is sized after the pilot (D5); real cat42b genomes need the cluster (`VAL-08`). **Observation for the reviewer, not
    changed:** with the default contamination, at abundance 1 the single molecule per virus is relocated to ambient
    (`max(2, ceil(f * N))`), and hopped-in copies from high-abundance donors of the same chemistry and partition give a 10xv3
    abundance-1 sample 6 ambient + 49 hopped truth molecules against 0 cell-origin ones, so low-end LOD scoring must use the origin split.
- [~] `VAL-02` — emit paired FASTQs, `truth_manifest.tsv`, read/molecule truth
  tables, barcode/chemistry metadata, input hashes, and a run manifest.
  - **2026-10-12 audit (`codex/val-software-audit`, code only):** at tiny scale the generator emits everything the row names:
    paired FASTQs (gzip `mtime=0`), `truth_manifest.tsv` (one row per non-host read, one per host molecule), the host-only,
    host-homology and mixed manifests, per-sample `barcode_pool.tsv` with chemistry in every truth row, and `run_manifest.json`
    (generator/ViralScan version, seeds, protocol sha256, FASTQ/template/truth hashes, `inputs` hashes for real genomes, on-list or
    background). New tests in `tests/test_val_generator_audit.py` check that every recorded hash equals the bytes on disk, that the
    manifest lists every template and truth file and no stray directory exists, and that every sample has chemistry and
    barcode-pool metadata. **Left:** nothing software-only at tiny scale; the manifest of a production panel (holdout hashes, 50 M-pair
    samples) waits on G3 and the D5 pilot, so the row stays `[~]`.
- [~] `VAL-03` — add synthetic host-only and adversarial GRCh38-homology
  conditions plus reagent/empty-droplet controls when available.
  - **2026-10-12 audit (`codex/val-software-audit`, code only):** synthetic host-only (`synthetic_host_only`: cells plus empty droplets
    carrying ambient host molecules, no viral truth) and adversarial homology (`synthetic_host_homology`: challenge reads from
    homology clusters at identity 0.8-1, `host_homology_manifest`, partitioned whole by cluster) are generated and tested
    (`tests/test_generate_truth_panel.py::test_host_homology_and_mixed_manifests`,
    `::test_artefacts_challenge_and_host_only_samples_yield_no_viral_calls_beyond_homology`, and new
    `tests/test_val_generator_audit.py::test_host_only_dataset_has_empty_droplets_with_host_ambient_and_no_viral_truth`).
    **Left (data):** reagent / no-template controls need a selected public or wet control (protocol datasets are `pending`, user);
    homology levels use the REF-07 table at G3 (user). Not a software item.
- [~] `VAL-05` — add planted target and sibling-virus positives for EBV, HHV-6,
  HSV-1/2, KSHV, and a separately scored anellovirus panel.

  - **2026-10-12 audit (`codex/val-software-audit`):** planted positives for EBV, HHV-6A/B, HSV-1/2 and KSHV with the three protocol
    sibling pairs (co-infected, disjoint, one-member-only regimes) are generated and checked
    (`tests/test_generate_truth_panel.py::test_origins_and_factor_constructions`, `::test_sibling_one_member_only_plants_one_member_per_pair`,
    `::test_exact_planted_molecule_recovery_on_the_golden_tiny_panel`; the real-genome path `--viral-fasta`/`--gene-spans` is AUD-18,
    and `scripts/val08_golden.py prepare` now builds those two inputs from a reference FASTA + GTF). **Left:** (a) the genomes planted
    on the cluster are the cat42b ones (`VAL-08`); (b) the separately scored anellovirus panel needs a protocol dataset id and
    anellovirus gene models, a DEF-00 amendment that is the user's (the generator's dataset list is fixed by the protocol;
    `scripts/plant_anello_10x.py` remains the separate anello planter, ANDET). No code change; stays `[~]`.
### WP5B — Scorer and tiny gate

- [~] `VAL-06` — **core done 2026-10-10, pre-G3 at the user's request, code only, no outcome runs** (`scripts/v3_score.py`, `scripts/v3_partition.py`):
  PRF (M3/M4), AUPRC (D6), negative false-call rate (M2), sibling confusion (M5), host-virus allocation (M6), the shared
  largest-remainder split. **Left:** host-homology false positives, burden concordance, calibration, LOD scoring.
  Molecule/cell precision, recall, F1, AUPRC, sibling
  confusion, host-homology false positives, burden concordance, calibration, and
  limit-of-detection scoring.
  - **2026-10-12 audit (`codex/val-software-audit`, code only):** the `Left` list above is partly stale. Already on `main`: host-homology
    false positives (`negative_cell_false_call_rate`, D7), tier specificity/PPV with one twin-exclusion set (D18/D19), cross-tool
    relative difference (M9/D20), the negative-library three-number scoring and T1-T5 tiers (`M04-SCORE`), and the native count-layer
    adapter. New `scripts/v3_lod.py` (kept out of `v3_score.py`, which `M04-SCORE` owns) adds **LOD scoring**: probit fit of detection
    on log10 abundance, LOD95, the no-extrapolation rule (`not_reached` / `below_range`, never a number), `separation` and
    `non_positive_slope` reported rather than regularised, and the BCa unit-level (cluster) bootstrap with the protocol's 2000
    replicates / 95 % / minimum three units, an interval withheld with a reason when any replicate or jackknife fit is not estimable.
    `seed` is a required argument (`seeds.bootstrap` is frozen at G3). Tests `tests/test_v3_lod.py` (14: exactly-probit data, two-level
    hand-computable fit, status table, whole-unit resampling, reproducibility). Count conservation (M1) is checked per run by
    `scripts/val08_golden.py`. **Left:** (a) tier calibration error (M8) needs the nominal confidences and the
    `calibration.threshold_search` result (protocol `pending`, user); (b) D21 per-10k burden needs a frozen common host-plus-viral
    denominator from a real run; (c) M7 two-step loss needs two-step output on identical input (cluster); (d) wiring the LOD
    estimator to a run's per-sample detection calls waits on the tier cutoffs (G3). No acceptance threshold anywhere. Row stays `[~]`.
  - **2026-11-04 (lane P4):** the generator, scorer and their tests live in ViralScan-reproducibility since the repo split, so this
    package tree has no code for this row. Work done there: repro PR #37 (D21 burden concordance, the VAL-09 freeze mechanism,
    M8 recorded as removed by the protocol). Left (user/G3): `seeds.generation`, the factor levels and the holdout salt digest.
- [~] `VAL-09` — freeze generator/scorer version, seeds, manifests, and expected
  tiny outputs before cluster-scale execution.
  - **2026-10-12 audit (`codex/val-software-audit`):** a freeze is a user act, so this row stays `[~]`. What exists: the generator version
    string (`viralscan-truth-panel/1`) and the tiny-panel expected outputs are pinned by hash in
    `tests/test_generate_truth_panel_real.py::GOLDEN_DEFAULT` (default and noisy panels, truth manifests, templates, per-sample FASTQ
    digests), the run manifest records generator/ViralScan version, seeds, protocol sha256 and every output hash
    (`tests/test_val_generator_audit.py`), and `scripts/val08_golden.py` fixes the check list. **Blocked on the user:** `seeds.generation`
    and the factor levels are `pending` in the protocol until G3, so nothing can be frozen; the scorer has no version string
    (`v3_score.py` is `M04-SCORE`'s); the cluster golden receipt (`VAL-08`) supplies the real expected outputs. Do not add a freeze file
    before G3: its seed and hashes would be provisional.
  - **2026-11-04 (lane P4):** the generator, scorer and their tests live in ViralScan-reproducibility since the repo split, so this
    package tree has no code for this row. Work done there: repro PR #37 (D21 burden concordance, the VAL-09 freeze mechanism,
    M8 recorded as removed by the protocol). Left (user/G3): `seeds.generation`, the factor levels and the holdout salt digest.
## WP6 — Run public positives and comparators

### WP6A — Public v3 reruns

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

### WP6B — Harmonized workflow matrix

Open rows moved to the reproducibility tracker (see "Moved to the reproducibility tracker").

### WP6C — Dataset run plan (new 2026-10-05)

- [x] `DLIST-02` — host-capture split as `--host-capture`: **removed (user decision, 2026-11-02, `codex/dlist02-remove`): gate not met; recover from commit ca2ce7f.** DLIST-01 I2 never ran, the feature never ran end to end on real kallisto, and the TSO finding says a D-list cannot fix F-028. Removed: the option, its `run_safety.omit_when_unset` entry (default fingerprints unchanged), the `host_capture` rule and config key, `scripts/host_capture.py`, `evidence.replay_host_capture_bus`, `tests/test_host_capture.py`, the ship-scope entries and the doc rows. `evidence._replay_quant_bus` stays (`replay_exact_target_bus` uses it).
## WP7 — Score, audit, and freeze results

No open rows; done rows are in the PLAN archive (see Next action).

## WP8 — Regenerate documentation and claim evidence

### WP8A — User documentation

- [~] `DOC-01` — reconcile README, installation, quickstart, CLI, outputs, API,
  - 2026-10-04: the pip/full-tier text has landed (7d4bae0). Still open: Sphinx
    `-W` (needs a user-provided sphinx env) and the REF-11 data-fetch
    wording.
  - 2026-10-12 (`codex/docs-pass`): Sphinx `-W` PASSES (0 warnings, `-E -a` clean build) in the
    `viralscan_test_full` env (sphinx 9.0.4, myst-parser 5.1.0, nbsphinx 0.9.8, sphinx_rtd_theme
    3.1.0 are now installed there; no new env needed). `-W -b linkcheck` also passes after adding
    `linkcheck_ignore` in `docs/conf.py` for the changelog compare/tag URLs (404 until tags are
    pushed) and the ACP DOI (403 to bots), and fixing the codecov and snakemake redirects. Still open:
    the REF-11 data-fetch wording (user decision) and a CI job that runs the two sphinx commands
    (`.github/workflows/` is owned by another agent).
  FAQ, reference-panel, support, security, and migration docs with v3 contracts.
  - 2026-10-02 (`v3/docs`):
    - Added `docs/migration.md` (rebuild-only) to the toctree, and linked
      SUPPORT/SECURITY from the index.
    - Guard tests cover "2.5.0", faq, reference_panel and migration.
    - Removed the covid Alphatorquevirus counts from cli_reference, faq and
      output_reference, using the Q11 wording, and the "~4×" claim in
      `BENCHMARK_COMPARISON.md`.
    - Earlier, under DOC-02: the v2.5 container commands and the stale
      primary-call mode.
    - Still open:
      - Sphinx `-W`: nbsphinx isn't registered in the codex env and
        `sphinx_rtd_theme` is missing (installs not approved). A stripped
        build still has 37 pre-existing warnings: `csv` lexer, PLAN
        cross-refs in docs/plans, header jumps.
      - pip/full tier text (REL-01/02) and the data-fetch wording (REF-11).
  - 2026-11-02 (`PLAN-RECON-01`): Sphinx `-W` now runs in CI (`.github/workflows/docs.yml:33`). Only the REF-11 data-fetch wording (user) is left.
  - 2026-11-04 (`codex/lane-p2-docs`): `.github/workflows/docs-check.yml` runs `sphinx-build -W --keep-going -E -a -b html` and `-W -b linkcheck` on every docs PR (no deploy; Pages stays user-owned). Fixed the one warning that blocked `-W` on main: `docs/evidence_unit.md` was in no toctree (now `orphan`). **Left (user):** question for the REF-11 data-fetch wording: should the docs say the panel archive comes from Zenodo (`viralscan data fetch`) or from the bundled cache? PLAN records no decision, so the wording is unchanged.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): REF-11 data-fetch wording settled: docs describe the bundled cache until the DOI is live (see `REF-11`). Nothing else is left under this row except that switch.
- [~] `DOC-05` — execute clean-install quickstart commands and validate the
  resulting run using only documented steps.
  - 2026-10-12 (`codex/docs-pass`): executed in a fresh venv (`python -m venv`, no system
    site-packages; `pip install ".[full]"` from this checkout, `doctor --profile pip` exit 0, plus
    `pip install kb-python==0.30.2`; kallisto/bustools from the conda env on PATH) on the tiny fixture
    `tests/data/evidence_tiny`.
    - Quickstart Mode 2 (`--reference -fasta -gtf`) completed with `--cell-calling none`, and Mode 1
      completed reusing its `output/index/{index.idx,t2g.txt}`. All four documented key results exist
      (`viral_summary.tsv`, `per_cell_viral.tsv`, `report.html`, `adata_multimap.h5ad`), and
      `viralscan validate-run output/` returned `"ok": true`, `"issues": []`.
    - Doc gaps found and fixed in `docs/quickstart.md`: Mode 2 writes its index to `output/index/`
      (was undocumented); the documented command without `--cell-calling none` fails on a 2-barcode input
      (emptyDrops error, `CellCallingError`); added the `validate-run` step.
    - NOT executed (user-owned input): Mode 3 (`-acc`) and `build-ref` need an NCBI contact email and
      network downloads (Ensembl host); the Mode 3/`build-ref` commands remain parse-checked only
      (`tests/test_docs_sources.py`). Needs a user run with a real email to close.
  - 2026-11-04 (`codex/lane-p2-docs`): re-ran in a fresh `uv venv` (Python 3.11, local disk) with `pip install ".[full]" kb-python==0.30.2`. `doctor --profile pip` and `--profile full` exit 0; quickstart Mode 2 on `tests/data/evidence_tiny` ran, and `validate-run` returned `"ok": true`. Log: `docs/install_runs/doc05_clean_install_2026-11-04.log`. Doc gap fixed in `docs/quickstart.md`: toy reads with one repeated barcode stop at the chemistry check (`tchem: no_match`) and need `--tchem off`. **Left (user):** quickstart Step 1 `build-ref` and Mode 3 need an NCBI contact email and the Ensembl download. **Left (repro):** register the log as the installation-claim artifact (see `DOC-10`).
### WP8B — Vignettes and claims

- [x] `DOC-07` (closed 2026-11-30, DOCS-DRIFT-02 audit 2026-11-30: `notebooks-heavy.yml` passed on 2026-11-08, -15, -22 and -29 and uploads its logs and `SHA256SUMS`) — execute six lightweight notebooks in CI and the reference/full-
  - 2026-10-04: the "3 of 6 fail on column drift" note is stale. DOC-06 moved the
    notebooks to v3 columns, and all 6 CI notebooks pass cell-by-cell.
    Not run through a real kernel, because nbconvert is not installed.
    Remaining: the scheduled full-notebook workflow and its logs/hashes.
  - 2026-10-12 (`codex/docs-pass`): the 6 CI notebooks now pass through a REAL kernel with the exact CI
    command (`MPLBACKEND=Agg pytest --nbmake` on the six `ci.yml` paths, `viralscan_test_full` env with
    nbmake 1.5.5 + ipykernel, package on `PYTHONPATH`): 6 passed in 76.71 s, notebooks left unmodified.
    The two `[skip-ci]` notebooks (`quickstart_fastq_to_viral_load`, `building_a_reference`) were not run,
    as the row requires. The 2026-09-27 "3 of 6 fail" note below is superseded. Still open: the
    scheduled workflow that runs the two heavy notebooks and saves logs/hashes (`.github/workflows/` is
    owned by another agent; needs a workflow change plus a real reference/index).
  - 2026-11-04 (`codex/lane-p2-docs`): added `.github/workflows/notebooks-heavy.yml` (weekly + manual): builds `environment.yml`, runs the two `[skip-ci]` notebooks with nbmake, and uploads `nbmake.log`, `environment.txt` and `SHA256SUMS` (notebooks, `environment.yml`, logs) as the `heavy-notebook-logs` artifact. **Left (user):** the first scheduled run on GitHub (not triggered here); fix the notebooks if it fails.
  workflow notebooks in the locked scheduled workflow; save logs and hashes.
  - **2026-09-27:** 3 of the 6 CI notebooks fail today, and they fail
    identically at `af4d5b3`. The breakage is notebook/API drift, not WP1C.
    Found while checking WP1C with nbclient, because `nbmake` is not installed
    locally.
    - `cell_calling_denominators`: `KeyError: "['viral_umi', 'total_umi'] not in index"`.
    - `qc_and_read_evidence`: `KeyError: 'viral_molecules_total_est'`.
    - `specificity_true_negative`: `KeyError: 'total_umi'`.
    - **Passing in both trees:** `multimapping_correction`,
      `cell_type_enrichment` (identical `padj` tables) and
      `host_response_depth_control`.
    - Fix the notebooks' column names against the current output schema before
      closing this row.
- [~] `DOC-08` — add a balanced five-workflow pros/cons table generated from the
  harmonized benchmark rather than rhetorical claims.
  - 2026-10-12 (`codex/docs-pass`): software part done. `scripts/gen_workflow_comparison.py [--check]`
    renders `docs/workflow_comparison.md` (in the Sphinx toctree; `-W` clean) from
    `workflow_matrix.workflows` in `analysis/v3_validation/protocol.yaml`; `tests/test_workflow_comparison.py`
    checks freshness, five families covering every non-legacy workflow once, and strengths plus
    limitations in every row.
    - Reading taken (the plan does not define "five"): the protocol's workflows grouped by strategy into
      ViralScan combined, ViralScan exact-fragment two-step, STARsolo, traditional host subtraction, and
      dedicated tools (Venus/Viral-Track/VIRTUS); the 2.2.0 arms are a predecessor comparison and are
      footnoted.
    - The page prints NO performance number and no ranking: the matrix is unexecuted
      (`workflow_matrix.status: pending`, `analysis/dedicated_tool_comparison/README.md` "not yet run"), and
      the only measured data in the repo, the pre-freeze 2x2 in
      `analysis/reference_strategy_benchmark/outputs/harmonized_2x2_unique.tsv`, predates `CMP-00` and is not
      a `validated_v3` artifact. Still open: add measured per-workflow columns once the `CMP-00..05` results
      exist (G5).
  - 2026-11-04 (`codex/lane-p2-docs`): `scripts/gen_workflow_comparison.py` and `tests/test_workflow_comparison.py` are no longer in this repo (moved to ViralScan-reproducibility with `analysis/`); `docs/workflow_comparison.md` stays here as the rendered page. The generator edit for measured columns belongs in the repro. Blocked on `CMP-00..05` results; row stays `[~]`.
- [~] `DOC-09` — add a claim-registry schema, validator, stale-hash detection, and
  - 2026-10-04: the validator already existed. Added: `--coverage` over every
    public doc, and a report-only `--report-unmarked` heuristic for numeric
    or comparative lines without a claim marker. It finds about 30 lines
    across cli_reference, faq, output_reference and CHANGELOG; some are false
    positives such as parameters, and triaging them is a user decision.
    The manuscript is not yet in scope. Run
    `python scripts/validate_claim_registry.py --coverage --report-unmarked`.
  - 2026-11-04 (`codex/lane-p2-docs`): `validate_claim_registry.py`, `claims/registry.json` and the inventory are in ViralScan-reproducibility, so the failing gate and the manuscript scope are repro changes at the next re-pin. Nothing in this repo can make that gate fail. **Left (repro):** `--coverage` as a failing check; manuscript in scope.
  coverage check for README, docs, manuscript, tables, figures, and captions.
- [~] `DOC-10` — require each quantitative, comparative, validated, performance,
  specificity, and installation claim to resolve to a `validated_v3` artifact.
  - 2026-10-12 (`codex/docs-pass`): registered the two claims that an existing artifact backs, each
    with a marker in `docs/faq.md`, a pinned `software_invariant` row in `claims/registry.json` and
    inventory rows (commits 695f7be, d6d384b; registry row re-pinned in the third commit):
    `lod95-poisson-depth-floor` (ln 20 = 2.996 observed / 5.991 true at capture 0.5;
    `tests/test_detection_sensitivity_contract.py`, `tests/test_sensitivity.py`) and
    `capture-cliff-substitution-model` (0.25 / 0.063 / 0.013 at 10 / 15 / 20 % divergence, 90 bp, k=31;
    `tests/test_sensitivity.py`). `--coverage --report-unmarked` flagged 36 lines before, 32 after.
  - Still UNCOVERED (no existing artifact backs them; a user or later task must supply one, or the wording
    must go): `docs/cli_reference.md:210-223` host-filter `p_unique` table and "3.5x", `:479` "lost 96.5%
    of its reads"; `docs/faq.md:195-196` TTV panel k-mer share (1.36 % / 85.8 %), `:433` "~8 % of the human
    genome" (literature, needs a citation entry), `:149` prevalence wording; `CHANGELOG.md:162,213,336`
    "~3x faster / ~6x lower memory" performance claims (`analysis/multimap_profiling` is untriaged);
    `docs/output_reference.md:239,280,318,353,440,469,701,714` (not touched here, the capture numbers at
    `:353` are covered by the new claim but carry no marker; M03/AUD-13 own that file; `CHANGELOG.md:25,61,63`
    likewise repeat the covered numbers). False positives to allow-list (parameters, badge, not claims):
    `README.md:13`, `cli_reference.md:71,187,597,642,710`, `reference_panel.md:60`, `faq.md:327`.
  - 2026-11-02 (`codex/doc10-gate`, user decision: triage, then make the gate fail): the checker moved to
    ViralScan-reproducibility in 40d1703, so the gate itself is a repro change, made at the next re-pin. Docs
    pass done here: `--report-unmarked` flagged 53 lines before, 26 after. Registered markers added
    (`lod95-poisson-depth-floor`, `capture-cliff-substitution-model`) in CHANGELOG and `output_reference.md`;
    host-filter `p_unique` table, "3.5x", "lost 96.5%", "85-93%", TTV k-mer share, "~8 % of the human genome",
    the -22 % shift and the "~3x / ~6x" performance wording were softened (magnitudes not registered).
    The 26 left are parameters, thresholds, definitions and worked examples; the checker has no allow-list,
    so the repro must allow-list them by text anchor (list in the PR) before the gate can fail.
  - Not done: the repro gate is not failing yet; installation claims still have no registry artifact (the
    DOC-05 run log is not committed or inventoried).
  - 2026-11-04 (`codex/lane-p2-docs`): the DOC-05 run log is now committed at `docs/install_runs/doc05_clean_install_2026-11-04.log` (clean-install Mode 2 run, `validate-run` ok). **Left (repro):** add a `claims/registry.json` row and inventory entry that pin its SHA-256, and make the gate fail on unregistered installation claims.
  - 2026-11-02 (`codex/changelog-4pct`): a reviewer read the `CHANGELOG.md` "4.0% to 0.2%" line as 50 of 1,000 = 5 %.
    The line is correct, so it is unchanged and the repro allow-list anchor stands. The fixture
    (`test_complete_universe_legacy_and_fractional`, commit 3f4f99b, since moved to the repro) has 50 viral-positive
    cells, of which 2 reach 10 molecules (the other 48 have 9.6). Legacy denominator = 50 viral-positive called
    cells: 2/50 = 4.0 %. New denominator = 1,000 called cells: 2/1,000 = 0.2 %. The 50 is a denominator, not the numerator.
## WP9 — Regenerate and review the manuscript

No open rows; done rows are in the PLAN archive (see Next action).

## WP10 — Publish and test `3.0.0rc1`

- [~] `RC-01` — freeze `3.0.0rc1` version, changelog, migration notes, CFF, locks,
  reference manifest, checksums, SBOM, licence report, and release notes on one
  green protected-main SHA.
  - 2026-11-02 (`codex/rc1-freeze`, PR only, nothing tagged): version strings (`__init__`, Dockerfile, Singularity.def,
    conda recipe, CITATION.cff x2, `cli_reference.md`, `release_policy.md`) all read `3.0.0rc1`. CHANGELOG: the
    "Unreleased (after 3.0.0rc1)" and `[Unreleased]` sections are folded into one `3.0.0rc1` section, because the
    `v3.0.0rc1` tag (now on `4da4674`, 164 commits behind main) never produced a release. `docs/migration.md` already
    covers layout v3. `uv.lock` unchanged (version is dynamic; no bump needed). Checksums, SBOM and licence report are
    produced by `release.yml` on the tag run, not committed.
    **Open (maintainer):** (1) the last release run 40038144113 failed at "Audit the product image before
    publication" (anchore, severity cutoff high), before any push, so nothing is on GHCR/TestPyPI; triage the findings
    or set an exception. (2) The stale remote tag `v3.0.0rc1` must be deleted and re-created on the chosen green main
    SHA (`RC-03`); this PR does not touch tags. (3) CITATION.cff `date-released`, authors and contact (`REL-15`).
    (4) Reference archive manifest (`REF-11`).
  - 2026-11-26 (`codex/r35-reopen`, reconcile only): the two dated bullets above describe the rc1 freeze as it stood on 2026-11-02 and 2026-11-04. Since then `ROADMAP-01` put `3.0.0b1` ahead of rc1 and `RELEASE-B1-01` moved all version strings to `3.0.0b1`, so the strings no longer read `3.0.0rc1`. This row is still the rc1 freeze: it reruns the version bump to `3.0.0rc1` after the b1 tag, once G2, G5 and G6a pass. The remote tag `v3.0.0rc1` (4da4674) is stale and is deleted before `v3.0.0b1` (`RC-03`, owner).
  - 2026-11-04 (`codex/lane-p1-release`, triage of run 40038144113): the job log is readable through `gh api repos/<repo>/actions/jobs/120703135933/logs` (`gh run view --log-failed` prints nothing). It confirms the earlier reading: grype 0.118.0, 545 packages from EOL distro `ubuntu 20.04`, failed at `--fail-on high`, and the log names no CVE (the JSON was never uploaded). So the findings cannot be listed. PR #177 (merged 2026-11-03) moved the base off Ubuntu 20.04; `image-audit.yml` then failed on the 24.04 image until the 2026-11-03 pin bumps and `.grype.yaml`, and passes on 41610716443 and 41771584074 (2026-11-04). So the 20.04 failure is superseded, but the original findings are not individually accounted for; the gate passing on the new image is the evidence.
- [!] `RC-02` — maintainers configure/approve TestPyPI or PyPI trusted publishing,
  GHCR/GitHub release permissions, and public artifact hosting.
- [ ] `RC-03` — tag `v3.0.0rc1` only after exact-SHA gates (2026-11-26 reconcile: `v3.0.0b1` is the first tag and goes out before the science gates, user U1; this row is the second tag, `rc1`, after G2, G5 and G6a; the b1 tag run is the TestPyPI dry run); publish prerelease
  wheel/sdist, versioned OCI, SIF, locks, checksums, attestations, reference
  archive, and GitHub prerelease. Do not update `latest`.
- [!] `RC-04` — recruit at least three external laboratories covering supported
  chemistries; give each a tester packet for clean install, tiny workflow,
  `validate-run`, and one supported real workflow.
- [ ] `RC-05` — track every correctness, data-loss, installation, documentation,
  and reproducibility failure to closure; rerun all gates after fixes.
## WP11 — Publish stable `3.0.0` and submit

- [ ] `STB-01` — freeze final truth-panel/comparator/manuscript bundles (2026-11-26: the manuscript bundle is no longer a precondition of the tag, `R35-REOPEN-01`; freeze the truth-panel and comparator bundles before the tag) and prove
  the release candidate's fixes did not change scientific outputs unexpectedly.
- [!] `STB-02` — reserve the Zenodo software DOI and benchmark/archive DOI, keep
  them distinct from the reference-data DOI, and provide them for metadata.
- [ ] `STB-03` — update CFF/metadata, pass exact-SHA gates, tag `v3.0.0`, and
  publish wheel, sdist, versioned plus `latest` OCI, SIF, locks, reference archive,
  release notes, migration guide, checksums, SBOM, licences, and attestations.
- [ ] `STB-04` — (post-tag; does not block the `3.0.0` tag, user 2026-11-26, `R35-REOPEN-01`) after the real PyPI sdist exists, insert its SHA-256 into the
  Bioconda recipe, lint/build/test it, submit the PR, and verify the installed
  package on the tiny workflow.
- [ ] `STB-05` — (post-tag; follows `G6`, does not block the `3.0.0` tag, user 2026-11-26, `R35-REOPEN-01`) archive software and benchmark artifacts, verify every public
  DOI/link/download, update `CITATION.cff`, then submit the manuscript.
## WP12 — Observe and maintain

- [x] `OPS-01` — publish supported-version, patch-release, deprecation, and
  - 2026-10-04: drafted in `docs/release_policy.md` (0b89ad5), with contacts and
    targets as placeholders pending REL-15. Marked as a draft awaiting
    maintainer approval.
  - 2026-10-12 (`codex/docs-pass`): checked the draft against `SECURITY.md`, `SUPPORT.md`,
    `release.yml`, `environment.yml`, `pyproject.toml` and the reference-manifest schema; added a "What the
    repository pins today" table sourced from those files, and tagged every policy choice
    `DRAFT: maintainer decision` (non-GitHub contact routes, previous-minor support window, version-part
    mapping, patch triggers, deprecation window and the absence of a deprecation mechanism in code,
    triage/fix targets). Stays `[~]`: closing needs maintainer approval and `REL-15` contacts.
  - 2026-11-04 (`codex/lane-p2-docs`): published as far as an agent can. The page is in the Sphinx toctree (`docs/index.md`, Project) and `README.md` links it under "Support and policies". **Left (user):** approve or change every item tagged `DRAFT: maintainer decision`; supply `REL-15` contacts; the page keeps its draft banner until then.
  security-response policies with named contact routes.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **accepted as proposed.** DRAFT tags removed from `docs/release_policy.md` (support windows, version-part mapping, patch triggers, deprecation window). The private contact stays a placeholder until `REL-15`. The security triage and fix targets had no proposed value, so they read 'Not set'; the maintainer supplies them.
  - 2026-12-12 (`codex/ops-values-confirmed`, applying user confirmation 2026-12-03): security triage target set to 7 days and fix target set to 90 days in `docs/release_policy.md`. Stays `[~]` only for the `REL-15` private contact placeholder.
- [x] `OPS-02` — establish reference-update cadence and manifest compatibility
  - 2026-10-04: drafted in `docs/reference_maintenance.md` (0b89ad5): invariants,
    a placeholder cadence, and manifest schema_version reader rules.
    Needs maintainer sign-off.
  - 2026-10-12 (`codex/docs-pass`): verified the manifest-compatibility section against the code
    (`load_build_manifest` MAJOR check in `virus_identity.py`; reference-manifest schema accepts
    `schema_version` 3.0.0 and 3.0.1, now stated). The invariants stay as drafted. The review interval, the
    update triggers and what a new version ships with are tagged `DRAFT: maintainer decision`; nothing in the
    code enforces a cadence. Stays `[~]` pending maintainer sign-off.
  - 2026-11-04 (`codex/lane-p2-docs`): `docs/reference_maintenance.md` joined the Sphinx toctree (it was `orphan`) and `README.md` links it. **Left (user):** maintainer sign-off on the review interval, triggers and release contents.
  rules; never silently change a frozen reference under an existing version.
  - 2026-11-04 (`codex/grill-decisions-2026-11-04`, user decision 2026-11-04): **accepted as proposed.** DRAFT tags removed from `docs/reference_maintenance.md` (triggers, contents of a new version). No review interval was ever proposed, so it reads 'not set'; the maintainer supplies it.
  - 2026-12-12 (`codex/ops-values-confirmed`, applying user confirmation 2026-12-03): scheduled review interval set to 6 months in `docs/reference_maintenance.md`; maintainer placeholder comment removed. Closed.
- [ ] `OPS-03` — triage false positives, false negatives, data loss, and reference
  drift as scientific incidents with reproducible packets.
- [ ] `OPS-04` — monitor install/usage failures during the first 90 days and ship
  patch releases from the same gate process.
- [ ] `OPS-05` — schedule independent truth-panel refreshes without changing v3
  thresholds retrospectively.
## Gate dashboard

| Gate | State | Required proof |
|---|:---:|---|
| `G0` governance | `[~]` | prescribed PyPA-frontend archive build and member check; governance validators otherwise pass |
| `G1` software | `[x]` | full unit/property/safety/tiny-workflow suite. 2026-10-05: green in the full env `viralscan_test_full` (integration 73/73, no skips; unit 1,715; ruff clean) |
| `G2` distribution | `[~]` | clean installs, locks, Docker/Apptainer parity, supply-chain reports |
| `G3` preregistration | `[ ]` | reviewed, schema-valid, hashed protocol frozen with no recorded pre-freeze outcome on scored or protected pending-row datasets. 2026-10-13: Q83 choices accepted and pasted (`DEV-028`); next is SCI-05 round 13, then the user's signature and the freeze commit |
| `G4` references | `[~]` | byte-rebuild, GRCh38 D-list, calibrated holdout safeguard |
| `G5` science | `[ ]` | truth holdout, public positives, all comparators, uncertainty, frozen bundle |
| `G6a` docs | `[~]` | parser parity, executable docs, complete validated claim graph |
| `G6` manuscript | `[ ]` | artifact-generated manuscript plus independent audits. Does not block the `3.0.0` tag (user, 2026-11-26, `R35-REOPEN-01`; earlier text said it did) |
| `G7` release candidate | `[ ]` | public RC artifacts and three-laboratory closure |
| `G8` stable/publication | `[ ]` | stable artifacts, archives/DOIs, Bioconda, manuscript submission. Bioconda, archives and submission follow the tag and do not block it (user, 2026-11-26, `R35-REOPEN-01`) |

## External inputs and authority

These items cannot be invented or completed by an implementation agent:

| Input | Needed by | Owner action |
|---|---|---|
| Author/ethics/funding/conflict metadata | `REL-15`, `MS-04` | authors approve final factual text |
| Publishing credentials and protected environments | `RC-02` | repository owner configures services |
| Three external laboratories | `RC-04` | maintainers recruit and coordinate testers |
| Zenodo DOI reservations | `STB-02` | archive owner reserves distinct DOIs |
| Orthogonal anellovirus-positive sample | `REF-10` | collaborator supplies lawful validated data, or claim stays screening-only |
| Published viral annotation panel archive and registered DOI | `REF-11` | archive owner publishes the panel and registers `10.5281/zenodo.20112332`, or the pinned record identifier is corrected |

## Stop rules

- Never tag or publish from a dirty, unreviewed, or non-green SHA.
- Never migrate or reinterpret a pre-v3 H5AD value as a v3 molecule count.
- Never select shared barcodes using ViralScan-positive outcomes.
- Never turn ambiguity/QC flags into biological conclusions automatically.
- Never claim real-anellovirus sensitivity, general superiority, or formal
  infection from a nonzero molecule without the required validation evidence.

## Evidence log

No open rows; done rows are in the PLAN archive (see Next action).

## VR pilot — read cleanup and transcript reconstruction (2026-10-14)

No open rows; done rows are in the PLAN archive (see Next action).

## Reviewed roadmap implementation — 2026-10-20

No open rows; done rows are in the PLAN archive (see Next action).

## Kraken2 taxonomic discovery (DISC, new 2026-10-21)

No open rows; done rows are in the PLAN archive (see Next action).
