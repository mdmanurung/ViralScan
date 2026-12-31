# Optional & Post-Hoc Analyses

ViralScan separates primary quantification (`viralscan run`) from post-hoc and
optional analyses (`viralscan rerun`, `viralscan discover`, `viralscan evidence`).
Post-hoc commands never modify `results/`, `plots/`, or `run_complete.json`;
instead they write isolated outputs under `<sample>/posthoc/<verb>/` (or an
external `-o` path outside the run tree).

```{topic} Related tutorials:

- {doc}`/vignettes/multimapping_correction` — comparing allocation methods with `rerun multimap`
- {doc}`/vignettes/host_response_depth_control` — depth-matched host-response modelling with `rerun hostresponse`
- {doc}`/vignettes/herpes_kshv_gene_programs_veto` — viral gene programmes and load-aware `betabinomial` vetoes
- {doc}`/vignettes/herpes_hhv6b_rare_cells_and_star` — orthogonal `--star-confirm` corroboration on rare 5′ calls
```

## Post-hoc re-runs (`viralscan rerun`)

### Compare multimapping methods (`rerun multimap`)

Re-allocate multimapping molecules (`conservative-em`, `conservative`, `em`,
`equal`) on a finished run without re-running `kb count`:

```bash
viralscan rerun multimap \
  --run-dir output/ \
  --multimap-method equal \
  --cores 6
```

By default, `rerun multimap` writes a clean copy under
`output/posthoc/multimap_<method>/`. Comparing `conservative-em` (the default)
against `conservative` or `equal` isolates how much of a viral signal depends on
multimapping allocation.

### Score viral gene programmes (`--gene-programs` / `rerun programs`)

Classify per-cell viral marker expression into kinetic/lifestyle states
(`latent`, `reactivating`, `productive`, `mixed`, or `indeterminate`). Enable
during the primary run with `--gene-programs`, or run post-hoc:

```bash
viralscan rerun programs \
  --run-dir output/ \
  --program-mixed-veto betabinomial
```

Results are written flat under `output/<sample>/posthoc/programs/`
(`gene_program_summary.tsv` and `gene_program_cells.tsv`). The default
`--program-mixed-veto catalogue` now enables the load-aware `betabinomial` veto
for KSHV (HHV-8) automatically to avoid load-driven `mixed` inflation on lytic
libraries (`any` for viruses without a fitted veto). `panel_completeness`
(`complete` vs `partial`) records whether the packaged catalogue covers both
latent and productive markers for each virus.

### Host-response modelling (`rerun hostresponse`)

Test whether host gene-expression differences between virus-positive and
virus-negative called cells survive sequencing-depth matching and
cross-validation:

```bash
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_adata.h5ad \
  --cv auto
```

Uses L2 logistic regression and randomized-Lasso stability selection
(uncalibrated; treat as descriptive). Coarsened-exact sequencing-depth matching
(`--depth-match`) is enabled by default, eliminating library-size confounding
(pass `--no-depth-match` for an unmatched cohort). `--cv auto` uses
group-disjoint cross-validation when a donor/sample column is detected,
otherwise cell-level CV with a donor-leakage warning.

## Unbiased discovery (`viralscan discover`)

The discovery arms are experimental: their thresholds are not yet calibrated against held-out ground truth ([Scope and limits](scope.md#experimental-arms)).

### Kraken2 taxonomic screening (`discover run`, `collapse`, `states`)

Screen host-unmapped reads from a `--host-filter starsolo` run against a local
Kraken2 database (`hash.k2d`, `opts.k2d`, `taxo.k2d`), then collapse ranks or
summarize candidate states:

```bash
viralscan discover run \
  --run-dir output/ \
  --kraken2-db /path/to/k2_pluspf_16 \
  --cores 8
viralscan discover collapse --run-dir output/ --rank genus
viralscan discover states --run-dir output/
```

`discover collapse` and `discover states` automatically resolve
`--discovery-dir` from `--run-dir` (`<sample>/posthoc/discovery/`). A Kraken2
classification is an observation of k-mer similarity, not an infection call.

### 6-frame translated protein search (`build translated-index`, `discover translated`)

Search reads in six translated protein frames against viral proteins (and
optionally PalmDB RdRP sequences) with a nucleotide host masking D-list
(requires `kallisto >= 0.51.1`):

```bash
viralscan build translated-index \
  --proteins-dir viral_proteins/ \
  --host-mask Homo_sapiens.GRCh38.cdna.all.fa.gz \
  --cores 4

viralscan discover translated \
  --run-dir output/ \
  --index viralscan_translated_ref/ \
  --cores 4
```

`discover translated` checks that at least 90% of translated barcodes match the
primary run's barcode space (`barcode_check.json`) and writes exploratory
protein-level counts under `output/<sample>/posthoc/translated/`.

## Check post-hoc history

List all recorded post-hoc runs and verify run integrity:

```bash
viralscan check run --run-dir output/
viralscan status --run-dir output/
```
