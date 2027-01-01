# Optional & Post-Hoc Analyses

ViralScan separates primary quantification (`viralscan run`) from post-hoc and
optional analyses (`viralscan rerun`, `viralscan discover`,
`viralscan evidence`). Post-hoc commands never modify `results/`, `plots/`, or
`run_complete.json`; instead, they write isolated outputs under
`<sample>/posthoc/<verb>/` (or an explicit external `-o` path outside the run
directory).

```{topic} Related tutorials:

- {doc}`/vignettes/multimapping_correction` — comparing allocation methods with `rerun multimap`
- {doc}`/vignettes/host_response_depth_control` — depth-matched host-response modeling with `rerun hostresponse`
- {doc}`/vignettes/herpes_kshv_gene_programs_veto` — viral gene programs and load-aware `betabinomial` vetoes
- {doc}`/vignettes/herpes_hhv6b_rare_cells_and_star` — orthogonal `--star-confirm` corroboration on rare 5′ calls
```

## Post-hoc re-runs (`viralscan rerun`)

### Compare multimapping methods (`rerun multimap`)

Re-allocate multimapping molecules (`conservative-em`, `conservative`, `em`, or
`equal`) on a completed run without repeating `kb count`:

```bash
viralscan rerun multimap \
  --run-dir output/ \
  --multimap-method equal \
  --cores 6
```

By default, `rerun multimap` writes a self-contained copy under
`output/posthoc/multimap_<method>/`. Comparing `conservative-em` (the default)
against `conservative` or `equal` quantifies how sensitive a viral signal is to
multimapping allocation.

### Score viral gene programmes (`--gene-programs` / `rerun programs`)

Classify per-cell viral marker expression into kinetic and life-cycle states
(`latent`, `reactivating`, `productive`, `mixed`, or `indeterminate`). Enable
scoring during the primary run with `--gene-programs`, or run it post-hoc:

```bash
viralscan rerun programs \
  --run-dir output/ \
  --program-mixed-veto betabinomial
```

Outputs are written directly to `output/<sample>/posthoc/programs/`
(`gene_program_summary.tsv` and `gene_program_cells.tsv`). Under the default
`--program-mixed-veto catalogue` setting, ViralScan automatically applies the
load-aware `betabinomial` veto for KSHV (HHV-8) to reduce viral-load-driven
inflation of `mixed` calls in lytic libraries, while using `any` for viruses
without a fitted veto. `panel_completeness` (`complete` versus `partial`)
indicates whether the packaged catalog covers both latent and productive
markers for a given virus.

### Host-response modelling (`rerun hostresponse`)

Evaluate whether host gene-expression differences between virus-positive and
virus-negative called cells persist after sequencing-depth matching and
cross-validation:

```bash
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_adata.h5ad \
  --cv auto
```

This workflow uses L2-penalized logistic regression and randomized-Lasso
stability selection (uncalibrated; interpret as descriptive). Coarsened-exact
sequencing-depth matching (`--depth-match`, enabled by default) mitigates
library-size confounding; pass `--no-depth-match` to analyze an unmatched
cohort. With `--cv auto`, ViralScan applies group-disjoint cross-validation
whenever a donor or sample column is present and otherwise falls back to
cell-level cross-validation with a donor-leakage warning.

## Unbiased discovery (`viralscan discover`)

Both discovery arms are experimental, and their thresholds are not yet
calibrated against held-out ground truth
([Scope and limits](scope.md#experimental-arms)).

### Kraken2 taxonomic screening (`discover run`, `collapse`, `states`)

Screen host-unmapped reads from a `--host-filter starsolo` run against a local
Kraken2 database (`hash.k2d`, `opts.k2d`, `taxo.k2d`), then collapse taxonomic
ranks or summarize candidate states:

```bash
viralscan discover run \
  --run-dir output/ \
  --kraken2-db /path/to/k2_pluspf_16 \
  --cores 8
viralscan discover collapse --run-dir output/ --rank genus
viralscan discover states --run-dir output/
```

`discover collapse` and `discover states` resolve `--discovery-dir`
automatically from `--run-dir` (`<sample>/posthoc/discovery/`). A Kraken2
taxonomic assignment reports k-mer similarity rather than confirmed infection.

### 6-frame translated protein search (`build translated-index`, `discover translated`)

Translate sequencing reads in all six reading frames and search against viral
protein sequences (and optionally PalmDB RdRP sequences) with a nucleotide
host-masking D-list (requires `kallisto >= 0.51.1`):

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

`discover translated` verifies that at least 90% of translated barcodes match
the primary run's barcode set (`barcode_check.json`) and writes exploratory
protein-level counts under `output/<sample>/posthoc/translated/`.

## Check post-hoc history

Inspect recorded post-hoc runs and verify parent run integrity:

```bash
viralscan check run --run-dir output/
viralscan status --run-dir output/
```
