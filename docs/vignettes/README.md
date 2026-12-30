# ViralScan examples

Task-oriented, runnable examples of what ViralScan is for. Each maps to a real
subcommand or feature and uses ViralScan 1.0 APIs and output columns. The six
CI-executed notebooks run on small synthetic matrices and quote no real-library
numbers; each includes a negative or ambiguous example next to the positive one.

These notebooks illustrate mechanics. They are **not** real-data performance
validation: none of them measures sensitivity or specificity on a real library.
The two Tier A and five Tier D case-study notebooks use public data and are not executed in CI (`[skip-ci]`).

| # | Example | Answers | Key command / API | Data | CI |
|---|---------|---------|-------------------|------|----|
| 1 | [Quickstart: from FASTQ to per-cell viral load](quickstart_fastq_to_viral_load.ipynb) | "How do I quantify virus per cell?" | `viralscan run`, `check whitelist` | Public data (not run in CI) | `[skip-ci]` |
| 2 | [Building a reference: fetch a panel or build your own](building_a_reference.ipynb) | "Where does the reference come from?" | `data fetch`, `build ref` | Public data (not run in CI) | `[skip-ci]` |
| 3 | [Multimapping correction](multimapping_correction.ipynb) | "Why does it find more virus than unique counting?" | `--multimap-method conservative-em`, `rerun multimap`, `em_gene_abundances`; includes an ambiguous host-virus case | Synthetic | ✅ |
| 4 | [Cell-calling & denominators](cell_calling_denominators.ipynb) | "Is my infection rate a denominator artifact?" | `--cell-calling external`, `compute_stats`; wrong-list failure example | Synthetic | ✅ |
| 5 | [Cell-type enrichment](cell_type_enrichment.ipynb) | "Which cell types are infected?" | `--cell-type-labels`, `cell_type_enrichment` | Synthetic | ✅ |
| 6 | [Specificity: true negative](specificity_true_negative.ipynb) | "Will it cry wolf when the virus is absent?" | `check whitelist`, `whitelist_match_rate` | Synthetic (negative example) | ✅ |
| 7 | [QC & read evidence](qc_and_read_evidence.ipynb) | "Can I trust this call?" | `evidence run` (`--splice`, `--html`), `check_sibling_crossmapping` (ambiguous EM-bleed example), breadth/ambiguity | Synthetic | ✅ |
| 8 | [Host-response with depth control](host_response_depth_control.ipynb) | "Do infected cells have a host program (really)?" | `rerun hostresponse`, depth-confound diagnostics (synthetic null) | Synthetic | ✅ |
| 9 | [EBV latency, lytic programmes & sibling cross-mapping](herpes_ebv_latency_and_siblings.ipynb) | "How does `conservative-em` resolve EBV-1 vs EBV-2?" | `run --gene-programs`, `rerun multimap`, `load_catalogue` | Public EBV (`SRR12682296`, `[skip-ci]`) | `[skip-ci]` |
| 10 | [HHV-6B rare cells, ciHHV-6 flags & STAR confirmation](herpes_hhv6b_rare_cells_and_star.ipynb) | "How do `--star-confirm` and `prepare_viral_gtf` confirm rare 5′ calls?" | `build star-index`, `run --star-confirm`, `prepare_viral_gtf` | Public HHV-6B (`SRR20710641`, `[skip-ci]`) | `[skip-ci]` |
| 11 | [KSHV gene programmes & beta-binomial mixed veto](herpes_kshv_gene_programs_veto.ipynb) | "How does the load-aware `betabinomial` veto (default for KSHV) prevent `mixed` inflation?" | `rerun programs` (`--program-mixed-veto catalogue` / `betabinomial`) | Public KSHV (`GSE190558`, `[skip-ci]`) | `[skip-ci]` |
| 12 | [HSV-1 Drop-seq denominators & `LAT` splicing](herpes_hsv1_denominators_and_lat.ipynb) | "Why do `pct_infected_called` and `pct_infected_barcodes` diverge in Drop-seq?" | `-x dropseq`, `compute_stats`, `evidence run --splice` | Public HSV-1 (`SRR8315713`, `[skip-ci]`) | `[skip-ci]` |
| 13 | [Bulk RNA-seq (Influenza A) & non-herpesvirus showcase (Ebolavirus)](bulk_rnaseq_and_nonherpes_showcase.ipynb) | "How does `viralscan bulk` (experimental) quantify segmented RNA viruses and validate calls with competitive `minimap2`?" | `viralscan bulk --evidence`, `compute_bulk_virus_tables`, `run -x dropseq` | Public Influenza A (`SRR25779462` / `SRR25779471`) & Ebolavirus (`SRR12698509`, `[skip-ci]`) | `[skip-ci]` |

## Suggested reading order

- **New users:** 1 → 2 → 4 → 5.
- **Evaluating the method:** 3 (multimapping allocation) and 4 (denominators) are
  the scientific differentiators; 6 shows specificity.
- **Advanced / analysis:** 7 (trust a call) and 8 (host-response, and how to
  avoid the sequencing-depth trap).
- **Real-virus modality case studies (Tier D):** 9 (EBV siblings + programmes), 10 (HHV-6B + STAR), 11 (KSHV mixed veto), 12 (HSV-1 Drop-seq denominators + splicing), 13 (Bulk Influenza A + Drop-seq Ebolavirus showcase).

## Running them

```bash
# CI-runnable notebooks need only the Python stack (numpy, pandas, scipy,
# anndata, matplotlib) plus ViralScan on the path:
PYTHONPATH=src jupyter nbconvert --to notebook --execute \
    docs/vignettes/multimapping_correction.ipynb
```

The `[skip-ci]` notebooks additionally require `kb` (kb-python) and `snakemake`.
The quickstart notebook caches its public 1M-read subsample in
`VS_FASTQ_CACHE` (default `~/.cache/viralscan/vignettes/`) and only prints the
download commands when the cache is empty, so the FASTQ is fetched once rather
than on every run. Point `VS_FASTQ_CACHE` at a shared read-only directory to
reuse one copy across users. CI executes only the six synthetic notebooks; the
seven `[skip-ci]` notebooks never download data in CI.

These notebooks are committed pre-executed (`python scripts/prerender_vignettes.py`)
with saved outputs and figures so Sphinx (`nbsphinx_execute = "never"`) renders
all tables and plots directly without re-running notebooks on every Docs CI build.

```{toctree}
:hidden:
:maxdepth: 1

Quickstart: FASTQ to per-cell viral load <quickstart_fastq_to_viral_load>
Building a reference <building_a_reference>
Multimapping correction <multimapping_correction>
Cell calling and denominators <cell_calling_denominators>
Cell-type enrichment <cell_type_enrichment>
Specificity: true negative <specificity_true_negative>
QC and read evidence <qc_and_read_evidence>
Host response with depth control <host_response_depth_control>
EBV latency and sibling cross-mapping <herpes_ebv_latency_and_siblings>
HHV-6B rare cells and STAR confirmation <herpes_hhv6b_rare_cells_and_star>
KSHV gene programmes and mixed veto <herpes_kshv_gene_programs_veto>
HSV-1 denominators and LAT splicing <herpes_hsv1_denominators_and_lat>
Bulk RNA-seq and non-herpesvirus showcase <bulk_rnaseq_and_nonherpes_showcase>
```
