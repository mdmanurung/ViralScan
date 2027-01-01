# ViralScan examples

These runnable, task-oriented notebooks demonstrate ViralScan 1.0 workflows,
subcommands, Python APIs, and output tables. The six CI-executed notebooks run
on compact synthetic count matrices without quoting real-library measurements;
each pairs a positive scenario with an explicit negative or ambiguous control.

These notebooks illustrate pipeline mechanics rather than empirical performance
validation: none estimates sensitivity or specificity on real sequencing
libraries. The two quick-start notebooks and five public-cohort case studies
analyze public datasets and are excluded from automated CI runs (`[skip-ci]`).

| # | Example | Answers | Key command / API | Data | CI |
|---|---------|---------|-------------------|------|----|
| 1 | [Quickstart: from FASTQ to per-cell viral load](quickstart_fastq_to_viral_load.ipynb) | "How do I quantify viral load per cell from raw FASTQ reads?" | `viralscan run`, `check whitelist` | Public data (not run in CI) | `[skip-ci]` |
| 2 | [Building a reference: fetch a panel or build your own](building_a_reference.ipynb) | "How do I obtain or build a combined host–virus reference?" | `data fetch`, `build ref` | Public data (not run in CI) | `[skip-ci]` |
| 3 | [Multimapping correction](multimapping_correction.ipynb) | "Why does multimapping allocation recover more viral signal than unique-only counting?" | `--multimap-method conservative-em`, `rerun multimap`, `em_gene_abundances`; includes an ambiguous host–virus case | Synthetic | ✅ |
| 4 | [Cell-calling & denominators](cell_calling_denominators.ipynb) | "Could an observed infection rate be driven by the choice of cell denominator?" | `--cell-calling external`, `compute_stats`; includes a mismatched barcode-list failure case | Synthetic | ✅ |
| 5 | [Cell-type enrichment](cell_type_enrichment.ipynb) | "Which annotated cell types are enriched for viral molecules?" | `--cell-type-labels`, `cell_type_enrichment` | Synthetic | ✅ |
| 6 | [Specificity: true negative](specificity_true_negative.ipynb) | "Does ViralScan avoid false-positive calls when no virus is present?" | `check whitelist`, `whitelist_match_rate` | Synthetic (negative example) | ✅ |
| 7 | [QC & read evidence](qc_and_read_evidence.ipynb) | "Which read-level diagnostics confirm whether a viral call is credible?" | `evidence run` (`--splice`, `--html`), `check_sibling_crossmapping` (ambiguous EM cross-allocation case), breadth and ambiguity metrics | Synthetic | ✅ |
| 8 | [Host-response with depth control](host_response_depth_control.ipynb) | "Do candidate infected cells exhibit a host transcriptional response beyond sequencing-depth confounding?" | `rerun hostresponse`, sequencing-depth confounding diagnostics (synthetic null) | Synthetic | ✅ |
| 9 | [EBV latency, lytic programmes & sibling cross-mapping](herpes_ebv_latency_and_siblings.ipynb) | "How does `conservative-em` resolve EBV-1 versus EBV-2 cross-mapping and viral gene programmes?" | `run --gene-programs`, `rerun multimap`, `load_catalogue` | Public EBV (`SRR12682296`, `[skip-ci]`) | `[skip-ci]` |
| 10 | [HHV-6B rare cells, ciHHV-6 flags & STAR confirmation](herpes_hhv6b_rare_cells_and_star.ipynb) | "How do `--star-confirm` and `prepare_viral_gtf` corroborate rare 10x 5′ HHV-6B calls?" | `build star-index`, `run --star-confirm`, `prepare_viral_gtf` | Public HHV-6B (`SRR20710641`, `[skip-ci]`) | `[skip-ci]` |
| 11 | [KSHV gene programmes & beta-binomial mixed veto](herpes_kshv_gene_programs_veto.ipynb) | "How does the load-aware `betabinomial` veto (default for KSHV) prevent `mixed` inflation?" | `rerun programs` (`--program-mixed-veto catalogue` / `betabinomial`) | Public KSHV (`GSE190558`, `[skip-ci]`) | `[skip-ci]` |
| 12 | [HSV-1 Drop-seq denominators & `LAT` splicing](herpes_hsv1_denominators_and_lat.ipynb) | "Why do `pct_infected_called` and `pct_infected_barcodes` diverge in Drop-seq, and how is `LAT` splicing verified?" | `-x dropseq`, `compute_stats`, `evidence run --splice` | Public HSV-1 (`SRR8315713`, `[skip-ci]`) | `[skip-ci]` |
| 13 | [Bulk RNA-seq (Influenza A) & non-herpesvirus showcase (Ebolavirus)](bulk_rnaseq_and_nonherpes_showcase.ipynb) | "How does experimental `viralscan bulk` quantify segmented RNA viruses and verify calls with competitive `minimap2`?" | `viralscan bulk --evidence`, `compute_bulk_virus_tables`, `run -x dropseq` | Public Influenza A (`SRR25779462` / `SRR25779471`) & Ebolavirus (`SRR12698509`, `[skip-ci]`) | `[skip-ci]` |

## Suggested reading order

- **New users:** 1 → 2 → 4 → 5.
- **Evaluating the method:** 3 (multimapping allocation) and 4 (cell-calling
  denominators) illustrate ViralScan's core methodological safeguards; 6
  demonstrates specificity on an uninfected control.
- **Diagnostic and host-response analyses:** 7 (read-level verification) and 8
  (host-response modeling with sequencing-depth control).
- **Public-cohort case studies:** 9 (EBV sibling resolution and gene
  programmes), 10 (HHV-6B rare cells and STAR confirmation), 11 (KSHV
  beta-binomial mixed-state veto), 12 (HSV-1 Drop-seq denominators and `LAT`
  splicing), and 13 (bulk influenza A and Drop-seq Ebolavirus).

## Running them

```bash
# CI-runnable notebooks need only the Python stack (numpy, pandas, scipy,
# anndata, matplotlib) plus ViralScan on the path:
PYTHONPATH=src jupyter nbconvert --to notebook --execute \
    docs/vignettes/multimapping_correction.ipynb
```

The `[skip-ci]` notebooks also require `kb` (`kb-python`) and `snakemake`. The
quickstart notebook caches its public 1M-read subsample in `VS_FASTQ_CACHE`
(default `~/.cache/viralscan/vignettes/`) and prints download instructions only
when the cache is empty, ensuring that the FASTQ files are downloaded once
rather than on every run. Point `VS_FASTQ_CACHE` to a shared read-only
directory to reuse a single copy across users. Automated CI executes only the
six synthetic notebooks; the seven `[skip-ci]` notebooks do not download
external data during CI.

All notebooks are committed pre-executed
(`python scripts/prerender_vignettes.py`) with saved outputs and figures so
Sphinx (`nbsphinx_execute = "never"`) renders tables and plots directly without
re-executing notebooks during documentation builds. To browse notebooks by
workflow track, see {doc}`/tutorials/index`.
