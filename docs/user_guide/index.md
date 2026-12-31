# User guide

ViralScan separates primary viral quantification from reference construction,
post-hoc modelling, and read-level forensic verification. Use the tables below
to jump straight from an analysis task to the matching guide, CLI command, and
interpretation rules.

## Single-cell RNA-seq quantification

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Run a complete host-aware scRNA-seq workflow | `viralscan run` | {doc}`/quickstart` | 10x 3′, 10x 5′, Drop-seq; chemistry & strand checks |
| Interpret molecules, denominators, and LOD95 | `report.html`, `results/viral_summary_core.tsv` | {doc}`/results` | Molecule units, ambient screen, 5 candidate checks |
| Understand what ViralScan answers and excludes | — | {doc}`/scope` | Evidentiary boundaries and non-diagnosis limits |

## References and specificity

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Fetch the 393-virus panel or build a combined host + virus index | `viralscan data fetch`, `viralscan build ref` | {doc}`/reference_panel` | Genome D-list masking, low-complexity & homology gates |
| Confirm chemistry, barcodes, and strandedness before running | `viralscan check chemistry`, `viralscan check whitelist` | {doc}`/quickstart` | Built-in detector, `tchem` second opinion, strand pilot |

## Forensic verification and downstream analysis

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Verify candidate calls at the read, alignment, splice, and BLAST level | `viralscan evidence run`, `viralscan evidence plot` | {doc}`/read_level_evidence` | Competitive host-vs-virus `minimap2`, `GT-AG` splice, IGV |
| Compare multimapping, score viral gene programmes, model host response, or discover unindexed viruses | `viralscan rerun`, `viralscan discover` | {doc}`/optional_analyses` | Isolated under `<sample>/posthoc/`; never mutates `results/` |
| Test single-cell viral coinfection and cell-type enrichment | `Run.coinfection()`, `Run.enrichment()` | {doc}`/api` | Two-sided/one-sided Fisher tests with BH FDR and bleed guards |

## Experimental bulk RNA-seq and public benchmarks

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Quantify bulk paired-end, single-end, or samplesheet RNA-seq | `viralscan bulk` | {doc}`/benchmarks_and_showcase` | Experimental arm; fragment-level `est_counts`, RPM, LOD95, `--evidence` |
| Review measured runtimes, RAM, and 16 full-depth public cohorts | `viralscan demo`, public benchmarks | {doc}`/benchmarks_and_showcase` | 1.81 B read pairs across 11 scRNA + 5 bulk public libraries |

```{topic} Hands-on tutorials:

- {doc}`/tutorials/quick_start` — FASTQ to per-cell viral load and reference building
- {doc}`/tutorials/scrna_methods` — multimapping, cell calling, enrichment, specificity, read evidence, and host response
- {doc}`/tutorials/herpesviruses` — EBV, HHV-6B, KSHV, and HSV-1 public case studies
- {doc}`/tutorials/bulk_and_showcase` — bulk Influenza A and Drop-seq Ebolavirus showcase
```

```{toctree}
:hidden: true
:maxdepth: 2

/quickstart
/results
/reference_panel
/read_level_evidence
/optional_analyses
/benchmarks_and_showcase
/scope
```
