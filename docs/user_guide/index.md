# User guide

ViralScan separates primary viral quantification from reference construction,
post-hoc modeling, and read-level verification. Start with the
**Background & methodology** primers to inspect the statistical equations
underlying each output table, or select a workflow guide below.

## Background & methodology

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Multimapping & per-cell EM {octicon}`git-merge;1em;`
:link: background/multimapping_and_em
:link-type: doc

Molecule conservation across equivalence classes, host-conservative gating of
mixed host–virus classes, and per-cell expectation–maximization
(`host-conservative-em-cell-af`).
:::

:::{grid-item-card} Denominators, ambient RNA & LOD95 {octicon}`shield-check;1em;`
:link: background/denominators_and_ambient
:link-type: doc

Host-transcriptome cell calling via EmptyDrops, comparable denominators, the
calibration-free $\rho = 1$ ambient screen (`soup_screen`), and Poisson LOD95
depth floors.
:::

:::{grid-item-card} Principled super-expressors {octicon}`flame;1em;`
:link: background/super_expressors
:link-type: doc

Three-gate classification combining ambient-adjusted Poisson BH-FDR testing,
adaptive 1D Gaussian mixture BIC splitting, and multi-gene unique support,
paired with viral Gini concentration.
:::

:::{grid-item-card} Host response & read evidence {octicon}`telescope;1em;`
:link: background/host_response_and_evidence
:link-type: doc

Library-depth matching, VanderWeele–Ding common-outcome E-values with 95% Wald
CIs, competitive `minimap2` realignment, and canonical splice-junction checks.
:::
::::

## Single-cell RNA-seq quantification

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Run a complete host-aware scRNA-seq workflow | `viralscan run` | {doc}`/quickstart` | 10x Genomics 3′ and 5′, Drop-seq; chemistry and strandedness checks |
| Interpret viral molecules, denominators, and LOD95 | `report.html`, `results/viral_summary_core.tsv` | {doc}`/results` | Molecule units, ambient-RNA screen, and five candidate checks |
| Understand what ViralScan establishes and excludes | — | {doc}`/scope` | Evidentiary boundaries and non-diagnostic scope |

## References and specificity

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Fetch the 393-virus panel or build a combined host–virus index | `viralscan data fetch`, `viralscan build ref` | {doc}`/reference_panel` | Genome D-list masking with low-complexity and homology gates |
| Confirm chemistry, barcodes, and strandedness before running | `viralscan check chemistry`, `viralscan check whitelist` | {doc}`/quickstart` | Built-in chemistry detector, `tchem` cross-check, and strandedness pilot |

## Forensic verification and downstream analysis

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Verify candidate calls by competitive alignment, splicing, and BLAST | `viralscan evidence run`, `viralscan evidence plot` | {doc}`/read_level_evidence` | Competitive host-versus-virus `minimap2`, canonical `GT-AG` splice checks, and IGV inspection |
| Compare multimapping, score viral gene programs, model host response, or discover unindexed viruses | `viralscan rerun`, `viralscan discover` | {doc}`/optional_analyses` | Written strictly under `<sample>/posthoc/`; primary `results/` tables remain unchanged |
| Test single-cell viral coinfection and cell-type enrichment | `Run.coinfection()`, `Run.enrichment()` | {doc}`/api` | Two-sided and one-sided Fisher exact tests with BH-FDR and sibling EM-bleed safeguards |

## Experimental bulk RNA-seq and public benchmarks

| Task | Entry point | Guide | Notes |
|---|---|---|---|
| Quantify bulk paired-end, single-end, or samplesheet RNA-seq | `viralscan bulk` | {doc}`/benchmarks_and_showcase` | Experimental mode; fragment-level `est_counts`, RPM, LOD95, and `--evidence` |
| Review measured runtimes, memory use, and 16 full-depth public cohorts | `viralscan demo`, public benchmarks | {doc}`/benchmarks_and_showcase` | 1.81 B read pairs across 11 scRNA-seq and 5 bulk public libraries |

```{topic} Hands-on tutorials:

- {doc}`/tutorials/quick_start` — FASTQ-to-viral-load quantification and combined reference construction
- {doc}`/tutorials/scrna_methods` — multimapping resolution, cell calling, enrichment, specificity, read-level evidence, and host-response modeling
- {doc}`/tutorials/herpesviruses` — EBV, HHV-6B, KSHV, and HSV-1 public case studies
- {doc}`/tutorials/bulk_and_showcase` — bulk Influenza A and Drop-seq Ebolavirus case studies
```

```{toctree}
:hidden: true
:maxdepth: 2

background/index
/quickstart
/results
/reference_panel
/read_level_evidence
/optional_analyses
/benchmarks_and_showcase
/scope
```
