# Bulk RNA-seq & non-herpesvirus showcase

This case study applies ViralScan beyond herpesviruses, combining experimental
bulk RNA-seq quantification of segmented influenza A libraries (with
competitive `minimap2` verification) and single-cell Drop-seq profiling of
Ebolavirus across all seven viral genes.

::::{grid} 1 1 2 2
:gutter: 2

:::{grid-item-card} Bulk Influenza A & Drop-seq Ebolavirus showcase
:link: /vignettes/bulk_rnaseq_and_nonherpes_showcase
:link-type: doc

Quantify paired-end and single-end influenza A libraries (`SRR25779462`
alongside mock-infected `SRR25779471`) with `viralscan bulk --evidence`, and
profile Ebolavirus (`SRR12698509`) with `viralscan run -x dropseq`.

<span class="vs-badge">viralscan bulk</span>
<span class="vs-badge">Influenza A</span>
<span class="vs-badge">Ebolavirus</span>
:::

:::{grid-item-card} Full public benchmarks & provenance
:link: /benchmarks_and_showcase
:link-type: doc

Review measured wall-clock runtimes, peak memory usage, and full SRA, GEO, and
DOI provenance across all 16 full-depth public libraries (1.81 B read pairs).

<span class="vs-badge">Benchmarks</span>
<span class="vs-badge">16 cohorts</span>
:::
::::

```{toctree}
:maxdepth: 1
:hidden: true

Bulk RNA-seq and non-herpesvirus showcase </vignettes/bulk_rnaseq_and_nonherpes_showcase>
```
