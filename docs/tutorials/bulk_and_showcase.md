# Bulk RNA-seq & non-herpesvirus showcase

Demonstrates ViralScan beyond herpesviruses: experimental bulk RNA-seq
quantification on segmented Influenza A libraries with competitive `minimap2`
verification, alongside single-cell Drop-seq Ebolavirus profiling across all
seven viral genes.

::::{grid} 1 1 2 2
:gutter: 2

:::{grid-item-card} Bulk Influenza A & Drop-seq Ebolavirus showcase
:link: /vignettes/bulk_rnaseq_and_nonherpes_showcase
:link-type: doc

Quantify paired-end and single-end Influenza A (`SRR25779462` vs mock
`SRR25779471`) using `viralscan bulk --evidence`, and profile Ebolavirus
(`SRR12698509`) with `viralscan run -x dropseq`.

<span class="vs-badge">viralscan bulk</span>
<span class="vs-badge">Influenza A</span>
<span class="vs-badge">Ebolavirus</span>
:::

:::{grid-item-card} Full public benchmarks & provenance
:link: /benchmarks_and_showcase
:link-type: doc

Measured wall times, peak memory, and complete SRA/GEO/DOI provenance across
all 16 full-depth public libraries (1.81 B read pairs).

<span class="vs-badge">Benchmarks</span>
<span class="vs-badge">16 cohorts</span>
:::
::::

```{toctree}
:maxdepth: 1
:hidden: true

Bulk RNA-seq and non-herpesvirus showcase </vignettes/bulk_rnaseq_and_nonherpes_showcase>
```
