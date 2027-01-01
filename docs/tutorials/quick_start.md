# Quick start

These introductory tutorials walk through the core ViralScan workflow, from raw
paired-end FASTQ reads and a combined host–virus reference to validated
per-cell viral counts and self-contained HTML reports.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Quickstart: FASTQ to per-cell viral load
:link: /vignettes/quickstart_fastq_to_viral_load
:link-type: doc

Verify barcode whitelists with `viralscan check whitelist`, quantify viral
transcripts with `viralscan run`, validate run integrity with
`viralscan check run`, and inspect `viral_summary_core.tsv` alongside per-cell
viral loads.

<span class="vs-badge">viralscan run</span>
<span class="vs-badge">Public data</span>
:::

:::{grid-item-card} Building a reference
:link: /vignettes/building_a_reference
:link-type: doc

Download the bundled 393-virus reference panel with `viralscan data fetch` or
build a custom combined host–virus index with `viralscan build ref`.

<span class="vs-badge">build ref</span>
<span class="vs-badge">data fetch</span>
:::
::::

```{toctree}
:maxdepth: 1
:hidden: true

Quickstart: FASTQ to per-cell viral load </vignettes/quickstart_fastq_to_viral_load>
Building a reference </vignettes/building_a_reference>
```
