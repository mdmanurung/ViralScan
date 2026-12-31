# Tutorials

The fastest way to learn ViralScan is to walk through the worked notebooks
below. Every notebook is committed pre-executed with saved tables and 300 dpi
figures so you can inspect all outputs directly in the documentation.

:::{note}
The six **Core scRNA-seq methods** notebooks run on small synthetic matrices in
CI and illustrate pipeline mechanics next to negative or ambiguous controls.
The seven **Quick start**, **Herpesvirus**, and **Bulk** case-study notebooks
use real public datasets (`[skip-ci]`). For questions or bug reports, open an
issue on [GitHub](https://github.com/mdmanurung/ViralScan/issues).
:::

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Quick start {octicon}`rocket;1em;`
:link: quick_start
:link-type: doc

End-to-end quantification from FASTQ to per-cell viral load, plus fetching or
building combined host + virus references.

<span class="vs-badge">2 notebooks</span>
<span class="vs-badge">Public data</span>
:::

:::{grid-item-card} Core scRNA-seq methods {octicon}`beaker;1em;`
:link: scrna_methods
:link-type: doc

Multimapping allocation, cell-calling denominators, cell-type enrichment,
true-negative specificity, read-level QC evidence, and depth-controlled host
response.

<span class="vs-badge">6 notebooks</span>
<span class="vs-badge">CI-executed</span>
:::

:::{grid-item-card} Herpesvirus case studies {octicon}`pulse;1em;`
:link: herpesviruses
:link-type: doc

Real-cohort deep dives on EBV latency and sibling cross-mapping, HHV-6B rare
cells and STAR confirmation, KSHV beta-binomial mixed veto, and HSV-1 Drop-seq
`LAT` splicing.

<span class="vs-badge">4 notebooks</span>
<span class="vs-badge">Public cohorts</span>
:::

:::{grid-item-card} Bulk RNA-seq & non-herpesvirus {octicon}`graph;1em;`
:link: bulk_and_showcase
:link-type: doc

Experimental `viralscan bulk --evidence` on segmented Influenza A RNA-seq plus
Drop-seq Ebolavirus quantification across all 7 genes.

<span class="vs-badge">1 notebook</span>
<span class="vs-badge">Public cohorts</span>
:::
::::

Looking for the complete 13-notebook index table and local execution commands?
See {doc}`/vignettes/README`.

```{toctree}
:maxdepth: 2
:hidden: true

quick_start
scrna_methods
herpesviruses
bulk_and_showcase
All tutorials & local execution </vignettes/README>
```
