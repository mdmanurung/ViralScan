# Tutorials

The fastest way to learn ViralScan is through the worked notebooks below. Each
notebook is pre-executed and committed with saved tables and 300 dpi figures,
allowing direct inspection of all outputs in the documentation.

:::{note}
The six **Core scRNA-seq methods** notebooks run on compact synthetic count
matrices in continuous integration (CI) to illustrate pipeline mechanics
alongside explicit negative or ambiguous controls. The seven **Quick start**,
**Herpesvirus**, and **Bulk** notebooks analyze public sequencing datasets and
are excluded from automated CI runs (`[skip-ci]`). For questions or bug
reports, open an issue on
[GitHub](https://github.com/mdmanurung/ViralScan/issues).
:::

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Quick start {octicon}`rocket;1em;`
:link: quick_start
:link-type: doc

Quantify per-cell viral loads from raw paired-end FASTQ reads, and download or
assemble combined host–virus references.

<span class="vs-badge">2 notebooks</span>
<span class="vs-badge">Public data</span>
:::

:::{grid-item-card} Core scRNA-seq methods {octicon}`beaker;1em;`
:link: scrna_methods
:link-type: doc

Examine multimapping allocation, cell-calling denominators, cell-type
enrichment, true-negative specificity, read-level evidence, and
sequencing-depth-controlled host responses.

<span class="vs-badge">6 notebooks</span>
<span class="vs-badge">CI-executed</span>
:::

:::{grid-item-card} Herpesvirus case studies {octicon}`pulse;1em;`
:link: herpesviruses
:link-type: doc

Explore public cohorts covering EBV latency and sibling cross-mapping, rare
HHV-6B-positive cells with STAR confirmation, KSHV gene-programme
classification under the beta-binomial mixed-state veto, and HSV-1 `LAT`
splicing in Drop-seq.

<span class="vs-badge">4 notebooks</span>
<span class="vs-badge">Public cohorts</span>
:::

:::{grid-item-card} Bulk RNA-seq & non-herpesvirus {octicon}`graph;1em;`
:link: bulk_and_showcase
:link-type: doc

Apply experimental `viralscan bulk --evidence` to segmented influenza A RNA-seq
libraries and quantify all 7 Ebolavirus genes in Drop-seq data.

<span class="vs-badge">1 notebook</span>
<span class="vs-badge">Public cohorts</span>
:::
::::

For the complete 13-notebook index and local execution instructions, see
{doc}`/vignettes/README`.

```{toctree}
:maxdepth: 2
:hidden: true

quick_start
scrna_methods
herpesviruses
bulk_and_showcase
All tutorials & local execution </vignettes/README>
```
