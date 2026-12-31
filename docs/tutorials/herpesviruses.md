# Herpesvirus case studies

Public-cohort case studies demonstrating ViralScan's herpesvirus-specific
safeguards: sibling resolution, rare-cell STAR confirmation, load-aware
gene-programme vetoes, and Drop-seq `LAT` splice verification.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} EBV latency, lytic programmes & siblings
:link: /vignettes/herpes_ebv_latency_and_siblings
:link-type: doc

See how `conservative-em` resolves EBV-1 vs EBV-2 cross-mapping and classifies
latent vs lytic programmes in lymphoblastoid cells (`SRR12682296`).

<span class="vs-badge">EBV</span>
<span class="vs-badge">Gene programmes</span>
:::

:::{grid-item-card} HHV-6B rare cells & STAR confirmation
:link: /vignettes/herpes_hhv6b_rare_cells_and_star
:link-type: doc

Detect rare HHV-6B super-expressors in 10x 5′ CAR-T cells (`SRR20710641`),
audit ciHHV-6 flags, and corroborate calls with `--star-confirm`.

<span class="vs-badge">HHV-6B</span>
<span class="vs-badge">10x 5′</span>
:::

:::{grid-item-card} KSHV gene programmes & beta-binomial veto
:link: /vignettes/herpes_kshv_gene_programs_veto
:link-type: doc

Compare `any` vs load-aware `betabinomial` mixed-state vetoes on lytic and
latent KSHV libraries (`GSE190558`) with `rerun programs`.

<span class="vs-badge">KSHV</span>
<span class="vs-badge">Mixed veto</span>
:::

:::{grid-item-card} HSV-1 Drop-seq denominators & LAT splicing
:link: /vignettes/herpes_hsv1_denominators_and_lat
:link-type: doc

Track why `pct_infected_called` and `pct_infected_barcodes` diverge in
Drop-seq (`SRR8315713`) and verify canonical `LAT` splicing via `evidence run`.

<span class="vs-badge">HSV-1</span>
<span class="vs-badge">Drop-seq</span>
:::
::::

```{toctree}
:maxdepth: 1
:hidden: true

EBV latency and sibling cross-mapping </vignettes/herpes_ebv_latency_and_siblings>
HHV-6B rare cells and STAR confirmation </vignettes/herpes_hhv6b_rare_cells_and_star>
KSHV gene programmes and mixed veto </vignettes/herpes_kshv_gene_programs_veto>
HSV-1 denominators and LAT splicing </vignettes/herpes_hsv1_denominators_and_lat>
```
