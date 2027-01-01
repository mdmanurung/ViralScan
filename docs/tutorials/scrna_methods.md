# Core scRNA-seq methods

These six synthetic notebooks run automatically in continuous integration (CI)
and demonstrate each statistical and read-level safeguard in ViralScan
alongside an explicit negative or ambiguous control.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Multimapping correction
:link: /vignettes/multimapping_correction
:link-type: doc

Compare `conservative-em` (default), `conservative`, `em`, and `equal`
allocation on ambiguous host–virus and sibling-virus equivalence classes with
`rerun multimap`.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Multimapping</span>
:::

:::{grid-item-card} Cell calling & denominators
:link: /vignettes/cell_calling_denominators
:link-type: doc

Examine why called-cell and all-barcode infection denominators diverge, and
verify how `--cell-calling external` detects mismatched barcode lists.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Denominators</span>
:::

:::{grid-item-card} Cell-type enrichment
:link: /vignettes/cell_type_enrichment
:link-type: doc

Identify annotated cell types enriched for viral molecules using
`--cell-type-labels` and `Run.enrichment()` with Benjamini–Hochberg false
discovery rate (FDR) control.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Enrichment</span>
:::

:::{grid-item-card} Specificity: true negative
:link: /vignettes/specificity_true_negative
:link-type: doc

Confirm zero false-positive detections in an uninfected synthetic library and
inspect barcode-whitelist preflight checks (`check whitelist`).

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Specificity</span>
:::

:::{grid-item-card} QC & read-level evidence
:link: /vignettes/qc_and_read_evidence
:link-type: doc

Use `evidence run` (`--splice`, `--html`), sibling cross-mapping ratios, and
locus breadth to distinguish true viral transcripts from alignment artefacts.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Forensics</span>
:::

:::{grid-item-card} Host response with depth control
:link: /vignettes/host_response_depth_control
:link-type: doc

Run `rerun hostresponse` with coarsened-exact sequencing-depth matching
(default) and evaluate sequencing-depth confounding with
area-under-the-ROC-curve (AUC) diagnostics.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Host response</span>
:::
::::

```{toctree}
:maxdepth: 1
:hidden: true

Multimapping correction </vignettes/multimapping_correction>
Cell calling and denominators </vignettes/cell_calling_denominators>
Cell-type enrichment </vignettes/cell_type_enrichment>
Specificity: true negative </vignettes/specificity_true_negative>
QC and read evidence </vignettes/qc_and_read_evidence>
Host response with depth control </vignettes/host_response_depth_control>
```
