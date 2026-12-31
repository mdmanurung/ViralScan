# Core scRNA-seq methods

Six CI-executed synthetic notebooks illustrating each statistical and forensic
safeguard in ViralScan alongside an explicit negative or ambiguous control.

::::{grid} 1 2 2 2
:gutter: 2

:::{grid-item-card} Multimapping correction
:link: /vignettes/multimapping_correction
:link-type: doc

Compare `conservative-em` (default), `conservative`, `em`, and `equal` on
ambiguous host–virus and sibling equivalence classes via `rerun multimap`.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Multimapping</span>
:::

:::{grid-item-card} Cell calling & denominators
:link: /vignettes/cell_calling_denominators
:link-type: doc

Understand why called-cell vs all-barcode denominators diverge and how
`--cell-calling external` guards against mismatched barcode lists.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Denominators</span>
:::

:::{grid-item-card} Cell-type enrichment
:link: /vignettes/cell_type_enrichment
:link-type: doc

Test which annotated cell types are enriched for viral molecules using
`--cell-type-labels` and `Run.enrichment()` with BH FDR control.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Enrichment</span>
:::

:::{grid-item-card} Specificity: true negative
:link: /vignettes/specificity_true_negative
:link-type: doc

Verify zero false positives on an uninfected library and check barcode
whitelist preflight gates (`check whitelist`).

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Specificity</span>
:::

:::{grid-item-card} QC & read-level evidence
:link: /vignettes/qc_and_read_evidence
:link-type: doc

Inspect `evidence run` (`--splice`, `--html`), sibling cross-mapping ratios,
and locus breadth to separate true viral transcripts from artefacts.

<span class="vs-badge">CI-executed</span>
<span class="vs-badge">Forensics</span>
:::

:::{grid-item-card} Host response with depth control
:link: /vignettes/host_response_depth_control
:link-type: doc

Run `rerun hostresponse` with coarsened-exact sequencing-depth matching
(default) and inspect depth-confound AUC diagnostics.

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
