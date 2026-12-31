# Run outputs: files, columns, layers

Paths are relative to one sample directory unless stated. The run root holds
`run_manifest.json`, `run_complete.json`, `combined_summary.tsv` and a `README.txt`.

## Which file answers which question

| Question | File |
|---|---|
| Is virus X present? | `results/viral_summary.tsv` (12-column first look: `results/viral_summary_core.tsv`) |
| Which cells carry virus, and how much? | `results/per_cell_viral.tsv` |
| Which barcodes are called cells? | `results/called_cells.tsv` (header `barcode`) |
| Which genes of the index are viral, and whose? | `results/virus_identity.tsv`; when a run has none, `results/analysis_genes.txt` |
| Which viral gene IDs exist in the index? | `results/analysis_genes.txt` (one ID per line, sorted) |
| Which viral genes carried counts? | `results/found_genes.txt` (`gene_id;count` per line) |
| Is the negative believable? | `results/sensitivity.tsv` |
| Is the call robust to multimapping? | `results/multimap_evidence.tsv` |
| Species and genus roll-ups | `results/viral_summary_by_species.tsv`, `results/viral_summary_by_genus.tsv` |
| What did the run do? | `run_manifest.json` (root), `results/reference_provenance.json` |
| Checksums of every file | `results/artifact_inventory.json` |
| Human-readable digest | `summary.txt`, `report.html` |
| Super-expressor calling (per detected virus) | `plots/SuperExpressor_<virus>.{tsv,json,png}` (3-gate ambient/GMM/gene-breadth classifier + viral Gini) |

Legacy layouts: v1 and v2 runs keep `analysis_genes.txt` at `log/analysis.txt` and
`found_genes.txt` at `log/found_genes.txt`; v1 to v3 put `kb-python`, `read_filtered`,
`host_filtered` and `star_hostvirus` directly under the sample directory instead of under
`intermediate`. The package readers fall back automatically.

## Vocabulary

| Word | Meaning |
|---|---|
| molecule | One distinct (barcode, UMI) group after counting. A molecule shared by several genes is **split**, so molecule columns hold fractions. Columns named `*_molecules*` count these. There are no `*_umis` columns. |
| barcode | Any column of the kb matrix, cell or not. `n_barcodes`, `infected_barcodes`, `pct_infected_barcodes` use **all** barcodes. |
| called cell | A barcode in `results/called_cells.tsv`. `n_called_cells`, `infected_called_cells`, `pct_infected_called` use only these. |
| `_est` | Total includes allocated ambiguous molecule mass (a model estimate). |
| `infected_` | Summed allocated molecules reach `infected_min_molecules`; **not** confirmed infection. |
| blank | Measurement unavailable. Never read a blank as 0 or as "clean". |

## `viral_summary.tsv`

One row per candidate virus — every virus with signal in the all-barcode screen, whether or
not it passes the called-cell gate. Filter on `detected` for the detected set.

The 12 core columns (also `viral_summary_core.tsv`, same rows and values):
`virus_name`, `role`, `detected`, `viral_molecules_total_est`, `infected_called_cells`,
`n_called_cells`, `pct_infected_called`, `viral_molecules_per_10k_est`, `claim_scope`,
`host_homology_status`, `ambient_assessment`, `denominator_note`.

Other frequently needed columns of the full table:

| Column | Meaning |
|---|---|
| `viral_molecules_total_est` | Unique viral molecules plus allocated ambiguous mass, over all barcodes |
| `molecules_unique` | All-barcode molecules compatible only with genes of this virus |
| `molecules_compatible` | Molecules compatible with any gene of this virus, counted whole. `molecules_unique` ≤ `viral_molecules_total_est` ≤ `molecules_compatible` |
| `unique_fraction` | Ratio of `molecules_unique` to `molecules_compatible` |
| `infected_barcodes`, `n_barcodes`, `pct_infected_barcodes` | All-barcode denominator (empty droplets included) |
| `infected_called_cells`, `n_called_cells`, `pct_infected_called` | Called-cell denominator; the within-run primary |
| `infected_comparable`, `n_comparable_cells`, `pct_infected_comparable` | Barcodes clearing an absolute 200-host-UMI floor, intersected with the called set; the only cross-run comparable rate |
| `infected_subthreshold_cells`, `infected_subthreshold_called` | Cells with more than 0 but less than `infected_min_molecules`; counted, never dropped, and **not** listed in `per_cell_viral.tsv` |
| `background_molecules` | Molecule mass in barcodes that are not called cells |
| `detected` | Passed the gate: at least `detection_min_cells` infected called cells **and** at least `detection_threshold` molecules inside called cells |
| `detection_source` | `kallisto`, `kallisto+alignment`, or `alignment_only` |
| `accession_breadth`, `n_features_supported`, `n_index_genes` | Gene-level breadth diagnostics |
| `host_viral_ambig_fraction` | From the `counts_unique` and `counts_host_viral_ambiguous` layers; independent of the multimap method |
| `role`, `reference_risk_flags`, `eve_risk`, `artifact_risk`, `claim_scope`, `sibling_crossmap_note`, `aggregate_note` | Labels and cautions — **never filters** |
| `ambient_*`, `soup_*`, `viral_depth_spearman`, `ambient_assessment` | Descriptive ambient-RNA screen. `detected` ignores all of it |
| `alignment_*` | Filled only with `--anello-align`; otherwise empty, meaning "not measured" |
| `star_*` | Filled only with `--star-confirm` |

`pct_infected_barcodes` and `viral_molecules_per_10k_est` are blank in a two-step
(`--host-filter starsolo`) run, with the reason in `denominator_note`.

## `per_cell_viral.tsv`

One row per infected cell and virus, for every candidate virus, detected or not. A cell
appears only once its summed allocated molecules reach `infected_min_molecules`.

Columns: `barcode`, `virus_name`, `viral_molecules_total_est`, `molecules_total_est`,
`viral_fraction`, `is_called_cell`. Rows with `is_called_cell` false are barcodes outside the
called set.

## `virus_identity.tsv`

One row per gene of the index. Key columns: `gene_id`, `genome_accession`, `status`
(one of `catalogued`, `uncatalogued`, `host`, `legacy_prefix`), `viral` (the lowercase
strings `true` or `false`, not booleans),
`virus_key`, `virus_name`, `organism`, `taxid`, `species`, `genus`, `family`,
`species_taxid`, `species_ncbi`, `genus_ncbi`, `subfamily_ncbi`, `family_ncbi`, `segment`,
`strain`, `sibling_group`, `risk_class`, `role`. This is the authoritative host-versus-viral
gene partition and the gene-to-virus mapping.

## `sensitivity.tsv`

One row per virus **in the index**, written on every run, including undetected viruses.
Answers "is there nothing there, or did we not look hard enough?".

Columns: `virus_name`, `observed_molecules`, `detection_threshold`, `detected`, `capture`,
`capture_measured`, `capture_status`, `lod95_per_10k`, `lod95_molecules`,
`lod95_expected_observed_molecules`, `lod_interpretation`, `depth_only_sufficient`,
`depth_sufficient`, `sensitivity_eligible`, `informative_negative`, `negative_blockers`,
`expected_molecules_at_1_per_10k`, `p_detect_at_1_per_10k`, `p_zero_at_lod95`, `notes`,
`lod95_is_floor`, `capture_lo`, `capture_hi`.

`informative_negative` is the column that matters and it is false unless depth is adequate,
a positive control measured capture in scope, and the virus is undetected. `lod95_molecules`
is required *true* molecules; `lod95_expected_observed_molecules` is how many survive capture.
They coincide only at capture 1. Depth here is the sum of the count matrix, not raw reads.
`lod95_is_floor` is true when the gate needs more than one molecule in one cell or more than
one cell (the default needs 2 molecules): the LOD95 is then a pooled-library floor and
`informative_negative` is false (blocker `lod95-is-floor`). `capture_lo` / `capture_hi` are the
exact 95 % interval of `capture`.

## `cell_type_enrichment.tsv`

Written by a run only with `--cell-type-labels`. Columns `virus`, `cell_type`, `n_infected`,
`n_total`, `pct`, `OR` (one-sided Fisher), `pvalue`, `padj` (BH across all rows of the table).
`run.enrichment()` returns the same frame without needing the run to have written it.

## `count_audit.tsv`

One row per sample, also at `adata.uns["molecule_audit"]`: `input_molecules`,
`resolved_molecules`, `unique_molecules`, `ambiguous_molecules`, `unresolved_molecules`,
`ignored_read_multiplicity`, `allocated_ambiguous_mass`, plus barcode-correction and
off-list-drop fields. Use this for molecule-conservation questions.

## AnnData layers (`adata_multimap.h5ad`)

Rows are barcodes, columns are genes, values are bustools-resolved molecules (floats).
All 13 layers below are written unconditionally by the multimapping step (when
`--no-multimapping` is passed, `adata.h5ad` is written instead without these layers).

| Layer | Holds |
|---|---|
| `counts_unique` | Molecules resolving to exactly one gene (host and viral) |
| `counts_ambiguous_allocated` | Ambiguous molecules allocated by the selected method |
| `counts_unique_viral` | `counts_unique` restricted to viral genes; host columns are 0 |
| `counts_host_viral_ambiguous` | Host-virus ambiguous molecules split equally among their viral genes only |
| `counts_host_viral_selected` | Part of the selected allocation placed on viral genes from host-virus ambiguous molecules |
| `counts_host_viral_selected_{equal,host_conservative,unique_weighted}` | The same per alternative method |
| `counts_multimap_equal` | Ambiguous molecules split equally among compatible genes |
| `counts_multimap_host_conservative` | Mixed host-virus mass allocated only to compatible host genes |
| `counts_multimap_unique_weighted` | Split weighted by unique-gene evidence plus a pseudocount |
| `counts_multimap_sibling_weighted` | Equal split with changed within-group shares for sibling viral genes |
| `counts_viral_ambiguous_upper` | Upper bound: whole mass of any viral-compatible ambiguous molecule split among its viral genes |

`adata.X` equals `counts_unique` plus `counts_ambiguous_allocated` (the complete
selected-method matrix). The selected method name is in `adata.uns["multimap_method"]`.

Per-cell per-virus-group matrices: `obsm["viral_groups_unique"]`,
`obsm["viral_groups_compatible"]`, `obsm["viral_groups_host_shared"]`, with column names in
`uns["viral_groups"]`. These do not depend on the multimap method.

Alias layers from older versions (still read, no longer written): `counts_original` is
`counts_unique`, `counts_corrected` is `counts_ambiguous_allocated`, `counts_combined` is
`adata.X`, and `counts_host_viral_selected_sibling_weighted` is
`counts_host_viral_selected_equal`.

## `run_manifest.json`

At the run root. `options` holds the effective run options (`infected_min_molecules`,
`detection_threshold`, `detection_min_cells`, `multimap_method`, cell-calling settings, and
the rest). Also `run_fingerprint`, `layout_version`, `viralscan_version`,
`software_identity`, `input_paths`, `input_fingerprints`, per-sample `chemistry_sanity` and
`catalogue_drift`, and `defaults_status` (`provisional` until calibration gate G5 closes,
regardless of release version).
`run_complete.json` is the completion marker: `run_fingerprint`, `samples`, `completed_at`
and sha256s of key artifacts. A run without `run_complete.json` was interrupted or is still
running.

## Cell calling

EmptyDrops calls cells on the **host** transcriptome only, never on viral reads, so the
called set is identical for every analysis of a library. `results/cell_calling_input.json`
records the input matrix digest, seed and tool versions. With `--cell-calling none` every
barcode is called, `background_molecules` is 0, and the `*_called` columns equal the
all-barcode values.

## Bulk RNA-seq runs (`modality == "bulk"`)

Runs created with `viralscan bulk` write `run_manifest.json` (`modality: "bulk"`),
`run_complete.json`, and `combined_summary.tsv` at the root, and per sample write
`results/viral_summary.tsv` (`est_counts`, `tpm`, `rpm`, `n_genes_expressed`,
`lod95_rpm`, `evidence_*`), `results/viral_summary_core.tsv`, `results/viral_genes.tsv`,
`results/sensitivity.tsv` (`unit = fragments`), `results/virus_identity.tsv`, `summary.txt`,
and `report.html`. With `--evidence`, each detected virus also writes
`posthoc/evidence/<virus>/{viral_reads.bam,fragment_verdicts.tsv,coverage.tsv,alignment_qc.tsv,interpretation_flags.tsv}`.
