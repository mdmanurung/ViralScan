# Output Reference

For a guided walkthrough of the primary results and how to evaluate candidate
calls, see [Results](results.md). This page defines the directory layout,
tab-separated table schemas, and AnnData count layers written by ViralScan.

To see which outputs to inspect first after a run completes, read
[What to open first](quickstart.md#what-to-open-first): start with
`report.html`, then review `results/viral_summary_core.tsv` and
`results/sensitivity.tsv`.

## Where do I find ...

| Question | File |
|---|---|
| Is virus X present? | `<sample>/results/viral_summary.tsv` (and `report.html`) |
| Which viral genes were detected, and at what counts? | `<sample>/results/found_genes.txt` |
| Which genes in the index are viral? | `<sample>/results/analysis_genes.txt` |
| Which cells carry viral molecules, and at what abundance? | `<sample>/results/per_cell_viral.tsv` |
| Which barcodes were retained as called cells? | `<sample>/results/called_cells.tsv` |
| Where is the per-cell count matrix (AnnData)? | `<sample>/intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad` |
| How sensitive is a call to multimapping allocation? | `<sample>/results/multimap_evidence.tsv` |
| Which files belong to the run, with SHA-256 checksums? | `<sample>/results/artifact_inventory.json` |
| What does each directory contain? | `<sample>/README.txt` (run root: `README.txt` lists all samples) |

ViralScan creates one sample directory under the path supplied to
`--output / -o`, deriving the sample name from the prefix of the R1 FASTQ
filename before the first underscore (for example, `sample_R1.fastq.gz` writes
to `output/sample/`).

### Run provenance and library diagnostics

Every run records `software_identity` in both the root `run_manifest.json` and
`results/reference_provenance.json`, capturing the executing package's content
digest alongside the Git commit hash and dirty-worktree status when executed
from a repository checkout. This descriptive field is excluded from the resume
fingerprint.

Post-quantification library checks are written to
`results/chemistry_sanity.json` and to each sample's `chemistry_sanity` block in
`run_manifest.json`, including failed or unavailable checks; all entries are
advisory diagnostics. Low pseudoalignment rates are evaluated only against
indices that include host genes, so two-step (`--host-filter`) runs and
virus-only indices (with no host genes in `virus_identity.tsv`) are exempt. In
those runs, an explicit `--strand forward` setting still emits an advisory
`strand` warning (never an error), because forward-strand quantification on a
5′ library silently discards most reads (observed on real 5′ libraries; exact
loss magnitude unquantified).

When the reference index includes a build manifest, the sample's
`catalogue_drift` block in `run_manifest.json` records whether the packaged
virus catalogue matches the version used to build the index (`status` is
`match`, `drift`, `not_pinned`, or `unavailable`, alongside both SHA-256
digests). Catalogue drift emits a warning, and display names continue to come
from the packaged catalogue.

### Cell-calling semantics

EmptyDrops calls cells strictly on host transcript counts, never on viral reads,
ensuring that the called-cell set depends solely on host expression. Two-step
EmptyDrops runs on the complete STARsolo `GeneFull/raw` host matrix. Combined
mode drops all viral columns from the `kb` count matrix (`count_layer`
`kb.host_genes`), so the `total` column in
`intermediate/kb-python/counts_unfiltered/emptydrops_cells.tsv` reports host
UMIs only. If a combined-mode run cannot determine the viral gene partition—or
encounters a count-matrix column absent from `virus_identity.tsv`—it halts with
an error rather than running EmptyDrops across viral features.

Both modes write `results/cell_calling_input.json`, recording digests of the
input matrix and called-cell list, the requested seed and the `effective_seed`
passed to R (seeds exceeding 2147483647 are reduced modulo 2147483647; smaller
seeds are used unchanged), R and DropletUtils versions, and the code revision
(`code_sha`, null outside a Git checkout, plus `build_sha256`). Combined mode
additionally records `partition_source` and `partition_sha256`. Any rerun
deletes prior `emptydrops_cells.tsv` and receipt files before starting, so a
failed run leaves neither artifact behind; modes that do not generate a receipt
(`--cell-calling none`, `knee`, or `external` in combined mode) likewise remove
any stale receipt.

Because combined-mode host counts depend on the reference D-list, substituting
a different panel or D-list can shift EmptyDrops cell calls (observed on HPV16
organotypic raft libraries; magnitude of the shift unquantified). By contrast,
two-step STARsolo host `GeneFull` counts and explicit external cell lists are
independent of the viral reference. In combined-index runs, the `knee`,
`inflection`, and `total` columns of `emptydrops_cells.tsv`—as well as derived
summaries such as `median_umi_called`—reflect host UMIs rather than combined
host-plus-viral counts; legacy `called_cells.tsv` or `emptydrops_cells.tsv`
files generated before host-only cell calling was enforced retain combined
host-plus-viral semantics and must not be reused as cell-calling references.

An explicit external cell list defines the full called-cell denominator,
including cells carrying zero viral molecules. Cross-strategy comparable metrics
evaluate host counts at the fixed host-depth floor and remain unavailable when
the host matrix or gene partition cannot be determined.

### Host-response evaluation manifests

Grouped host-response analyses write `hostresponse_manifest.json` alongside
their result tables, capturing input and output digests, software identity,
raw-depth source, cross-validation fold assignments, training features, random
seeds, cell-type strata, and permutation settings. Its `called_cells` block
records the host barcode count, the called-cell count, and the number of host
barcodes excluded as uncalled; only barcodes in `results/called_cells.tsv` enter
the models.

Failed strata and permutation replicates remain visible in the manifest and
output tables; these software diagnostics do not establish biological validity.
Cell-split panel metrics retain their documented descriptive interpretation,
whereas group-split panel selection restricts feature selection to training
folds. The default `--cv auto` resolves to `group` or `cell` before model
fitting: `cv_mode` records the executed mode, `cv_mode_requested` records the
requested setting, and `cv_auto_fallback` gives the reason whenever an
auto-selected group column could not be used (otherwise null).

---

## Directory layout

```
output/
├── README.txt                                    # lists the samples, points at each report.html
├── run_manifest.json
├── run_complete.json
├── combined_summary.tsv
├── posthoc/                                      # only rerun multimap: <run>/posthoc/multimap_<method>/
└── sample/
    ├── report.html                               # first stop
    ├── summary.txt                               # first stop
    ├── README.txt                                # what is where; generated from outputs.SAMPLE_LAYOUT
    ├── config.yaml
    ├── results/                                  # user-facing tables
    │   ├── artifact_inventory.json               # path, size, sha256 of every file below (see below)
    │   ├── analysis_genes.txt                    # viral gene IDs of the index (v1/v2: log/analysis.txt)
    │   ├── found_genes.txt                       # detected genes with counts (v1/v2: log/found_genes.txt)
    │   ├── count_audit.tsv
    │   ├── virus_identity.tsv
    │   ├── scautoqc_gene_annotations.tsv         # only with --scautoqc
    │   ├── viral_summary.tsv
    │   ├── viral_summary_core.tsv                # 12 core columns of viral_summary.tsv
    │   ├── viral_summary_by_species.tsv
    │   ├── viral_summary_by_genus.tsv
    │   ├── sensitivity.tsv
    │   ├── positive_control.json
    │   ├── gene_program_summary.tsv
    │   ├── gene_program_cells.tsv
    │   ├── per_cell_viral.tsv
    │   ├── called_cells.tsv
    │   ├── host_called_cells.tsv                 # host cells of an EmptyDrops / external call
    │   ├── multimap_evidence.tsv
    │   ├── molecule_assignments.tsv.gz
    │   ├── anello_alignment_by_accession.tsv
    │   ├── anello_alignment_by_virus.tsv
    │   ├── star_support_by_virus.tsv             # only with --star-confirm
    │   ├── cell_type_enrichment.tsv
    │   ├── reference_provenance.json
    │   ├── superexpressor/                       # SuperExpressor_<virus>.{tsv,json} (v1/v2: plots/)
    │   ├── hostresponse/                         # only with --host-h5ad (v1/v2: <sample>/hostresponse/)
    │   └── evidence/<genus>/                     # only with --auto-evidence
    ├── plots/                                    # images and interactive HTML only
    │   ├── <virus>_histogram.png
    │   ├── SuperExpressor_<virus>.png
    │   ├── umap_binary.html
    │   └── umap_continuous.html
    ├── posthoc/                                  # post-hoc verbs: posthoc/<verb>/
    │   └── programs/                             # flat gene_program_summary.tsv & gene_program_cells.tsv
    ├── log/                                      # logs and .done sentinels only
    │   ├── kb.done, kb_count.log
    │   ├── host_filter.done, read_filter.done    # only with --host-filter / --read-filter
    │   ├── multimap.done, detection.done, umap.done
    │   ├── scautoqc.done                         # only with --scautoqc
    │   ├── anello_align.done                     # only with --anello-align
    │   ├── star_confirm.done                     # only with --star-confirm
    │   ├── gene_programs.done                    # only with --gene-programs
    │   ├── auto_evidence.done                    # only with --auto-evidence
    │   └── hostresponse.done                     # only with --host-h5ad
    └── intermediate/                             # machine-only work dirs, skipped by inventory (except *.h5ad)
        ├── kb-python/                            # kb count work dir
        │   ├── counts_unfiltered/
        │   │   ├── adata.h5ad
        │   │   └── adata_multimap.h5ad           # the matrix to load
        │   ├── output.bus, output.resolved.sorted.bus(.txt), run_info.json
        │   └── ...
        ├── read_filtered/                        # FASTQs after the read filter (--read-filter)
        ├── host_filtered/                        # STARsolo host-filter work dir (--host-filter starsolo)
        └── star_hostvirus/                       # STAR host+virus BAM (--star-confirm)
```


Each subdirectory inside a sample folder has a single role: `results/` holds
user-facing tables, `plots/` holds static figures and interactive HTML plots,
`log/` holds workflow logs and `.done` sentinels, `posthoc/<verb>/` holds
isolated post-hoc analyses, and `intermediate/` groups machine-oriented working
directories (`kb-python/`, `read_filtered/`, `host_filtered/`,
`star_hostvirus/`). Both the sample `README.txt` and the directory tree above
distinguish intermediate artifacts from final results.

`layout_version` in `run_manifest.json` (excluded from `run_fingerprint`)
increments whenever a published output path moves; the current layout is
**version 4**. Layouts 1, 2, and 3 remain valid, and all readers fall back to
their legacy paths (`kb-python/`, `read_filtered/`, `host_filtered/`,
`star_hostvirus/`, `log/analysis.txt`, `log/found_genes.txt`,
`plots/SuperExpressor_<virus>.{tsv,json}`, `<sample>/hostresponse/`, and
`<run>/posthoc/<verb>/<sample>/`). See {ref}`Release policy <upgrading-2x>`.

`results/artifact_inventory.json` catalogs every published file in the sample
directory with its relative path, byte size, and SHA-256 digest (conforming to
`schemas/v3/artifact_inventory.schema.json`; entries populate governance claim
fields with `"unspecified"`). Written alongside `run_complete.json`, the
inventory omits itself, `posthoc/`, `.snakemake/`, `.done` sentinels, and the
intermediate working directories listed above, while retaining their `*.h5ad`
matrices. At the run root, `combined_summary.tsv` concatenates each sample's
`results/viral_summary.tsv` with a leading `sample` column; it is rewritten with
`run_complete.json` without recomputing values. `summary.txt` opens with the
legacy summary block (`Found viral Gene IDs including the count:`,
`<virus> has a viral load of: N UMIs.` for detected viruses only, the totals
line, the count-matrix path, and cell counts), followed by the v3 headline,
candidate, and gate summaries below a `--- ViralScan v3 ---` divider.

### Core and conditional sample files

- `reference_provenance.json` records the reference index, `t2g`, GTF, chemistry
  setting, multimapping options, and all indexed versus detected viral
  accessions for annotation traceability.
- `virus_identity.tsv` is written by every run (see `results/virus_identity.tsv`
  in the core tables reference).
- `called_cells.tsv` lists barcodes retained by cell calling (header `barcode`),
  defining both the denominator for all `*_called` rates and the cell set scored
  by viral gene-program analysis.
- `results/analysis_genes.txt` (v1/v2: `log/analysis.txt`) lists sorted viral
  gene IDs in the index, one per line with version suffixes intact. IDs are
  drawn from the index build manifest (`<index>.build_manifest.json`,
  `viral_gene_ids`) when present, augmented by any `--gtf` gene IDs and
  anellovirus candidate IDs; ViralScan falls back to the bundled GTF panel
  (`viralscan data fetch`) only when no build manifest exists. When the build
  manifest includes `catalogue_sha256` (the SHA-256 digest of the packaged
  `virus_catalog.tsv` at index build time), ViralScan logs a warning if the
  currently installed catalogue differs; manifests lacking this field remain
  valid. The comparison is recorded in `run_manifest.json` under
  `reference_catalogue` (`expected_sha256`, `observed_sha256`, and `matches`:
  `true`, `false`, or `null` when either digest is unavailable), outside
  `run_fingerprint`.
- Conditional outputs appear only when the corresponding option is active:
  `gene_program_*.tsv` (`--gene-programs`; see
  `results/gene_program_summary.tsv`), `cell_type_enrichment.tsv`
  (`--cell-type-labels`), `multimap_evidence.tsv` (multimapping enabled),
  `molecule_assignments.tsv.gz` (`--multimap-molecule-assignments`),
  `results/evidence/<genus>/` and `log/auto_evidence.done` (`--auto-evidence`),
  `anello_alignment_by_accession.tsv` and `anello_alignment_by_virus.tsv`
  (anellovirus alignment branch), `star_support_by_virus.tsv` and
  `star_hostvirus/` (`--star-confirm`), `host_filtered/` (`--host-filter`), and
  UMAP HTML files (`--umap`).
- With `--scautoqc`, quality-control annotations are appended in place to the
  count H5AD files without removing cells; QC-space UMAP HTML plots are written
  when both `--scautoqc` and `--umap` are enabled.
- `log/kb_count.log` captures stdout and stderr from `kb count`. Quantification
  writes into a unique temporary staging directory and verifies a non-empty
  `counts_unfiltered/adata.h5ad` before atomically replacing `kb-python/`, so a
  failed run preserves any existing count directory, configuration, and notes.

### BUS resolution and host-filtering lineage

Raw `output.bus` files are never quantified directly in v3. When a barcode
whitelist is supplied, ViralScan corrects barcodes and sorts records with
`bustools`, retaining both the resolved sorted BUS file and its text
representation for molecule quantification and read-lineage tracing.

When the v3 STAR host filter runs, it writes `host_filter_audit.tsv` (input,
retained, and removed fragment totals) and `fragment_lineage.tsv.gz` (one row
per input fragment in input order, with columns `read_id`, `filter_decision`,
and `reason`):

- `retained` / `host_unmapped`: STAR left the read pair unmapped to the host
  genome, passing it forward to viral quantification.
- `removed` / `host_mapped`: the read pair did not appear in STAR's unmapped
  output, indicating host alignment or host-aligned ambiguity. Running
  `viralscan dev host-loss --truth TSV` joins a ground-truth read list against
  this lineage file and writes `posthoc/host_loss/host_loss.json` (protocol
  endpoints D15 for fragments and D16 for molecules). This estimate is a lower
  bound because reads never seen by the host filter are unobserved, and the
  sensitivity cost of the STARsolo path on real libraries remains unmeasured
  until full library-level benchmarking is completed. Because STAR runs with
  `--outSAMtype None`, finer removal subclasses are unavailable; removed rows
  are computed as input IDs minus retained IDs.

ViralScan verifies paired-end mate synchronization before and after host
filtering. For validation benchmarks, the internal helper
`viralscan._internal.scripts.host_filter.lost_truth_counts` quantifies
ground-truth viral fragments and molecules removed at the host-filtering
boundary (protocol endpoints D15 and D16). When supplied with `read_id` values
from `mixed_host_virus_manifest.tsv` via `mixed_manifest_tsv=`, it also returns
`mixed_fragments` (manifest fragments observed in the lineage) and
`removed_host_virus_mixed` (those removed at the boundary). Both return `None`
when no manifest is supplied, and mixed fragments absent from the lineage are
not counted.

**Kind column.** Every column schema table across this reference assigns each
field one of five evidence kinds, separating direct measurements from modeled
estimates and diagnostic caveats:

| Kind | Meaning |
|------|---------|
| observation | A count, identifier, or measurement read directly from the sequencing inputs or reference annotation, with no statistical or allocation model applied |
| model estimate | A quantity dependent on a modeling choice (multimapping allocation, capture model, statistical test, or classifier) that changes if that choice changes |
| evidence tier | A categorical level assigned from molecule-level evidence by a fixed rule; never a calibrated probability |
| diagnostic flag | A quality-control, provenance, or caveat indicator that qualifies other fields rather than constituting a primary finding |
| biological interpretation | A statement about infection, latency, or viral biology; v3 emits no column of this kind and requires orthogonal experimental confirmation |

---

(column-vocabulary)=
## Column vocabulary

Every output table uses a uniform naming convention for shared concepts:

| Word | Meaning |
|---|---|
| molecule | One distinct (barcode, UMI) read group after quantification. Because multimapping resolution splits shared molecules across compatible genes or viruses, molecule columns can hold fractional values. Columns matching `*_molecules*` sum these values across a virus's genes. "UMI" refers strictly to the read-level molecular tag; `viral_summary.tsv` contains no `*_umis` columns |
| `_est` | Identifies headline molecule totals and rates that include allocated ambiguous molecule mass (`viral_molecules_total_est` and `viral_molecules_per_10k_est`). `background_molecules` is derived from the same allocated matrix but omits this suffix |
| barcode | Any cell-barcode row in the `kb` count matrix, whether or not it passed cell calling. `n_barcodes`, `infected_barcodes`, and `pct_infected_barcodes` include **all** barcodes, empty droplets included |
| called cell | A barcode retained in the called-cell set (`called_cells.tsv`). `n_called_cells`, `infected_called_cells`, and `pct_infected_called` are restricted to these barcodes |
| `pct_` | A percentage (0 to 100) computed over the denominator named by its suffix: `_barcodes` over `n_barcodes`, `_called` over `n_called_cells`, and `_comparable` over `n_comparable_cells`. Reported as blank (NA) when the denominator is unavailable. Represents a candidate-support rate, not a biological infection rate |
| `infected_` | Barcodes or cells whose summed allocated viral molecules meet `--infected-min-molecules`; does not establish confirmed biological infection |


### Safe to delete after a finished run

Only remove intermediate files after `run_complete.json` has been written.
Deleting the paths below does not alter any primary result table, but disables
`--resume` reuse and post-hoc commands that re-read BUS files or FASTQ inputs
(`rerun multimap --multimap-method em`, `evidence`, and `translated`). This
list is generated from `SAMPLE_LAYOUT` and echoed in each sample's `README.txt`.

| Path (under `<sample>/`) | What it contains |
|---|---|
| `intermediate/read_filtered/` | FASTQ files retained after read filtering |
| `intermediate/host_filtered/` | STARsolo host-filtering working directory and filtered FASTQ files |
| `intermediate/star_hostvirus/` | STAR host-plus-virus confirmation BAM |
| `intermediate/kb-python/` except `counts_unfiltered/` | BUS files and `run_info.json` |
| `intermediate/.kb-count.*`, `intermediate/.kb-previous.*` | Temporary staging directories left by an interrupted `kb count` run |

Retain `intermediate/kb-python/counts_unfiltered/`, `results/`, `plots/`,
`config.yaml`, and all files at the run root.

### README.txt

ViralScan writes `README.txt` at run startup (flagged **NOT FINISHED**) and
overwrites it upon completion so that interrupted or in-progress runs remain
self-documenting. Each sample `README.txt` records the ViralScan version,
layout version, completion status, a quick-lookup guide to key files, outputs
for enabled optional flags (`--umap`, `--gene-programs`), a note clarifying that
an absent virus indicates "not detected" rather than confirmed absence (pointing
to `results/sensitivity.tsv` for detection limits), and the list of
safe-to-delete intermediate paths. The run-root `README.txt` adds the run
fingerprint and multimapping method. `report.html` populates its "Output Files"
table from the same registry (`outputs.RESULT_FILES`).

---

<!-- viralscan-claim:v3-evidence-workflow status=provenance_incomplete -->

## Multiple samples

When `--r1` and `--r2` contain comma-separated FASTQ lists,
ViralScan processes each pair separately:

```bash
viralscan run \
  -t t2g.txt -i index.idx -o output/ --strand auto \
  --r1 A_R1.fastq.gz,B_R1.fastq.gz \
  --r2 A_R2.fastq.gz,B_R2.fastq.gz
```

Expected directories:

```text
output/A/
output/B/
```

## Bulk RNA-seq directory layout (`viralscan bulk`)

```text
bulk_output/
├── run_manifest.json                             # modality: "bulk", options, per-sample summary
├── run_complete.json                             # modality: "bulk", completion timestamp
├── combined_summary.tsv                          # stacked per-sample viral_summary.tsv
└── sample/
    ├── report.html                               # self-contained HTML bulk report
    ├── summary.txt                               # plain-text summary
    ├── config.yaml                               # resolved inputs and kallisto run_info
    ├── results/
    │   ├── viral_summary.tsv                     # per-virus counts, TPM, RPM, LOD95, evidence_*
    │   ├── viral_summary_core.tsv                # 12 core columns
    │   ├── viral_genes.tsv                       # expressed viral genes per virus
    │   ├── sensitivity.tsv                       # fragment-level Poisson LOD95_RPM floor
    │   └── virus_identity.tsv                    # index gene-to-virus mapping
    ├── intermediate/kallisto/                    # kallisto quant abundance.tsv & run_info.json
    └── posthoc/evidence/<virus>/                 # only with --evidence on detected viruses
        ├── viral_reads.bam(.bai)                 # primary viral alignments
        ├── fragment_verdicts.tsv                 # per-fragment virus_as vs host_as verdict
        ├── coverage.tsv                          # per-contig covered_bp, breadth, mean_depth
        ├── alignment_qc.tsv                      # summary virus_best / host_best / tie counts
        └── interpretation_flags.tsv              # host_homology and low_coverage_breadth flags
```


## Stage-by-stage table schemas

- [Core run & summary outputs](reference/outputs/core_tables.md) — `run_complete.json`, `virus_identity.tsv`, `viral_summary.tsv`, `sensitivity.tsv`, `positive_control.json`, `per_cell_viral.tsv`, `report.html`, `cell_type_enrichment.tsv`, `count_audit.tsv`, species/genus roll-ups, normalization, and `.h5ad` layers.
- [Multimapping, homology & read-level evidence outputs](reference/outputs/evidence_and_qc.md) — ambient RNA / barcode swapping, `multimap_evidence.tsv`, `molecule_assignments.tsv.gz`, `viral_loci.tsv`, `host_homology_loci.tsv`, `viralscan evidence` tables, and exploratory plots.
- [Gene programmes, optional arms & post-hoc outputs](reference/outputs/optional_arms.md) — `gene_program_*.tsv`, `anello_align/`, `star_hostvirus/`, `posthoc/`, `hostresponse/`, and `viralscan discover run`.

```{toctree}
:maxdepth: 1

reference/outputs/core_tables
reference/outputs/evidence_and_qc
reference/outputs/optional_arms
```
