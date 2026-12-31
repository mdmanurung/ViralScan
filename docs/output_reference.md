# Output Reference

For the guided path through the main files and how to weigh a candidate, see
[Results](results.md). This page is the exact file, column and AnnData-layer
dictionary.

To see what to open first after a run, read
[What to open first](quickstart.md#what-to-open-first): `report.html`, then
`results/viral_summary_core.tsv`, then `results/sensitivity.tsv`.

## Where do I find ...

| Question | File |
|---|---|
| Is virus X present? | `<sample>/results/viral_summary.tsv` (and `report.html`) |
| Which viral genes were detected, with counts? | `<sample>/results/found_genes.txt` |
| Which genes of the index are viral? | `<sample>/results/analysis_genes.txt` |
| Which cells carry virus, and how much? | `<sample>/results/per_cell_viral.tsv` |
| Which barcodes were called as cells? | `<sample>/results/called_cells.tsv` |
| The per-cell counts matrix (AnnData)? | `<sample>/intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad` |
| Is the call robust to multimapping? | `<sample>/results/multimap_evidence.tsv` |
| Which files does the run hold, with checksums? | `<sample>/results/artifact_inventory.json` |
| What does each folder hold? | `<sample>/README.txt` (run root: `README.txt` lists the samples) |

Runs record `software_identity` in the root `run_manifest.json` and in
`results/reference_provenance.json`: the executing package's content digest, plus Git
commit and dirty-source status when run from its own checkout.
This descriptive field does not alter the resume fingerprint. Post-count library checks
write `results/chemistry_sanity.json` and the manifest's per-sample `chemistry_sanity` block,
including failed or unavailable checks; these checks are recorded as advisory diagnostics.
A low pseudoalignment rate is judged only against a host-containing index: a `--host-filter`
(two-step) run and a virus-only index (no host genes in the Virus Identity table) are not judged on it.
There an explicit `--strand forward` still produces a `strand` warning (never an error), because on a
5' library it silently loses most reads (observed on real 5' libraries; the size of the loss is not registered).
When the index has a build manifest, the manifest's per-sample `catalogue_drift` block records
whether the packaged virus catalogue is the one the index was built against (`status` is
`match`, `drift`, `not_pinned` or `unavailable`, with both SHA-256 values); a drift also logs a
warning, and virus names still come from the packaged catalogue.

EmptyDrops calls cells on the host transcriptome only, never on viral reads, so the called set
is the same for every analysis of a library. Two-step EmptyDrops uses the complete STARsolo
`GeneFull/raw` host matrix. Combined mode uses the host gene columns of the kb matrix (viral
columns are dropped, `count_layer` `kb.host_genes`); the `total` column of
`intermediate/kb-python/counts_unfiltered/emptydrops_cells.tsv` is then host UMIs. A combined run whose viral
gene partition cannot be determined stops with an error rather than calling cells on every
column; a matrix column the Virus Identity table does not list stops it too. Both modes record the
input matrix and called-cell-list digests in `results/cell_calling_input.json`, together with the
seed and the `effective_seed` R used (a seed above 2147483647 is reduced modulo 2147483647;
smaller seeds are used as given), the R and DropletUtils versions and the code revision
(`code_sha`, null outside a git checkout, and `build_sha256`); combined mode also records the
partition file and its SHA-256 (`partition_source`, `partition_sha256`). A re-run deletes the
previous `emptydrops_cells.tsv` and receipt first, so a failed run leaves neither, and a run
that writes no receipt (`--cell-calling none` or `knee`, or `external` in combined mode) removes
the old one. The combined-mode host columns depend on the reference's
D-list (swapping `cat42b` for `cat42d` moved EmptyDrops calls on the HPV16 rafts,
`REF-06`; size of the shift not registered); STARsolo host `GeneFull` counts (two-step) and an external list are independent of
the reference.
From `CELLS-02` the `knee`, `inflection` and `total` columns of a combined run's
`emptydrops_cells.tsv` are host-only, so the dossier's `median_umi_called`, `knee` and
`inflection` (`dsr05_dossier.py`) are host UMIs there, not host plus viral. A
`called_cells.tsv` or `emptydrops_cells.tsv` written before `CELLS-02` carries host plus viral
semantics and must not be reused as a cell anchor.
An explicit external cell list supplies the full called-cell denominator, including cells
with no viral molecules. Comparable metrics use host counts at the existing host-depth
floor; they remain unavailable when the host matrix or gene partition is unavailable.

Grouped host-response evaluation writes `hostresponse_manifest.json` alongside its tables.
It records input and output digests, software identity, raw-depth source, fold memberships
and training features, seeds, cell-type strata, and the declared permutation settings. Its `called_cells` block holds the host barcode count,
the called-cell count, and how many host barcodes were excluded as not called: only the run's
called cells (`results/called_cells.tsv`) enter the models.
Failed strata and permutation replicates remain visible; these software diagnostics do
not establish scientific validity. The existing cell-split panel metric retains its
documented descriptive interpretation; group-split panel selection uses training folds.
The default `--cv auto` resolves to `group` or `cell` before any fit; the manifest's `cv_mode`
is the concrete mode, `cv_mode_requested` is what was asked for, and `cv_auto_fallback` is
the reason when an auto-selected group column could not be used (otherwise null).

ViralScan writes one sample directory under the path passed to `--output / -o`.
The sample directory is inferred from the R1 FASTQ filename before the first
underscore. For `sample_R1.fastq.gz`, the run directory is `output/sample/`.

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


Each sample folder has one job per sub-folder: `results/` holds user-facing tables, `plots/`
images and HTML only, `log/` logs and `.done` sentinels only, `posthoc/<verb>/` the post-hoc
verbs, and `intermediate/` groups the machine-only work dirs (`kb-python/`, `read_filtered/`,
`host_filtered/`, `star_hostvirus/`). The sample `README.txt` and this tree mark which are
intermediates.
`layout_version` in `run_manifest.json` (outside `run_fingerprint`) is bumped whenever a published
path moves; this layout is **version 4**. Versions 1, 2, and 3 still validate, and every reader falls
back to their paths (`kb-python/`, `read_filtered/`, `host_filtered/`, `star_hostvirus/`,
`log/analysis.txt`, `log/found_genes.txt`, `plots/SuperExpressor_<virus>.{tsv,json}`,
`<sample>/hostresponse/`, `<run>/posthoc/<verb>/<sample>/`). See {ref}`Release policy <upgrading-2x>`.

`results/artifact_inventory.json` lists every file of the sample with its path, size and sha256
(schema `schemas/v3/artifact_inventory.schema.json`; entries carry `"unspecified"` for the claim fields
the governance schema requires). It is written with `run_complete.json` and skips itself, `posthoc/`,
`.snakemake/`, `.done` sentinels and the intermediate work dirs above (their `*.h5ad` matrices are listed).
`combined_summary.tsv` at the run root stacks every sample's `results/viral_summary.tsv` under a
leading `sample` column; it is rewritten with `run_complete.json` and holds no recomputed value.
`summary.txt` opens with the original's block (`Found viral Gene IDs including the count:`,
`<virus> has a viral load of: N UMIs.` for detected viruses only, the totals line, the cell-matrix
pointer, then the cell counts); the v3 headline, candidate and gate lines follow after a
`--- ViralScan v3 ---` line.

`reference_provenance.json` records the viral reference used (index/t2g/GTF,
technology, multimap settings, and the viral accessions in the reference and
detected) so results are traceable to their annotation.
`gene_program_*.tsv` are present only when `--gene-programs` is supplied; see
`results/gene_program_summary.tsv` below.
`called_cells.tsv` lists the barcodes cell calling kept (header `barcode`), the
set every `*_called` rate is over and the set layer 2 scores (since 2026-10-03,
PLAN `PROG-17`).
`cell_type_enrichment.tsv` is present only when `--cell-type-labels` is supplied.
`multimap_evidence.tsv` is present only when multimapping is enabled.
`molecule_assignments.tsv.gz` is present only with `--multimap-molecule-assignments`.
`results/analysis_genes.txt` (v1/v2: `log/analysis.txt`) lists the viral gene IDs of the index, one per line, sorted, with version
suffixes as stored. They come from the index build manifest (`<index>.build_manifest.json`,
`viral_gene_ids`) when it exists, plus any `--gtf` gene IDs and the anellovirus candidate IDs;
only an index with no build manifest falls back to the bundled GTF panel
(`viralscan data fetch`). The manifest's optional `catalogue_sha256` is the sha256 of the
packaged `virus_catalog.tsv` at build time, and a run warns when the packaged catalogue no
longer matches it; manifests without the field remain valid.
The run manifest records this comparison in `reference_catalogue`: the
`expected_sha256` from the index build, `observed_sha256` from the running package,
and `matches` (`true`/`false`, or `null` when either hash is unavailable).
This provenance is outside the resume fingerprint; drift remains a warning.
`results/evidence/<genus>/` and `log/auto_evidence.done` are present only with
`--auto-evidence`; see `results/evidence/<genus>/` below.
`anello_alignment_by_accession.tsv` and `anello_alignment_by_virus.tsv` are
present only when the anellovirus alignment branch ran (see below).
`star_support_by_virus.tsv` and `star_hostvirus/` are present only with `--star-confirm` (see below).
UMAP files are present only when `--umap` is supplied. scAutoQC annotations are
added in place to existing count H5ADs only with `--scautoqc`; its QC-space UMAP
HTML files are written when both `--scautoqc` and `--umap` are enabled. QC flags
do not remove cells. `host_filtered/` is
present only when `--host-filter` is supplied.
`log/kb_count.log` retains the count command's output. Counting writes into a
unique temporary directory and checks for a non-empty `counts_unfiltered/adata.h5ad` before replacing
`kb-python/`. A failed count preserves the previous count directory, sample
configuration, and user notes.

`virus_identity.tsv` is written by every run; see
`results/virus_identity.tsv` below.

The raw `output.bus` is not a v3 counting input. ViralScan barcode-corrects it
when a whitelist is supplied, sorts it with bustools, and retains the resolved
sorted BUS plus text representation used for molecule counting and read lineage.

The v3 STAR filter also writes `host_filter_audit.tsv` with input, retained,
and removed fragment totals, plus `fragment_lineage.tsv.gz` with one row per
input fragment, in input order. Its columns are `read_id`, `filter_decision`
and `reason`:

- `retained` / `host_unmapped`: STAR left the pair unmapped to the host, so it
  reached viral quantification.
- `removed` / `host_mapped`: the pair is absent from STAR's unmapped output,
  meaning it was host-aligned or ambiguous. `viralscan dev host-loss --truth TSV` joins a truth
  list to this file and writes `posthoc/host_loss/host_loss.json` (D15 fragments, D16
  molecules); that loss is a lower bound, because reads the filter never saw are invisible,
  and the sensitivity cost of the STARsolo path (`HOST-05`) stays unmeasured until the
  real-library harness runs. STAR runs with `--outSAMtype None`,
  so no finer subclass is available. Removed rows are derived as input IDs
  minus retained IDs.

ViralScan validates mate synchronization before and after filtering. For
validation, the Python-only `viralscan._internal.scripts.host_filter.lost_truth_counts`
counts truth-viral fragments and molecules removed at this boundary (protocol
endpoints D15 and D16). Given the `read_id`s of `mixed_host_virus_manifest.tsv`
(`mixed_manifest_tsv=`) it also returns `mixed_fragments` and `removed_host_virus_mixed`,
the host-virus-ambiguous boundary count: the manifest's fragments the lineage saw, and
those the boundary removed. Both are `None` without the manifest, and mixed reads the
lineage never saw are not counted.

**Kind column.** Every column table below labels each field with one of five
kinds, so an observed count is never read as a model output or a conclusion:

| Kind | Meaning |
|------|---------|
| observation | A count, identifier or measurement taken directly from the inputs or the reference, with no model between it and the data |
| model estimate | A value that depends on a model choice (multimap allocation, capture model, statistical test, classifier) and moves if that choice changes |
| evidence tier | A categorical level assigned from molecule-level evidence by a fixed rule; never a calibrated probability |
| diagnostic flag | A QC, provenance or caveat field that qualifies other fields; it is not itself a result |
| biological interpretation | A statement about infection, latency or biology; v3 emits none as a column and requires orthogonal confirmation |

---

(column-vocabulary)=
## Column vocabulary

The same words mean the same thing in every table (COLNAMES-01).

| Word | Meaning |
|---|---|
| molecule | One distinct (barcode, UMI) read group after counting. A molecule that several genes or viruses share is split between them by the multimapping step, so a molecule column can hold fractions. Columns named `*_molecules*` count these, summed over a virus's genes. "UMI" names the tag on a read; `viral_summary.tsv` has no `*_umis` column any more |
| `_est` | Marks the headline molecule totals and rates that include allocated ambiguous molecule mass: `viral_molecules_total_est` and `viral_molecules_per_10k_est`. `background_molecules` comes from the same allocated matrix but keeps its name without the suffix |
| barcode | Any column of the kb matrix, whether or not it is a cell. `n_barcodes`, `infected_barcodes` and `pct_infected_barcodes` use **all** barcodes, empty droplets included |
| called cell | A barcode in the called-cell set (`called_cells.tsv`). `n_called_cells`, `infected_called_cells` and `pct_infected_called` use only these |
| `pct_` | A percentage (0 to 100) of the numerator over the denominator named by its suffix: `_barcodes` over `n_barcodes`, `_called` over `n_called_cells`, `_comparable` over `n_comparable_cells`. It is blank (NA) where its row below says the denominator is unavailable. It is a candidate-support rate, not a biological infection rate |
| `infected_` | Cells or barcodes whose summed allocated molecules reach `--infected-min-molecules`; not confirmed infection |


### Safe to delete after a finished run

Only after `run_complete.json` exists. Nothing here changes a result, but you lose `--resume`
reuse and the post-hoc verbs that re-read BUS files or FASTQs (`rerun multimap --multimap-method em`,
`evidence`, `translated`). The list is generated from `SAMPLE_LAYOUT` and is printed in each
sample's `README.txt`.

| Path (under `<sample>/`) | What it is |
|---|---|
| `intermediate/read_filtered/` | FASTQs after the read filter |
| `intermediate/host_filtered/` | STARsolo host-filter work dir and filtered FASTQs |
| `intermediate/star_hostvirus/` | STAR host+virus confirmation BAM |
| `intermediate/kb-python/` except `counts_unfiltered/` | BUS files and `run_info.json` |
| `intermediate/.kb-count.*`, `intermediate/.kb-previous.*` | staging left by an interrupted `kb count` |

Keep `intermediate/kb-python/counts_unfiltered/`, `results/`, `plots/`, `config.yaml` and the run-root files.

### README.txt

`README.txt` is written at the start of a run (marked **NOT FINISHED**) and rewritten when the run
completes, so a failed or running run explains itself. It names the ViralScan version and layout
version, says whether the run finished, answers "where do I find ...", lists the files of the
options you enabled (`--umap`, `--gene-programs`), explains that a missing virus means "not detected"
and points to `results/sensitivity.tsv` for the detection limit, and lists the safe-to-delete paths.
The run-level file adds the run fingerprint and multimap method. `report.html` builds its "Output Files"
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
