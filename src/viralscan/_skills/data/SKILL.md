---
name: viralscan
description: Work with ViralScan, the single-cell and experimental bulk viral RNA-seq scanner. Use it to answer questions about a finished run directory or its outputs — which viruses were detected and in how many cells (or bulk genes/RPM), molecule counts from the count matrix (unique vs. ambiguous/allocated), per-cell viral load, cell-type enrichment, sensitivity floors — and to pick the right `viralscan` CLI subcommand to quantify, re-analyse or validate a run.
---

# ViralScan

ViralScan quantifies viral **molecules** — corrected `(cell barcode, UMI)` pairs, not reads —
from single-cell RNA-seq (`viralscan run`), and fragment-level `est_counts`/TPM/RPM from
experimental bulk RNA-seq (`viralscan bulk`), writing a run directory of TSVs plus (for
single-cell runs) an AnnData matrix. Most work is *reading a finished run*, not running the
pipeline.

## Orient before you compute

Runs differ in modality (`scrna` vs `bulk`), layout version, and optional steps, and therefore
in which files, columns and layers exist. Check `run.modality` first before calling `run.adata()`:

```python
import os, viralscan
run = viralscan.open_run("path/to/run")      # run root, or one sample directory
# viralscan.open_run(path, sample="S1")      # when the root holds several samples
print(run.modality, sorted(os.listdir(os.path.join(run.sample_dir, "results"))))
if run.modality == "scrna":
    a = run.adata(); print(a.shape, list(a.layers), list(a.var_names[:5]))
else:  # bulk run (no AnnData matrix; run.adata()/run.cells() raise RunOpenError)
    print(run.viral_genes().head())
```

Nothing named below is guaranteed to be present — never assume a file, column or layer
exists because this document lists it. Choose the route from what the run actually has.

`open_run` needs **both** `run_manifest.json` and `run_complete.json` at the run root, plus a
`config.yaml` in the sample directory; otherwise it raises `viralscan.RunOpenError`. If it
refuses, read the TSVs in the sample's `results/` directory directly — they are the same data.

Layout of one sample (layout version 4; v1–v3 runs put the `intermediate/` subdirectories
directly under the sample directory, and all readers fall back to that):

```
RUN/  run_manifest.json   run_complete.json   combined_summary.tsv
RUN/SAMPLE/
  results/      viral_summary.tsv  viral_summary_core.tsv  per_cell_viral.tsv
                called_cells.tsv  virus_identity.tsv  sensitivity.tsv
                analysis_genes.txt  found_genes.txt  multimap_evidence.tsv ...
  intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad   # the count matrix
  summary.txt   report.html   config.yaml   plots/   log/   posthoc/
```

## Goal to route

| Goal | Do this |
|---|---|
| Which viruses were found, headline numbers | `run.summary()` (full) or `run.detected()` (gate-passing rows) |
| How many cells carry a virus | `infected_called_cells` in the summary, or `run.cells(called_only=True)` |
| Per-cell viral load (scRNA) | `run.cells()`, i.e. `results/per_cell_viral.tsv` |
| Expressed viral genes (bulk) | `run.viral_genes()`, i.e. `results/viral_genes.tsv` (`run.modality == "bulk"`) |
| Any molecule count by gene, cell or layer | `run.adata()` and pick the right **layer** (scRNA only; see below) |
| Unique (unambiguous) molecules | the `counts_unique` layer |
| Which genes are viral, and whose | partition the columns — see point 2 below |
| Cell-type enrichment | `run.enrichment("cell_types.csv")` (scRNA only) |
| Single-cell coinfection | `run.coinfection()` / `run.coinfection(kind="cells")` (scRNA only) |
| Detection-limit floor (negatives) | `run.sensitivity()` / `results/sensitivity.tsv` (`lod95_per_10k`, `lod95_is_floor`, `negative_blockers`; default 1.0 runs do not certify negatives) |
| What options did the run use? | `run.manifest()["options"]` |
| Change multimap method, re-score, validate | CLI verbs — see `references/cli.md` |

## Three things that are easy to get wrong

**1. `adata.X` is not the unique count.** `X = counts_unique + counts_ambiguous_allocated`
(disjoint, they sum exactly). `X` includes ambiguous molecule mass spread by the multimapping
model, so it is a *model estimate* and carries fractional values. Asking for "unique",
"unambiguous" or "uniquely supported" molecules means the `counts_unique` layer, never `X`.
Every layer is listed in `references/run-outputs.md`.

**2. Splitting viral from host genes.** Do not reach for a gene-ID prefix first. Use the first
source the run actually has — the same fallback chain the package itself uses:

1. `results/virus_identity.tsv` — authoritative: one row per gene of the index, with
   `gene_id`, `virus_name`, and `viral` as the lowercase string `true` or `false`.
2. `results/analysis_genes.txt` — viral gene IDs, one per line (v1/v2: `log/analysis.txt`).
3. the `counts_unique_viral` layer — `counts_unique` with host columns zeroed. Written only
   when the multimapping step ran, so check `adata.layers` before using it.
4. Only if none of those exist: host genes carry Ensembl IDs (`ENSG…`, `ENSMUSG…`) and viral
   gene IDs are built from the genome accession (`NC_######.#_gene1`). Split `var_names` on
   that, then confirm it with the reconciliation check below.

```python
import numpy as np, scipy.sparse as sp
cols = [i for i, g in enumerate(adata.var_names) if g in viral_gene_ids]
m = adata.layers["counts_unique"]
m = m.toarray() if sp.issparse(m) else np.asarray(m)
total_unique_viral = float(m[:, cols].sum())
```

**Reconciliation check** (works in any run, and confirms the partition): summed over a virus's
columns and **all** barcodes, `counts_unique + counts_ambiguous_allocated` equals that virus's
`viral_molecules_total_est` in `viral_summary.tsv`, because that column is `X` over its viral
genes. A match means the gene set is right — stop there rather than re-deriving it again.

**3. Two denominators.** "Cells" usually means **called cells** (real droplets,
`results/called_cells.tsv`), not all barcodes. `per_cell_viral.tsv` contains rows for barcodes
*outside* the called set — filter on `is_called_cell` — and it lists a cell only once its
summed molecules reach `infected_min_molecules` (default **2.0**); weaker cells appear only as
`infected_subthreshold_cells` in the summary. `*_barcodes` columns use all barcodes (empty
droplets included); `*_called` columns use the called set; `*_comparable` uses an absolute
host-UMI floor and is the only one comparable across runs.

## Recipes

Detected viruses and their cell counts:

```python
df  = run.summary()                # results/viral_summary.tsv (all candidate viruses)
det = run.detected()               # rows with detected == True; NOTE: core=True by default
det = run.detected(core=False)     # full column set (background_molecules, molecules_unique, ...)
```

`run.summary()` defaults to the **full** table; `run.detected()` defaults to the **12-column
core** table, so it raises `FileNotFoundError` on a run that wrote no `viral_summary_core.tsv`
— use `run.detected(core=False)` there. `detected` is a configured gate (at least
`detection_min_cells` infected called cells *and* at least `detection_threshold` molecules
inside called cells), not a biological conclusion; `detected == False` means "candidate only", not absent.

Counting called cells that carry a virus — these two agree, use either:

```python
n = int(run.summary().query("detected")["infected_called_cells"].iloc[0])

cells = run.cells(called_only=True)
n2 = cells[cells["virus_name"] == virus]["barcode"].nunique()
```

Cell-type enrichment (one-sided Fisher exact plus BH FDR):

```python
df = run.enrichment("cell_types.csv")    # CSV columns: barcode,cell_type
```

Returns `virus, cell_type, n_infected, n_total, pct, OR, pvalue, padj`, already sorted by
`(virus, padj, pvalue, cell_type)` — so the first row of a virus is its lowest `padj`. By
default it groups genes by `results/virus_identity.tsv` (falling back to the packaged virus
catalogue), tests only the viruses `viral_summary.tsv` marks detected, and takes the threshold
from `options.infected_min_molecules` in the run manifest (else 2.0) — that *is* "the run's
configured threshold", so pass `min_molecules=` only to override it deliberately. BH spans all
`(virus, cell_type)` rows together, and every labelled barcode is used whether or not it is a
called cell. It returns the table and writes nothing; `write=True` writes under the sample's
post-hoc directory, never into `results/`.

## Conventions that bite

- **Blank is "unavailable", never 0 and never "clean."** Empty `pct_infected_comparable`,
  `capture`, `host_homology_*` or alignment columns mean the measurement could not be made.
- **Fractional counts are correct.** A molecule shared between genes is split, so molecule
  columns and `X` hold floats. Cast to `int` only when the task asks for an integer.
- **Read thresholds from the run, not from memory.** `run.manifest()["options"]` holds the
  values actually used. Package defaults: `infected_min_molecules` 2.0, `detection_min_cells`
  1, `detection_threshold` 1, multimap method `host-conservative-em-cell-af`.
- **Column names:** current runs write `virus_name` in `viral_summary.tsv` and
  `per_cell_viral.tsv`, but some runs carry it as `virus`. Resolve it from the actual header
  instead of hardcoding. The `run.enrichment()` DataFrame always uses `virus`; on a run whose
  summary header is the legacy `virus`, the detected-only default of `run.enrichment()` raises
  `ValueError: Viral summary row has no virus_name.` — pass `viruses=`.
- Booleans read from TSV may arrive as the strings `"True"` or `"False"`; `run.detected()` and
  `run.cells(called_only=True)` normalise case already, so prefer them to hand-rolled filters.
- `run.adata()` loads `adata_multimap.h5ad` and silently falls back to `adata.h5ad` (which has
  no multimap layers) when the multimapping step did not run.
- The run root holds `combined_summary.tsv`: every sample's `viral_summary.tsv` stacked under
  a leading `sample` column — use it for multi-sample questions.

## References

- `references/run-outputs.md` — file-by-file and column-by-column dictionary, every AnnData
  layer and `obsm` or `uns` key, sensitivity and multimap-evidence tables.
- `references/python-api.md` — full `Run` method signatures, defaults, return types, errors.
- `references/cli.md` — subcommand map: quantification, post-hoc re-analysis, validation.
