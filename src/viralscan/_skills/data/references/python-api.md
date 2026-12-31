# Python API

Everything public is re-exported from the top-level package:

```python
from viralscan import open_run, open_runs, list_samples, Run, references
from viralscan import ViralScanError, RunOpenError, ViralScanDataError
import viralscan; viralscan.__version__
```

Nothing else is stable. `viralscan._internal.*` is private; prefer the facade, and when you
must reach into it, verify the symbol in the installed package first.

## `open_run(path, sample=None) -> Run`, `open_runs(path)`, `list_samples(path)`

`path` is the run root (the directory given to `-o`) or one sample directory. When the root
holds several samples, name one with `sample=` (or use `list_samples(path)` / `open_runs(path)`
to enumerate or open every sample keyed by sample name). Raises `RunOpenError` (a `ValueError`)
when the path is not a *completed* run (`run_manifest.json` and `run_complete.json` must both be
at the root, and the sample must have a `config.yaml`) or when the sample is ambiguous.
The run is opened read-only; nothing in it is modified.

## `Run`

Attributes: `root` (run root), `sample_dir`, `sample` (the sample's directory name),
`report_path` (the sample's `report.html`), `modality` (`'scrna'` or `'bulk'`).

| Method | Returns | Notes |
|---|---|---|
| `manifest()` | `dict` | The root `run_manifest.json`. Effective options live under `["options"]` |
| `summary(core=False)` | DataFrame | `results/viral_summary.tsv`; `core=True` reads the 12-column `viral_summary_core.tsv` |
| `detected(core=True)` | DataFrame | Rows of `summary` whose `detected` is true, index reset. **Note the default flips to `core=True`** — pass `core=False` for the full column set |
| `sensitivity()` | DataFrame | `results/sensitivity.tsv`: per-virus detection sensitivity and LOD95 floor |
| `virus_identity()` | DataFrame | `results/virus_identity.tsv`: gene-to-virus identity and taxonomy table |
| `viral_genes()` | DataFrame | `results/viral_genes.tsv` (`viralscan bulk` runs): expressed viral genes with `est_counts`, `tpm`, `rpm` |
| `cells(called_only=False)` | DataFrame | `results/per_cell_viral.tsv` (scRNA only; raises `RunOpenError` on bulk); `called_only=True` keeps `is_called_cell` rows |
| `called_cells()` | DataFrame | `results/called_cells.tsv` (scRNA only): barcodes called as real cells |
| `adata()` | `anndata.AnnData` | `adata_multimap.h5ad` (falling back to `adata.h5ad`, scRNA only; raises `RunOpenError` on bulk) |
| `multimap_evidence()` | DataFrame | `results/multimap_evidence.tsv` (scRNA only): unique vs allocated molecule breakdown |
| `count_audit()` | DataFrame | `results/count_audit.tsv` (scRNA only): molecule conservation and resolution audit |
| `programs(per_cell=False, output=None)` | DataFrame | `gene_program_summary.tsv` or `gene_program_cells.tsv` (scRNA only) |
| `host_response(virus=None, kind="status", output=None)` | DataFrame / `dict` | Host-response `status`, `manifest`, `cv_summary`, or `differential` table (scRNA only) |
| `discovery(kind="candidates", output=None)` | DataFrame | Kraken2 discovery `candidates`, `states`, `taxonomy`, or `evidence` table (scRNA only) |
| `translated(called_only=True, output=None)` | `dict` | Translated-search `summary.cells.json` or `summary.all.json` (scRNA only) |
| `evidence(virus, output=None)` | DataFrame | `interpretation_flags.tsv` from `posthoc/evidence/<virus>/` (works on scRNA and bulk) |
| `status()` | `list[dict]` | Recorded post-hoc step attempts for this sample, oldest first; empty list when none |
| `enrichment(cell_types, ...)` | DataFrame | Cell-type enrichment (scRNA only; see below) |
| `coinfection(kind="pairs", ...)` | DataFrame | Single-cell viral coinfection pairs + two-sided Fisher exact / BH FDR or per-cell multi-virus table (scRNA only; see below) |
| `extract_reads(viruses, out_dir=None, *, cores=4, viral_fasta=None, host_fasta=None)` | `dict[str, VirusReads]` | Extracts reads supporting the named viruses (scRNA only). Needs BUS files and FASTQs |

Boolean columns read from TSV may arrive as the strings `"True"` or `"False"`; `detected()`
and `cells(called_only=True)` already normalise case before filtering, so prefer them over
hand-rolled comparisons.

### `enrichment`

```python
Run.enrichment(cell_types, *, viruses=None,
               min_molecules=None, write=False) -> DataFrame
```

- `cell_types`: path to a CSV with `barcode` and `cell_type` columns (if the header is
  missing those names, the first two columns are used). Barcodes are matched to
  `adata.obs_names` after stripping a 10x `-1` gem-group suffix on either side. Duplicate
  identical labels are fine; conflicting labels for one barcode raise `ValueError`. A missing
  file raises `FileNotFoundError`; no overlapping barcodes gives an empty DataFrame.
- Gene grouping defaults to `results/virus_identity.tsv`, falling back to the packaged virus
  catalogue. `viruses=` restricts to named viruses and bypasses the detected-only filter.
- Without `viruses=`, only viruses that `results/viral_summary.tsv` marks detected are tested. That
  filter reads the summary's `virus_name` column; on a legacy run whose header is `virus` it
  raises `ValueError: Viral summary row has no virus_name.` — pass `viruses=` to bypass it.
- `min_molecules=None` takes `options.infected_min_molecules` from the run manifest, else the
  package default 2.0. This is the run's configured threshold; set it only to override.
- Statistics: per virus and cell type a one-sided Fisher exact test
  (`alternative="greater"`) of infected versus not, then Benjamini-Hochberg across **all**
  rows of the table together.
- Returns `virus, cell_type, n_infected, n_total, pct, OR, pvalue, padj`, sorted by
  `(virus, padj, pvalue, cell_type)` with the index reset.
- Every labelled barcode in the matrix is used, called cell or not.
- `write=True` writes `cell_type_enrichment.tsv` under the sample's post-hoc enrichment
  directory. The `results` directory is never modified.

### `coinfection`

```python
Run.coinfection(*, kind="pairs", called_only=True, detected_only=True,
                exclude_contaminants=True, exclude_bleed=True,
                viruses=None, min_viruses=2, write=False) -> DataFrame
```

- `kind="pairs"` (default) returns pairwise overlap counts, Jaccard similarity, expected
  co-occurrence, two-sided Fisher exact `OR`/`pvalue`, BH `padj`, `sibling_bleed_warning`,
  `same_genus`, and `same_family` against the called-cell denominator (`results/host_called_cells.tsv`
  on two-step runs, else `results/called_cells.tsv`, falling back to `n_called_cells` in
  `viral_summary.tsv`). Verify any `same_genus == True` pair
  at read level with `viralscan evidence run`.
- `kind="cells"` returns barcodes carrying `>= min_viruses` distinct viruses
  (`barcode, n_viruses, viruses, total_viral_molecules, is_called_cell`).
- Excludes `role == "contaminant"` and `possible_em_bleed`-flagged viruses by default; pass
  `exclude_bleed=False`, `exclude_contaminants=False`, or explicit `viruses=[...]` to inspect them.
- `write=True` writes `posthoc/coinfection/coinfection_{pairs,cells}.tsv`; `results/` is never modified.

## `viralscan.references`

Lazy namespace for reference building and downloads: `fetch_viral_data`, `ensure_viral_data`,
`cache_valid`, `install_tchem`, `fetch_reference`, `fetch_host_cdna`,
`build_combined_reference`. These download and build; they are not needed to read a run.

## Errors

`ViralScanError` is the base. `RunOpenError` (also a `ValueError`) comes from `open_run`.
`ViralScanDataError` covers the packaged data and panel downloads.

## Reading without the API

If `open_run` refuses (an unfinished run, a missing marker, a hand-assembled fixture), read
the files directly — they are plain TSV, JSON and H5AD:

```python
import pandas as pd, anndata as ad
sample = "RUN/SAMPLE"
summary = pd.read_csv(f"{sample}/results/viral_summary.tsv", sep="\t")
adata   = ad.read_h5ad(f"{sample}/intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad")
```

Older layouts drop the `intermediate` level. Sparse layers answer `.sum()` directly (SciPy
sparse); call `.toarray()` before NumPy fancy indexing. A matrix may also be dense already —
guard with `scipy.sparse.issparse` instead of calling `.toarray()` unconditionally.

Analysis options on `Run` methods are keyword-only (`run.detected(core=False)`,
`run.cells(called_only=True)`, `run.coinfection(write=True)`); positional arguments are
accepted for `open_run(path, sample=None)`, `run.extract_reads(viruses, out_dir=None, *, ...)`,
and the leading arguments of `viralscan.references` helpers.
