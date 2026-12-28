# Python API

Everything public is re-exported from the top-level package:

```python
from viralscan import open_run, Run, references
from viralscan import ViralScanError, RunOpenError, ViralScanDataError
import viralscan; viralscan.__version__
```

Nothing else is stable. `viralscan._internal.*` is private; prefer the facade, and when you
must reach into it, verify the symbol in the installed package first.

## `open_run(path, sample=None) -> Run`

`path` is the run root (the directory given to `-o`) or one sample directory. When the root
holds several samples, name one with `sample=`. Raises `RunOpenError` (a `ValueError`) when
the path is not a *completed* run (`run_manifest.json` and `run_complete.json` must both be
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
| `viral_genes()` | DataFrame | `results/viral_genes.tsv` (`viralscan bulk` runs): expressed viral genes with `est_counts`, `tpm`, `rpm` |
| `cells(called_only=False)` | DataFrame | `results/per_cell_viral.tsv` (single-cell only; raises `RunOpenError` on bulk runs); `called_only=True` keeps rows whose `is_called_cell` is true |
| `adata()` | `anndata.AnnData` | `adata_multimap.h5ad` under the sample's kb counts directory, falling back to `adata.h5ad` (no multimap layers) when no multimap step ran. Raises `FileNotFoundError` when neither exists |
| `status()` | `list[dict]` | Recorded post-hoc step attempts for this sample, oldest first; empty list when none |
| `enrichment(cell_types, ...)` | DataFrame | See below |
| `extract_reads(viruses, out_dir=None, *, output=None, cores=4, viral_fasta=None, host_fasta=None)` | `dict[str, VirusReads]` | Extracts reads supporting the named viruses. Writes to the sample's post-hoc evidence directory unless `out_dir` or `output` is given. Needs the BUS files and FASTQs to still be present |

Boolean columns read from TSV may arrive as the strings `"True"` or `"False"`; `detected()`
and `cells(called_only=True)` already normalise case before filtering, so prefer them over
hand-rolled comparisons.

### `enrichment`

```python
Run.enrichment(cell_types, *, viruses=None, group_by_virus=None,
               min_molecules=None, write=False) -> DataFrame
```

- `cell_types`: path to a CSV with `barcode` and `cell_type` columns (if the header is
  missing those names, the first two columns are used). Barcodes are matched to
  `adata.obs_names` after stripping a 10x `-1` gem-group suffix on either side. Duplicate
  identical labels are fine; conflicting labels for one barcode raise `ValueError`. A missing
  file raises `FileNotFoundError`; no overlapping barcodes gives an empty DataFrame.
- Gene grouping defaults to `results/virus_identity.tsv`, falling back to the packaged virus
  catalogue. `viruses=` restricts to named viruses; `group_by_virus=` supplies your own
  mapping of virus name to gene IDs and bypasses the detected-only filter.
- With neither, only viruses that `results/viral_summary.tsv` marks detected are tested. That
  filter reads the summary's `virus_name` column; on a legacy run whose header is `virus` it
  raises `ValueError: Viral summary row has no virus_name.` — pass `viruses=` or
  `group_by_virus=` to bypass it.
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

All keyword arguments above are keyword-only: `run.detected(core=False)`,
`run.cells(called_only=True)` — positional forms raise `TypeError`.
