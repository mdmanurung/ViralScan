# API

This page documents the importable ViralScan Python API. The `viralscan` CLI covers
most use. Import these symbols to write notebooks, tests, or automation around
ViralScan runs and references.

Internal modules — including `viralscan.scripts.*`, `viralscan.compute`,
`viralscan.enrichment`, `viralscan.reads`, and any name starting with `_` — are
workflow implementation details, not part of the stable 3.x Python API.

---

## Stability

The stable Python API of 3.x consists of two namespaces:

- **`viralscan`**: `open_run`, `Run`, `ViralScanError`, `references`, `__version__`
- **`viralscan.references`**: `build_combined_reference`, `fetch_host_cdna`,
  `fetch_reference`, `fetch_viral_data`, `ensure_viral_data`, `cache_valid`

Each name is in its module's `__all__`, and changes follow the deprecation rule in
[release policy](release_policy.md): a `FutureWarning` naming the replacement and at
least one MINOR release before removal.

---

## Common imports

```python
from viralscan import Run, ViralScanError, open_run, references
```

---

## Reading and analyzing a finished run

### `open_run`

```python
def open_run(path: str | os.PathLike[str], sample: str | None = None) -> Run: ...
```

Opens a finished ViralScan run root (the `-o` directory) or a single sample directory.
When a run root contains multiple samples, pass `sample="name"`. Raises `ValueError`
if the directory is missing, incomplete, or ambiguous.

```python
from viralscan import open_run

run = open_run("output/")
manifest = run.manifest()
summary = run.summary(core=True)
cells = run.cells(called_only=True)
adata = run.adata()
```

### `Run`

One sample of a finished run, returned by `open_run()`. Attributes: `root` (`Path`),
`sample_dir` (`Path`), and `sample` (`str`).

| Method | Returns | Description |
|--------|---------|-------------|
| `run.manifest()` | `dict[str, Any]` | `run_manifest.json` (options, versions, fingerprints). |
| `run.summary(core=False)` | `pandas.DataFrame` | `results/viral_summary.tsv` (`core=True` reads the 12-column `viral_summary_core.tsv`). |
| `run.cells(called_only=False)` | `pandas.DataFrame` | `results/per_cell_viral.tsv` (`called_only=True` keeps called cells only). |
| `run.adata()` | `anndata.AnnData` | `adata_multimap.h5ad`, falling back to `adata.h5ad`. |
| `run.enrichment(cell_types, *, viruses=None, group_by_virus=None, min_molecules=None, write=False)` | `pandas.DataFrame` | One-sided Fisher exact test + BH FDR per virus × cell type using the run's `virus_identity.tsv` and recorded `infected_min_molecules` threshold. Tests the viruses the run marks as detected; `viruses=` or `group_by_virus=` replaces that list. `write=True` writes `posthoc/enrichment/cell_type_enrichment.tsv` and never changes `results/`. |
| `run.extract_reads(viruses, out_dir, *, cores=4, viral_fasta=None, host_fasta=None)` | `dict[str, VirusReads]` | Extracts reads supporting one or more detected viruses into `out_dir`. |

#### Cell-type enrichment example

`cell_types.csv` must contain `barcode` and `cell_type` columns:

```text
barcode,cell_type
AAACCCAAGAGT-1,T cell
AAACCCAGTGCA-1,Monocyte
```

```python
from viralscan import open_run

run = open_run("output/sample_A")
df = run.enrichment("cell_types.csv", write=True)
print(df.sort_values("padj").head())
```

Returned columns: `virus`, `cell_type`, `n_infected`, `n_total`, `pct`, `OR`, `pvalue`, `padj`.

#### Read extraction example

```python
from viralscan import open_run

run = open_run("output/sample_A")
reads = run.extract_reads("Epstein-Barr virus", out_dir="ebv_reads")
```

---

## Reference building and downloads (`viralscan.references`)

### `references`

All reference-fetching, index-building, and viral panel cache helpers live under
`viralscan.references`.

### `fetch_viral_data`

```python
def fetch_viral_data(
    cache_dir: str | pathlib.Path | None = None,
    *,
    archive_url: str | None = None,
    expected_sha256: str | None = None,
    force: bool = False,
) -> pathlib.Path: ...
```

Downloads the bundled viral GTF archive from Zenodo (equivalent to `viralscan data fetch`)
and returns the unpacked cache directory.

### `ensure_viral_data`

```python
def ensure_viral_data(cache_dir: str | pathlib.Path | None = None) -> pathlib.Path: ...
```

Returns the cached viral GTF directory or raises `ViralScanDataError` if missing.

### `cache_valid`

```python
def cache_valid(cache_dir: str | pathlib.Path | None = None) -> bool: ...
```

Returns `True` when the cached viral GTF directory is populated and passes integrity checks.

### `fetch_reference`

```python
def fetch_reference(
    accessions: Iterable[str],
    out_dir: str | os.PathLike[str],
    *,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
) -> tuple[pathlib.Path, pathlib.Path]: ...
```

Downloads viral FASTA and GTF records from NCBI for one or more nucleotide accessions.

### `fetch_host_cdna`

```python
def fetch_host_cdna(
    species: str,
    out_dir: os.PathLike[str] | str,
    *,
    cache_dir: os.PathLike[str] | str | None = None,
    ensembl_release: int | None = None,
) -> tuple[pathlib.Path, pathlib.Path]: ...
```

Downloads Ensembl host cDNA FASTA and GTF for `species` (for example `"human"` or `"mouse"`).

### `build_combined_reference`

```python
def build_combined_reference(
    host_species: str,
    virus_accessions: Iterable[str],
    out_dir: os.PathLike[str] | str,
    *,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: os.PathLike[str] | str | None = None,
    run_kb_ref: bool = True,
    include_anellovirus: bool = False,
    allow_partial_panel: bool = False,
    profile: str = "curated",
    genome_dlist: os.PathLike[str] | str | None = None,
    mask: bool = True,
    ensembl_release: int | None = None,
    strict_reference: bool = False,
    cores: int | None = None,
) -> dict[str, pathlib.Path | None]: ...
```

Builds a combined host + viral kallisto reference (equivalent to `viralscan build ref`).

```python
from viralscan import references

references.fetch_viral_data()
built = references.build_combined_reference(
    host_species="human",
    virus_accessions=["NC_045512.2"],
    out_dir="ref/",
    cores=8,
)
print(built["index"], built["t2g"])
```

---

## Errors

### `ViralScanError`

```python
class ViralScanError(Exception): ...
```

Base exception for all user-facing ViralScan failures (invalid inputs, missing tools,
failed downloads, schema mismatches).

---

## Signatures (autodoc)

Generated from the docstrings of the stable modules; the sections above carry worked
examples.

### Run facade

```{eval-rst}
.. autofunction:: viralscan.open_run
.. autoclass:: viralscan.Run
   :members:
```

### References

```{eval-rst}
.. autofunction:: viralscan.references.build_combined_reference
.. autofunction:: viralscan.references.fetch_host_cdna
.. autofunction:: viralscan.references.fetch_reference
.. autofunction:: viralscan.references.fetch_viral_data
.. autofunction:: viralscan.references.ensure_viral_data
.. autofunction:: viralscan.references.cache_valid
```

### Errors

```{eval-rst}
.. autoclass:: viralscan.ViralScanError
```
