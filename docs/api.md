# Python API

Import ViralScan as:

```python
import viralscan
```

This page documents the stable 1.x Python API for inspecting completed runs,
performing downstream cell-type enrichment and coinfection analyses, and
constructing combined host–viral references in notebooks or scripts. End-to-end
FASTQ processing is provided by the `viralscan` command-line interface
([CLI reference](cli_reference.md)).

:::{note}
Internal modules—including `viralscan._internal.*` (such as
`viralscan._internal.scripts.*`, `viralscan._internal.compute`,
`viralscan._internal.enrichment`, and `viralscan._internal.reads`) and any
identifier starting with `_`—are internal workflow implementation details and
are not part of the stable 1.x Python API.
:::

---

## Stability

The stable Python API comprises two namespaces:

- **`viralscan`**: `open_run`, `open_runs`, `list_samples`, `Run`, `RunOpenError`, `ViralScanDataError`, `ViralScanError`, `references`, `__version__`
- **`viralscan.references`**: `build_combined_reference`, `fetch_host_cdna`,
  `fetch_reference`, `fetch_viral_data`, `ensure_viral_data`, `cache_valid`, `install_tchem`

Every public symbol is exported in its module's `__all__`, and breaking changes
follow the deprecation policy in [release policy](release_policy.md): a
`FutureWarning` naming the replacement is emitted for at least one MINOR
release before removal.

---

## Common imports

```python
from viralscan import (
    Run,
    RunOpenError,
    ViralScanDataError,
    ViralScanError,
    list_samples,
    open_run,
    open_runs,
    references,
)
```

---

## Reading and analyzing a finished run

### `open_run`

```python
def open_run(path: str | os.PathLike[str], sample: str | None = None) -> Run: ...
```

Opens a completed ViralScan run root (the `-o` directory) or an individual sample
directory. When a run root contains multiple samples, specify `sample="name"`.
Raises `RunOpenError` (a subclass of `ValueError`) if the directory is missing,
incomplete, or ambiguous.

```python
from viralscan import open_run

run = open_run("output/")
manifest = run.manifest()
summary = run.summary(core=True)
cells = run.cells(called_only=True)
adata = run.adata()
```

### `list_samples`

```python
def list_samples(path: str | os.PathLike[str]) -> list[str]: ...
```

Returns sorted sample names in a completed run root, or `[sample]` when passed a
single sample directory. Raises `RunOpenError` if the path is missing, incomplete,
or contains no samples.

### `open_runs`

```python
def open_runs(path: str | os.PathLike[str]) -> dict[str, Run]: ...
```

Opens every sample in a completed run root in read-only mode, returning
`{sample_name: Run}`.

### `Run`

Represents a single sample from a completed run, returned by `open_run()` or
`open_runs()`. Attributes: `root` (`Path`), `sample_dir` (`Path`), `sample`
(`str`), and `report_path` (`Path`).

| Method | Returns | Description |
|--------|---------|-------------|
| `run.manifest()` | `dict[str, Any]` | `run_manifest.json` containing run options, software versions, input fingerprints, and `modality`. |
| `run.modality` | `str` (property) | `'scrna'` for single-cell RNA-seq runs or `'bulk'` for `viralscan bulk` runs. |
| `run.status()` | `list[dict[str, Any]]` | Recorded post-hoc analysis attempts for this sample, ordered from oldest to most recent. |
| `run.summary(core=False)` | `pandas.DataFrame` | `results/viral_summary.tsv`; pass `core=True` to read the 12-column `viral_summary_core.tsv`. |
| `run.detected(core=True)` | `pandas.DataFrame` | Subset of `run.summary(core=core)` where `detected` evaluates to true. |
| `run.viral_genes()` | `pandas.DataFrame` | `results/viral_genes.tsv`: expressed viral genes with `est_counts`, `tpm`, and `rpm` (`viralscan bulk` runs). |
| `run.cells(called_only=False)` | `pandas.DataFrame` | `results/per_cell_viral.tsv`; pass `called_only=True` to retain called cells only. |
| `run.called_cells()` | `pandas.DataFrame` | `results/called_cells.tsv`: barcodes retained as called cells. |
| `run.sensitivity()` | `pandas.DataFrame` | `results/sensitivity.tsv`: per-virus detection sensitivity and 95% limit-of-detection (LOD95) estimates. |
| `run.multimap_evidence()` | `pandas.DataFrame` | `results/multimap_evidence.tsv`: breakdown of uniquely aligned versus allocated multimapping molecules. |
| `run.count_audit()` | `pandas.DataFrame` | `results/count_audit.tsv`: molecule conservation and barcode-resolution audit. |
| `run.virus_identity()` | `pandas.DataFrame` | `results/virus_identity.tsv`: gene-to-virus identity and taxonomic lineage table. |
| `run.adata()` | `anndata.AnnData` | `intermediate/kb-python/counts_unfiltered/adata_multimap.h5ad`, falling back to `adata.h5ad` (and legacy v1–v3 `kb-python/` paths). |
| `run.programs(*, per_cell=False, output=None)` | `pandas.DataFrame` | `gene_program_summary.tsv` (or `gene_program_cells.tsv` when `per_cell=True`) from `posthoc/programs/`, falling back to legacy `posthoc/programs/results/` and inline `results/` paths. |
| `run.host_response(*, virus=None, kind="status", output=None)` | `pandas.DataFrame \| dict[str, Any]` | `hostresponse_status.tsv`, `hostresponse_manifest.json`, `<safe_virus>_cv_summary.tsv`, or `<safe_virus>_differential.csv` from `posthoc/hostresponse/` (or inline `results/hostresponse/`). |
| `run.discovery(*, kind="candidates", output=None)` | `pandas.DataFrame` | `candidates.tsv`, `candidate_states.tsv`, `taxonomy.tsv`, or `evidence.tsv` from `posthoc/discovery/`. |
| `run.translated(*, called_only=True, output=None)` | `dict[str, Any]` | `summary.cells.json` (or `summary.all.json` when `called_only=False`) from `posthoc/translated/`. |
| `run.evidence(virus, *, output=None)` | `pandas.DataFrame` | `interpretation_flags.tsv` from `posthoc/evidence/<virus>/` (accepts raw virus names or slugified directory names). |
| `run.enrichment(cell_types, *, viruses=None, min_molecules=None, write=False)` | `pandas.DataFrame` | One-sided Fisher exact test with Benjamini–Hochberg (BH) FDR adjustment per virus × cell-type pair, using `virus_identity.tsv` and the recorded `infected_min_molecules` threshold. Tests viruses marked as detected unless restricted or overridden via `viruses=`. Setting `write=True` writes `posthoc/enrichment/cell_type_enrichment.tsv` without modifying `results/`. |
| `run.coinfection(*, kind="pairs", called_only=True, detected_only=True, exclude_contaminants=True, exclude_bleed=True, viruses=None, min_viruses=2, write=False)` | `pandas.DataFrame` | Single-cell viral coinfection analysis from `results/per_cell_viral.tsv` and `results/viral_summary.tsv`. With `kind="pairs"`, computes pairwise overlap, Jaccard similarity, two-sided Fisher exact odds ratio and p-value, BH FDR (`padj`), `sibling_bleed_warning`, `same_genus`, and `same_family`; with `kind="cells"`, lists barcodes carrying `>= min_viruses` distinct viruses. Excludes viruses with `role=contaminant` or flagged as `possible_em_bleed` by default. Setting `write=True` writes `posthoc/coinfection/coinfection_{pairs,cells}.tsv` without modifying `results/`. |
| `run.extract_reads(viruses, out_dir=None, *, cores=4, viral_fasta=None, host_fasta=None)` | `dict[str, VirusReads]` | Extracts reads supporting one or more detected viruses; defaults to writing under `<sample>/posthoc/evidence/`. |

For bulk RNA-seq runs (`run.modality == "bulk"`), `manifest()`, `status()`, `summary()`, `detected()`,
`viral_genes()`, `sensitivity()`, `virus_identity()`, `evidence()`, and `report_path` operate as described above.
Single-cell-only methods (`cells()`, `called_cells()`, `adata()`, `multimap_evidence()`,
`count_audit()`, `programs()`, `host_response()`, `discovery()`, `translated()`, `enrichment()`,
`coinfection()`, and `extract_reads()`) raise `RunOpenError`.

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

#### Coinfection example

```python
from viralscan import open_run

run = open_run("output/sample_A")
pairs = run.coinfection()                 # pairwise co-occurrence + two-sided Fisher + BH FDR
cells = run.coinfection(kind="cells")     # barcodes with >= 2 distinct viruses
```

`kind="pairs"` columns: `virus_a`, `virus_b`, `n_coinfected`, `n_a`, `n_b`, `n_total`,
`pct_a_with_b`, `pct_b_with_a`, `jaccard`, `expected_coinfected`, `OR`, `pvalue`, `padj`,
`sibling_bleed_warning`, `same_genus`, `same_family`. `kind="cells"` columns: `barcode`,
`n_viruses`, `viruses`, `total_viral_molecules`, `is_called_cell`. Pass `exclude_bleed=False`,
`exclude_contaminants=False`, or an explicit `viruses=[...]` list to inspect bleed-flagged
sibling viruses or vector contaminants; verify any `same_genus == True` pair at divergent loci
using `viralscan evidence run`.

#### Read extraction example

```python
from viralscan import open_run

run = open_run("output/sample_A")
reads = run.extract_reads("Epstein-Barr virus", out_dir="ebv_reads")
```

---

## Reference building and downloads (`viralscan.references`)

### `references`

Helper functions for reference retrieval, index construction, and viral panel
cache management are grouped under `viralscan.references`.

### `fetch_viral_data`

```python
def fetch_viral_data(
    cache_dir: str | pathlib.Path | None = None,
    *,
    force: bool = False,
) -> pathlib.Path: ...
```

Downloads the bundled viral GTF archive from GitHub Releases (`viral-panel-v3.0`),
equivalent to `viralscan data fetch`, and returns the unpacked cache directory.

### `ensure_viral_data`

```python
def ensure_viral_data(cache_dir: str | pathlib.Path | None = None) -> pathlib.Path: ...
```

Returns the cached viral GTF directory, or raises `ViralScanDataError` if the cache is absent.

### `cache_valid`

```python
def cache_valid(cache_dir: str | pathlib.Path | None = None) -> bool: ...
```

Returns `True` when the cached viral GTF directory is populated and passes integrity verification.

### `install_tchem`

```python
def install_tchem(
    prefix: os.PathLike[str] | str | None = None,
    *,
    target: str | None = None,
) -> pathlib.Path: ...
```

Installs the pinned `tchem` chemistry-detection binary into `<prefix>/opt/tchem`
and creates a symlink at `<prefix>/bin/tchem` (equivalent to
`viralscan data install-tchem`). `prefix` defaults to `$CONDA_PREFIX` or
`sys.prefix`.

### `fetch_reference`

```python
def fetch_reference(
    accessions: str | Iterable[str],
    out_dir: str | os.PathLike[str] = "viralscan_ncbi_ref",
    *,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
    output: str | os.PathLike[str] | None = None,
) -> tuple[pathlib.Path, pathlib.Path]: ...
```

Downloads viral FASTA and GTF annotation records from NCBI for one or more nucleotide accessions.

### `fetch_host_cdna`

```python
def fetch_host_cdna(
    species: str,
    out_dir: os.PathLike[str] | str = "viralscan_host_ref",
    *,
    cache_dir: os.PathLike[str] | str | None = None,
    ensembl_release: int | None = None,
) -> tuple[pathlib.Path, pathlib.Path]: ...
```

Downloads Ensembl host cDNA FASTA and GTF annotation files for `species` (for example, `"human"` or `"mouse"`).

### `build_combined_reference`

```python
def build_combined_reference(
    host_species: str,
    virus_accessions: Iterable[str],
    out_dir: os.PathLike[str] | str,
    *,
    cores: int | None = None,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: os.PathLike[str] | str | None = None,
    ensembl_release: int | None = None,
    include_anellovirus: bool = False,
) -> dict[str, pathlib.Path | None]: ...
```

Builds a combined host-and-viral kallisto reference index (equivalent to `viralscan build ref`).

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

Base exception for all user-facing ViralScan errors (invalid inputs, missing
external tools, failed downloads, and schema mismatches).

### `RunOpenError`

```python
class RunOpenError(ViralScanError, ValueError): ...
```

Raised when `open_run()` cannot open a run or sample directory because it is
missing, incomplete, or ambiguous.

### `ViralScanDataError`

```python
class ViralScanDataError(ViralScanError, RuntimeError): ...
```

Raised when the external viral annotation panel (`viralscan data fetch`) is
missing, incomplete, or fails checksum verification.

---

## Signatures (autodoc)

Auto-generated from the docstrings of the stable modules; the sections above
provide worked usage examples.

### Run facade

```{eval-rst}
.. autofunction:: viralscan.open_run
.. autofunction:: viralscan.open_runs
.. autofunction:: viralscan.list_samples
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
.. autofunction:: viralscan.references.install_tchem
```

### Errors

```{eval-rst}
.. autoclass:: viralscan.ViralScanError
.. autoclass:: viralscan.RunOpenError
.. autoclass:: viralscan.ViralScanDataError
```
