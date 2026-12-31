# CLI map

`viralscan <subcommand> --help` is authoritative and self-documenting; check it before
guessing a flag. Verbs are two words (`rerun multimap`, `check run`), except `run`, `bulk`,
`status` and `demo`.

| Verb | Does |
|---|---|
| `run` | Quantify viral load from paired single-cell FASTQ samples |
| `bulk` | Quantify viral load from paired-end or single-end bulk RNA-seq FASTQ samples (experimental) |
| `status` | List the post-hoc steps already run on a completed run |
| `demo` | Run the bundled tiny dataset and check it against pinned digests |
| `data fetch` | Download the viral annotation panel from GitHub Releases |
| `data fetch-sra` | Resolve an SRA, ENA or GEO accession and download reads |
| `data install-tchem` | Install the pinned chemistry-detection binary |
| `build ref` | Build a combined host plus virus kallisto reference |
| `build star-index`, `build translated-index` | STAR index; translated-search protein index |
| `evidence run` | Trace and extract the reads behind viral calls, align competitively |
| `evidence plot` | Plot molecule-level host versus virus alignments |
| `rerun multimap` | Switch multimapping method on a finished run **without redoing `kb count`** |
| `rerun programs` | Re-score gene programmes on a completed run |
| `rerun hostresponse` | Host-response analysis on a completed run |
| `discover run` | Kraken2 taxonomic discovery on a completed run |
| `discover collapse`, `discover states`, `discover translated` | Project a discovery to species, genus or family; assign candidate states; six-frame translated protein search |
| `check chemistry` | Diagnose bulk versus single-cell, chemistry, 3-prime versus 5-prime, strand |
| `check whitelist` | Check barcode whitelist and chemistry compatibility |
| `check env` | Check Python and full-workflow dependencies |
| `check run` | Validate v3 schemas and count invariants on a finished run |

## Quantification

```bash
viralscan build ref --host human --virus-accessions NC_045512.2 -o ref/ --ncbi-email you@example.org
viralscan run -t ref/t2g.txt -i ref/index.idx -o output/ --strand auto --r1 S_R1.fastq.gz --r2 S_R2.fastq.gz
viralscan check run --run-dir output/
```

Three ways to supply a reference to `run`: a prebuilt index (`-t` and `-i`), FASTA plus GTF
(`--reference --fasta --gtf`), or NCBI accessions (`--ncbi-accession`, fetched and built).
Comma-separated `--r1` and `--r2` lists process several samples; the sample directory name
is the R1 filename up to the first underscore. For bulk RNA-seq (paired-end or
single-end), use `viralscan bulk`, which reuses the same combined host + virus index
and writes `viral_summary.tsv`, `viral_genes.tsv`, `sensitivity.tsv`, `report.html`,
and optional competitive `minimap2` read evidence (`--evidence`).

Options whose values the downstream tables depend on, and which are recorded in
`run_manifest.json` under `options`: `--multimap-method` (default
`host-conservative-em-cell-af`, alias `conservative-em`; internal EM convergence
tolerance `1e-4`), `--infected-min-molecules` (default `2.0`),
`--detection-min-cells` (default `1`), `--detection-threshold` (default `1`),
`--cell-calling` (default `auto`), `--min-counts` (UMAP QC default `500`),
`--host-h5ad` (host-response runs depth-matched by default; use `viralscan rerun hostresponse`
with `--no-depth-match` to disable), `--host-filter`, `--cell-type-labels`,
`--gene-programs` (KSHV uses the load-aware `betabinomial` mixed veto by default),
`--umap`, `--anello-align`, `--star-confirm`, `--scautoqc`. For `viralscan bulk`, the
default detection gate is `--min-counts 10.0 --min-genes 1 --min-rpm 0.5`.

## Post-hoc verbs

They never modify the primary `results` tables. Each writes under a `posthoc` directory of
the run or sample unless `--output` is given, and each records an attempt that
`viralscan status --run-dir RUN` and `Run.status()` list.

```bash
viralscan rerun multimap --run-dir out/ --multimap-method conservative
viralscan evidence run --run-dir out/ --sample S1 --virus EBV --viral-fasta viruses.fa --host-fasta GRCh38.fa
viralscan status --run-dir out/
```

`rerun multimap` accepts `conservative-em`, `conservative`, `em` and `equal`. Switching to
`conservative` or `equal` is instant because those layers are already stored in the multimap
h5ad; `em` and `conservative-em` reprocess the BUS file but still skip `kb count`. Detection
and UMAP are regenerated in the new result directory, which by default is the run's
`posthoc` directory under `multimap_<method>`; host-response analyses must be rerun
separately.

`check run` verifies schemas, count invariants, the completion marker, the run fingerprint
and artifact hashes. A missing `run_complete.json` is an error for runs whose manifest sets
`completion_marker`, otherwise a warning.
