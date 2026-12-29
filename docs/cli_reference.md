# CLI Reference

Run `viralscan --help` or `viralscan <subcommand> --help` to see options for
the installed version. This page documents the public CLI as of ViralScan
**1.0.0rc1**. Verbs sit in groups (`check`, `discover`, `rerun`, `build`, and a hidden `dev`); `viralscan check --help` lists a group's commands. The old top-level names (`build-ref`, `doctor`, `validate-run`, `hostresponse`, ...) are removed; each now exits 2 and names its replacement (table in {ref}`release policy <upgrading-2x>`). `discover` and `evidence` are group names, so their old flat form gives a usage error. Available subcommands:

<!-- BEGIN GENERATED: subcommands -->

`run`, `bulk`, `status`, `demo`, `data`, `data fetch`, `data fetch-sra`, `data install-tchem`, `evidence`, `evidence run`, `evidence plot`, `check`, `check chemistry`, `check run`, `check env`, `check whitelist`, `discover`, `discover run`, `discover collapse`, `discover states`, `discover translated`, `rerun`, `rerun multimap`, `rerun programs`, `rerun hostresponse`, `build`, `build ref`, `build star-index`, `build translated-index`, `dev`, `dev host-loss`

<!-- END GENERATED -->

---

## `viralscan run` — viral quantification

```
viralscan run [OPTIONS]
```

A bare `viralscan [OPTIONS]` (no subcommand) still runs `run`, with a deprecation warning.

Use this command with paired FASTQ files. ViralScan validates inputs, prepares
or reuses the reference, then dispatches the Snakemake workflow.

For host-aware viral detection, the recommended workflow is to build a combined
host+virus reference with `viralscan build ref`, then pass its `index.idx` and
`t2g.txt` to this command. The default multimapping method is
`conservative-em` (canonical name `host-conservative-em-cell-af`), which keeps host-virus ambiguous EC mass out of
primary viral estimates and shares virus-virus and host-host ambiguous mass by a per-cell EM. This is the
conservative choice for combined host+virus references where
host-virus cross-homology can create candidate evidence. `--multimap-method conservative` keeps the
earlier default (host-virus mass excluded, the rest split equally). Use
`--multimap-method equal` for an explicit equal-allocation comparison, or
`--multimap-method em` for iterated, cell-local allocation. `--multimap-method` shows four options
(`conservative-em`, `conservative`, `em`, `equal`). They are CLI aliases: the parser resolves them to the canonical engine
names `host-conservative-em-cell-af`, `host-conservative`, `em-cell` and `equal`, and run manifests, `config.yaml`, h5ad `uns` and outputs
record only the canonical name. The expert values `unique-weighted`, `sibling-weighted`, `em-global`, `em-cell-af` (a per-cell EM that mirrors the allocation of alevin-fry and simpleaf) (and the
canonical names themselves) are still accepted but not listed. `em-global` can leave a small residue on a gene with zero unique support at extreme count ratios and its tolerance matters; see
[Results](results.md) before using it.

### Input / output

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--output PATH` | `-o` | *(required)* | Root output directory. Each FASTQ pair is written to a sample subdirectory. |
| `--r1 PATHS` | | *(required)* | R1 FASTQ path, or comma-separated R1 paths for multiple samples. |
| `--r2 PATHS` | | *(required)* | R2 FASTQ path, or comma-separated R2 paths matching `--r1`. |

### Reference (choose one of three modes)

| Flag | Short | Description |
|------|-------|-------------|
| `--index PATH` | `-i` | Pre-built kallisto index from `kb ref`. Required in pre-built mode. |
| `--transcripts PATH` | `-t` | `t2g.txt` transcript-to-gene map from `kb ref`. Required in pre-built mode. |
| `--reference` | | Build index from `--fasta` + `--gtf` |
| `--fasta PATH` | | FASTA file(s), comma-separated |
| `--gtf PATH` | | GTF file(s), comma-separated |
| `--ncbi-accession ACC` | | NCBI accession(s), comma-separated; fetch + build |
| `--ncbi-email EMAIL` | | Contact email for NCBI (or `$NCBI_EMAIL`); needed only when a sequence must be downloaded, not for a cache hit |
| `--cache-dir PATH` | | Viral annotation cache root for the bundled panel (`PATH/data/`); read only for an index without a `<index>.build_manifest.json` |

Reference modes are mutually exclusive:

- Pre-built: use `-i` and `-t`.
- FASTA/GTF: use `--reference --fasta ... --gtf ...`.
- NCBI: use `--ncbi-accession ...` and provide an NCBI email.

`--reference`, `--visual` and `--multimapping` take no value: use the `--no-` form to turn
one off. The original single-dash and value forms (`-ref True`, `-v False`, `-mm False`) were
removed in 1.0 and now fail with the replacement named; see {ref}`release policy <upgrading-2x>`.

### Analysis parameters

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--technology STRING` | `-x` | *(detected from the reads)* | Single-cell technology (`kb --list` for all). Without `-x`, the chemistry check picks it from the first 100k R1 reads; `--kb-params auto` also fills it |
| `--whitelist PATH` | `-w` | *(bundled)* | Barcode whitelist file. The STAR host filter (`--host-filter starsolo`) uses it too; without `-w`, named 10x chemistries use the bundled on-list and Drop-seq or custom `bc:umi:seq` geometries pass STAR `None` |
| `--strand {forward,reverse,unstranded,auto}` | | *(required unless tchem confirms 3′)* | Read strandedness passed to `kb count --strand`. Without the flag the run stops and prints `kbparams` advice, unless tchem confirms a 3′ chemistry (a `10x 3'` or `Drop-seq` layout); a confirmed 3′ run then keeps `unstranded` under the pinned kallisto. 10x 5′ libraries need `reverse` or `unstranded` (F-020). On `--resume` the check is skipped when the manifest records a strand or kb already finished. `auto` (opt-in) pilots all three on the first 1M read pairs per sample and picks `reverse` or `forward` if it keeps ≥0.8 of the unstranded pseudoalignment rate (larger ratio wins, tie → `unstranded`), else `unstranded`; recorded as `strand_inference` in `run_manifest.json` and reused on `--resume` |
| `--cores N` | `-c` | `6` | CPU cores |
| `--multimapping` / `--no-multimapping` | | on | Multimapping correction |
| `--multimap-method METHOD` | | `host-conservative-em-cell-af` | Multimapper allocation: `conservative-em` (the default), `conservative`, `em`, or `equal` |
| `--multimap-pseudocount FLOAT` | | `1.0` | Positive pseudocount for `unique-weighted` |
| `--multimap-em-max-iter N` | | `100` | Maximum iterations for `em-global`, `em-cell` or `em-cell-af` |
| `--multimap-em-tol FLOAT` | | `1e-4` | Convergence tolerance for `em-global`, `em-cell` or `em-cell-af` (per-gene change in molecules for `em-cell-af`) |
| `--multimap-af-small-thresh N` | | off | `em-cell-af` and the default `host-conservative-em-cell-af` (its fitted classes): a cell with fewer than `N` molecules is not fitted and its ambiguous molecules split equally (alevin-fry `--small-thresh` analogue; opt-in) |
| `--multimap-af-resolution {cb-umi,parsimony}` | | *(unset = `cb-umi`)* | Molecule resolution of `em-cell-af` and the default `host-conservative-em-cell-af`. `parsimony` ports alevin-fry's per-cell UMI graph (explore option; see the counting contract) |
| `--cell-calling METHOD` | | `auto` | `auto`, `emptydrops`, `external`, `knee`, or `none`; `auto` uses an external list when supplied and otherwise EmptyDrops on the host transcriptome only (needs R with DropletUtils; `Rscript` on `PATH`). `knee` is sensitivity-only and not for reported numbers: on real libraries it lands at the 10-molecule floor and calls empty droplets as cells |
| `--called-cells-file PATH` | | *(none)* | External called-cell barcodes used by `auto` or required by `external` |
| `--umap` | | off | Generate UMAP plot |
| `--visual` / `--no-visual` | | on | Generate visualisations |
| `--host-filter ALIGNER` | | *(none)* | Optional irreversible host subtraction before quantification. V3 supports `starsolo` only. |
| `--host-index PATH` | | *(none)* | Required with `--host-filter`; a full-host-genome STAR index directory. |
| `--host-filter-star-params SET` | | `pinned` | STAR filter parameters for `--host-filter starsolo`: `pinned` or `star-default` (STAR's own defaults). |
| `--star-confirm` / `--no-star-confirm` | | off | STARsolo confirmation arm: align the host-filtered reads to a host+virus STAR index and add `star_*` support columns to `viral_summary.tsv` plus `results/star_support_by_virus.tsv`. Labels only; no call changes. Requires `--host-filter starsolo`, `--star-hostvirus-index`, and STAR and samtools on `PATH` |
| `--star-hostvirus-index DIR` | | *(none)* | Index directory from `viralscan build star-index` (must hold `star_hostvirus_index.json`); required by `--star-confirm` |
| `--read-filter MODE` | | `off` | Read-artefact filter before `kb count` (DEF-01): `off` or `artefact`. Drops TSO/reagent chimeras and reads with no complex body; also drops low-complexity viral reads. |

### Detection thresholds

| Flag | Default | Description |
|------|---------|-------------|
| `--detection-threshold N` | `1` | Min estimated viral molecules summed over the **called cells** for a virus to pass the detection gate; molecules in non-called barcodes are reported as `background_molecules` |
| `--detection-min-cells N` | `1` | Distinct called cells that must be infected for a virus to pass the gate. Viruses seen only in the all-barcode screen stay in `viral_summary.tsv` as candidates (`detected` = False). With `--cell-calling none` every barcode counts as called |
| `--infected-min-molecules X` | `2.0` | A cell is infected for a virus when its summed allocated molecules reach X (one rule for detection, enrichment and the UMAP). Cells with 0 < weight < X are counted in `infected_subthreshold_cells`, not dropped |
| `--hostresponse-min-molecules N` | `10` | Per-cell positive label for host-response (the sample gate stays `--detection-threshold`) |
| `--gene-programs` / `--no-gene-programs` | off | Second layer: for viruses already detected, infer the viral gene programme (latent vs productive) per cell and write `results/gene_program_summary.tsv` + `results/gene_program_cells.tsv` |
| `--program-min-breadth N` | `2` | Distinct non-overlapping overlap groups required before a program is called. Counted in overlap groups rather than genes because herpesvirus latent and lytic ORFs share exonic sequence; a per-gene comparison gives a latent:lytic ratio of 1.15 in a latently-infected cell line. Must be >= 1 |
| `--cell-type-labels PATH` | *(none)* | CSV with `barcode,cell_type` columns for per-virus cell-type enrichment |

### Host-response analysis (optional)

Associate viral presence with host gene expression by providing a host h5ad.
When `--host-h5ad` is supplied, ViralScan trains per-virus L2 logistic
regression models (Luebbert et al. 2025) and runs a randomized Lasso selection-frequency
ranking (uncalibrated); results are written to `<output>/results/hostresponse/`. Pathway enrichment
requires `pip install "viralscan[enrichment]"`.

| Flag | Default | Description |
|------|---------|-------------|
| `--host-h5ad PATH` | *(none)* | Host gene-expression h5ad (cells × genes). Triggers host-response analysis when provided. Only the run's called cells (`results/called_cells.tsv`) are used. |
| `--hostresponse-n-seeds N` | `6` | Number of random seeds for the multi-seed L2 regression |
| `--hostresponse-n-stab-iter N` | `100` | Iterations for randomized Lasso stability selection |
| `--hostresponse-use-hvg` / `--no-hostresponse-use-hvg` | on | Use highly variable genes as features (disable to use all genes) |
| `--hostresponse-depth-match` / `--no-hostresponse-depth-match` | on | Restrict host-response modelling to a coarsened-exact depth-matched cohort (`--no-hostresponse-depth-match` to disable) |
| `--hostresponse-stab-min-prob PROB` | `0.6` | Min selection probability to call a gene stably associated |
| `--hostresponse-top-n-genes N` | `50` | Top N stable genes to pass to pathway enrichment |
| `--enrichment` | off | Run pathway enrichment via gget (requires `viralscan[enrichment]`) |
| `--enrichment-db DB` | `GO_Biological_Process_2023` | gget.enrichr database |

### UMAP / QC parameters

These flags affect only the optional `--umap` workflow.

| Flag | Default | Description |
|------|---------|-------------|
| `--min-counts N` | `500` | Min selected-method molecule estimate per cell (UMAP QC) |
| `--min-genes N` | `200` | Min detected genes per cell (UMAP QC) |
| `--hvg-min-mean X` | `0.0125` | Scanpy highly-variable-gene `min_mean` |
| `--hvg-max-mean X` | `3.0` | Scanpy highly-variable-gene `max_mean` |
| `--hvg-min-disp X` | `0.5` | Scanpy highly-variable-gene `min_disp` |
| `--umap-n-neighbors N` | `15` | Neighbor count for Scanpy graph construction |

### Verbosity

| Flag | Description |
|------|-------------|
| `--verbose` | Enable DEBUG-level logging |
| `--quiet` | Suppress INFO; show warnings and errors only |

### Output reuse and safety

The default mode refuses a non-empty output directory. Reuse must be explicit:

| Flag | Behavior |
|------|----------|
| `--resume` | Resume only when the existing `run_manifest.json` fingerprint exactly matches the current invocation and input bytes, and the run was made by the same ViralScan version |
| `--force` | Replace only the resolved output target after an explicit confirmation |
| `--yes`, `-y` | Answer the `--force` confirmation, and the `--reference` prompt that asks whether to continue when `-i`/`-t` are also given (they are ignored; the reference is built into the output directory). It does not imply `--force` or `--resume`. Without a terminal and without `--yes`, that prompt is an error, not a hang |

`--resume` and `--force` are mutually exclusive. A missing manifest or
fingerprint mismatch makes resume fail without changing the output directory, and
the error lists the options and input files that differ (for example
`Options that differ: --strand.`).

The fingerprint covers the input bytes, not just their paths: the FASTQs, `-t`, `-i`,
`-w`, `--gtf`, `--fasta`, `--called-cells-file`, `--positive-control-receipt`, and also the
STAR host index directory (`--host-index`, hashed as a directory), `--host-h5ad`,
`--cell-type-labels`, `--host-fasta` and `--viral-fasta`. For `--ncbi-accession` runs the sha256 of the
fetched NCBI FASTA and GTF is recorded in the manifest after the fetch, and `--resume`
refuses a run whose accession now returns different bytes. A run that used any of these
newer inputs and was started on an earlier version has no matching fingerprint: finish it
with `--force` rather than `--resume`. Plain runs that use none of them keep their
fingerprint. `--ncbi-email` and `--ncbi-api-key` are not recorded in the manifest.

---

## `viralscan bulk` — bulk RNA-seq viral quantification

```
viralscan bulk [OPTIONS]
```

Quantify viral RNA from paired-end or single-end bulk RNA-seq FASTQs using ViralScan's
combined host + virus kallisto index (`index.idx` and `t2g.txt` from `viralscan build ref`).
Aggregates kallisto transcript `est_counts` and `tpm` to gene and virus level via
`VirusIdentityTable`, computes fragment-level Poisson LOD95 sensitivity (`sensitivity.tsv`),
and writes `viral_summary.tsv`, `viral_summary_core.tsv`, `viral_genes.tsv`,
`combined_summary.tsv`, `summary.txt`, `report.html`, `run_manifest.json` (`modality: "bulk"`),
and `run_complete.json`. Passing `--evidence` runs two-stage competitive `minimap2` viral-vs-host
alignment per detected virus (writing `viral_reads.bam`, `fragment_verdicts.tsv`, `coverage.tsv`,
`alignment_qc.tsv`, and `interpretation_flags.tsv` under `<sample>/posthoc/evidence/<virus>/`).

<!-- BEGIN GENERATED: bulk -->

| Flag | Default | Help |
|------|---------|------|
| `-o, --output DIR` | *required* | Output run directory. |
| `-i, --index IDX` | *required* | Combined kallisto index. |
| `-t, --transcripts T2G` | *required* | Transcript-to-gene (t2g) map. |
| `--gtf GTF` | *(none)* | Viral panel GTF (optional when index build manifest is present). |
| `--r1 FASTQ` | *(none)* | R1 (or single-end) FASTQ file. |
| `--r2 FASTQ` | *(none)* | R2 FASTQ file (paired-end). |
| `--sample NAME` | *(none)* | Sample name (single-sample). |
| `--samplesheet TSV` | *(none)* | Multi-sample TSV/CSV with columns: sample, r1[, r2]. |
| `--single` | `False` | Single-end bulk RNA-seq (uses --fragment-length and --fragment-sd). |
| `--fragment-length BP` | `200.0` | Estimated mean fragment length for --single. Default: 200.0. |
| `--fragment-sd BP` | `20.0` | Estimated fragment length SD for --single. Default: 20.0. |
| `--strand STRAND` | `unstranded` | Library strandedness for kallisto quant. Default: unstranded. |
| `-c, --cores N` | `4` | CPU threads. Default: 4. |
| `--min-counts N` | `10.0` | Minimum kallisto est_counts for detected=True. Default: 10.0. |
| `--min-genes N` | `1` | Minimum expressed viral genes for detected=True. Default: 1. |
| `--min-rpm N` | `0.5` | Minimum viral reads-per-million pseudoaligned fragments (RPM) for detected=True (scales with sequencing depth). Default: 0.5. |
| `--force` | `False` | Overwrite an existing ViralScan bulk output directory (requires run_manifest.json). |
| `--evidence` | `False` | Run competitive minimap2 viral-vs-host read evidence on detected viruses. |
| `--viral-fasta FASTA` | *(none)* | Viral reference FASTA for --evidence (auto-discovered beside --index if omitted). |
| `--host-fasta FASTA` | *(none)* | Host genome FASTA for competitive --evidence alignment. |
| `--evidence-max-viruses N` | `10` | Maximum detected viruses to validate with --evidence per sample. Default: 10. |
| `--verbose` | `False` | Enable DEBUG logging. |
| `--quiet` | `False` | Suppress INFO logging. |

<!-- END GENERATED -->

Example:

```bash
viralscan bulk \
  -i ref_human_virus/index.idx -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  -o bulk_out/ --cores 4
```

---

## `viralscan build ref` — reference builder

```
viralscan build ref [OPTIONS]   # --cores N bounds kb ref / minimap2 / cd-hit-est (unset: legacy 8 / 3 / all CPUs)
```

Build a combined host + virus kallisto reference without running a full
analysis. The command downloads the host cDNA FASTA/GTF from Ensembl, viral
FASTA/GTF from NCBI, concatenates them, and runs `kb ref` unless
`--no-kb-ref` is supplied. This is the preferred host-aware setup for routine
runs.

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--host SPECIES` | | *(none)* | Host species (see `--list-species`) |
| `--virus-accessions ACC [ACC ...]` | | *(none)* | One or more NCBI accessions separated by spaces |
| `--profile PROFILE` | | `curated` | Frozen profile label: `curated` or explicitly requested `broad-discovery` |
| `--output PATH` | `-o` | `viralscan_ref` | Output directory |
| `--ensembl-release N` | | *(current release)* | Pin the Ensembl release of the host cDNA FASTA/GTF (for example `116`). Without it the current release is read from `ftp.ensembl.org/pub/VERSION`; if that cannot be reached the build stops and asks for a pin instead of silently using an old release. The cache is keyed by release (`<cache>/ensembl/<species>/release-N/`), so two releases never share a file |
| `--ncbi-email EMAIL` | | *(none)* | Contact email for NCBI (needed only when a sequence has to be downloaded, not for a cache hit) |
| `--ncbi-api-key KEY` | | *(none)* | NCBI API key |
| `--cache-dir PATH` | | `~/.cache/viralscan/` | Download cache root |
| `--no-kb-ref` | | off | Stop after writing FASTA + GTF; skip `kb ref` |
| `--genome-dlist FASTA` | | *(none)* | Full host genome used as kallisto D-list and for raw viral host-homology measurements; requires minimap2. **See the warning below — measured to be the weakest of the three host-control options** |
| `--anellovirus` / `--no-anellovirus` | | off | Explicitly include the expanded packaged Anelloviridae table in a host+virus reference |
| `--allow-partial-panel` | | off | Permit an incomplete expanded panel and write the complete missing-accession report; default fails closed |
| `--reference-panel anellovirus` | | *(none)* | Build a predefined Anelloviridae panel (bundled FASTA if cached, else NCBI download) |
| `--no-mask` | | off | Skip dustmasker low-complexity masking of the viral sequence (every build path); the k-mer gate then allows a few low-complexity k-mers instead of none |
| `--cluster` | | off | Cluster anellovirus sequences at 95% identity (cd-hit-est) after masking |
| `--list-species` | | off | Print supported host species and exit |
| `--verbose` | | off | DEBUG-level logging |
| `--quiet` | | off | Warnings + errors only |

The default curated reference contains the host and explicit
`--virus-accessions`; expanded anellovirus inclusion is opt-in. Requested
masking, clustering, and index construction fail if their tools are missing.
Every successful build writes `reference_manifest.json` with a combined hash
and per-sequence identifier, source, retrieval time, digest, and length.
`kb ref` is always run with `--overwrite`, so rebuilding into a non-empty output
directory replaces the index and t2g instead of silently keeping the old ones. A host
cDNA cache written by an earlier version (without the `release-N/` level) is
downloaded again once.

### ⚠ `--genome-dlist` is the weakest host-control option, not the strongest

Measured on the same covid PBMC sample (`LUM-SJ-x213-g`, 1,203,332,091 reads),
comparing three ways of removing host signal before viral quantification:

| | no filter | `--genome-dlist` | `--host-filter starsolo` |
|---|---:|---:|---:|
| reads reaching viral quant | 1,203,332,091 | 1,203,332,091 | 120,405,696 |
| `p_pseudoaligned` | measured | lower than no filter | between the two |
| **`p_unique`** | middle | **lowest** | **highest** |
| quantified molecules | 21,613,840 | 8,404,326 | 5,308,302 |
| called cells | 143,243 | 28,922 | 28,921 |

D-list masking left most of the anellovirus artifact in place (the published covid *Alphatorquevirus* signal was an artefact of poly-G no-signal reads (most) and host-homologous reads (the rest) (F-005, F-019); low-level divergent anellovirus is not excluded) while cutting
`p_unique` to the lowest of the three arms (one sample; magnitudes not registered), i.e. it destroyed uniquely-placed molecules
to achieve very little. The reason is mechanical: a kallisto D-list masks shared
k-mers by *exact match*, so it cannot see host sequence that has diverged even
slightly. Divergent host sequence is exactly the case that produces the artifact
in the first place.

In the table above, `--host-filter starsolo` gave the highest `p_unique`
and `--genome-dlist` the lowest. The table does not include a
combined host+virus *genome* reference arm, so this page does not rank that
option against the other two; no ordering beyond the measured three is claimed.
Prefer `--host-filter starsolo` over `--genome-dlist` for host subtraction, and
use `--genome-dlist` only when the host genome FASTA is already on hand and its
host-homology measurements are the actual goal.
With `--genome-dlist`, `host_homology_annotations.tsv` retains maximum identity,
query coverage, aligned bases, and best host target for every viral sequence;
the genome path and SHA-256 are frozen in the manifest.

Example:

```bash
viralscan build ref \
  --host human \
  --virus-accessions NC_045512.2 NC_002021.3 \
  --output ref_human_virus/ \
  --ncbi-email you@example.org
```

Expected outputs when `kb ref` succeeds:

| File | Use |
|------|-----|
| `combined.fa` | Concatenated host + virus FASTA |
| `combined.gtf` | Concatenated host + virus GTF |
| `index.idx` | Pass to `viralscan run -i` |
| `t2g.txt` | Pass to `viralscan run -t` |
| `reference_manifest.json` | Frozen profile and per-sequence provenance/digests |
| `cdna.fa` | cDNA FASTA produced by `kb ref -f1` |

### Supported host species

Run `viralscan build ref --list-species` for the current list.
Examples: `human`, `mouse`, `rat`, `zebrafish`, `chicken`, `macaque`, `pig`.

---

## `viralscan data fetch` — bundled viral panel

```
viralscan data fetch [OPTIONS]
```

Download the bundled viral GTF panel from GitHub Releases (`viral-panel-v3.0`, PLAN `REF-11`),
verify its SHA-256 checksum, and unpack the GTF files into the local ViralScan cache.
A run needs the panel only for an index without a `<index>.build_manifest.json` (such as one
not built by `viralscan build ref`); with a manifest the viral gene list comes from the manifest.

| Flag | Default | Description |
|------|---------|-------------|
| `--cache-dir PATH` | `~/.cache/viralscan/` | Cache root. GTF files are written to `PATH/data/`. |
| `--url URL` | GitHub Releases archive URL | Override archive URL (mirrors, tests). Requires `--sha256`. |
| `--sha256 DIGEST` | *(none)* | Expected SHA-256 digest of the archive. Required with `--url`. |
| `--force` | off | Re-download and replace cached GTF files. |
| `--verbose` | off | DEBUG-level logging. |
| `--quiet` | off | Warnings + errors only. |

Typical use:

```bash
viralscan data fetch
```

---

## `viralscan build translated-index` and `viralscan discover translated` — kallisto translated search

Exploratory protein-level arm (Luebbert et al. 2025, doi:10.1038/s41587-025-02614-y). It never
changes `detected`, tiers or any primary output; it writes only under
`<run-dir>/<sample>/posthoc/translated/`.

`build translated-index` runs `kb ref --aa` over the annotated viral proteins written by
`scripts/prepare_viral_proteins.py`, optionally combined with the PalmDB RdRP set (three
pinned files downloaded from the kallisto tutorial), with a plain nucleotide host D-list. It
refuses a kallisto below 0.51.1, which does not translate the D-list.

<!-- BEGIN GENERATED: build translated-index -->

| Flag | Default | Help |
|------|---------|------|
| `--proteins-dir DIR` | *required* | Directory containing viral protein inputs. |
| `--host-mask FASTA` | *required* | Host cDNA/DNA FASTA for the D-list. |
| `--output, -o DIR` | `viralscan_translated_ref` | Output directory (writes <output>/index/). Default: viralscan_translated_ref/. |
| `--palmdb, --no-palmdb` | `True` | Add the PalmDB RdRP proteins (downloaded, sha256-pinned). Default: on. |
| `--palmdb-adapter-filter, --no-palmdb-adapter-filter` | `True` | Leave out PalmDB members that share 9 amino acids with a translated sequencing adapter or 10x primer, or 7 amino acids within their first or last 10 residues (they give hits in nearly every barcode of a library with adapter read-through). The dropped members are listed in reference/reference.json. Default: on. |
| `--cores, -c N` | `4` | kb ref threads. Default: 4. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

`discover translated` runs `kb count --aa --parity single` on the run's FASTQ pair (six-frame search, so
no strand flag) and writes a per-virus/protein UMI summary over all barcodes
(`summary.all.json`) and over the run's called cells (`summary.cells.json`), a barcode-format
check (`barcode_check.json`; the verb stops when fewer than 90 % of the called cells appear in
the translated matrix), a receipt and a completion marker. `--counts-dir` summarises an existing
`kb count --aa` output instead of counting.

<!-- BEGIN GENERATED: discover translated -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | Completed run root (holds run_manifest.json). |
| `--sample SAMPLE` | *(none)* | Sample subdirectory when the run has several. |
| `--index, -i DIR` | *required* | Translated index directory (the --output folder of `viralscan build translated-index` or its index/ subdir). |
| `--counts-dir DIR` | *(none)* | Existing kb count --aa output to summarise. |
| `--called-cells-file FILE` | *(none)* | Called-cell list; default results/called_cells.tsv. |
| `--expected-taxa EXPECTED_TAXA` | *(none)* | Taxon ids to report first, comma-separated, e.g. 10376,37296 (';' also works). |
| `--output, -o OUTPUT` | *(none)* | Default <run-dir>/<sample>/posthoc/translated. |
| `--cores, -c N` | `4` | kb count threads. Default: 4. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

## `viralscan evidence run` — trace reads behind viral calls

```
viralscan evidence run [OPTIONS]
```

Trace the reads whose corrected (barcode, UMI) molecule was assigned to viral
genes in a completed ViralScan run. With exact host and target FASTA inputs,
ViralScan aligns reads competitively, writes IGV assets, and reports coverage,
identity, duplication, complexity, and host-competition diagnostics. These
outputs strengthen or weaken candidate evidence; they do not by themselves
confirm infection.

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--run-dir PATH` | | *(required)* | Completed run root (holds `run_manifest.json`) |
| `--sample NAME` | | *(the run's only sample)* | Sample subdirectory when the run has several |
| `--output PATH` | `-o` | `<run-dir>/<sample>/posthoc/evidence/<virus>` | Directory for evidence outputs |
| `--viral-fasta PATH` | | *(none)* | Exact target-virus FASTA; enables competitive BAM/coverage/QC and requires `--host-fasta` |
| `--host-fasta PATH` | | *(none)* | Full host-genome FASTA required with `--viral-fasta` |
| `--virus STRING` | | *(required unless `--review-candidates`)* | Exact accession/gene, registered alias, or canonical detected call; substring matching is forbidden |
| `--blast` | | off | Competitively BLAST a deterministic read sample against host plus target (requires `blast+`) |
| `--dedup MODE` | | `umi` | `umi`, `markdup`, or `none`; raw and selected deduplicated BAMs remain separate. `umi` keeps one deterministic representative per corrected (CB, UMI, reference) molecule regardless of start, strand or CIGAR (rank: MAPQ, AS, NM, aligned query span, then lexical); `markdup` is positional alignment deduplication, not molecule evidence. Primary mapped alignments only (FLAG 0xF04 excluded in coverage, depth, QC and start tallies) |
| `--read-start-profile` | | off | Write a per-position 5-prime read-start profile |
| `--cell-tags` | | off | Write an indexed CB/UB-tagged BAM and add it to the IGV session |
| `--sampling-seed N` | | `42` | Seed for order-independent deterministic BLAST sampling |
| `--cores N` | `-c` | `4` | Threads for minimap2/samtools/blast |
| `--verbose` | | off | Enable DEBUG-level logging |
| `--quiet` | | off | Suppress INFO messages |

Example:

```bash
viralscan evidence run \
  --run-dir output/ \
  --viral-fasta EBV.fa \
  --host-fasta GRCh38.fa \
  --virus EBV \
  --blast --read-start-profile --cell-tags
# writes output/<sample>/posthoc/evidence/EBV/; pass -o DIR to write elsewhere
```

---

## `viralscan evidence plot` — molecule-level host versus virus alignment

Draws `competitive_alignment.png` and `.pdf` for each `viralscan evidence` directory (the evidence files are
only read). Counts default to one representative read per corrected cell barcode and UMI (the read with the best viral
alignment), selected **after kb alignment and competitive alignment**, retaining that read's primary, secondary and
supplementary hits.
Panel A shows molecule lanes (virus row, host row, clipped bases, poly-A/T runs, 10x TSO, verdict and
both alignment scores), panel B the virus-versus-host score scatter, panel C the human loci hit (1 kb bins).
Panel D is a histogram of viral aligned length (M/=/X, no clips) per molecule with the 60-base Q137 gate marked. The lane block (panel A) is drawn only up to `--max-lanes` molecules (default 60) and is left out above that. `--layer raw` shows
explicitly labelled raw-read diagnostics. `viralscan evidence`
writes the figure itself when the competitive BAM exists. With `--cross-call PREFIX`, the alignments of all given
directories are pooled into `PREFIX.tsv` and `PREFIX.png` (host loci in 1 kb bins, viral positions in 100 bp
bins, with distinct molecules, calls and libraries per locus, recurrent loci first). The cross-call TSV adds
`count_layer` and `n_molecules`; its legacy `n_reads` column counts representative reads in the UMI layer.

`viralscan evidence` also writes `viral_reads.umi_dedup.fasta` for BLAST sampling, `molecule_support.tsv` and
`read_support_summary.tsv` (Q137 provisional flags per molecule and per call; columns in `docs/output_reference.md`;
loci in `src/viralscan/data/read_support_loci.tsv`; `python -m viralscan.read_support <evidence dir> -o <dir>` recomputes
them read-only). Flags remove no reads and change no detection threshold. Raw BAMs and raw-read verdict
tables remain diagnostic artifacts. The package writes no read-verdict table. The DSR post-processing in the
ViralScan-reproducibility repository writes separate `molecule_read_verdicts.tsv.gz` and
`molecule_read_verdict_summary.tsv`; call-level complexity and genome structure use UMI-deduplicated QC.
Legacy evidence with only raw QC must be regenerated before it can support those checks.

```bash
viralscan evidence plot --evidence-dir ev/callA ev/callB -o plots/ --cross-call plots/cross_call_loci
```

---

## `viralscan rerun multimap` — swap multimapping method

```
viralscan rerun multimap [OPTIONS]
```

Re-run the multimapping step with a different algorithm for an existing run,
skipping the expensive pseudoalignment (`kb count`). The source tree is copied
to a new output directory (default `<run-dir>/posthoc/multimap_<method>`); the
run's own outputs are never modified. For `equal`,
`host-conservative`, and `unique-weighted`, a schema-valid v3 H5AD can use its
pre-stored allocation layers without BUS reprocessing. `em-global`, `em-cell`, `em-cell-af`,
and older/incomplete H5AD files reprocess the retained BUS input.

**Development limitation:** the current command refreshes multimapping,
detection, and UMAP workflow checkpoints, but complete invalidation and
regeneration of every downstream method-dependent artifact is not yet release-
gated. In particular, copied host-response outputs may be stale and must not be
used without an explicit rerun and audit. This remains tracked as `SW-04` and
`SW-05` in `PLAN.md`.

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--run-dir PATH` | | *(required)* | Completed source run; its own outputs are never modified. |
| `--output PATH` | `-o` | `<run-dir>/posthoc/multimap_<method>` | New result directory; it must not already be non-empty. |
| `--multimap-method METHOD` | | *(required)* | Multimapping resolution method: `conservative`, `em`, or `equal` |
| `--cores N` | `-c` | `6` | Total CPU budget; native workers (kb, bustools, STAR, ...) are bounded to it |
| `--multimap-em-max-iter N` | | *(preserve)* | (EM methods) Maximum iterations; omit to keep the existing config value |
| `--multimap-em-tol TOL` | | *(preserve)* | (EM methods) Convergence tolerance; omit to keep the existing config value |
| `--multimap-af-small-thresh N` | | *(preserve)* | (`em-cell-af`) Cells under `N` molecules are split equally, not fitted; `0` turns it off; omit to keep the existing config value |
| `--multimap-af-resolution {cb-umi,parsimony}` | | *(preserve)* | (`em-cell-af` and `host-conservative-em-cell-af`) Molecule resolution; a change re-reads the BUS file instead of swapping a stored layer |
| `--verbose` | | off | Enable DEBUG-level logging |
| `--quiet` | | off | Suppress INFO messages |

Examples:

```bash
viralscan rerun multimap --run-dir out/ --multimap-method conservative   # -> out/posthoc/multimap_conservative/
viralscan rerun multimap --run-dir out/ -o out_em/ --multimap-method em --cores 8
```

**Tip:** `conservative-em` (the `run` default) and `conservative` are the safe choices; use
`equal` for an equal-allocation comparison or `em` for iterated cell-local
allocation. Always validate the new result tree before analysis.

---

## `viralscan rerun hostresponse` — host-response analysis

```
viralscan rerun hostresponse [OPTIONS]
```

Associate candidate viral molecule support with host gene expression via logistic regression
(Luebbert et al. 2025 approach) on a completed viralscan run. For each
detected virus, ViralScan trains an L2 logistic regression model predicting
candidate-positive vs. candidate-negative labels from host gene expression, then runs
randomized Lasso selection frequency to rank associated host genes (uncalibrated: no error
rate is controlled, and with many positives noise genes pass the threshold).
Optional gget pathway enrichment (`--enrichment`) identifies enriched biological
processes in the above-threshold gene set.

The viralscan output directory must already contain `config.yaml` and a
completed multimap step (`log/multimap.done`). Results are written to
`<run-dir>/<sample>/posthoc/hostresponse/` unless `--output` is given.

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--run-dir PATH` | | *(required)* | Completed run root (holds `run_manifest.json`) |
| `--sample NAME` | | *(the run's only sample)* | Sample subdirectory when the run has several |
| `--output DIR` | `-o` | `<run-dir>/posthoc/hostresponse` | Directory hostresponse writes to |
| `--host-h5ad PATH` | | *(required)* | Host gene-expression h5ad (cells × genes, matched barcodes) |
| `--n-seeds N` | | from config or `6` | Random seeds for multi-seed L2 regression |
| `--n-stab-iter N` | | from config or `100` | Stability-selection iterations |
| `--use-hvg` / `--no-use-hvg` | | on | Use highly variable genes as features; `--no-use-hvg` uses all genes |
| `--stab-min-prob P` | | from config or `0.6` | Min selection probability to call a gene stably associated |
| `--top-n-genes N` | | from config or `50` | Top N stable genes to pass to pathway enrichment |
| `--min-molecules N` | | from config or `10` | Min selected-method viral molecule estimate for the per-cell raw candidate-support label |
| `--label {raw,cpm,fraction}` | | `raw` | Candidate-support label (see **Depth-confound controls** below) |
| `--depth-match` / `--no-depth-match` | | on | Restrict each virus to a coarsened-exact depth-matched cohort to remove measured total-depth imbalance (`--no-depth-match` to disable); residual confounding can remain |
| `--mito-control` / `--no-mito-control` | | on | Add per-cell %mito as a covariate to the per-gene E-values |
| `--gene-symbols` | | off | Annotate output CSVs with HGNC symbols from Ensembl IDs via mygene.info (network) |
| `--differential` | | off | Write a genome-wide depth/%mito-adjusted differential table (`<virus>_differential.csv`) |
| `--enrichment` | | off | Run pathway enrichment via gget (requires `pip install "viralscan[enrichment]"`) |
| `--enrichment-db DB` | | `GO_Biological_Process_2023` | gget.enrichr database |
| `--verbose` | | off | Enable DEBUG-level logging |
| `--quiet` | | off | Suppress INFO messages |

### Cell alignment (host cells are the universe)

The host h5ad defines the analysed cells. A two-step run's viral matrix holds only
barcodes with non-host reads, so a host cell missing from it was observed with host
reads and has **zero viral reads**: it is zero-filled and counts as a negative. A
viral-matrix barcode that is not in the host h5ad has no host observation: it is
**dropped** (unavailable, never a zero). `hostresponse_manifest.json` records both as
`barcode_alignment` (`n_viral_zero_filled`/`frac_viral_zero_filled` over host cells,
`n_viral_dropped_not_host_called`/`frac_viral_dropped_not_host_called` over viral
barcodes). The run errors, rather than guessing a universe, when the host h5ad has no
cells or when no viral barcode matches any host barcode (typically mismatched barcode
strings, which would otherwise zero-fill every cell). A grouping or cell-type column
that exists only in the viral matrix is missing for zero-filled cells; put it in the host
h5ad obs.

### Depth-confound controls (important)

The default candidate-support label (`--label raw`, `counts >= min-umi`)
**tracks sequencing depth**: deeper cells carry more viral *and* more host counts,
so a naive host-gene AUC can partly reflect library size rather than biology.
Every run reports a depth-confound baseline and enables coarsened-exact depth
matching by default (`--depth-match`; pass `--no-depth-match` to disable). Two
controls adjust the cohort or label to reduce measured depth imbalance, though
neither proves that technical or biological confounding has been eliminated:

- **Always reported** (no flag needed): `hostresponse_metrics.csv` includes
  `depth_alone_auc_mean` (the AUC from sequencing depth alone, under the identical
  split) next to the model AUC, and `<virus>_depth_diagnostics.csv` gives a
  depth-adjusted odds ratio + [E-value](https://doi.org/10.7326/M16-2607) per stable
  gene. If `depth_alone_auc` ≈ the model AUC, treat the headline as depth-confounded.
- **`--depth-match` / `--no-depth-match` (on by default)**: builds a coarsened-exact
  depth-matched case/control cohort so the observed depth distributions align
  (`depth_alone_auc_mean` ≈ 0.50). Inspect balance diagnostics and the depth-only
  baseline; residual and unmeasured confounding can remain.
- **`--label cpm`** (or `fraction`, opt-in): a depth-normalized, prevalence-matched
  label — candidate-positive cells have the highest viral molecule estimate per total
  molecule estimate, keeping the same prevalence for comparison. The ratio can
  still correlate with depth or other technical factors.

Examples:

```bash
# Minimal — run with calibrated defaults (raw label + depth-matched cohort)
viralscan rerun hostresponse --run-dir output/ --host-h5ad host_genes.h5ad

# Unmatched raw cohort (explicit opt-out of depth matching) + genome-wide differential table
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_genes.h5ad \
  --no-depth-match --differential

# Depth-normalized label + %mito control + gene symbols
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_genes.h5ad \
  --label cpm --gene-symbols

# With stability tuning and pathway enrichment
viralscan rerun hostresponse \
  --run-dir output/ \
  --host-h5ad host_genes.h5ad \
  --n-stab-iter 200 \
  --enrichment
```

> **Pathway enrichment**: requires the optional `gget` dependency.
> Install it with `pip install "viralscan[enrichment]"` before using `--enrichment`.

---

## `viralscan check whitelist` — chemistry/whitelist preflight

```
viralscan check whitelist --r1 R1.fastq.gz -w WHITELIST -x TECHNOLOGY
```

Sample the first reads of R1, extract the cell barcode using the technology's
barcode geometry, and report the fraction that match the whitelist. A low match
rate means `--technology` / `--whitelist` do **not** match the library chemistry —
in which case `bustools` silently discards most reads and `kb count` produces an
all-empty-droplet matrix with no error. (In one real case a GEM-X 5′ library
mislabeled as `10xv3` lost most of its reads before this was caught.)

Run this before a long quantification job when you are unsure of the chemistry.
The main `viralscan` run also performs this check automatically as a **warning**
whenever an explicit `--whitelist` is supplied.

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--r1 R1` | | *(required)* | R1 FASTQ (the barcode read; optionally `.gz`) |
| `--whitelist PATH` | `-w` | *(required)* | Barcode whitelist, one barcode per line (optionally `.gz`) |
| `--technology X` | `-x` | *(required)* | Single-cell technology (sets the barcode length/offset) |
| `--min-match-rate F` | | `0.5` | Minimum acceptable barcode match rate |
| `--n-sample N` | | `100000` | Number of R1 reads to sample |

Exits `0` when the match rate is acceptable and `1` on a likely mismatch, so it
can gate a pipeline. Example:

```bash
viralscan check whitelist \
  --r1 sample_R1.fastq.gz \
  -w 3M-february-2018.txt \
  -x 10xv3
```

---

## `viralscan check chemistry` — library chemistry and strand diagnosis

```
viralscan check chemistry --r1 R1.fastq.gz [--r2 R2.fastq.gz -i index.idx -t t2g.txt] [-x TECH] [-w LIST] [--json PATH]
```

Read-only check before a run. From the first R1 reads it reports bulk vs single-cell, the
on-list/chemistry call and UMI length; with `--r2`, `-i` and `-t` it also runs the 1M-pair strand
pilot, which tells 3' from 5' and picks `--strand`. It prints the `-x`/`-w`/`--strand` to use and
exits 1 when the chemistry is unresolved or the evidence conflicts. Flags: see the generated
table below.

---

## `viralscan data fetch-sra` — reads from an SRA, ENA or GEO accession

```
viralscan data fetch-sra ACCESSION -o DIR [-i index.idx -t t2g.txt] [--max-sra-gb N] [--tmp-dir DIR] [--force]
```

Gives `kb count` the automatic per-accession setup that scRecounter gives STARsolo (PLAN `FETCH-SRA-01`).
`ACCESSION` is an SRR/ERR/DRR, SRX, SRP, SRS, PRJ or SAMN accession (resolved through ENA) or a GSM/GSE
accession (run list from NCBI E-utils, then ENA; set `NCBI_API_KEY` for the faster NCBI rate).

1. **Subset.** The first 1,000,000 spots of one run per experiment. ENA files are streamed and cut early,
   so nothing is downloaded in full; SRA-only runs use `fastq-dump -X`.
2. **Roles.** The file with the shorter mean read length is R1 (barcode and UMI), the longer is R2 (cDNA).
   With three or more files, those under 26 bp are technical (index) reads and get the names `I1`, `I2`.
   Equal lengths fall back to file order and the manifest says so. Single-end runs are refused.
3. **Advice.** The `-x`, `-w` and `--strand` come from the same signals as `run --kb-params auto`:
   the chemistry detector, the tchem second opinion and the 1M-pair strand pilot. The pilot needs
   `-i` and `-t`; without them the command stops after the chemistry and downloads nothing. The fetch
   refuses (exit 1, reason in `fetch_manifest.json` with `status: refused`) unless every parameter is
   `accepted`, so tchem must be installed. Chemistries with no kb-bundled on-list (10x GEM-X 5',
   Multiome) are refused; fetch those reads another way and pass your own `-w` to `run`.
4. **Download.** Each run goes to `DIR/<run>/fastq/<run>_R1.fastq.gz` and `<run>_R2.fastq.gz`. ENA FASTQ
   over HTTPS is first, with the ENA md5 checked. A run with no ENA FASTQ, or one whose ENA download
   fails after 3 retries, uses the SRA Toolkit (`prefetch`, `vdb-validate`, `fasterq-dump
   --split-files --include-technical`, temp files under `--tmp-dir`, default `$TMPDIR`). A file with
   fewer reads than the archive lists is rejected. If a run still fails, every FASTQ of the fetch is
   removed and the command exits 1; there is no truncated fallback.
5. **Record.** `DIR/fetch_manifest.json` holds the runs, URLs, ENA md5, tool versions, the roles, the
   advice and the sha256 of each **decompressed** FASTQ (never the `.gz` bytes). `experiments` lists the
   runs of each experiment in the order to concatenate lanes; runs are not merged, and each run is one
   sample for `viralscan run`.

The command prints the `viralscan run` line to use. `--max-sra-gb N` refuses a fetch whose expected size
exceeds N GB (default: no cap). Free space must be at least 3 x the expected size in the temp directory
(SRA Toolkit route) and 1 x in `DIR`, unless `--force`. Flags: see the generated table below.

---

## `viralscan build star-index` — host + viral STAR index

Builds the single STAR index used by `viralscan run --star-confirm`. It prefixes the host and viral FASTA/GTF
with `HOST|` / `VIRUS|`, runs `STAR --runMode genomeGenerate`, and writes `star_hostvirus_index.json` (input
sha256 values, STAR version, exact arguments, contig counts, viral exons synthesized). `run` refuses an index without that manifest.
STAR builds genes from `exon` lines only, and most viral GTFs are CDS-only, so the viral GTF first gets one `exon` over the `gene` row of every gene that has none (the span `kb ref` indexes), so STAR and kb count the same viral genes. The host GTF is copied as given. Indexes built before this (manifest schema `/1`) are refused by `run`; rebuild them with `--force`. `--transcripts <ref>/panel.t2g` stops the build when the STAR viral gene set differs from kb's. `--prepare-only` writes `<out-dir>/reference/` and stops, with no STAR run.
Output: `<out-dir>/reference/` and `<out-dir>/index/`. A human genome plus the full panel took about 77 GB RAM
and ~50 min; this is a one-off build, so do not run it on a login node.

```bash
viralscan build star-index --host-fasta GRCh38.fa --host-gtf GRCh38.gtf \
  --viral-fasta viral.fa --viral-gtf viral.gtf --output star_hostvirus_ref --cores 16
```

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--host-fasta PATH`, `--host-gtf PATH` | | *required* | Host genome FASTA and annotation |
| `--viral-fasta PATH`, `--viral-gtf PATH` | | *required* | Viral panel FASTA and annotation |
| `--output PATH` | `-o` | *required* | Output directory |
| `--cores N` | `-c` | `4` | STAR threads |
| `--ram-bytes N` | | `85000000000` | STAR `--limitGenomeGenerateRAM` |
| `--force` | | off | Rebuild over an existing `<out-dir>/index` (only if it holds a star-index manifest) |
| `--transcripts PATH` | `-t` | *(none)* | kb `t2g` of the same viral GTF; the build stops if the viral gene sets differ |
| `--prepare-only` | | off | Write `<out-dir>/reference/` and stop (no index) |

See the Output reference for what `--star-confirm` adds and does not do. In particular, HHV-6A/6B/7 telomeric repeat reads exceed STAR's 100-locus cap and are absent from every `star_*` column (`star_host_competing` is a lower bound), and `star_molecules` is a Unique-mode, repeat-depleted lower bound.

---

## `viralscan check env` — dependency/profile check

```
viralscan check env [--profile {pip,full,discovery,coverage}] [--json PATH] [--verbose | --quiet]
```

Check whether the current installation provides the dependencies required by a
declared installation tier. This is a diagnostic command; a green pip profile
does not imply that native full-workflow tools are installed.

| Flag | Default | Description |
|------|---------|-------------|
| `--profile {pip,full,discovery,coverage}` | `full` | Check the Python/reporting/validation tier, the complete external-tool workflow tier, the Kraken2 discovery add-on, or the optional coverage-map tools (`environment.coverage.yml`: `bamCoverage`, `pyGenomeTracks`, `gtf2bed`; the evidence step skips the maps with a warning when absent) |
| `--json PATH` | *(none)* | Also write the report as JSON (it is always printed) |

The report also has a `viral_annotations` block (`present`, `path`, `warning`). When the annotations from `viralscan data fetch` are absent, `check env` prints a `warning:` line and still exits 0, because runs with `--gtf` or an index with a build manifest do not need them. `viralscan run` stops with the same message before kb count when it would need them.

Example:

```bash
viralscan check env --profile full --json doctor_report.json
```

---

## `viralscan status` — post-hoc steps run on a run

```
viralscan status --run-dir RUN_DIR
```

Every post-hoc command (`evidence run`, `evidence plot`, `rerun multimap`, `rerun programs`, `dev host-loss`,
`discover run`, `discover collapse`, `discover states`, `rerun hostresponse`, `discover translated`) writes one record per
invocation (PLAN `EVID-01`). `status` rebuilds `posthoc/records/index.json` from those records and prints
one line per attempt: verb, state, sample, target and output. The `verb` is the canonical name from before the command groups (`rerun-multimap`, `hostresponse`, `host-loss`, `discover-states`, ...), whichever spelling was typed. Records made with `--output` outside the run
sit beside that output in `<output>.records/` and are not listed. See `docs/output_reference.md`,
"Post-hoc records".

```bash
viralscan status --run-dir output/
```

---

## `viralscan check run` — schema and count-invariant check

```
viralscan check run --run-dir RUN_DIR [--no-verify-inputs] [--json PATH]
```

Validate a v3 output tree against its run manifest, schemas, fingerprints, and
available count invariants. Validation reports defects; it does not convert or
reinterpret a pre-v3 H5AD file.

| Argument/flag | Default | Description |
|---------------|---------|-------------|
| `--run-dir RUN_DIR` | *(required)* | Output directory containing `run_manifest.json` |
| `--no-verify-inputs` | off | Skip re-hashing manifested input files; use only when those inputs are intentionally unavailable |
| `--json PATH` | *(none)* | Write the validation report as JSON |

Example:

```bash
viralscan check run --run-dir output/ --json output/validation_report.json
```

Missing required schemas, incompatible schema versions, fingerprint failures,
or broken count invariants make validation fail rather than silently downgrade.

## `viralscan rerun programs` — re-score gene programmes

Run layer 2 over a completed run; results go to `<run-dir>/<sample>/posthoc/programs/` by default:

```bash
viralscan rerun programs --run-dir output/ --program-min-breadth 2
```

`--program-productive-min-molecules N` makes a productive marker count toward productive
breadth only at N or more molecules in the cell (default 1, any nonzero value); latent
markers keep their own bar. A value of 2 cuts single-molecule `mixed` calls on KSHV but also
moves lytic cells to `latent`, so check it on your own lytic control first.

`--program-mixed-veto betabinomial` replaces the one-molecule veto with a load-aware test:
a cell is `mixed` only when its latent-veto molecules are improbably many for a lytic cell at
its depth (one-sided beta-binomial test against the virus's fit in `gene_program_vetoes.tsv`,
per-cell level `--program-mixed-veto-alpha`, default 0.01). A virus without a fit keeps
`any` and the run logs it. The default, `catalogue`, uses each virus's shipped rule in
`gene_program_vetoes.tsv`: `betabinomial` for Human herpesvirus 8 (KSHV, PLAN
`DEFAULTS-CALIBRATION-01`) and `any` for all other viruses.

Unlike `rerun multimap` this does not copy the run. Layer 2 only reads the count
matrices and layer 1's `viral_summary.tsv` and writes two `gene_program_*.tsv`
files under `results/` of the output directory (`-o DIR` overrides the default);
the run's own outputs are not modified. It requires `log/detection.done` in the run
directory; without it the command refuses rather than emitting empty tables.

---

## Where a post-hoc command finds its run

Every post-hoc command takes `--run-dir RUN`, the run root (the `-o` directory of `run`, which holds
`run_manifest.json` and `run_complete.json`). A command that reads one sample (`evidence run`,
`rerun programs`, `rerun hostresponse`, `dev host-loss`, `discover run`, `discover states`, `discover translated`) also takes
`--sample NAME`; it is optional when the run has one sample and required when it has several. The run
must be finished. `rerun multimap`, `check run` and `status` act on the whole run and take no
`--sample`. `evidence plot` and `discover collapse` read published post-hoc directories, not a run.

Before 1.0.0rc1, `evidence`, `rerun programs`, `rerun hostresponse`, `dev host-loss` and `status` accepted a sample
directory as `--run-dir`. That form still works, prints `viralscan: warning: ... is deprecated; use
--run-dir RUN --sample NAME ...` on stderr, and is removed in 1.1.0. A post-hoc `--output` inside the
run's own tree, outside `posthoc/`, is refused with exit 1, `--force` included.

## Exit codes

Every subcommand uses the same codes (PLAN `CLI-EXITS-01`). A pipeline can branch on them.

| Code | Meaning |
|-----:|---------|
| `0` | The command finished. A valid run with no virus found is still `0`. |
| `1` | A runtime failure: a missing tool, an unreadable or truncated input, a failed step, or a declined prompt. One `ERROR` line names the cause; add `--verbose` for the traceback. |
| `2` | A usage error: an unknown, removed or conflicting flag, a value out of range, or `--strand` required but not given. The command stops before it touches the output directory. |
| `130` | Interrupted with Ctrl-C (SIGINT). |
| `143` | Terminated by SIGTERM, for example a Slurm cancel. The tool and its child processes are stopped first. |

## Complete flag index (generated)

These tables are generated from the argument parser by
`scripts/gen_cli_reference.py` (`PYTHONPATH=src python scripts/gen_cli_reference.py`;
`--check` fails if they are stale). They list every flag with its parser default and help text;
the sections above add context. Do not edit between the markers.

### viralscan run

`viralscan run --help` lists 16 essential options: `--output`, `--r1`, `--r2`, `--transcripts`,
`--index`, `--cores`, `--technology`, `--strand`, `--kb-params`, `--whitelist`, `--reference`, `--gtf`,
`--fasta`, `--ncbi-accession`, `--cell-calling` and `--resume`. `viralscan run --help-all` lists every
option. The table below has them all. `--f1`, `--se-threshold` and `--multimap-primary-call` were
removed and exit 2 with a message (see {ref}`release policy <upgrading-2x>`).

<!-- BEGIN GENERATED: run -->

| Flag | Default | Help |
|------|---------|------|
| `--output, -o OUTPUT` | *required* | The path to the output directory. |
| `--r1 R1` | *required* | The path to the forward FASTQ sample (gunzipped is preferred). |
| `--r2 R2` | *required* | The path to the backward FASTQ sample (gunzipped is preferred). |
| `--transcripts, -t TRANSCRIPTS` | *(none)* | The path to the transcripts (t2g) file produced by kb ref. |
| `--index, -i INDEX` | *(none)* | The path to the reference index created by kb ref. |
| `--cores, -c CORES` | `6` | The amount of cores the workflow can use. Default: 6. |
| `--reference, --no-reference` | `False` | Build a kb ref index from --fasta and --gtf into the output directory. |
| `--reference-host-species NAME` | *(none)* | With --reference: host species label recorded in reference_manifest.json (for example 'Homo sapiens'). A label only; it does not change the index. Default: 'unspecified'. |
| `--gtf GTF` | *(none)* | Path to GTF files (comma-delimited, without space in-between). |
| `--fasta FASTA` | *(none)* | Path to FASTA files (comma-delimited, without space in-between). |
| `--visual, --no-visual` | `True` | Add visualizations to the output. Use --no-visual to disable. Default: True. |
| `--technology, -x TECHNOLOGY` | *(none)* | Single-cell technology (`kb --list` to view). Default: detected from the first 100k R1 reads of each sample (on-list match, TSO/poly-T position). An explicit -x that the reads contradict, or reads that fit no single chemistry, stop the run. GEM-X 5' needs its on-list via -w. |
| `--force-technology` | `False` | Run with the explicit -x even when the chemistry check disagrees or cannot decide. The detection is still logged. |
| `--tchem TCHEM` | `auto` | TusslChemistry (tchem) second opinion on the chemistry. auto (default): use it when a tchem binary is found, otherwise skip silently; require: stop when it is missing or unusable; off: skip. A disagreement with -x, or a tchem verdict of ambiguous/no_match, stops the run unless --force-technology. |
| `--tchem-bin PATH` | *(none)* | tchem executable (default: $VIRALSCAN_TCHEM, then PATH). |
| `--tchem-whitelists DIR` | *(none)* | Directory of tchem barcode lists (default: $VIRALSCAN_TCHEM_WHITELISTS). |
| `--require-chemistry-sanity` | `False` | Stop after kb count if library sanity reports an error or cannot be checked. Diagnostics are retained; warnings alone do not stop the run. |
| `--whitelist, -w WHITELIST` | *(none)* | Path to file of whitelisted barcodes. If absent, kb-python's bundled whitelist is used. |
| `--strand STRAND` | *(none)* | Read strandedness passed to `kb count --strand`. Required unless tchem confirms a 3' chemistry (a 10x 3' or Drop-seq layout); with 10x 5' or an unconfirmed chemistry the run stops and prints advice, because the wrong strand loses reads (forward pseudoaligns only 6.5-8.9% of reads on 10x 5'). Confirmed 3' without the flag keeps the old behaviour: the pinned kallisto 0.52.0 runs `unstranded`. `auto` (opt-in) pilots forward/reverse/unstranded on the first 1M read pairs of each sample and picks one; the choice is recorded in run_manifest.json. |
| `--kb-params KB_PARAMS` | `off` | `auto` fills -x (when absent) and --strand (when absent or `auto`) from the built-in detector, tchem and the strand pilot. It stops the run unless every signal agrees. Default `off`. |
| `--multimapping, --no-multimapping` | `True` | Take multimapping into account. Use --no-multimapping to disable. Default: True. |
| `--umap` | `False` | Generate a UMAP plot. Significantly increases runtime. Default: off. |
| `--scautoqc, --no-scautoqc` | `False` | Add optional SCTK scAutoQC cell/cluster flags and QC-space UMAP coordinates to H5AD outputs in place. Cells are retained. Requires viralscan[scautoqc]. Default: off. |
| `--ncbi-accession NCBI_ACCESSION` | *(none)* | One or more NCBI nucleotide accessions (e.g. 'NC_002021.3'), comma-separated. ViralScan will download FASTA + GTF for each and build the index. Mutually exclusive with --reference / --fasta / --gtf. |
| `--ncbi-email NCBI_EMAIL` | *(none)* | Contact email for NCBI E-utilities. Falls back to $NCBI_EMAIL. |
| `--ncbi-api-key NCBI_API_KEY` | *(none)* | NCBI API key for higher E-utilities request rates with --ncbi-accession. Falls back to $NCBI_API_KEY. |
| `--cache-dir PATH` | *(none)* | Root cache directory for ViralScan's fetched viral annotation panel. Default: $VIRALSCAN_CACHE or ~/.cache/viralscan/. |
| `--detection-threshold DETECTION_THRESHOLD` | `1` | Minimum selected-method viral molecule estimate, summed over the called cells, required for a virus to pass the called-cell detection gate (see --detection-min-cells). Molecules in non-called barcodes (empty droplets) do not count and are reported as background_molecules. Default: 1. |
| `--detection-min-cells N` | `1` | Minimum number of distinct called cells that must be infected (see --infected-min-molecules) for a virus to pass the detection gate. A virus seen only in the all-barcode screen is listed as a candidate, never dropped. With --cell-calling none every barcode counts as a called cell. Default: 1. |
| `--infected-min-molecules X` | `2.0` | A cell is infected for a virus when its summed allocated molecules across that virus's genes reach X. One rule for detection, cell-type enrichment and the UMAP. Cells with 0 < weight < X are counted as sub-threshold (infected_subthreshold_cells), not dropped. Fractional EM or multimapper weights make a bare 'greater than 0' rule too permissive. Default: 2.0. |
| `--positive-control-gene GENE_ID` | *(none)* | Gene ID of a spike-in planted at a known molecule count. It is the only way to measure the k-mer capture term, and therefore the only way to turn 'no virus detected' into a certifiable negative rather than a sampling statement. Must be given together with --positive-control-molecules. |
| `--positive-control-molecules N` | *(none)* | Molecules of --positive-control-gene planted in the library. Capture is measured as observed/N and reported in results/positive_control.json; capture=1.0 means no loss was measurable and implies nothing about sequence divergence. |
| `--positive-control-scope POSITIVE_CONTROL_SCOPE` | *(none)* | What the positive control may certify. exact_sequence: only the virus row named by --positive-control-virus-key, and only that exact sequence. panel_mechanics: the pipeline recovers a planted molecule; certifies no virus. Unset on a configured control behaves as panel_mechanics and warns once. |
| `--positive-control-virus-key VIRUS_KEY` | *(none)* | Virus row (the name in results/sensitivity.tsv) an exact_sequence control was measured on. Required with --positive-control-scope exact_sequence. |
| `--positive-control-receipt JSON` | *(none)* | Pinned control identity/measurement receipt required for exact-sequence certification. |
| `--require-positive-control, --no-require-positive-control` | `False` | Fail the run when nothing is detected and no positive control could measure a capture term. A mechanics/recovery gate: passing it does not certify any virus outside the control's declared scope. Default: False. |
| `--anellovirus-gene-ids, --no-anellovirus-gene-ids` | `True` | Treat the expanded anellovirus panel's {accession}_geneN IDs as viral. Required for any reference built with `viralscan build ref --reference-panel anellovirus` (or the bundled-panel builder), because those GTFs are materialized into the index rather than the panel directory. Off means 2,021 of 2,041 anellovirus genomes are counted but never reported. Default: True. |
| `--gene-programs, --no-gene-programs` | `False` | Second layer: for viruses the detection rule already called, infer the viral gene programme (latent vs productive) per cell from uniquely-placing molecules, and write results/gene_program_summary.tsv and results/gene_program_cells.tsv. Only nine viruses have a programme model; for the rest a 'not_applicable' row is emitted so silence is not read as 'programme not detected'. Off by default. Default: False. |
| `--anello-align, --no-anello-align` | `False` | Anellovirus alignment branch: align every host-unmapped read to the panel's anellovirus genomes with STARsolo, independent of kallisto, and add alignment_* evidence columns plus detection_source to viral_summary.tsv. Runs only with --host-filter starsolo and an anello_star/ index next to the kb index (built by scripts/build_bundled_panel_ref.py); otherwise alignment_status records why it was skipped. The columns are labels, never filters. Default: False. |
| `--star-confirm, --no-star-confirm` | `False` | STARsolo confirmation arm: align the host-filtered reads to the host+virus index given by --star-hostvirus-index (built by `viralscan build star-index`) and add star_* per-virus support columns to viral_summary.tsv, plus results/star_support_by_virus.tsv. Labels only: no call, tier or threshold changes. Requires --host-filter starsolo and STAR/samtools on PATH. Default: False. |
| `--star-hostvirus-index PATH` | *(none)* | Directory of a finished `viralscan build star-index` index (must hold star_hostvirus_index.json). Required by --star-confirm. |
| `--discover` | `False` | After the run completes, run `viralscan discover run` on every sample (Kraken2 on the host-unmapped reads, defaults --confidence 0.05 --minimum-hit-groups 4 --polya-trim), writing <output>/<sample>/posthoc/discovery/. Requires --host-filter and --kraken2-db; kraken2 and k2 on PATH. Never changes the primary results. |
| `--kraken2-db DIR` | *(none)* | Kraken2 database directory for --discover (hash.k2d, opts.k2d, taxo.k2d). |
| `--auto-evidence, --no-auto-evidence` | `off` | After detection, run `viralscan evidence` with host confirmation (minimap2 against host + viral) for every detected Anelloviridae genus, writing results/evidence/<genus>/. Needs --host-fasta, a viral-only FASTA (--viral-fasta, or viral.fa next to the index, as written by scripts/build_bundled_panel_ref.py), minimap2 and samtools, and multimapping. Re-reads the FASTQs once per genus. Opt-in, and stays so until ANELLO-PRIOR.3 closes. Default: off. |
| `--host-fasta FASTA` | *(none)* | Full host-genome FASTA for --auto-evidence's competitive alignment. |
| `--viral-fasta FASTA` | *(none)* | Viral-only FASTA for --auto-evidence. Default: viral.fa next to the kb index. |
| `--program-min-breadth N` | `2` | Distinct non-overlapping overlap groups required before a program is called. Counted in overlap groups rather than genes because EBV's latent and lytic ORFs share exonic sequence: on the EBV LCL run a naive per-gene comparison gives a latent:lytic ratio of 1.15 in a cell line defined by latency. Must be >= 1. Default: 2. |
| `--program-latent-min-breadth N` | `1` | Distinct latent overlap groups required before 'latent' is called. Must be >= 1. Default: 1. |
| `--program-min-molecules X` | `0.0` | A marker counts as evidence only at >= X molecules; 0 means any nonzero value. Must be >= 0. Default: 0.0. |
| `--program-productive-min-molecules N` | `1` | A productive marker counts toward productive breadth only at >= N molecules in the cell; latent markers are unaffected. 1 means any nonzero value. Must be >= 1. Default: 1. |
| `--program-mixed-veto PROGRAMME_MIXED_VETO` | `catalogue` | How a latent molecule turns a productive cell into mixed: catalogue (each virus's shipped rule in gene_program_vetoes.tsv: betabinomial for HHV-8/KSHV, any otherwise), any (one latent-veto molecule), or betabinomial (only when the latent load is improbably high for a lytic cell at its depth; needs a fitted veto in gene_program_vetoes.tsv). Default: catalogue. |
| `--program-mixed-veto-alpha A` | `0.01` | Per-cell significance level of the beta-binomial mixed veto, in (0, 1). Default: 0.01. |
| `--min-counts MIN_COUNTS` | `500` | Minimum total molecule count per cell (for UMAP QC). Default: 500. |
| `--min-genes MIN_GENES` | `200` | Minimum detected genes per cell (for UMAP QC filter). Default: 200. |
| `--hvg-min-mean HVG_MIN_MEAN` | `0.0125` | Scanpy highly-variable-gene min_mean parameter. Default: 0.0125. |
| `--hvg-max-mean HVG_MAX_MEAN` | `3.0` | Scanpy highly-variable-gene max_mean parameter. Default: 3.0. |
| `--hvg-min-disp HVG_MIN_DISP` | `0.5` | Scanpy highly-variable-gene min_disp parameter. Default: 0.5. |
| `--umap-n-neighbors UMAP_N_NEIGHBORS` | `15` | Number of neighbors for Scanpy graph construction before UMAP. Default: 15. |
| `--cell-calling CELL_CALLING` | `auto` | How to identify real (non-empty-droplet) cells so viral rates are reported over called cells (primary) as well as all barcodes (secondary). 'auto' uses --called-cells-file when supplied, otherwise EmptyDrops; 'external' requires that called-cell list; 'emptydrops' runs DropletUtils::emptyDrops (needs R) on the host transcriptome only, never on viral reads; 'knee' is a sensitivity-only barcode-rank approximation, not for reported numbers (it calls empty droplets as cells on real libraries); 'none' = all barcodes. 'none' and 'knee' are refused with --host-index. Default: auto. |
| `--called-cells-file CALLED_CELLS_FILE` | *(none)* | Path to an external called-cell barcode list (one per line, optional -1 suffix) used when --cell-calling external. Typically a CellRanger/STARsolo filtered barcodes.tsv(.gz). |
| `--emptydrops-seed EMPTYDROPS_SEED` | `100` | Random seed for DropletUtils::emptyDrops. It is a Monte-Carlo test, so this decides which borderline barcodes are called. Set it from the preregistered seed when running under a frozen protocol. Default: 100. |
| `--emptydrops-niters EMPTYDROPS_NITERS` | `10000` | Monte-Carlo iterations for DropletUtils::emptyDrops. Default: 10000. |
| `--emptydrops-fdr EMPTYDROPS_FDR` | `0.01` | FDR cut-off for DropletUtils::emptyDrops: a barcode is a called cell when its adjusted p-value is at or below it. Must be in (0, 1). Only used with emptyDrops cell calling. Default: 0.01. |
| `--emptydrops-lower EMPTYDROPS_LOWER` | `100` | Total-UMI ceiling below which a barcode is taken as ambient RNA by DropletUtils::emptyDrops (its `lower` argument). Only used with emptyDrops cell calling. Default: 100. |
| `--knee-min-umi KNEE_MIN_UMI` | `10.0` | Lowest total UMI count a barcode needs to enter the barcode-rank knee estimate. Must be > 0. Only used with --cell-calling knee, which is sensitivity-only. Default: 10.0. |
| `--cell-caller-rscript CELL_CALLER_RSCRIPT` | `Rscript` | Rscript executable that runs emptyDrops (needs R and DropletUtils). Only used with emptyDrops cell calling. Default: Rscript. |
| `--multimap-method {conservative-em,conservative,em,equal}` | `host-conservative-em-cell-af` | How to allocate multi-gene EC counts. 'conservative-em' excludes host-virus ambiguous EC mass from viral genes and shares virus-virus and host-host ambiguous mass by a per-cell EM that follows each gene's unique support (recommended for combined host+virus references); 'conservative' excludes host-virus ambiguous EC mass from viral genes and splits the rest equally (the default before 2026-12-01); 'em' iterates the allocation using cell-local evidence; 'equal' splits reads equally (fast, unbiased first pass). Use 'viralscan rerun multimap' to switch methods after the run without redoing the pseudoalignment. Default: conservative-em. |
| `--multimap-pseudocount MULTIMAP_PSEUDOCOUNT` | `1.0` | Positive pseudocount for weighted multimap allocation. em-cell spreads it as one prior of this total mass over the cell; the other weighted methods add it to each gene; em-cell-af ignores it. Default: 1.0. |
| `--multimap-em-max-iter MULTIMAP_EM_MAX_ITER` | `100` | Maximum EM iterations for the EM methods (conservative-em, em). Default: 100. |
| `--multimap-em-tol MULTIMAP_EM_TOL` | `0.0001` | EM convergence tolerance for the EM methods (conservative-em, em). Default: 0.0001. |
| `--multimap-af-small-thresh N` | *(none)* | (conservative-em) Cells with fewer than N molecules are not fitted: their ambiguous molecules are split equally, as alevin-fry resolves cells below its --small-thresh (default 100) without EM. Default: off (every cell is fitted). |
| `--multimap-af-resolution {cb-umi,parsimony}` | *(none)* | How --multimap-method conservative-em resolves molecules. 'cb-umi' (the default when unset) intersects the equivalence classes of one corrected CB-UMI. 'parsimony' ports alevin-fry's per-cell UMI graph: Hamming-1 UMIs with overlapping classes are merged and each component is covered by the fewest genes (see (see docs/results.md). Explore option; conservative-em only. |
| `--multimap-molecule-assignments, --no-multimap-molecule-assignments` | `False` | Write results/molecule_assignments.tsv.gz: one row per corrected CB-UMI molecule with its EC ids, status (unique/ambiguous/unresolved), compatible genes and the selected --multimap-method's per-gene weights. Optional, off by default, and it changes no count. Needs one extra pass over the BUS text; the file is large on deep samples. Default: False. |
| `--cell-type-labels CELL_TYPES` | *(none)* | Path to a CSV (barcode,cell_type) providing cell-type labels for per-type viral enrichment in the HTML report. Optional. |
| `--host-filter ALIGNER` | *(none)* | Optional advanced host-subtraction pre-step before viral quantification. Removes reads that align to the host genome, reducing false positives. V3 supports 'starsolo' (full-genome STAR alignment) because it preserves exact fragment identity. Requires --host-index. Usually not needed when using a combined host+virus reference. |
| `--read-filter READ_FILTER` | *(none)* | Read-artefact filter before kb count (after --host-filter, if any). 'off' (the default) counts every read. 'artefact' drops pairs whose R1 carries the 10x TSO in the barcode/UMI span, whose R2 is reagent (TSO\|poly-T, TruSeq chimera), or whose R2 has no complex body before its first >=15 nt homopolymer in either orientation. It also drops genuine low-complexity viral reads. 'tso-trim' keeps every pair but cuts the 10x TSO (30 nt) from the start of R2, because TSO-led host reads that STAR's host filter misses pseudoalign to viral CAG tracts. Writes read_filtered/read_filter_audit.tsv and fragment_lineage.tsv.gz. |
| `--host-filter-star-params HOST_FILTER_STAR_PARAMS` | *(none)* | STAR filter parameter set for --host-filter starsolo. 'pinned' (the default) removes only near-identical, near-full-length host alignments (at most 4 mismatches, 90% of the read aligned, up to 20 loci). 'star-default' uses STAR's own defaults (10 mismatches, 66% aligned, up to 10 loci). Both are passed explicitly and recorded in host_filter_audit.tsv. |
| `--host-index PATH` | *(none)* | Path to the STAR host-genome directory required by --host-filter, built with STAR --runMode genomeGenerate. |
| `--host-h5ad PATH` | *(none)* | Path to a host gene-expression h5ad file (cells × host genes, log-normalised or raw). When provided, ViralScan trains per-virus logistic regression models predicting virus presence from host gene expression (Luebbert et al. 2025 approach) and writes results to <output>/results/hostresponse/. Only the run's called cells (results/called_cells.tsv) are used. |
| `--hostresponse-cv HOSTRESPONSE_CV` | `auto` | CV scheme (default: auto). auto = group-disjoint CV on --groups, or on the one donor/sample-like obs column if there is exactly one, else cell-level CV with a leakage warning (also if group CV cannot run on that auto-selected column); cell = legacy cell-level CV (a donor can span train and test); group = group-disjoint CV, requires --groups, fails closed. |
| `--hostresponse-groups HOSTRESPONSE_GROUPS` | *(none)* | obs column declaring donor/sample groups; used by --cv group and --cv auto (ignored, with a warning, under --cv cell). |
| `--hostresponse-cv-folds HOSTRESPONSE_CV_FOLDS` | `5` | Number of group-disjoint folds (default: 5). |
| `--hostresponse-cell-type-column HOSTRESPONSE_CELL_TYPE_COLUMN` | *(none)* | obs column used for cell-type baselines and strata. |
| `--hostresponse-cell-types HOSTRESPONSE_CELL_TYPES` | *(none)* | Declared cell types to analyze separately (space- or comma-separated). |
| `--hostresponse-panel-in-fold, --no-hostresponse-panel-in-fold` | *(none)* | Fit the selection-frequency panel within each training fold. |
| `--hostresponse-permutations HOSTRESPONSE_PERMUTATIONS` | `0` | Structured-null replicates (default: 0). |
| `--hostresponse-permutation-unit HOSTRESPONSE_PERMUTATION_UNIT` | *(none)* | Explicit exchangeability unit for the null. |
| `--hostresponse-permutation-block HOSTRESPONSE_PERMUTATION_BLOCK` | *(none)* | obs column restricting label exchangeability. |
| `--hostresponse-min-negative-cells HOSTRESPONSE_MIN_NEGATIVE_CELLS` | `10` | Minimum negative cells per stratum (default: 10). |
| `--hostresponse-min-groups HOSTRESPONSE_MIN_GROUPS` | `2` | Minimum groups per stratum (default: 2). |
| `--hostresponse-n-seeds N` | `6` | Number of random seeds for the multi-seed L2 logistic regression, 1-6 (default: 6). |
| `--hostresponse-n-stab-iter N` | `100` | Iterations for randomized Lasso selection frequency (uncalibrated; default: 100). |
| `--hostresponse-min-molecules N` | `10` | Per-cell positive label for host-response: a cell is virus-positive when its viral molecule estimate is >= N. Separate from --detection-threshold, which is the sample-level gate (default: 10). |
| `--hostresponse-use-hvg, --no-hostresponse-use-hvg` | `True` | Use highly variable genes as features (default: on). --no-hostresponse-use-hvg uses all genes. |
| `--hostresponse-stab-min-prob PROB` | `0.6` | Minimum uncalibrated selection frequency to flag a gene; a ranking threshold, not an error rate (default: 0.6). |
| `--hostresponse-top-n-genes N` | `50` | Top N above-threshold genes to pass to pathway enrichment (default: 50). |
| `--hostresponse-label HOSTRESPONSE_LABEL` | *(none)* | Virus-support labeling strategy for hostresponse (default: raw = selected-method molecule estimate >= detection_threshold). 'cpm'/'fraction' normalize by measured host molecule depth but do not remove all depth confounding. |
| `--hostresponse-depth-match, --no-hostresponse-depth-match` | `True` | Restrict hostresponse to a coarsened-exact depth-matched cohort to remove measured sequencing-depth confounding (default: on; --no-hostresponse-depth-match to disable). |
| `--hostresponse-mito-control, --no-hostresponse-mito-control` | `True` | Include %mito as a covariate in hostresponse depth-adjusted E-values (default: on). Disable with --no-hostresponse-mito-control if the host h5ad has no mitochondrial genes. |
| `--hostresponse-differential` | `False` | Run a genome-wide depth-and-mito-adjusted differential expression test alongside the selection-frequency model (written to <output>/results/hostresponse/<virus>_differential.csv). |
| `--enrichment` | `False` | Run pathway enrichment on above-threshold host genes via gget.enrichr (requires gget; install with pip install 'ViralScan[enrichment]'). |
| `--enrichment-db DB` | *(none)* | Enrichment database for gget.enrichr. Default when unset: GO_Biological_Process_2023. |
| `--resume` | `False` | Resume only when run_manifest.json exactly matches this invocation and the run was made by the same ViralScan version. |
| `--force` | `False` | Explicitly replace a non-empty output directory after confirmation. |
| `--yes, -y` | `False` | Answer the --force confirmation; does not imply force or resume. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan data fetch-sra

<!-- BEGIN GENERATED: data fetch-sra -->

| Flag | Default | Help |
|------|---------|------|
| `accession` | *required* | SRR/ERR/DRR, SRX, SRP, SRS, PRJ, SAMN, GSM or GSE. |
| `--output, -o DIR` | *required* | Output directory. |
| `--index, -i INDEX` | *(none)* | kallisto index (enables the strand pilot). |
| `--transcripts, -t T2G` | *(none)* | t2g file (enables the strand pilot). |
| `--cores, -c CORES` | `4` | Threads for the strand pilot. |
| `--max-sra-gb N` | *(none)* | Refuse when the expected download exceeds N GB (default: no cap). |
| `--tmp-dir DIR` | *(none)* | Scratch space for subsets and SRA Toolkit temp files (default: $TMPDIR). |
| `--force` | `False` | Skip the free-space check and replace a finished fetch in --output. |
| `--tchem TCHEM` | `auto` | TusslChemistry (tchem) second opinion on the chemistry. auto (default): use it when a tchem binary is found, otherwise skip silently; require: stop when it is missing or unusable; off: skip. A disagreement with -x, or a tchem verdict of ambiguous/no_match, stops the run unless --force-technology. |
| `--tchem-bin PATH` | *(none)* | tchem executable (default: $VIRALSCAN_TCHEM, then PATH). |
| `--tchem-whitelists DIR` | *(none)* | Directory of tchem barcode lists (default: $VIRALSCAN_TCHEM_WHITELISTS). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan data install-tchem

<!-- BEGIN GENERATED: data install-tchem -->

| Flag | Default | Help |
|------|---------|------|
| `--prefix DIR` | *(none)* | Target prefix directory (default: $CONDA_PREFIX or sys.prefix). |
| `--target TARGET` | *(none)* | Release target triple (default: auto-detected from this host). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan build ref

<!-- BEGIN GENERATED: build ref -->

| Flag | Default | Help |
|------|---------|------|
| `--host HOST` | *(none)* | Host species, e.g. 'human', 'mouse'. Run --list-species for all options. |
| `--virus-accessions ACCESSION` | *(none)* | One or more NCBI nucleotide accessions, space- or comma-separated, e.g. NC_045512.2,NC_001806.2. |
| `--profile PROFILE` | `curated` | Frozen combined-reference profile. Default: curated. |
| `--output, -o OUTPUT` | `viralscan_ref` | Output directory for reference files. Default: viralscan_ref/ |
| `--ncbi-email NCBI_EMAIL` | *(none)* | Contact e-mail for NCBI E-utilities (avoids throttling). |
| `--ncbi-api-key NCBI_API_KEY` | *(none)* | NCBI API key for higher request rates. |
| `--cache-dir CACHE_DIR` | *(none)* | Root directory for download cache. Default: ~/.cache/viralscan/ |
| `--ensembl-release N` | *(none)* | Pin the Ensembl release used for the host cDNA/GTF (e.g. 116). Default: the current release from ftp.ensembl.org/pub/VERSION (an error if unreachable). Cached per release and recorded in the reference manifest. |
| `--no-kb-ref` | `False` | Skip running 'kb ref'; only produce concatenated FASTA and GTF. |
| `--genome-dlist FASTA` | *(none)* | Full host-genome FASTA passed to kallisto as a D-list and used for raw viral host-homology annotation. Requires minimap2 and the full tool profile. |
| `--strict-reference, --no-strict-reference` | `False` | Fail the build when two reference records are near-copies of each other on either strand (under 5% of one record's 31-mers lie outside the other) and are not declared catalogue siblings. Default: log a warning and continue. |
| `--anellovirus, --no-anellovirus` | `False` | Include the full packaged Anelloviridae accession table (2,041 accessions) in the combined host+viral reference (explicit opt-in; default: off). When --reference-panel anellovirus is used instead, builds an Anelloviridae-only reference without a host transcriptome; combine with --no-mask / --cluster for masking/clustering options. |
| `--allow-partial-panel` | `False` | Allow an incomplete expanded panel and write missing_accessions.tsv; default fails closed. |
| `--no-mask` | `False` | Skip dustmasker hard-masking of low-complexity viral sequence; the k-mer gate then allows a few. |
| `--cluster` | `False` | (--anellovirus) Run cd-hit-est clustering at 95% identity after masking. |
| `--reference-panel PANEL` | *(none)* | Build a pre-defined reference panel. Currently supported: 'anellovirus'. Uses the bundled FASTA from `viralscan data fetch` when available, otherwise falls back to NCBI accession download (same as --anellovirus). Combine with --no-mask / --cluster for masking/clustering options. |
| `--list-species` | `False` | Print all supported host species and exit. |
| `--cores, -c N` | `4` | Total CPU budget for kb ref, minimap2 homology and cd-hit-est. Native workers are bounded to N (kb ref min(8, N), minimap2 min(3, N), cd-hit-est -T N). Default: 4. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan evidence run

<!-- BEGIN GENERATED: evidence run -->

| Flag | Default | Help |
|------|---------|------|
| `--review-candidates` | `False` | Review all Anelloviridae candidates, including below-gate and STAR-only rows; write evidence_review.tsv under the output directory. |
| `--run-dir RUN_DIR` | *required* | Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory of --run-dir; needed only when the run has several samples. |
| `--output, -o OUTPUT` | *(none)* | Directory for evidence outputs (default: <run-dir>/<sample>/posthoc/evidence/<virus>). |
| `--viral-fasta VIRAL_FASTA` | *(none)* | Viral genome FASTA to align extracted reads against (enables BAM/coverage/BLAST). Omit for read-extraction only. |
| `--host-fasta HOST_FASTA` | *(none)* | Full host-genome FASTA required with --viral-fasta for competitive v3 alignment and BLAST. |
| `--host-gtf HOST_GTF` | *(none)* | Host annotation GTF (exon rows) used to calibrate strand_qc.tsv on host reads. Without it strand_qc.tsv is written as not_assessed. |
| `--competitor-fasta COMPETITOR_FASTA` | *(none)* | Explicit alternate/related/decoy FASTA; requires --competitor-manifest. |
| `--competitor-manifest COMPETITOR_MANIFEST` | *(none)* | Checksum-pinned TSV covering target, host and competitor FASTA records. |
| `--blast-tie-delta BLAST_TIE_DELTA` | `0.0` | Nonnegative bitscore distance retaining top BLAST ties (default: 0). |
| `--virus VIRUS` | *(none)* | Exact target (required unless --review-candidates): accession/gene ID, canonical detected virus label, or registered alias (for example EBV or HHV6B). Substring matching is not used. |
| `--blast` | `False` | BLAST a sample of extracted reads against the viral reference (requires blast+). |
| `--read-start-profile` | `False` | Write a per-position 5' read-start distribution along the viral genome (read_start_profile.tsv). Requires --viral-fasta. |
| `--cell-tags` | `False` | Write viral_reads.tagged.bam with CB/UB cell-barcode tags (from read names) for per-cell IGV inspection (group by tag CB). Requires --viral-fasta. |
| `--splice` | `False` | Realign the member reads of counted virus-best molecules to the viral genome alone with minimap2 -ax splice:sr (needs minimap2 >= 2.29) and write splice/ (splice.bam, junctions.tsv, splice_summary.tsv, splice_manifest.json). Supports viral RNA processing; it does not establish origin, infection or reactivation. Requires --viral-fasta. |
| `--html` | `False` | Write igv_browser.html: one self-contained igv.js page (no network) with a seeded sample of the member reads of counted virus-best molecules, the viral genome, genes and, with --splice, splice reads. The page states its sampling rule and shows no metric. Requires --viral-fasta. Not available in competitor mode. |
| `--dedup DEDUP` | `umi` | PCR-duplicate handling for --read-start-profile: umi (collapse per CB+UMI; default), markdup (samtools markdup), or none. Default: umi. |
| `--bin-size BIN_SIZE` | `1` | Bin width (bp) for the read-start profile. Default: 1. |
| `--sampling-seed SAMPLING_SEED` | `42` | Seed for deterministic BLAST read sampling. Default: 42. |
| `--cores, -c CORES` | `4` | Threads for minimap2/samtools/blast. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan evidence plot

<!-- BEGIN GENERATED: evidence plot -->

| Flag | Default | Help |
|------|---------|------|
| `--evidence-dir EVIDENCE_DIR` | *required* | One or more 'viralscan evidence' output directories. |
| `--output, -o OUTPUT` | *(none)* | Write <output>/<evidence dir name>/competitive_alignment.{png,pdf}; a name given by two samples becomes <sample>_<name>. Default: inside each evidence directory. |
| `--cross-call PREFIX` | *(none)* | Also write PREFIX.tsv and PREFIX.png pooling all --evidence-dir directories. |
| `--layer LAYER` | `umi` | Count post-alignment UMI representatives (default) or diagnostic raw reads. |
| `--max-lanes MAX_LANES` | `60` | Draw the lane block (panel A) only up to this many molecules; the aligned-length histogram (panel D) is always drawn. Default: 60. |
| `--coverage-map` | `False` | Draw coverage and optional gene track from retained BAMs. |
| `--target TARGET` | *(none)* | Exact BAM reference; optional only for one explicit viral reference. |
| `--annotation ANNOTATION` | *(none)* | GTF annotation; seqid = target, or the bare accession for viral CLASS\|ACC targets. |
| `--html` | `False` | Instead of the figures, write igv_browser.html (self-contained igv.js page) from the evidence directory's BAM and tables. Needs the viral genome: --viral-fasta, or splice/target_genome.fa from an earlier --splice run. --annotation adds the gene track. The evidence manifest is not rewritten. |
| `--viral-fasta VIRAL_FASTA` | *(none)* | Viral FASTA for --html (contig names as in the evidence BAM, without the VIRUS\| prefix). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan rerun multimap

<!-- BEGIN GENERATED: rerun multimap -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | Completed source RUN ROOT (holds run_manifest.json and one folder per sample), not a sample folder. The whole run is copied into the new result directory; the source is never modified. |
| `--output, -o OUTPUT` | *(none)* | New result directory; must not already be non-empty (default: <run-dir>/posthoc/multimap_<method>). |
| `--multimap-method {conservative-em,conservative,em,equal}` | *required* | Multimapping resolution method to apply: conservative-em, conservative, em or equal (see 'viralscan run --help' for what each does). |
| `--cores, -c CORES` | `6` | Number of cores for snakemake workers. Default: 6. |
| `--multimap-em-max-iter N` | *(none)* | (EM methods) Maximum EM iterations. Default: preserves existing config value. |
| `--multimap-em-tol TOL` | *(none)* | (EM methods) EM convergence tolerance. Default: preserves existing config value. |
| `--multimap-af-small-thresh N` | *(none)* | (conservative-em) Cells with fewer than N molecules are not fitted: their ambiguous molecules are split equally. alevin-fry's --small-thresh analogue (its default is 100). 0 disables. Default: preserves existing config value (off). |
| `--multimap-af-resolution {cb-umi,parsimony}` | *(none)* | (conservative-em) Molecule resolution: cb-umi or parsimony. Default: preserves the existing config value. A change re-reads the BUS file (no layer swap). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan discover run

Kraken2 taxonomic discovery on a completed run's STAR
host-unmapped reads. It never modifies the source run; its results are candidate taxonomic observations, not
infection calls.

<!-- BEGIN GENERATED: discover run -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | Completed run root (holds run_manifest.json). It is never modified. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory to classify; required when the run has more than one. |
| `--output, -o OUTPUT` | *(none)* | Discovery output directory; default <run-dir>/<sample>/posthoc/discovery. Outside --run-dir or under its posthoc/ folder; must be empty, absent or a previous publication. |
| `--kraken2-db KRAKEN2_DB` | *required* | Kraken2 database directory (hash.k2d, opts.k2d, taxo.k2d). Never downloaded or modified. |
| `--host-filter ALIGNER` | *(none)* | Run a discovery-only STAR host subtraction when the source run has no host_filtered/ output. Its reads go under --output; the source run is not changed. |
| `--host-index HOST_INDEX` | *(none)* | STAR genomeDir for --host-filter. |
| `--called-cells-file FILE` | *(none)* | Use this called_cells.tsv instead of the sample's own (e.g. the EmptyDrops cells of a full-matrix run of the same library). Its barcode space is read from the cell_calling_input.json beside it; its sha256 enters the provenance and fingerprint. |
| `--host-filter-star-params HOST_FILTER_STAR_PARAMS` | `pinned` | STAR filter parameter set for --host-filter (as in the main run). Default: pinned. |
| `--confidence CONFIDENCE` | `0.05` | Kraken2 --confidence (a k-mer fraction threshold, not a probability). Default: 0.05, the Cellsnake documented default; not calibrated here (Kraken2's own default is 0.0). |
| `--minimum-hit-groups MINIMUM_HIT_GROUPS` | `4` | Kraken2 --minimum-hit-groups. Default: 4, the Cellsnake documented default; not calibrated here (Kraken2's own default is 2). |
| `--memory-mapping` | `False` | Pass --memory-mapping to Kraken2 (no full database load into RAM; needs fast storage). |
| `--polya-trim, --no-polya-trim` | `True` | Cut a 3' polyA tail (first run of >= 15 A) and a 5' polyT head (leading run of >= 15 T) from R2 before Kraken2 (reads.tsv.gz records r2_trim). Default: on. |
| `--force` | `False` | Replace a previously published --output whose fingerprint differs. Without it a matching output is a no-op and a differing one is refused. |
| `--cores, -c N` | `4` | Kraken2 and STAR threads. Default: 4. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan discover collapse

Sums a published discovery's `cell_taxon.h5ad` columns into their
species, genus or family ancestor via `taxonomy.tsv`. Taxa above the rank stay as themselves
(`above_rank = True`); no group is reclassified and each cell's total is conserved.

<!-- BEGIN GENERATED: discover collapse -->

| Flag | Default | Help |
|------|---------|------|
| `--discovery-dir DIR` | *(none)* | Published discovery output directory (default: <run-dir>/<sample>/posthoc/discovery). |
| `--run-dir RUN_DIR` | *(none)* | Completed run root (used when --discovery-dir is omitted). |
| `--sample SAMPLE` | *(none)* | Sample subdirectory when the run has several. |
| `--rank RANK` | *required* |  |
| `-o, --output FILE` | *(none)* | Output .h5ad. Default: OUT/cell_taxon_<rank>.h5ad. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan discover states

Assigns a state to every taxon of a published discovery and writes `candidate_states.tsv`
plus `candidate_states.provenance.json` beside `candidates.tsv`. Route (i) corroboration
uses the run's pruned STAR BAM when present, else kb molecule assignments
(`--multimap-molecule-assignments`), else stays `not_assessed`; route (ii) read support
runs only with `--minimap2`. A taxon with Kraken2 support alone stays `observation`.
Nothing changes in the primary run, `detected` or tiers; cut-offs are
documented constants, not calibrated.

<!-- BEGIN GENERATED: discover states -->

| Flag | Default | Help |
|------|---------|------|
| `--discovery-dir DIR` | *(none)* | Published discovery output directory (default: <run-dir>/<sample>/posthoc/discovery). |
| `--run-dir RUN_DIR` | *(none)* | The primary run OUT was built from. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory when the run has several. |
| `--minimap2` | `False` | Route (ii): align the taxon's reads competitively (needs --run-dir, --host-fasta, --candidate-fasta). |
| `--host-fasta HOST_FASTA` | *(none)* | Host genome/transcriptome FASTA for --minimap2. |
| `--candidate-fasta TAXID=FASTA` | `[]` | Candidate genome for --minimap2; repeatable, at most 3. |
| `--panel-fasta PANEL_FASTA` | *(none)* | Optional viral panel FASTA competitor. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan dev host-loss

Joins a truth list (`read_id`, `label`, optional `molecule_id`) to the run's
`host_filtered/fragment_lineage.tsv.gz` and writes `posthoc/host_loss/host_loss.json` with the
truth-viral fragments (D15) and molecules (D16) the STAR host filter removed, and the
host-virus-mixed boundary count with `--mixed-manifest`. The figure is a **lower bound** on the
sensitivity cost of `--host-filter starsolo` (`HOST-05` stays open until the real-library
harness runs): the lineage sees the filter's input only, and a truth read it never saw makes
the row not estimable.

<!-- BEGIN GENERATED: dev host-loss -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir DIR` | *required* | Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory of --run-dir; needed only when the run has several samples. |
| `--truth TSV` | *required* | read_id, label[, molecule_id] table. |
| `--viral-label VIRAL_LABEL` | `viral` | Truth label of viral reads. Default: viral. |
| `--mixed-manifest TSV` | *(none)* | mixed_host_virus_manifest.tsv (read_id column). |
| `--output, -o DIR` | *(none)* | Default <run-dir>/<sample>/posthoc/host_loss. |
| `--force` | `False` | Write into --output although it already holds files (same-named files are replaced; nothing is deleted). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan rerun programs

<!-- BEGIN GENERATED: rerun programs -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir DIR` | *required* | Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory of --run-dir; needed only when the run has several samples. |
| `--output, -o DIR` | *(none)* | Directory to write gene_program_*.tsv under (default: <run-dir>/<sample>/posthoc/programs). |
| `--program-min-breadth N` | *(none)* | Distinct non-overlapping overlap groups required before a program is called. Must be >= 1. Default: the run's own config (2 if it set none). |
| `--program-latent-min-breadth N` | *(none)* | Distinct latent overlap groups required before 'latent' is called. Must be >= 1. Default: the run's own config (1 if it set none). |
| `--program-min-molecules X` | *(none)* | A marker counts as evidence only at >= X molecules; 0 means any nonzero value. Must be >= 0. Default: the run's own config (0.0 if it set none). |
| `--program-productive-min-molecules N` | *(none)* | A productive marker counts toward productive breadth only at >= N molecules in the cell; latent markers are unaffected. 1 means any nonzero value. Must be >= 1. Default: the run's own config (1 if it set none). |
| `--program-mixed-veto PROGRAMME_MIXED_VETO` | *(none)* | How a latent molecule turns a productive cell into mixed: catalogue (each virus's shipped rule in gene_program_vetoes.tsv: betabinomial for HHV-8/KSHV, any otherwise), any (one latent-veto molecule), or betabinomial (only when the latent load is improbably high for a lytic cell at its depth; needs a fitted veto in gene_program_vetoes.tsv). Default: the run's own config (catalogue if it set none). |
| `--program-mixed-veto-alpha A` | *(none)* | Per-cell significance level of the beta-binomial mixed veto, in (0, 1). Default: the run's own config (0.01 if it set none). |
| `--force` | `False` | Write into --output although it already holds files (same-named files are replaced; nothing is deleted). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan rerun hostresponse

<!-- BEGIN GENERATED: rerun hostresponse -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME. |
| `--sample SAMPLE` | *(none)* | Sample subdirectory of --run-dir; needed only when the run has several samples. |
| `--output, -o DIR` | *(none)* | Directory hostresponse writes to (default: <run-dir>/<sample>/posthoc/hostresponse). |
| `--host-h5ad PATH` | *required* | Host gene-expression h5ad (cells × genes, matched to the viralscan run). Only the run's called cells (results/called_cells.tsv) are used; other barcodes are ignored. |
| `--n-seeds N` | *(none)* | Random seeds for multi-seed L2 regression, 1-6 (default: from config or 6). |
| `--n-stab-iter N` | *(none)* | Selection-frequency (randomized-Lasso) iterations (default: from config or 100). |
| `--use-hvg, --no-use-hvg` | `True` | Use highly variable genes as features (default: on). --no-use-hvg uses all genes. |
| `--stab-min-prob P` | `0.6` | Min uncalibrated selection frequency to flag a gene; a ranking threshold, not an error rate (default: 0.6). |
| `--top-n-genes N` | `50` | Top N above-threshold genes to pass to pathway enrichment (default: 50). |
| `--min-molecules N` | *(none)* | Minimum selected-method viral molecule estimate for the per-cell positive label (default: from config or 10). |
| `--label LABEL` | `raw` | Candidate-support label: 'raw' (default, depth-confounded estimate>=threshold) or depth-normalized 'cpm'/'fraction' (prevalence-matched burden per host molecule). |
| `--depth-match, --no-depth-match` | `True` | Restrict analysis to a coarsened-exact depth-matched cohort to remove measured total-depth imbalance (default: on; --no-depth-match to disable). |
| `--mito-control, --no-mito-control` | `True` | Add %mito as a covariate to the per-gene E-values (default: on; --no-mito-control to disable). |
| `--gene-symbols` | `False` | Annotate output CSVs with HGNC symbols from Ensembl IDs via mygene.info (network). |
| `--differential` | `False` | Write a genome-wide depth/%mito-adjusted differential table (<virus>_differential.csv). |
| `--enrichment` | `False` | Run pathway enrichment via gget (requires viralscan[enrichment]). |
| `--enrichment-db DB` | *(none)* | gget.enrichr database. Default when unset: GO_Biological_Process_2023. |
| `--force` | `False` | Write into --output although it already holds files (same-named files are replaced; nothing is deleted). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |
| `--cv CV` | `auto` | CV scheme (default: auto). auto = group-disjoint CV on --groups, or on the one donor/sample-like obs column if there is exactly one, else cell-level CV with a leakage warning (also if group CV cannot run on that auto-selected column); cell = legacy cell-level CV (a donor can span train and test); group = group-disjoint CV, requires --groups, fails closed. |
| `--groups GROUPS` | *(none)* | obs column declaring donor/sample groups; used by --cv group and --cv auto (ignored, with a warning, under --cv cell). |
| `--cv-folds CV_FOLDS` | `5` | Number of group-disjoint folds (default: 5). |
| `--cell-type-column CELL_TYPE_COLUMN` | *(none)* | obs column used for cell-type baselines and strata. |
| `--cell-types CELL_TYPES` | *(none)* | Declared cell types to analyze separately (space- or comma-separated). |
| `--panel-in-fold, --no-panel-in-fold` | *(none)* | Fit the selection-frequency panel within each training fold. |
| `--permutations PERMUTATIONS` | `0` | Structured-null replicates (default: 0). |
| `--permutation-unit PERMUTATION_UNIT` | *(none)* | Explicit exchangeability unit for the null. |
| `--permutation-block PERMUTATION_BLOCK` | *(none)* | obs column restricting label exchangeability. |
| `--min-negative-cells MIN_NEGATIVE_CELLS` | `10` | Minimum negative cells per stratum (default: 10). |
| `--min-groups MIN_GROUPS` | `2` | Minimum groups per stratum (default: 2). |

<!-- END GENERATED -->

### viralscan check whitelist

<!-- BEGIN GENERATED: check whitelist -->

| Flag | Default | Help |
|------|---------|------|
| `--r1 R1` | *required* | R1 FASTQ (barcode read). |
| `--whitelist, -w PATH` | *required* | Barcode whitelist (optionally .gz). |
| `--technology, -x TECHNOLOGY` | *required* | Single-cell technology (sets the barcode geometry, e.g. 10xv2, 10xv3, 10xv4, dropseq). |
| `--min-match-rate F` | `0.5` | Minimum acceptable barcode match rate (default: 0.5). |
| `--n-sample N` | `100000` | Number of R1 reads to sample (default: 100000). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan check chemistry

<!-- BEGIN GENERATED: check chemistry -->

| Flag | Default | Help |
|------|---------|------|
| `--r1 R1` | *required* | R1 FASTQ (barcode read). |
| `--r2 R2` | *(none)* | R2 FASTQ (for the pilot). |
| `--index, -i INDEX` | *(none)* | kallisto index (enables the strand pilot). |
| `--transcripts, -t TRANSCRIPTS` | *(none)* | t2g file (enables the strand pilot). |
| `--whitelist, -w PATH` | *(none)* | Barcode on-list. |
| `--technology, -x TECHNOLOGY` | *(none)* | Technology you plan to use; checked. |
| `--cores, -c CORES` | `4` | Threads for the pilot. |
| `--json PATH` | *(none)* | Also write the report as JSON. |
| `--tchem TCHEM` | `auto` | TusslChemistry (tchem) second opinion on the chemistry. auto (default): use it when a tchem binary is found, otherwise skip silently; require: stop when it is missing or unusable; off: skip. A disagreement with -x, or a tchem verdict of ambiguous/no_match, stops the run unless --force-technology. |
| `--tchem-bin PATH` | *(none)* | tchem executable (default: $VIRALSCAN_TCHEM, then PATH). |
| `--tchem-whitelists DIR` | *(none)* | Directory of tchem barcode lists (default: $VIRALSCAN_TCHEM_WHITELISTS). |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan build star-index

<!-- BEGIN GENERATED: build star-index -->

| Flag | Default | Help |
|------|---------|------|
| `--host-fasta PATH` | *required* |  |
| `--host-gtf PATH` | *required* |  |
| `--viral-fasta PATH` | *required* |  |
| `--viral-gtf PATH` | *required* |  |
| `--output, -o PATH` | `viralscan_star_ref` | Output directory (writes <output>/reference/ and <output>/index/). Default: viralscan_star_ref/. |
| `--cores, -c N` | `4` | STAR threads. Default: 4. |
| `--ram-bytes RAM_BYTES` | `85000000000` | STAR --limitGenomeGenerateRAM in bytes. GRCh38 + 2,343 viral genomes needed about 77 GB RAM and ~50 min. Default: 85000000000. |
| `--force` | `False` | Rebuild over an existing <out-dir>/index (only if it holds a star-index manifest). |
| `--transcripts, -t PATH` | *(none)* | t2g of the kb index built from the same viral GTF (<ref>/panel.t2g). The viral gene set STAR will see must equal kb's, or the build stops before STAR runs. |
| `--prepare-only` | `False` | Write <out-dir>/reference/ (hostvirus.fa and hostvirus.gtf, with an exon for every CDS-only viral gene) and stop; no STAR run, no index. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan check env

<!-- BEGIN GENERATED: check env -->

| Flag | Default | Help |
|------|---------|------|
| `--profile PROFILE` | `full` |  |
| `--json PATH` | *(none)* | Also write the report as JSON. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan status

<!-- BEGIN GENERATED: status -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use the run root. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan demo

Runs the bundled two-read-pair dataset through `viralscan run`, then `viralscan check run`, and
compares 16 deterministic outputs with pinned sha256 digests. It needs the full tier. Exit 0: all pass.
Exit 1: a mismatch or a failed step. Exit 2: a tool is missing (run `viralscan check env --profile full`)
or the output directory already holds files.

<!-- BEGIN GENERATED: demo -->

| Flag | Default | Help |
|------|---------|------|
| `--output, -o OUTPUT` | `viralscan_demo` | New directory for the demo; an existing non-empty one is refused without --force. |
| `--cores, -c CORES` | `2` | CPU budget passed to `viralscan run`. |
| `--keep` | `False` | Keep the inputs and the run after a PASS. Without it only demo_report.json stays. |
| `--force` | `False` | Write into an existing output; its inputs/ and run/ are replaced. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->

### viralscan check run

<!-- BEGIN GENERATED: check run -->

| Flag | Default | Help |
|------|---------|------|
| `--run-dir RUN_DIR` | *required* | ViralScan output directory containing run_manifest.json. |
| `--no-verify-inputs` | `False` |  |
| `--json PATH` | *(none)* | Also write the report as JSON. |
| `--verbose` | `False` | Enable DEBUG-level logging. |
| `--quiet` | `False` | Suppress INFO messages. |

<!-- END GENERATED -->
