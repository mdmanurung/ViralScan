# Run ViralScan

This guide covers the recommended workflow for a routine host-aware single-cell
run: build a combined host + virus reference, quantify viral molecules, validate
run integrity, and inspect the outputs. All commands below assume the full
installation ([Installation](installation.md)) and paired-end FASTQ files in the
current working directory.

```{topic} Related tutorials:

- {doc}`/vignettes/quickstart_fastq_to_viral_load` — end-to-end single-cell quantification from FASTQ to per-cell viral load
- {doc}`/vignettes/building_a_reference` — fetching the 393-virus panel or building a custom host + virus index
```

## Before you run

Verify the toolchain and run the bundled offline self-check (~2.5 min, no
downloads) before launching a full analysis:

```bash
viralscan --help
viralscan check env --profile full      # also prints the tchem version; 0.1.0 expected
viralscan demo                          # offline 16-file SHA-256 end-to-end check (~2.5 min)
kb info
snakemake --version
```

`viralscan check env --profile full` prints a JSON dependency report and exits
with a nonzero status when any required full-workflow tool is missing. A passing
`pip` profile check does not verify that `kb`, `snakemake`, or STAR are installed.

| Requirement | What to check |
|---|---|
| Reads | Paired-end FASTQ files (plain or gzipped); both `--r1` (R1) and `--r2` (R2) are required, with R1 carrying the cell barcode and UMI. |
| Chemistry | 10x 3′, 10x 5′, and Drop-seq libraries are supported. ViralScan infers chemistry from the first 100k R1 reads and halts if an explicit `-x` contradicts the reads. GEM-X 5′ libraries require an explicit barcode on-list via `-w`. |
| Reference | A kallisto `index.idx` and transcript-to-gene map (`t2g.txt`). Step 1 builds a combined host + virus reference; compatible pre-built indices can be reused. |
| Cell calling | The default `--cell-calling auto` runs EmptyDrops and requires `Rscript` with `DropletUtils`. Supply a precomputed barcode list with `--called-cells-file` if available. |
| Resources | `-c/--cores` defaults to 6. Building a combined reference downloads Ensembl host cDNA and NCBI viral records before running `kb ref`; reserve disk space for `combined.fa`, `combined.gtf`, and the index. |

ViralScan refuses to write into a non-empty output directory. Reuse must be
explicit: `--resume` requires an exact run-fingerprint match, and `--force`
overwrites the resolved output target after confirmation.

An active run holds `<output>/.viralscan.lock` (recording PID and hostname) and
removes it on exit, causing a second run targeting the same directory to fail
with the lock path. A stale lock from a terminated run on the same host is
replaced with a warning, whereas a stale lock from another host must be removed
manually. Because `--resume` also clears any stale Snakemake lock left by an
interrupted run, manual `snakemake --unlock` calls are unnecessary. Sending
`SIGTERM` or `Ctrl-C` terminates Snakemake and `kb` cleanly as well.

## Step 1 — Build a combined host + virus reference

A combined host + virus index is the recommended reference for routine
host-aware analysis. Indexing host and viral transcripts together keeps
host–virus sequence ambiguity explicit rather than discarding ambiguous reads
before viral quantification.

```bash
viralscan build ref \
  --host human \
  --virus-accessions NC_045512.2 NC_002021.3 \
  --output ref_human_virus/ \
  --ncbi-email you@example.org
```

Replace the example accessions with the viruses of interest, and run
`viralscan build ref --list-species` to list supported host organisms. The build
produces:

- `ref_human_virus/index.idx` — kallisto index (passed to `-i`)
- `ref_human_virus/t2g.txt` — transcript-to-gene map (passed to `-t`)
- `ref_human_virus/index.idx.build_manifest.json` — index gene-set receipt read by every run
- `ref_human_virus/reference_manifest.json` — source records, digests, and build receipt
- `ref_human_virus/combined.fa` and `combined.gtf` — concatenated host and viral FASTA and GTF inputs

Expanded anellovirus sequences are never added implicitly; pass `--anellovirus`
only when building an explicit screening reference. Reference builds fail closed
on missing accessions, duplicate identifiers or sequences, or unavailable
external tools.

**Already have a compatible index?** Skip Step 1 and pass the existing
`index.idx` and `t2g.txt` directly to Step 2. Any index built with
`viralscan build ref` includes `<index>.build_manifest.json` alongside
`index.idx` and needs no additional files. For an index lacking that manifest,
run `viralscan data fetch` once to populate the viral gene list from the bundled
panel (`run` halts before `kb count` if it is absent); runs that pass `--gtf` or
`--ncbi-accession` do not require the bundled panel.

## Step 2 — Check chemistry and quantify

Before launching a full quantification run, verify `-x`, `-w`, and `--strand`
with the read-only chemistry check:

```bash
viralscan check chemistry \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt
```

The command exits with code 1 if chemistry cannot be resolved or if detection
signals conflict. Once the check passes, run quantification:

```bash
viralscan run \
  -t ref_human_virus/t2g.txt \
  -i ref_human_virus/index.idx \
  -o output/ \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --kb-params auto
```

`--kb-params auto` populates `-x` and `--strand` using the built-in chemistry
detector, `tchem`, and the strand pilot. It accepts an inferred setting only
when two independent signals agree (the built-in detector and `tchem` for `-x`;
`tchem` and the strand pilot for `--strand`) and otherwise stops with exit code
1 (a runtime stop triggered after the output directory is created, because
strand testing runs at that stage). Without `tchem`, `--kb-params auto` always
stops; `tchem` is installed separately
([Installation](installation.md#tchem-chemistry-second-opinion)), and without it
you must specify `-x` and `--strand` explicitly.

ViralScan derives the sample directory name from the R1 filename prefix before
the first underscore, so this example writes outputs to `output/sample/`.

Without `--kb-params auto`, `run` exits with code 2 unless `tchem` confirms a 3′
chemistry (10x 3′ or Drop-seq). For 10x 5′ or unconfirmed libraries, pass
`--strand forward|reverse|unstranded|auto`. Run `viralscan check chemistry` to
inspect each signal directly.

Key defaults:

- `--multimap-method conservative-em` (recorded as `host-conservative-em-cell-af`,
  the default) excludes host–virus ambiguous molecule mass from primary viral
  estimates and resolves within-kingdom ambiguity by per-cell EM, making it the
  conservative choice for a combined reference. `--multimap-method conservative`
  (`host-conservative`, the pre-2026-12-01 behavior) splits within-kingdom
  ambiguity equally, `--multimap-method equal` provides an equal-allocation
  comparator rather than a recommended choice, and `em` applies iterated
  cell-local allocation.
- `--cell-calling auto` uses an external barcode list when `--called-cells-file`
  is provided and otherwise runs EmptyDrops strictly on the host transcriptome
  (never on viral reads). This called-cell set defines the denominator for every
  `*_called` field.
- Multiple samples can be processed in a single run by passing comma-separated,
  positionally matched paths to `--r1` and `--r2` (for example,
  `--r1 A_R1.fastq.gz,B_R1.fastq.gz --r2 A_R2.fastq.gz,B_R2.fastq.gz`).

### The called-cell requirement

Cell calling defines the barcode denominator for all per-cell rates. EmptyDrops
requires a realistic barcode distribution and serves as the default because an
all-barcode denominator is diluted by empty droplets.

- If precomputed cell calls are available, pass `--called-cells-file cells.tsv`
  with `--cell-calling auto` (or `external`). The complete external list forms
  the denominator, including cells with zero viral molecules.
- `--cell-calling knee` serves only as a sensitivity check and should not be
  used for reported estimates.
- `--cell-calling none` is intended strictly for synthetic toy datasets because
  it aggregates over all barcodes, including empty droplets. It is **not** a
  workaround for failed cell calling; resolve the chemistry, whitelist, or
  external cell list instead. Toy datasets containing a single repeated barcode
  also fail the chemistry check (`tchem: no_match`) and require `--tchem off`
  for those synthetic inputs only.

## Step 3 — Validate the run

```bash
viralscan check run --run-dir output/
```

Validation emits a JSON report; a passing run reports `"ok": true` with no
`error`-level entries:

```json
{
  "ok": true,
  "run_dir": "/path/to/output",
  "issues": []
}
```

Each issue records a `level` (`error` or `warning`), a `code`, a message, and a
file path, and the command exits with a nonzero status when `ok` is `false`.
Validation verifies technical integrity:

- the run manifest is present and conforms to the v3 schema;
- the run fingerprint and recorded input digests still match the files on disk;
- `run_complete.json` is present when required by the manifest, matches the
  current run, and agrees with all recorded artifact digests;
- the count H5AD file is readable and satisfies the v3 count contract, including
  molecule-conservation invariants.

Older manifests that declare no completion marker trigger a warning. Pass
`--no-verify-inputs` only when input FASTQ or reference files are intentionally
unavailable (for example, after relocating a run directory) to skip input
re-hashing.

Technical validation does **not** establish biological validity: it cannot
determine whether the reference covers a virus of interest, whether a call
represents infection, or whether a negative result is informative; see
[Results](results.md).

## Step 4 — Open the results

### What to open first

Inspect these three files in order under `output/sample/` (for
`sample_R1.fastq.gz`):

1. **`report.html`.** The primary entry point listed in the sample README; it is
   self-contained and opens offline.
2. **`results/viral_summary_core.tsv`.** One row per virus across 12 columns,
   reporting molecule estimates, infected called cells, the called-cell
   denominator, and the `detected` flag. The complete table is
   `results/viral_summary.tsv`.
3. **`results/sensitivity.tsv`.** The per-virus limit of detection. Inspect this
   table before interpreting a negative result: an absent row or
   `detected = false` indicates non-detection rather than proof of viral absence.

Next, inspect which post-hoc modules ran and load the core summary table in
Python:

```bash
viralscan status --run-dir output/
```

```python
from viralscan import open_run

run = open_run("output")
print(run.status())
run.detected(core=True)
run.summary(core=True)
```

Additional top-level outputs written for `sample_R1.fastq.gz`:

```text
output/sample/results/per_cell_viral.tsv
output/sample/results/called_cells.tsv
output/run_complete.json
output/run_manifest.json
```

[Results](results.md) details which output answers each analytical question, how
molecule estimates and denominators are defined, how to interpret rows of
`viral_summary.tsv`, and which five checks to complete before reporting a
candidate viral call.

## Other reference modes

The workflow above is the recommended default. Alternative reference strategies
(a pre-built index, `--reference --fasta ... --gtf ...`, `--ncbi-accession`, and
the extended Anelloviridae panel) and additional host-control options (STARsolo
pre-subtraction and genome D-list masking) are documented in
[Reference panel](reference_panel.md); read
{ref}`Host control and reference strategies <host-control>` before selecting one.
Without a host genome D-list, `build ref` warns that host homology was not
measured (which does not imply zero homology) and flags reference records that
are near-copies of one another on either strand (see
[Reference panel](reference_panel.md)).

## Bulk RNA-seq quickstart (`viralscan bulk`, experimental)

Bulk RNA-seq quantification is an **experimental arm** with provisional
thresholds not yet validated on held-out bulk truth cohorts. It reuses the same
combined host + virus kallisto index from Step 1 (`index.idx` and `t2g.txt`) and
supports paired-end (`--r1` and `--r2`), single-end (`--single`), and
multi-sample (`--samplesheet`) inputs. Add `--evidence` with `--host-fasta` to
run paired-end-aware, two-stage competitive `minimap2` viral-versus-host read
verification:

```bash
viralscan bulk \
  -i ref_human_virus/index.idx \
  -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --cores 8 \
  --evidence \
  --host-fasta GRCh38.fa \
  -o bulk_output/

viralscan check run --run-dir bulk_output/
```

Load the completed bulk run through the same Python API:

```python
from viralscan import open_run

run = open_run("bulk_output")
print(run.modality)        # "bulk"
run.detected(core=False)   # detected viruses with est_counts, TPM, RPM, evidence_*
run.viral_genes()          # expressed viral genes per virus
```

See [Benchmarks & Public Data Showcase](benchmarks_and_showcase.md) for measured
bulk and single-cell examples on public datasets.
