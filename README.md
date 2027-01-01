# ViralScan

[![CI](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml/badge.svg)](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/mdmanurung/ViralScan/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mdmanurung/ViralScan)
[![PyPI](https://img.shields.io/pypi/v/ViralScan)](https://pypi.org/project/ViralScan/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/mdmanurung/ViralScan/blob/main/LICENSE)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12-blue)](https://pypi.org/project/ViralScan/)

**ViralScan** quantifies viral RNA in single-cell RNA-seq (`viralscan run`) and
experimental bulk RNA-seq (`viralscan bulk`) FASTQ data. Built on
[kallisto | bustools](https://www.kallistobus.tools/) (`kb-python`) and Snakemake,
it constructs combined host + virus references, resolves multimapping with
host-aware allocation, and quantifies corrected `(cell barcode, UMI)` viral
molecules in single-cell libraries or fragment-level counts, TPM, and RPM in bulk
libraries. Each run produces per-virus and per-cell summary tables, a
self-contained HTML report, and SHA-256 provenance manifests.

ViralScan is developed at the [Leiden University Medical Centre (LUMC)](https://www.lumc.nl/)
and is independent of the earlier `huangyh09/ViralScan` pipeline (Ban et al., *Brain*, 2024).
Full documentation is available at **[mdmanurung.github.io/ViralScan](https://mdmanurung.github.io/ViralScan/)**.

---

## Core Capabilities

- **Curated 393-virus reference panel** — distributes 393 viral annotations via
  GitHub Releases (`viral-panel-v3.0`), downloaded and SHA-256-verified by
  `viralscan data fetch`.
- **Combined host + virus indexing (`viralscan build ref`)** — retrieves Ensembl
  host cDNA and GTF files alongside NCBI viral records so host and viral
  transcripts compete in a single index, with optional `--genome-dlist`
  host-genome masking and raw host-homology reporting. <!-- viralscan-claim:v3-reference-homology status=implemented_not_calibrated -->
- **Host-aware molecule multimapping** — defaults to `host-conservative-em-cell-af`
  (`--multimap-method conservative-em`), which excludes host–virus ambiguous
  molecule mass from primary viral estimates and resolves within-kingdom ambiguity
  by per-cell expectation–maximization (EM).
- **Explicit denominators and detection limits** — calls cells on the host
  transcriptome with EmptyDrops, reports comparable host-depth denominators, and
  estimates per-virus 95% limits of detection (LOD95; `results/viral_summary_core.tsv`,
  `results/sensitivity.tsv`).
- **Read-level verification and post-hoc analyses** — supports competitive read
  alignment and igv.js inspection (`viralscan evidence run`), viral gene-program
  scoring (`--gene-programs` and `viralscan rerun programs`, where KSHV defaults to
  the load-aware `betabinomial` mixed veto), depth-matched host-response modeling
  (`viralscan rerun hostresponse`), and Kraken2 or translated-sequence discovery
  (`viralscan discover`).
- **Bulk RNA-seq support (`viralscan bulk`, experimental)** — quantifies paired-end,
  single-end (`--single`), or multi-sample (`--samplesheet`) libraries using the
  same combined host + virus kallisto index (default gate: `--min-counts 10.0 --min-genes 1 --min-rpm 0.5`).
  Outputs include a fragment-level LOD95 depth floor, an HTML report, and optional
  competitive `minimap2` viral-versus-host read evidence (`--evidence`); thresholds
  remain provisional and are not yet validated on held-out bulk truth cohorts.
- **CLI and Python API (`viralscan`)** — exposes user-tunable command-line
  parameters alongside fixed internal defaults, and provides `open_run()`,
  `open_runs()`, `list_samples()`, `Run`, and `viralscan.references` for
  downstream analysis in notebooks and scripts.

**Validation status:** Detection defaults remain provisional (`defaults_status` in
`run_manifest.json`) until planted-truth validation (gate G5) is completed. Pre-v3
corrected or combined count outputs are incompatible with the v3 molecule-counting
contract. <!-- viralscan-claim:legacy-corrected-counts status=ineligible_legacy -->
See [Scope and limits](https://github.com/mdmanurung/ViralScan/blob/main/docs/scope.md).

---

## Installation

### Conda (recommended — full workflow)

```bash
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
conda env create -f environment.yml
conda activate viralscan
python -m pip install .
viralscan data install-tchem          # installs pinned tchem v0.1.0 (SHA-256 verified)
viralscan data fetch                  # fetches 393-annotation viral panel
viralscan check env --profile full
```

### pip (reference building, validation & read-level evidence)

The `1.0.0rc1` release candidate is published on TestPyPI only; PyPI receives releases
only from stable `MAJOR.MINOR.PATCH` tags, so `pip install ViralScan` becomes available
after the first stable release.

```bash
pip install --pre -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ ViralScan
viralscan check env --profile pip
```

The pip installation does not bundle native binaries. `viralscan build ref` requires
`kb` and `dustmasker` unless invoked with `--no-kb-ref --no-mask`, which writes the
combined FASTA and GTF files without building an index. `viralscan evidence run`
requires `minimap2` and `samtools`; see
[Installation](https://github.com/mdmanurung/ViralScan/blob/main/docs/installation.md).

### Container

A floating `:latest` image tag is published only for stable `MAJOR.MINOR.PATCH`
releases and is not available for the release candidate. Pull a versioned image tag
listed in the release notes, such as `ghcr.io/mdmanurung/viralscan:v1.0.0rc1` (after
confirming the tag exists), or use the Conda installation above.

### Agent skill

Every installation includes the `viralscan` agent skill. Run
`ViralScan-install-skills --agent {claude,codex,agents,claude-science}` (or `--dest <dir>`)
to copy the skill into a framework's skills directory so coding agents can inspect run
directories and select appropriate CLI subcommands.

See [Installation](https://github.com/mdmanurung/ViralScan/blob/main/docs/installation.md)
for barcode whitelist setup, Pixi, and Apptainer/Singularity instructions.

---

## Quickstart

See [Run ViralScan](https://github.com/mdmanurung/ViralScan/blob/main/docs/quickstart.md) for the full step-by-step guide. To verify a fresh installation end-to-end offline in ~2.5 min without external downloads, run `viralscan demo` first:

```bash
# 0. Verify the local installation end-to-end (~2.5 min, 16 SHA-256 digests, offline)
viralscan demo

# 1. Build a combined host + virus kallisto index
viralscan build ref \
  --host human \
  --virus-accessions NC_045512.2 NC_002021.3 \
  --output ref_human_virus/ \
  --ncbi-email you@example.org

# 2. Check sequencing chemistry
viralscan check chemistry \
  --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  -i ref_human_virus/index.idx -t ref_human_virus/t2g.txt

# 3. Quantify viral molecules
viralscan run \
  -t ref_human_virus/t2g.txt -i ref_human_virus/index.idx \
  -o output/ --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --kb-params auto

# 4. Validate manifests and count conservation
viralscan check run --run-dir output/

# Bulk RNA-seq (reuses the same combined host + virus index)
viralscan bulk \
  -i ref_human_virus/index.idx -t ref_human_virus/t2g.txt \
  --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --cores 8 -o bulk_output/
```

See [Benchmarks & Public Data Showcase](https://github.com/mdmanurung/ViralScan/blob/main/docs/benchmarks_and_showcase.md)
for measured runtime and memory benchmarks and public single-cell and bulk RNA-seq examples.

### Output directory structure

```text
output/
├── run_manifest.json
├── run_complete.json
├── combined_summary.tsv
└── sample/
    ├── report.html              # Interactive report (start here)
    ├── summary.txt              # Plain-text headline summary
    ├── results/                 # viral_summary_core.tsv, per_cell_viral.tsv, sensitivity.tsv, ...
    ├── plots/                   # UMI bar plots, super-expressor scatter plots, optional UMAP HTML
    ├── posthoc/                 # Post-hoc outputs (evidence/, programs/, hostresponse/, discovery/)
    ├── intermediate/            # Machine-only work dirs (kb-python/, read_filtered/, host_filtered/)
    └── log/                     # Logs and .done sentinels
```

### Python API

```python
from viralscan import open_run, references

run = open_run("output")
summary = run.detected(core=True)
adata = run.adata()
```

See the [API reference](https://github.com/mdmanurung/ViralScan/blob/main/docs/api.md) for `Run`, `open_run`, `references`, and
error types.

---

## Documentation

- [Installation](https://github.com/mdmanurung/ViralScan/blob/main/docs/installation.md)
- [Quickstart](https://github.com/mdmanurung/ViralScan/blob/main/docs/quickstart.md)
- [Reading Results](https://github.com/mdmanurung/ViralScan/blob/main/docs/results.md)
- [Reference Panel](https://github.com/mdmanurung/ViralScan/blob/main/docs/reference_panel.md)
- [Scope and limits](https://github.com/mdmanurung/ViralScan/blob/main/docs/scope.md)
- [FAQ](https://github.com/mdmanurung/ViralScan/blob/main/docs/faq.md)
- [Read-Level Evidence](https://github.com/mdmanurung/ViralScan/blob/main/docs/read_level_evidence.md)
- [Optional & Post-Hoc Analyses](https://github.com/mdmanurung/ViralScan/blob/main/docs/optional_analyses.md)
- [Benchmarks & Public Data Showcase](https://github.com/mdmanurung/ViralScan/blob/main/docs/benchmarks_and_showcase.md)
- [Examples & Vignettes](https://github.com/mdmanurung/ViralScan/blob/main/docs/vignettes/README.md)
- [Release policy](https://github.com/mdmanurung/ViralScan/blob/main/docs/release_policy.md)
- [CLI Reference](https://github.com/mdmanurung/ViralScan/blob/main/docs/cli_reference.md) · [Output Reference](https://github.com/mdmanurung/ViralScan/blob/main/docs/output_reference.md) · [API Reference](https://github.com/mdmanurung/ViralScan/blob/main/docs/api.md)

---

## Citation

If you use ViralScan in published work, please cite it using the metadata in
[`CITATION.cff`](https://github.com/mdmanurung/ViralScan/blob/main/CITATION.cff) (Emma Vonk and Mikhael D. Manurung, Leiden
University Medical Centre).

## License

MIT License — see [`LICENSE`](https://github.com/mdmanurung/ViralScan/blob/main/LICENSE).
