# ViralScan

[![CI](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml/badge.svg)](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/mdmanurung/ViralScan/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mdmanurung/ViralScan)
[![PyPI](https://img.shields.io/pypi/v/ViralScan)](https://pypi.org/project/ViralScan/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/mdmanurung/ViralScan/blob/main/LICENSE)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12-blue)](https://pypi.org/project/ViralScan/)

**ViralScan** quantifies viral RNA from single-cell RNA-seq (`viralscan run`) and
experimental bulk RNA-seq (`viralscan bulk`) FASTQ files. Powered by [kallisto | bustools](https://www.kallistobus.tools/)
(`kb-python`) and Snakemake, it builds combined host + virus references, counts
corrected `(cell barcode, UMI)` viral molecules (or fragment-level counts/TPM/RPM
in bulk), applies host-aware multimapping allocation, and produces per-virus and
per-cell summary tables, an interactive HTML report, and SHA-256 provenance manifests.

ViralScan is developed at the [Leiden University Medical Centre (LUMC)](https://www.lumc.nl/)
(independent of and distinct from the earlier `huangyh09/ViralScan` pipeline, Ban et al., *Brain* 2024).
Full documentation lives at **[mdmanurung.github.io/ViralScan](https://mdmanurung.github.io/ViralScan/)**.

---

## Core Capabilities

- **393 curated viral annotations** distributed via GitHub Releases
  (`viral-panel-v3.0`, downloaded and SHA-256-verified by `viralscan data fetch`).
- **Combined host + virus indexing (`viralscan build ref`)** — fetches Ensembl
  host cDNA/GTF and NCBI viral records so host and viral transcripts compete in
  one index, with optional `--genome-dlist` host-genome masking and raw
  host-homology reporting. <!-- viralscan-claim:v3-reference-homology status=implemented_not_calibrated -->
- **Host-aware molecule multimapping** — defaults to `host-conservative-em-cell-af`
  (`--multimap-method conservative-em`), keeping host–virus ambiguous mass out of
  primary viral counts while resolving within-kingdom ambiguity via per-cell EM.
- **Honest denominators & sensitivity** — EmptyDrops cell calling on the host
  transcriptome, comparable host-depth denominators, and per-virus LOD95
  sensitivity estimates (`results/viral_summary_core.tsv`, `results/sensitivity.tsv`).
- **Read-level evidence & optional arms** — competitive read alignment &
  igv.js inspection (`viralscan evidence run`), gene-programme scoring
  (`--gene-programs` / `viralscan rerun programs`; KSHV defaults to the
  load-aware `betabinomial` mixed veto), depth-matched host-response modelling
  (`viralscan rerun hostresponse`), and Kraken2 / translated discovery
  (`viralscan discover`).
- **Bulk RNA-seq support (`viralscan bulk`, experimental)** — paired-end, single-end (`--single`),
  or multi-sample (`--samplesheet`) quantification reusing the same combined host +
  virus kallisto index (default gate `--min-counts 10.0 --min-genes 1 --min-rpm 0.5`),
  with fragment-level LOD95 floor, HTML report, and optional competitive
  `minimap2` viral-vs-host read evidence (`--evidence`). Thresholds are provisional
  and not yet validated on held-out bulk truth cohorts.
- **Streamlined CLI & Python API (`viralscan`)** — exposes only user-tunable
  options (calibrated internal defaults under the hood), plus `open_run()`,
  `open_runs()`, `list_samples()`, `Run`, and `viralscan.references` for
  downstream analysis in notebooks and pipelines.

**Validation status:** the detection defaults are provisional (`defaults_status` in
`run_manifest.json`) until the planted-truth validation (gate G5) closes; pre-v3
corrected/combined counts are incompatible with the v3 molecule-counting contract.
<!-- viralscan-claim:legacy-corrected-counts status=ineligible_legacy --> See
[Scope and limits](https://github.com/mdmanurung/ViralScan/blob/main/docs/scope.md).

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

The 1.0.0rc1 release candidate is on TestPyPI only. A stable `MAJOR.MINOR.PATCH` tag
publishes to PyPI, so `pip install ViralScan` works only after the first stable release.

```bash
pip install --pre -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ ViralScan
viralscan check env --profile pip
```

The pip tier has no native tools. `viralscan build ref` needs `kb` and `dustmasker`
unless you pass `--no-kb-ref --no-mask` (it then writes the FASTA and GTF but no index).
`viralscan evidence run` needs `minimap2` and `samtools`; see
[Installation](https://github.com/mdmanurung/ViralScan/blob/main/docs/installation.md).

### Container

The `:latest` tag moves only on a stable `MAJOR.MINOR.PATCH` release tag, so it does not
exist for the release candidate. Use the versioned tag from the release notes, for example
`ghcr.io/mdmanurung/viralscan:v1.0.0rc1` (check the tag exists first), or the conda install above.

### Agent skill

Any install also ships the `viralscan` agent skill: run
`ViralScan-install-skills --agent {claude,codex,agents,claude-science}` (or `--dest <dir>`) to copy
it into that framework's skills directory, so an agent can answer questions about a run directory
and pick the right CLI subcommand.

See [Installation](https://github.com/mdmanurung/ViralScan/blob/main/docs/installation.md) for barcode whitelist setup, Pixi, and
Apptainer/Singularity instructions.

---

## Quickstart

See [Run ViralScan](https://github.com/mdmanurung/ViralScan/blob/main/docs/quickstart.md) for the complete step-by-step guide. To verify a fresh installation end-to-end in ~2.5 min with no downloads, run `viralscan demo` first:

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
for measured runtime/memory benchmarks and real public dataset examples across single-cell and bulk RNA-seq.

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

If you use ViralScan in your research, please cite it using the metadata in
[`CITATION.cff`](https://github.com/mdmanurung/ViralScan/blob/main/CITATION.cff) (Emma Vonk & Mikhael D. Manurung, Leiden
University Medical Centre).

## License

MIT License — see [`LICENSE`](https://github.com/mdmanurung/ViralScan/blob/main/LICENSE).
