# ViralScan

[![CI](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml/badge.svg)](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/mdmanurung/ViralScan/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mdmanurung/ViralScan)
[![PyPI](https://img.shields.io/pypi/v/ViralScan)](https://pypi.org/project/ViralScan/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.11-blue)](https://pypi.org/project/ViralScan/)

**ViralScan** quantifies viral RNA at single-cell resolution from paired-end
scRNA-seq FASTQ files. Powered by [kallisto | bustools](https://www.kallistobus.tools/)
(`kb-python`) and Snakemake, it builds combined host + virus references, counts
corrected `(cell barcode, UMI)` viral molecules, applies host-aware multimapping
allocation, and produces per-virus and per-cell summary tables, an interactive
HTML report, and SHA-256 provenance manifests.

ViralScan is developed at the [Leiden University Medical Centre (LUMC)](https://www.lumc.nl/).
Full documentation lives at **[mdmanurung.github.io/ViralScan](https://mdmanurung.github.io/ViralScan/)**.

---

## Core Capabilities

- **393 curated viral annotations** distributed via GitHub Releases
  (`viral-panel-v3.0`, downloaded and SHA-256-verified by `viralscan data fetch`).
- **Combined host + virus indexing (`viralscan build ref`)** — fetches Ensembl
  host cDNA/GTF and NCBI viral records so host and viral transcripts compete in
  one index.
- **Host-aware molecule multimapping** — defaults to `host-conservative-em-cell-af`
  (`--multimap-method conservative-em`), keeping host–virus ambiguous mass out of
  primary viral counts while resolving within-kingdom ambiguity via per-cell EM.
- **Honest denominators & sensitivity** — EmptyDrops cell calling on the host
  transcriptome, comparable host-depth denominators, and per-virus LOD95
  sensitivity estimates (`results/viral_summary_core.tsv`, `results/sensitivity.tsv`).
- **Read-level evidence & optional arms** — competitive read alignment &
  igv.js inspection (`viralscan evidence`), gene-programme scoring
  (`--gene-programs` / `viralscan rerun programs`), host-response modelling
  (`viralscan rerun hostresponse`), and Kraken2 / translated discovery
  (`viralscan discover`).
- **Clean Python API (`viralscan`)** — `open_run()`, `Run`, and
  `viralscan.references` for downstream analysis in notebooks and pipelines.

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

```bash
pip install ViralScan
viralscan check env --profile pip
```

### Container

```bash
docker run --rm -v "$PWD":/data ghcr.io/mdmanurung/viralscan:latest --help
```

### Agent skill

Any install also ships the `viralscan` agent skill: run
`ViralScan-install-skills --agent {claude,codex,agents,claude-science}` (or `--dest <dir>`) to copy
it into that framework's skills directory, so an agent can answer questions about a run directory
and pick the right CLI subcommand.

See [Installation](docs/installation.md) for barcode whitelist setup, Pixi, and
Apptainer/Singularity instructions.

---

## Quickstart

See [Run ViralScan](docs/quickstart.md) for the complete step-by-step guide:

```bash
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
```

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

See the [API reference](docs/api.md) for `Run`, `open_run`, `references`, and
error types.

---

## Documentation

- [Installation](docs/installation.md)
- [Quickstart](docs/quickstart.md)
- [Reading Results](docs/results.md)
- [Reference Panel](docs/reference_panel.md)
- [Read-Level Evidence](docs/read_level_evidence.md)
- [Optional & Post-Hoc Analyses](docs/optional_analyses.md)
- [Examples & Vignettes](docs/vignettes/README.md)
- [CLI Reference](docs/cli_reference.md) · [Output Reference](docs/output_reference.md) · [API Reference](docs/api.md)

---

## Citation

If you use ViralScan in your research, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff) (Emma Vonk & Mikhael D. Manurung, Leiden
University Medical Centre).

## License

MIT License — see [`LICENSE`](LICENSE).
