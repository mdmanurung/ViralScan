# ViralScan

**ViralScan quantifies viral RNA at single-cell resolution.** It pseudoaligns
paired-end FASTQ files against a combined host + virus kallisto index, counts
corrected (cell barcode, UMI) molecules for each virus and cell, and writes a
self-contained HTML report, per-virus and per-cell tables, and provenance
receipts.

ViralScan reports *candidate* evidence with explicit denominators. A `detected`
row is not a diagnosis, and passing a threshold does not establish infection.

[![CI](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml/badge.svg)](https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/mdmanurung/ViralScan/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mdmanurung/ViralScan)
[![PyPI](https://img.shields.io/pypi/v/ViralScan)](https://pypi.org/project/ViralScan/)

## Quick start

1. [Install](installation.md) the full toolchain (`conda` + `viralscan data install-tchem` + `viralscan data fetch`).
2. [Run](quickstart.md) a sample: build a combined host + virus reference, check
   chemistry, quantify, validate, and open `report.html`.
3. [Read the results](results.md): molecule units, denominators, sensitivity
   limits, and candidate checks.

Worked notebooks are under [Examples](vignettes/README.md). Every flag, output
file, and Python symbol is documented in the [CLI reference](cli_reference.md),
[Output reference](output_reference.md), and [API reference](api.md).

## Inputs at a glance

- **Reads:** paired-end FASTQ (optionally gzipped), where R1 carries the cell
  barcode and UMI. Supports 10x 3′, 10x 5′, and Drop-seq chemistries.
- **Reference:** a kallisto `index.idx` and `t2g.txt`. Build a combined
  host + virus index with `viralscan build ref`, or fetch the 393-annotation
  viral panel with `viralscan data fetch` ([Reference panel](reference_panel.md)).
- **Toolchain:** Linux x86-64, Python 3.11+, `kb-python`, `snakemake`,
  `kallisto`, `bustools`, and `STAR`. EmptyDrops cell calling uses R with
  `DropletUtils`.

## Project

Upgrading from ViralScan 2.x? See [Release policy](release_policy.md#upgrading-from-viralscan-2x)
(ViralScan 1.0 does not migrate legacy 2.x outputs in place). Support routes and
security reporting are in
[SUPPORT.md](https://github.com/mdmanurung/ViralScan/blob/main/SUPPORT.md) and
[SECURITY.md](https://github.com/mdmanurung/ViralScan/blob/main/SECURITY.md).

```{toctree}
:hidden:
:maxdepth: 1
:caption: Getting Started

installation
quickstart
results
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Guides & Examples

reference_panel
read_level_evidence
optional_analyses
vignettes/README
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Reference

cli_reference
output_reference
api
faq
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Project

release_policy
changelog
```
