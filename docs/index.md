# Documentation

`ViralScan` is a Python package and workflow for quantifying viral RNA from
single-cell and bulk RNA-seq data, developed at Leiden University Medical
Centre (LUMC) and distinct from `huangyh09/ViralScan` (Ban et al., *Brain*
2024). ViralScan has two main components:

- **Single-cell viral quantification and forensics (`viralscan run`)**:
  pseudoaligns paired-end FASTQ reads against a combined host + virus kallisto
  index, resolves multimapping with host-conservative per-cell EM, calls
  cells on the host transcriptome, and pairs per-cell molecule tables with
  depth-aware super-expressor calling, gene-programme scoring, host-response
  modelling, and competitive read-level verification.
- **Experimental bulk RNA-seq screening (`viralscan bulk`)**: reuses the same
  combined host + virus kallisto index and virus identity table to produce
  fragment-level `est_counts`, TPM, RPM, Poisson LOD95 depth floors, and
  optional competitive `minimap2` viral-vs-host read evidence.

:::{note}
ViralScan reports *candidate* viral evidence with explicit denominators and
provenance receipts. A `detected` row is not a clinical diagnosis, and default
1.0 runs do not certify viral absence. See {doc}`scope` for full evidentiary
boundaries.
:::

<div class="vs-badges">
<a href="https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml"><img src="https://github.com/mdmanurung/ViralScan/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://app.codecov.io/gh/mdmanurung/ViralScan"><img src="https://codecov.io/gh/mdmanurung/ViralScan/branch/main/graph/badge.svg" alt="codecov"></a>
<a href="https://pypi.org/project/ViralScan/"><img src="https://img.shields.io/pypi/v/ViralScan" alt="PyPI"></a>
</div>

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} Installation {octicon}`plug;1em;`
:link: installation
:link-type: doc

New to *ViralScan*? Install the full conda toolchain or the lightweight pip
tier, configure `tchem`, and run the offline `viralscan demo` self-check.
:::

:::{grid-item-card} Tutorials {octicon}`play;1em;`
:link: tutorials/index
:link-type: doc

Step-by-step pre-rendered notebooks covering quickstart quantification,
multimapping, denominators, herpesvirus case studies, and bulk RNA-seq.
:::

:::{grid-item-card} User guide {octicon}`info;1em;`
:link: user_guide/index
:link-type: doc

Mathematical methodology primers and task-oriented guides covering references,
multimapping, super-expressors, read-level verification, and public benchmarks.
:::

:::{grid-item-card} API & CLI reference {octicon}`book;1em;`
:link: reference/index
:link-type: doc

Complete technical reference for the `viralscan` Python API, every CLI
subcommand and flag, and all output tables, layers, and provenance receipts.
:::

:::{grid-item-card} FAQ & Release policy {octicon}`question;1em;`
:link: faq
:link-type: doc

Answers to common workflow questions, troubleshooting, and version
compatibility rules (including {ref}`upgrading from 2.x <upgrading-2x>`).
:::

:::{grid-item-card} Developer & GitHub {octicon}`mark-github;1em;`
:link: developer/index
:link-type: doc

Codebase architecture, contract generators, release checks, and links to
[GitHub source & issues](https://github.com/mdmanurung/ViralScan).
:::
::::

## Project and support

Upgrading from ViralScan 2.x? See {ref}`Release policy <upgrading-2x>`
(ViralScan 1.0 does not migrate legacy 2.x outputs in place). For help and
security reporting, see
[SUPPORT.md](https://github.com/mdmanurung/ViralScan/blob/main/SUPPORT.md) and
[SECURITY.md](https://github.com/mdmanurung/ViralScan/blob/main/SECURITY.md).

```{toctree}
:hidden: true
:maxdepth: 2
:titlesonly: true

installation
tutorials/index
user_guide/index
reference/index
developer/index
faq
release_policy
changelog
references
```
