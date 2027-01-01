# Documentation

`ViralScan` is a Python package and Snakemake workflow for quantifying viral RNA
in single-cell and bulk RNA-seq data, developed at the Leiden University Medical
Centre (LUMC) and independent of the earlier `huangyh09/ViralScan` pipeline
(Ban et al., *Brain*, 2024). ViralScan comprises two workflows:

- **Single-cell viral quantification and characterization (`viralscan run`)**:
  pseudoaligns paired-end FASTQ reads to a combined host + virus kallisto index,
  resolves multimapping by host-conservative per-cell expectation–maximization
  (EM), and calls cells on the host transcriptome. Downstream modules pair
  per-cell molecule counts with depth-aware super-expressor detection, viral
  gene-program scoring, host-response modeling, and competitive read-level
  verification.
- **Experimental bulk RNA-seq screening (`viralscan bulk`)**: reuses the same
  combined host + virus kallisto index and viral identity table to estimate
  fragment-level counts (`est_counts`), TPM, RPM, and Poisson 95%
  limit-of-detection (LOD95) depth floors, with optional competitive `minimap2`
  viral-versus-host read verification.

:::{note}
ViralScan reports *candidate* viral evidence accompanied by explicit denominators
and provenance receipts. A `detected` row is not a clinical diagnosis, and default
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

Install the full Conda toolchain or the lightweight pip tier, configure `tchem`,
and verify your setup with the offline `viralscan demo` check.
:::

:::{grid-item-card} Tutorials {octicon}`play;1em;`
:link: tutorials/index
:link-type: doc

Pre-rendered step-by-step notebooks covering quickstart quantification,
multimapping, denominators, herpesvirus case studies, and bulk RNA-seq.
:::

:::{grid-item-card} User guide {octicon}`info;1em;`
:link: user_guide/index
:link-type: doc

Methodological primers and task-oriented guides covering reference construction,
multimapping, super-expressors, read-level verification, and public benchmarks.
:::

:::{grid-item-card} API & CLI reference {octicon}`book;1em;`
:link: reference/index
:link-type: doc

Technical reference for the `viralscan` Python API, every CLI subcommand and
flag, and all output tables, layers, and provenance receipts.
:::

:::{grid-item-card} FAQ & Release policy {octicon}`question;1em;`
:link: faq
:link-type: doc

Answers to workflow questions, troubleshooting guidance, and version
compatibility rules, including {ref}`upgrading from 2.x <upgrading-2x>`.
:::

:::{grid-item-card} Developer & GitHub {octicon}`mark-github;1em;`
:link: developer/index
:link-type: doc

Codebase architecture, contract generators, release checks, and links to
[GitHub source and issues](https://github.com/mdmanurung/ViralScan).
:::
::::

## Project and support

Upgrading from ViralScan 2.x? See the {ref}`Release policy <upgrading-2x>`
(ViralScan 1.0 does not migrate legacy 2.x outputs in place). For user support
and security reporting, see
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
