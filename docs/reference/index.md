# API & Reference

Run ViralScan from the command line (`viralscan`) for end-to-end FASTQ
quantification, or import the Python API to inspect completed runs, construct
reference indices, and perform downstream analyses in notebooks or scripts:

```python
import viralscan
```

```bash
viralscan --help
```

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} Python API {octicon}`code;1em;`
:link: /api
:link-type: doc

`open_run`, `open_runs`, `list_samples`, `Run` analysis methods (including
`enrichment`, `coinfection`, and `evidence`), and `viralscan.references`.
:::

:::{grid-item-card} CLI reference {octicon}`terminal;1em;`
:link: /cli_reference
:link-type: doc

Every `viralscan` subcommand, option, default value, exit code, and migration
mapping from removed 2.x commands.
:::

:::{grid-item-card} Output reference {octicon}`table;1em;`
:link: /output_reference
:link-type: doc

Run directory layout, tab-separated output schemas, AnnData count layers,
quality-control receipts, and optional-module tables.
:::
::::

```{toctree}
:hidden: true
:maxdepth: 2

/api
/cli_reference
/output_reference
```
