# API & Reference

Use ViralScan from the command line (`viralscan`) for end-to-end workflows, or
import the Python API to inspect finished runs, build references, and run
downstream analyses in notebooks:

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

`open_run`, `open_runs`, `list_samples`, `Run` methods (including
`enrichment`, `coinfection`, `evidence`), and `viralscan.references`.
:::

:::{grid-item-card} CLI reference {octicon}`terminal;1em;`
:link: /cli_reference
:link-type: doc

Every `viralscan` subcommand, flag, default value, exit code, and removed
2.x command mapping.
:::

:::{grid-item-card} Output reference {octicon}`table;1em;`
:link: /output_reference
:link-type: doc

Exact run directory layout, core TSV column dictionaries, AnnData layers,
QC receipts, and optional arm tables.
:::
::::

```{toctree}
:hidden: true
:maxdepth: 2

/api
/cli_reference
/output_reference
```
