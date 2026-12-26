# Release, support and security policy

> **Accepted (PLAN `OPS-01` & `REL-15`, finalized 2026-12-19).** Security triage (7 days),
> fix (90 days), and maintainer contact routes are finalized below.
> Untagged statements restate `SECURITY.md`, `SUPPORT.md`, the release workflow or the
> pins listed under "What the repository pins today". The
> root-level [`SUPPORT.md`](https://github.com/mdmanurung/ViralScan/blob/main/SUPPORT.md)
> and [`SECURITY.md`](https://github.com/mdmanurung/ViralScan/blob/main/SECURITY.md)
> remain the short statements; this page is the full policy behind them.

## Project links

- [GitHub Issues](https://github.com/mdmanurung/ViralScan/issues) for bugs and
  support; [CONTRIBUTING.md](https://github.com/mdmanurung/ViralScan/blob/main/CONTRIBUTING.md)
  for contributions.
- [Changelog](changelog.md), {ref}`Upgrading from ViralScan 2.x <upgrading-2x>`,
  [Python API](api.md), and [Reference panel](reference_panel.md).

## Contact routes

GitHub Issues, GitHub Security Advisories, and maintainer email (`m.d.manurung@lumc.nl`)
are active contact routes.

| Purpose | Route |
|---|---|
| Reproducible bugs, feature requests | GitHub Issues |
| Suspected vulnerabilities | GitHub Security Advisories (private); fallback `m.d.manurung@lumc.nl` |
| Scientific incidents (false positive/negative, data loss, reference drift) | GitHub Issues with a reproducible packet; restricted data by `m.d.manurung@lumc.nl` only |
| Citation, licence, authorship questions | `m.d.manurung@lumc.nl` |

Never attach human-subject FASTQs, H5AD files, clinical metadata, credentials or
institutional paths to any public route.

## Supported versions

Stated in `SECURITY.md`: 1.0 development receives security fixes during the release-candidate
period, the latest stable 1.x line receives security and correctness fixes once 1.0 is stable,
and scientific output from 2.x and earlier is unsupported. The finer split below is accepted.

| Release line | Status | Receives |
|---|---|---|
| 1.0 release candidates (`1.0.0rc*`) | Active release candidate | All fixes; API/layout frozen except critical bugfixes |
| Latest stable 1.x | Supported | Security and correctness patches |
| Earlier stable 1.x minors | Not supported once a newer 1.x minor is stable | Upgrade to the latest 1.x |
| 2.x and earlier | Scientific output unsupported | Nothing; counts must be rebuilt ({ref}`upgrading <upgrading-2x>`) |

Only the latest stable minor line is supported. There is no support window for the previous minor
line.

## What the repository pins today

These are read from the files named, not chosen here. The support promise for each is the
supported-versions table above.

| Item | Pinned value | Source |
|---|---|---|
| Package version | `1.0.0rc1` | `src/viralscan/__init__.py` |
| Python (pip tier) | `>=3.11,<3.13`; CI runs 3.11 and 3.12 on ubuntu and macOS | `pyproject.toml`, `.github/workflows/ci.yml` |
| Full workflow toolchain | Python 3.11 on `linux-64`; `kb-python` 0.30.2, kallisto 0.52.0, bustools 0.45.1, STAR 2.7.11b, snakemake 9.23.1 | `environment.yml` |
| Release channel | tag `vMAJOR.MINOR.PATCH` publishes to PyPI and may advance the container `latest`; any other tag goes to TestPyPI | `.github/workflows/release.yml` |
| Reference manifest schema | `reference_manifest.json` `schema_version` accepts `3.0.0` and `3.0.1` | `src/viralscan/schemas/v3/reference_manifest.schema.json` |
| Run contract versions | JSON `schema_version` `3.0.0`; `count_schema_version` `3.0.0`; output layout 4 (readers accept layouts 1, 2, 3 and 4); inventory schema `1.1.0` | `src/viralscan/_internal/contract.py` |

## Versioning

The mapping of change types to version parts below is accepted. Releases use
`MAJOR.MINOR.PATCH` (the release workflow treats only a tag of exactly that shape as stable).

- **PATCH**: bug, security and correctness fixes; documentation. It must not
  change a documented output column, its meaning, or a default that alters
  scientific results.
- **MINOR**: new flags, subcommands or output columns that are additive and
  default-off or default-neutral. A change to a scientific default (for example
  which reference or multimapping method is used by default) is MINOR at the
  least, is recorded in `CHANGELOG.md`, and for pre-registered analyses needs a
  deviation record.
- **MAJOR**: removal of a deprecated interface, or a change to the molecule
  counting contract or an output schema major version.

## Resuming a run across versions

`viralscan run --resume` continues a run only when the run was made by the same ViralScan version and
the same options and inputs. The version is part of the run fingerprint, so a patch release also
refuses a resume, with a message that names both versions. Start the run again in a new output
directory, or finish it with the version that began it. `check run` reads output written by any
1.x version, because the layout and schema versions above do not change within a MAJOR line.

An unset option takes its documented default, so `--detection-min-cells 1` and leaving the flag out
are the same run. Changing a default is a MINOR change and therefore also a different run.

## Patch releases

The release workflow requires the latest completed, successful `ci.yml` push
run on `main` for the exact tagged commit. It builds distributions once,
checks their checksums, and gives the same artifacts to downstream jobs.
The OCI image is scanned before publication; its digest supplies the generated
Apptainer definition. This workflow preparation does not establish runtime parity.

Maintainers must resolve immutable Action pins and configure Trusted Publishers
and protected `testpypi`/`pypi` environments in repository settings. A workflow
environment declaration does not enable required reviewers. Stable publication
uses PyPI and may advance the container's `latest`; candidates use TestPyPI and
keep `latest` unchanged. Licence and vulnerability reports require review.

The triggers for a patch release are: a security fix; a correctness bug that changes
reported viral counts, calls or denominators; data loss or a silent wrong-sample
result; an installation break on a supported platform.

Every patch release must:

1. Pass the same gates as a minor release (lint, tests, `viralscan check env`,
   docs-consistency tests); no gate is skipped for urgency.
2. Add a `CHANGELOG.md` entry stating the affected versions and, for a
   correctness fix, whether previously produced results should be re-run.
3. Be built from a tagged commit with checksums recorded for the release
   artefacts.

If a correctness bug invalidates earlier results, the advisory states which
versions and which output tables are affected.

(upgrading-2x)=
## Upgrading from ViralScan 2.x

These flat command names are removed. Each exits 2 and names its replacement
(`REMOVED_COMMANDS` in `viralscan/_internal/cli/parsers.py`).

| Removed | Use |
|---------|-----|
| `check-chemistry` | `check chemistry` |
| `detect-chemistry` | `check chemistry` |
| `check-whitelist` | `check whitelist` |
| `validate-run` | `check run` |
| `doctor` | `check env` |
| `fetch-sra` | `data fetch-sra` |
| `evidence-plot` | `evidence plot` |
| `discover-collapse` | `discover collapse` |
| `discover-states` | `discover states` |
| `rerun-multimap` | `rerun multimap` |
| `rerun-programs` | `rerun programs` |
| `hostresponse` | `rerun hostresponse` |
| `build-ref` | `build ref` |
| `star-index` | `build star-index` |
| `translated-index` | `build translated-index` |
| `translated` | `discover translated` |
| `host-loss` | `dev host-loss` |

ViralScan 1.0 does **not** migrate legacy 2.x outputs in place. Pre-1.0 H5AD
matrices and summary tables used incompatible read/UMI counting rules; rebuild
references with `viralscan build ref` and re-run quantification from FASTQ.
For runs created earlier in the v3/1.0 development cycle (layout versions 1–3),
readers automatically fall back to the legacy paths, and `--resume` /
`rerun multimap` migrate intermediate directories cleanly under
`intermediate/`.

## Deprecation

The whole section is accepted, including the minimum of one MINOR release
before removal. The mechanism is `viralscan.utils.deprecation_message` (the CLI prints it as a `viralscan: warning:`
line) and `viralscan.utils.warn_deprecated` (a `FutureWarning` for a Python name). Both name the
replacement and the first release that may remove the interface, `DEPRECATION_REMOVAL` (1.1.0 for
anything deprecated in 1.0). `tests/test_deprecation.py` pins the wording.

- A CLI flag, output column, config key or Python API name is deprecated
  by (a) emitting a warning that names the replacement and the first release in
  which it may be removed, and (b) listing it in `CHANGELOG.md` and in the
  affected reference page.
- A deprecated interface keeps working for at least one MINOR release after
  the release that deprecates it, and is removed only in a release that
  `CHANGELOG.md` flags as removing it.
- Scientific-output changes are not "deprecated quietly": a changed meaning of
  an existing column is a schema-version change (`schema_version`), not a
  deprecation.
- Security or correctness fixes may remove an unsafe behaviour immediately;
  the changelog says so.

## Security response

Scope: code in this repository, the packaged data files, and the release
artefacts. Third-party tools (`kb`, `snakemake`, STAR, kallisto) are reported
upstream, with a note in the advisory if ViralScan needs a version pin.

| Step | Target |
|---|---|
| Acknowledge a private report | within 7 days (as stated in `SECURITY.md`) |
| Triage and confirm or reject, with severity | within 7 days |
| Fix, patch release, advisory published | within 90 days; coordinated with the reporter |
| Credit | reporter named in the advisory unless they decline |

Reports are handled privately until a fixed release exists. Fixes ship as a
patch release of the latest stable line; older lines are not backported.

<!-- MAINTAINER: supply the private contact (REL-15) before OPS-01 closes. -->
