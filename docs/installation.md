# Installation

## Quick install

Install ViralScan into a fresh `conda` environment (recommended for the full
single-cell and bulk quantification workflow) or via `pip` for lightweight
reference inspection, run validation, and post-hoc Python analysis.

::::{tab-set}

:::{tab-item} Conda (full workflow)
```bash
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
conda env create -f environment.yml
conda activate viralscan
python -m pip install .
viralscan data install-tchem
viralscan check env --profile full
```
:::

:::{tab-item} pip (lightweight tier)
```bash
python -m venv .viralscan-env
source .viralscan-env/bin/activate
pip install ViralScan
viralscan check env --profile pip
```
:::

:::{tab-item} Verify offline (~2.5 min)
```bash
viralscan demo
```
:::
::::

## Installation tiers and prerequisites

ViralScan supports two installation tiers:

- **pip tier** (`pip install ViralScan`; Python 3.11–3.12, `requires-python = ">=3.11,<3.13"`):
  supports `build ref`, `evidence run`, `check run`, and `check env --profile pip`
  without Snakemake. Several subcommands still invoke native binaries that
  `check env --profile pip` does not test: `build ref` exits with code 2 unless `kb`
  and `dustmasker` (BLAST+) are available, so pip-only installations must pass
  `build ref --no-kb-ref --no-mask` to write the combined FASTA and GTF files without
  building an index. Likewise, `evidence run` requires `minimap2` and `samtools`, and
  `--blast` additionally requires `blastn` and `makeblastdb`.
- **Full tier** (quantification workflow): uses Python 3.11 on `linux-64` (the
  canonical tested toolchain) together with [kb-python](https://www.kallistobus.tools/)
  (`kb`), [Snakemake](https://snakemake.readthedocs.io/en/stable/) 9 (`>=9,<10`),
  kallisto, bustools, and STAR. EmptyDrops cell calling also requires R with
  `DropletUtils`. Running `pip install "ViralScan[full]"` installs only the Python
  dependencies of this tier; `kb`, kallisto, bustools, and STAR must be installed
  through Conda. Coverage tracks in `evidence plot` require `pyBigWig`, which is
  included in `environment.yml` or installed via `pip install "ViralScan[coverage]"`.
- **Python versions:** CI tests Python 3.11 and 3.12. Python 3.10 is end-of-life and
  unsupported in 1.0, and Python 3.13 is untested, undeclared in package classifiers,
  and unsupported in 1.0. Optional `--scautoqc` (`sctk==0.2.0`) supports Python 3.11
  only.

## Conda (recommended)

```bash
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
conda env create -f environment.yml
conda activate viralscan
python -m pip install .
viralscan check env --profile full
```

`environment.yml` pins Python, `kb-python`, `snakemake`, kallisto, bustools, STAR,
samtools, minimap2, BLAST, CD-HIT, and R with `DropletUtils`. The final two commands
install the repository checkout and verify that every full-workflow dependency is on
`PATH`. Because `tchem` is not distributed on Conda, install it separately using the
[tchem instructions](#tchem-chemistry-second-opinion) below.

Two optional extras can be installed in the same environment with
`python -m pip install -e '.[<extra>]'`: `scautoqc` (SCTK and pybiomart for
`--scautoqc`, where the first opt-in run queries Ensembl and caches gene annotations in
the sample's `results/scautoqc_gene_annotations.tsv`) and `enrichment` (`gget>=0.27.9`
for `viralscan rerun hostresponse --enrichment`). Neither extra is required for
standard quantification or host-response modeling.

## Resources (measured examples)

The measurements below illustrate representative runtime and memory usage rather than
strict hardware requirements; actual resource consumption scales with host genome size,
viral panel size, and sequencing depth. See
[Benchmarks & Public Data Showcase](benchmarks_and_showcase.md) for the complete
benchmark table and public dataset runs.

| Step | Input | Cores | Wall time | Peak memory |
|---|---|---:|---:|---:|
| `viralscan build ref` | human Ensembl 116 plus 393 viral annotations (`552df863`, pre-`BUILDREF-SPEED-01`) | 8 | 9 h 50 min | 45.8 GiB |
| `viralscan run` (10x 3′ v3 negative) | PBMC 1k v3 (66.6 M pairs, 1,183 called cells; `1.0.0rc1`) | 8 | 24 min 15 sec | 4.04 GiB |
| `viralscan run` (10x 3′ v2 EBV LCL) | `SRR12682296` (127.0 M pairs, 2,662 called cells; `1.0.0rc1`) | 8 | 1 h 04 min | 10.78 GiB |
| `viralscan run` (Drop-seq Ebolavirus) | `SRR12698509` (273.9 M pairs, 2,402 called cells; `1.0.0rc1`) | 8 | 1 h 29 min | 23.51 GiB |
| `viralscan run` (10x 3′ v3 HPV16) | `SRR13927092` (310.5 M pairs, 13,896 called cells; `1.0.0rc1`) | 8 | 2 h 24 min | 11.01 GiB |
| `viralscan bulk --samplesheet --evidence` (experimental) | Influenza A `SRR25779462` (26.7 M) + mock `SRR25779471` (25.6 M) + `minimap2` (`1.0.0rc1`) | 8 | 23 min 54 sec | 6.72 GiB |
| `viralscan demo` | bundled synthetic self-check + `kb ref` + 16/16 SHA-256 digests (`1.0.0rc1`) | 4 | 2 min 26 sec | 4.00 GiB |

In the pre-optimization (`552df863`) reference build, ~6.5 h were spent in the Python
manifest k-mer screen and ~3.2 h in `kb ref`, producing a 482–506 MB index. Subsequent
optimizations (`BUILDREF-SPEED-01` and `D3`) reduced the k-mer screen to ~6–8 min,
although a complete re-timing on `1.0.0rc1` is pending. Reserve ~15–20 GiB of free disk
space for `combined.fa`, `combined.gtf`, and index build intermediates, and allocate at
least 16–32 GiB of RAM for routine full-depth single-cell runs (48 GiB for a full
human + 393-virus reference build).

## tchem (chemistry second opinion)

[tchem](https://github.com/Tussl-Co/TusslChemistry) (Apache-2.0, Rust binary) infers
sequencing chemistry from the initial reads of a library. `viralscan run` uses `tchem`
to confirm 3′ libraries: when `tchem` is absent, `run` stops with exit code 2 unless
`--strand` is supplied, and `--kb-params auto` always stops because it accepts an
inferred parameter only when `tchem` agrees with the built-in chemistry detector or the
strand pilot. ViralScan has been tested with **v0.1.0** (the sole release; this reflects
a tested version rather than a validation claim), and the container images pin this
version. Because no Conda or PyPI package exists, download the release archive and
verify it against the SHA-256 digests below. These digests were recorded from the
published `.sha256` release files on 2026-11-26; do not substitute a digest downloaded
alongside the archive.

| Asset (`tchem-v0.1.0-<target>.tar.gz`) | sha256 |
|---|---|
| `x86_64-unknown-linux-musl` | `9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e` |
| `aarch64-unknown-linux-musl` | `df31fd49bfdc3c8ec64cdc54b4cf1c0e62e5078cb9a909234600891d7a19159f` |
| `x86_64-apple-darwin` | `98478f308a8bdbbc3472fdd625ef3cbc833bf1623fde01dac1975ca3a3802a09` |
| `aarch64-apple-darwin` | `05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639` |

Install `tchem` into the active environment with one command, which downloads the archive and verifies its pinned SHA-256 digest automatically:

```bash
viralscan data install-tchem
```

Alternatively, install manually into `$CONDA_PREFIX` on Linux x86_64 (use `$HOME/.local` for a pip installation):

```bash
T=x86_64-unknown-linux-musl
curl -fsSLO https://github.com/Tussl-Co/TusslChemistry/releases/download/v0.1.0/tchem-v0.1.0-$T.tar.gz
echo "9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e  tchem-v0.1.0-$T.tar.gz" | sha256sum -c -
mkdir -p "$CONDA_PREFIX/opt/tchem" && tar -xzf tchem-v0.1.0-$T.tar.gz -C "$CONDA_PREFIX/opt/tchem" --strip-components=1
ln -sf "$CONDA_PREFIX/opt/tchem/bin/tchem" "$CONDA_PREFIX/bin/tchem"
```

On macOS (Apple Silicon shown; use `x86_64-apple-darwin` and its matching digest on Intel), verify with `shasum` rather than `sha256sum`:

```bash
T=aarch64-apple-darwin
curl -fsSLO https://github.com/Tussl-Co/TusslChemistry/releases/download/v0.1.0/tchem-v0.1.0-$T.tar.gz
echo "05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639  tchem-v0.1.0-$T.tar.gz" | shasum -a 256 -c -
mkdir -p "$HOME/.local/opt/tchem" && tar -xzf tchem-v0.1.0-$T.tar.gz -C "$HOME/.local/opt/tchem" --strip-components=1
mkdir -p "$HOME/.local/bin" && ln -sf "$HOME/.local/opt/tchem/bin/tchem" "$HOME/.local/bin/tchem"
```

From a repository checkout, `python scripts/install_tchem.py --prefix "$CONDA_PREFIX"`
performs the same installation and SHA-256 verification for any of the four targets; in
Pixi, run `pixi run install-tchem`. `viralscan check env` reports the detected `tchem`
path and version and emits a warning if `tchem` is absent or its version is not 0.1.0,
without changing its exit code.

**Barcode whitelists.** `tchem` requires vendor barcode whitelists, which are not
bundled with ViralScan because they remain under vendor distribution terms (10x Genomics
whitelists total ~315 MB). Download them once with the script included in the `tchem`
archive:

```bash
"$CONDA_PREFIX/opt/tchem/scripts/fetch_whitelists.sh" "$HOME/tchem_whitelists"
# 10x Flex lists ship only inside Cell Ranger: add --cellranger <install dir> to copy them
```

Pass the resulting directory to `run` and `check chemistry` via
`--tchem-whitelists DIR`, or set `VIRALSCAN_TCHEM_WHITELISTS=DIR` (`tchem`'s native
`TUSSL_CHEMISTRY_WHITELISTS` variable is also recognized). ViralScan locates the `tchem`
binary in order of precedence: `--tchem-bin`, `VIRALSCAN_TCHEM`, and `PATH`. When
running inside a container, mount the whitelist directory and export the environment
variable: `docker run -v "$HOME/tchem_whitelists":/whitelists -e VIRALSCAN_TCHEM_WHITELISTS=/whitelists ...`.
Both the Docker image and `Singularity.pixi.def` fetch and verify this pinned `tchem`
archive during image build while retaining `tchem`'s `LICENSE` and `NOTICE` files in
`/opt/tchem`; `Singularity.def` inherits it from the OCI image and fails its `%test`
block on any other version. Docker images are built for `linux/amd64` only.

## Pixi

[Pixi](https://pixi.sh) installs the same pinned dependencies as `environment.yml` from
the repository's `pixi.toml` (`linux-64`):

```bash
curl -fsSL https://pixi.sh/install.sh | bash   # once
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
pixi install                                    # default environment
pixi run doctor                                 # viralscan check env --profile full
pixi run viralscan --help
```

Additional environments are defined for development (`pixi install -e dev`, adding
pytest, ruff, and mypy; run tests with `pixi run -e dev test`), documentation
(`pixi install -e docs`; build this site into `docs/_build/html` with
`pixi run -e docs docs`), and discovery (`pixi install -e discovery`, adding Kraken2).
Keep both the repository checkout and the Pixi cache on a local disk, as network
filesystems can trigger `uv` cache lock timeouts during dependency solving. Commit
`pixi.lock` once generated so environments resolve identically across machines.

## Containers

`Singularity.pixi.def` builds a single container image with ViralScan and its full tool
suite from `pixi.toml`. Because it re-solves dependencies at build time, treat it as a
development and convenience image rather than a frozen release artifact. Build and run
it from the repository root with `APPTAINER_TMPDIR` placed on a local disk (build time
is ~20 min):

```bash
export APPTAINER_TMPDIR=/tmp/$USER-apptainer && mkdir -p "$APPTAINER_TMPDIR"
apptainer build viralscan-pixi.sif Singularity.pixi.def
apptainer test viralscan-pixi.sif        # runs viralscan check env --profile full
apptainer run --bind /path/to/data:/data viralscan-pixi.sif run \
  -t /data/t2g.txt -i /data/index.idx -o /data/out --strand auto \
  --r1 /data/a_1.fastq.gz --r2 /data/a_2.fastq.gz
```

Release images replay the committed `environment.explicit.txt` lockfile and install the
tested wheel instead of building directly from a repository checkout:

```bash
docker build --build-context wheel=./dist -t viralscan:release-test .
python scripts/release_sif_definition.py \
  ghcr.io/mdmanurung/viralscan@sha256:<full-digest> > Singularity.release.def
apptainer build viralscan.sif Singularity.release.def
```

The root `Singularity.def` is a template; `release_sif_definition.py` rejects mutable
tags and requires a full image digest. Versioned container images are listed in the
release notes when published; a verified v3 image and Docker/Apptainer parity receipt
remain pending.

## pip only

```bash
pip install ViralScan                 # pip tier
pip install "viralscan[full]"         # adds snakemake, scanpy, scikit-learn, plotly, pyfiglet
conda install -c bioconda -c conda-forge kb-python kallisto bustools star   # native tools
viralscan check env --profile full
```

A quantification run exits with an error naming the `full` extra whenever `snakemake` or
`kb` is absent. Because `snakemake` depends transitively on `connection_pool`, which
fails to build under recent `setuptools` releases, install it through Conda rather than
pip. Conda remains the recommended route for the full workflow.

## The bundled viral reference panel

By default, ViralScan looks up viral GTF annotations in its bundled panel cache (the GTF
files from `src/viralscan/data/`, stored in `~/.cache/viralscan/data/`). A run requires
this cache only when its kallisto index lacks a `<index>.build_manifest.json` file;
every index created by `viralscan build ref` includes that manifest and carries its own
viral gene list, and runs supplying `--gtf` or `--ncbi-accession` do not need the cache.

`viralscan data fetch` downloads and verifies the 393-annotation panel archive from
GitHub Releases (`viral-panel-v3.0`):

```bash
viralscan data fetch                                   # ~/.cache/viralscan/data/
viralscan data fetch --cache-dir /shared/viralscan-cache   # shared HPC cache
```

To use a shared cache, pass `viralscan run --cache-dir /shared/viralscan-cache ...` or
set `VIRALSCAN_CACHE=/shared/viralscan-cache` for both commands. `viralscan data fetch`
verifies the archive SHA-256 checksum before unpacking. If the release asset has not yet
been published, build an index directly with `viralscan build ref` or supply `--gtf`.
