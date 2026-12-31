# Installation

## Quick install

Install ViralScan into a fresh `conda` environment (recommended for the full
single-cell and bulk quantification workflow) or via `pip` for lightweight
reference inspection, validation, and post-hoc Python analysis.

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

ViralScan installs in two tiers.

- **pip tier** (`pip install ViralScan`, Python 3.11–3.12, `requires-python = ">=3.11,<3.13"`): `build ref`, `evidence run`,
  `check run`, `check env --profile pip`. No Snakemake is needed, but some commands call
  native tools that `check env --profile pip` does not test. `build ref` exits 2 without
  `kb` and `dustmasker` (BLAST+), so with pip alone run it as
  `build ref --no-kb-ref --no-mask`: it writes the FASTA and GTF but no index.
  `evidence run` needs `minimap2` and `samtools`,
  and `--blast` adds `blastn` and `makeblastdb`.
- **Full tier** (quantification workflow): Python 3.11 on `linux-64` (the canonical,
  tested toolchain), [kb-python](https://www.kallistobus.tools/) (`kb` command) and
  [Snakemake](https://snakemake.readthedocs.io/en/stable/) 9 (`>=9,<10`), plus kallisto,
  bustools and STAR. EmptyDrops cell calling additionally needs R with `DropletUtils`.
  `pip install "ViralScan[full]"` adds the Python packages of this tier, not the native
  tools: `kb`, kallisto, bustools and STAR always come from conda. `evidence plot` coverage
  tracks also need `pyBigWig` (included in `environment.yml`, or `pip install "ViralScan[coverage]"`).
- **Python versions:** 3.11 and 3.12 are tested in CI (Python 3.10 is end-of-life and
  unsupported from 1.0). Python 3.13 is not tested and not declared in the package
  classifiers, so it is unsupported for 1.0. Optional `--scautoqc` (`sctk==0.2.0`)
  requires Python 3.11 only.

## Conda (recommended)

```bash
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
conda env create -f environment.yml
conda activate viralscan
python -m pip install .
viralscan check env --profile full
```

`environment.yml` pins Python, `kb-python`, `snakemake`, kallisto, bustools, STAR,
samtools, minimap2, BLAST, CD-HIT and R/DropletUtils. The last two commands install
the checkout and check that every full-workflow tool is on `PATH`. tchem is not on conda, so install it
with the [tchem section](#tchem-chemistry-second-opinion) below.

Optional extras, each installed with `python -m pip install -e '.[<extra>]'` in that
environment: `scautoqc` (SCTK and pybiomart for `--scautoqc`; the first opt-in run
queries Ensembl and caches the annotations in the sample's
`results/scautoqc_gene_annotations.tsv`) and `enrichment` (`gget>=0.27.9` for
`viralscan rerun hostresponse --enrichment`). Standard quantification and host-response
analysis need neither.

## Resources (measured examples)

These are measured runs, not hard requirements. Wall time and memory depend on the host genome, panel size,
and library depth. See [Benchmarks & Public Data Showcase](benchmarks_and_showcase.md) for the complete
benchmark table and real public dataset runs.

| Step | Input | Cores | Wall time | Peak memory |
|---|---|---:|---:|---:|
| `viralscan build ref` | human Ensembl 116 plus 393 viral annotations (`552df863`, pre-`BUILDREF-SPEED-01`) | 8 | 9 h 50 min | 45.8 GiB |
| `viralscan run` (10x 3′ v3 negative) | PBMC 1k v3 (66.6 M pairs, 1,183 called cells; `1.0.0rc1`) | 8 | 24 min 15 sec | 4.04 GiB |
| `viralscan run` (10x 3′ v2 EBV LCL) | `SRR12682296` (127.0 M pairs, 2,662 called cells; `1.0.0rc1`) | 8 | 1 h 04 min | 10.78 GiB |
| `viralscan run` (Drop-seq Ebolavirus) | `SRR12698509` (273.9 M pairs, 2,402 called cells; `1.0.0rc1`) | 8 | 1 h 29 min | 23.51 GiB |
| `viralscan run` (10x 3′ v3 HPV16) | `SRR13927092` (310.5 M pairs, 13,896 called cells; `1.0.0rc1`) | 8 | 2 h 24 min | 11.01 GiB |
| `viralscan bulk --samplesheet --evidence` (experimental) | Influenza A `SRR25779462` (26.7 M) + mock `SRR25779471` (25.6 M) + `minimap2` (`1.0.0rc1`) | 8 | 23 min 54 sec | 6.72 GiB |
| `viralscan demo` | bundled synthetic self-check + `kb ref` + 16/16 SHA-256 digests (`1.0.0rc1`) | 4 | 2 min 26 sec | 4.00 GiB |

In that pre-optimization (`552df863`) reference build, ~6.5 h went to the Python manifest k-mer
screen (since cut to ~6–8 min by `BUILDREF-SPEED-01` + `D3`; full re-timing on `1.0.0rc1` is
pending) and ~3.2 h to `kb ref`. The resulting index was 482–506 MB. Allow ~15–20 GiB free
disk for `combined.fa`, `combined.gtf`, and index build intermediates, and at least 16–32 GiB
RAM for routine full-depth single-cell runs (48 GiB for a full human+393 reference build).

## tchem (chemistry second opinion)

[tchem](https://github.com/Tussl-Co/TusslChemistry) (Apache-2.0, a Rust binary) reads the first reads
of a sample and names its chemistry. `run` uses it to confirm a 3' library: without tchem, `run` stops
(exit 2) unless you pass `--strand`, and `--kb-params auto` always stops, because it accepts a value only
when tchem agrees with the detector or the strand pilot. ViralScan was tested with **v0.1.0**, the
only release (a tested version, not a validation claim), and the container images pin it. No conda or PyPI
package exists, so install the release asset and check it against the digest printed here. These
digests were copied from the release's published `.sha256` files on 2026-11-26; do not replace them
with a digest downloaded next to the archive.

| Asset (`tchem-v0.1.0-<target>.tar.gz`) | sha256 |
|---|---|
| `x86_64-unknown-linux-musl` | `9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e` |
| `aarch64-unknown-linux-musl` | `df31fd49bfdc3c8ec64cdc54b4cf1c0e62e5078cb9a909234600891d7a19159f` |
| `x86_64-apple-darwin` | `98478f308a8bdbbc3472fdd625ef3cbc833bf1623fde01dac1975ca3a3802a09` |
| `aarch64-apple-darwin` | `05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639` |

Install into the active environment with one command (downloads and verifies the pinned SHA-256 digest automatically):

```bash
viralscan data install-tchem
```

Or install manually into `$CONDA_PREFIX` (Linux x86_64; use `$HOME/.local` for a pip install):

```bash
T=x86_64-unknown-linux-musl
curl -fsSLO https://github.com/Tussl-Co/TusslChemistry/releases/download/v0.1.0/tchem-v0.1.0-$T.tar.gz
echo "9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e  tchem-v0.1.0-$T.tar.gz" | sha256sum -c -
mkdir -p "$CONDA_PREFIX/opt/tchem" && tar -xzf tchem-v0.1.0-$T.tar.gz -C "$CONDA_PREFIX/opt/tchem" --strip-components=1
ln -sf "$CONDA_PREFIX/opt/tchem/bin/tchem" "$CONDA_PREFIX/bin/tchem"
```

macOS (Apple silicon shown; for Intel use `x86_64-apple-darwin` and its digest). macOS has `shasum`, not `sha256sum`:

```bash
T=aarch64-apple-darwin
curl -fsSLO https://github.com/Tussl-Co/TusslChemistry/releases/download/v0.1.0/tchem-v0.1.0-$T.tar.gz
echo "05e3ed8c74a477b9ea9330cd1b69af1b914ece131b9cac49c01f8c7a432ca639  tchem-v0.1.0-$T.tar.gz" | shasum -a 256 -c -
mkdir -p "$HOME/.local/opt/tchem" && tar -xzf tchem-v0.1.0-$T.tar.gz -C "$HOME/.local/opt/tchem" --strip-components=1
mkdir -p "$HOME/.local/bin" && ln -sf "$HOME/.local/opt/tchem/bin/tchem" "$HOME/.local/bin/tchem"
```

From a checkout, `python scripts/install_tchem.py --prefix "$CONDA_PREFIX"` does the same for any of the four
assets and checks the same digests; `pixi run install-tchem` runs it in the pixi environment.
`viralscan check env` prints the tchem path and version it finds and warns when the version is not 0.1.0
or tchem is missing. The warning never changes the exit code.

**Barcode lists.** tchem needs the vendors' barcode lists, which are not bundled here (they belong to
their vendors and 10x's are about 315 MB). The archive holds the fetch script, so download them once:

```bash
"$CONDA_PREFIX/opt/tchem/scripts/fetch_whitelists.sh" "$HOME/tchem_whitelists"
# 10x Flex lists ship only inside Cell Ranger: add --cellranger <install dir> to copy them
```

Then point ViralScan at the directory with `--tchem-whitelists DIR` on `run` and `check chemistry`, or set
`VIRALSCAN_TCHEM_WHITELISTS=DIR` (tchem's own `TUSSL_CHEMISTRY_WHITELISTS` also works). The binary is found
through `--tchem-bin`, then `VIRALSCAN_TCHEM`, then `PATH`. In a container, mount the directory and set the
variable: `docker run -v "$HOME/tchem_whitelists":/whitelists -e VIRALSCAN_TCHEM_WHITELISTS=/whitelists ...`.
The Docker image and `Singularity.pixi.def` download the same asset with this digest at build time and keep
tchem's `LICENSE` and `NOTICE` in `/opt/tchem`; `Singularity.def` inherits it from the OCI image and its `%test`
fails on any other version. Docker images are linux/amd64 only.

## Pixi

[Pixi](https://pixi.sh) installs the same pins as `environment.yml` from the
repository's `pixi.toml` (linux-64):

```bash
curl -fsSL https://pixi.sh/install.sh | bash   # once
git clone https://github.com/mdmanurung/ViralScan && cd ViralScan
pixi install                                    # default environment
pixi run doctor                                 # viralscan check env --profile full
pixi run viralscan --help
```

Other environments: `pixi install -e dev` (pytest, ruff, mypy; `pixi run -e dev test`),
`pixi install -e docs` (`pixi run -e docs docs` builds this site into `docs/_build/html`)
and `pixi install -e discovery` (adds Kraken2). Keep the checkout and the pixi cache on a
local disk: on a network filesystem the solve can stop with a uv cache lock timeout.
Commit `pixi.lock` once generated so every machine resolves identically.

## Containers

`Singularity.pixi.def` builds one image with ViralScan and the whole tool suite from
`pixi.toml`. It re-solves at build time, so it is a development and convenience image,
not a release artifact. Build and run it from the repository root; the build needs
`APPTAINER_TMPDIR` on a local disk and takes about 20 minutes:

```bash
export APPTAINER_TMPDIR=/tmp/$USER-apptainer && mkdir -p "$APPTAINER_TMPDIR"
apptainer build viralscan-pixi.sif Singularity.pixi.def
apptainer test viralscan-pixi.sif        # runs viralscan check env --profile full
apptainer run --bind /path/to/data:/data viralscan-pixi.sif run \
  -t /data/t2g.txt -i /data/index.idx -o /data/out --strand auto \
  --r1 /data/a_1.fastq.gz --r2 /data/a_2.fastq.gz
```

Release images replay the committed `environment.explicit.txt` lock and install the
tested wheel instead of building from the checkout:

```bash
docker build --build-context wheel=./dist -t viralscan:release-test .
python scripts/release_sif_definition.py \
  ghcr.io/mdmanurung/viralscan@sha256:<full-digest> > Singularity.release.def
apptainer build viralscan.sif Singularity.release.def
```

The root `Singularity.def` is a template; the generator refuses a mutable tag and
needs the image's full digest. A versioned image is listed in the release notes when
one is available; a verified v3 image and Docker/Apptainer parity receipt are still
pending.

## pip only

```bash
pip install ViralScan                 # pip tier
pip install "viralscan[full]"         # adds snakemake, scanpy, scikit-learn, plotly, seaborn, pyfiglet
conda install -c bioconda -c conda-forge kb-python kallisto bustools star   # native tools
viralscan check env --profile full
```

A workflow run stops with an error naming the `full` extra when `snakemake` or `kb`
is missing. `snakemake` has a transitive dependency (`connection_pool`) that fails
to build with recent setuptools; installing it from conda avoids that. Prefer the
conda route for the full workflow.

## The bundled viral reference panel

The default viral GTF annotation panel is the bundled cache (the GTFs in
`src/viralscan/data/`, read from `~/.cache/viralscan/data/`). A run needs it only when its
index has no `<index>.build_manifest.json`; every index from `viralscan build ref` has one and
carries its own viral gene list. Custom `--gtf` and `--ncbi-accession` runs do not
need it either.

`viralscan data fetch` downloads and SHA-256-verifies the 393-annotation panel archive from GitHub Releases (`viral-panel-v3.0`):

```bash
viralscan data fetch                                   # ~/.cache/viralscan/data/
viralscan data fetch --cache-dir /shared/viralscan-cache   # shared HPC cache
```

Point runs at a shared cache with `viralscan run --cache-dir /shared/viralscan-cache ...`
or set `VIRALSCAN_CACHE=/shared/viralscan-cache` for both commands. The fetch command
verifies the archive SHA-256 checksum before unpacking. If the release asset has not been
published yet, build an index directly with `viralscan build ref` or supply `--gtf`.
