"""Argument parsers for the ``viralscan`` CLI (PLAN ``SW-09``).

Moved verbatim out of ``menu.py``: ``build_parser`` and one ``_build_*_parser`` per subcommand.
Nothing here runs a command. ``menu`` re-exports every name so ``from viralscan._internal.menu import
build_parser`` (and the tests that import the private builders) keep working.
"""

import argparse
import os
import sys
from collections.abc import Sequence
from typing import Any

from viralscan._internal.defaults import (
    AF_RESOLUTIONS,
    CELL_CALLING_METHODS,
    DEFAULTS,
    MULTIMAP_METHOD_ALIASES,
    MULTIMAP_METHODS,
)
from viralscan._internal.hostresponse_contract import CellTypesAction
from viralscan._internal.runconfig import CAPTURE_SCOPES
from viralscan._internal.utils import deprecation_message

try:
    from pyfiglet import figlet_format as _figlet_format
except ImportError:  # pyfiglet is optional

    def _figlet_format(text: str, font: str = "standard", **kwargs: Any) -> Any:
        return text


figlet_format = _figlet_format


# Flat verbs removed in 3.0 (PLAN CMDGROUP-01): old word -> the command that replaced it.
REMOVED_COMMANDS = {
    "check-chemistry": "check chemistry",
    "detect-chemistry": "check chemistry",
    "check-whitelist": "check whitelist",
    "validate-run": "check run",
    "doctor": "check env",
    "fetch-sra": "data fetch-sra",
    "evidence-plot": "evidence plot",
    "discover-collapse": "discover collapse",
    "discover-states": "discover states",
    "rerun-multimap": "rerun multimap",
    "rerun-programs": "rerun programs",
    "hostresponse": "rerun hostresponse",
    "build-ref": "build ref",
    "star-index": "build star-index",
    "translated-index": "build translated-index",
    "translated": "discover translated",
    "host-loss": "dev host-loss",
}

# Spellings removed by PLAN CLI-UNIFY-01 (hard break, no aliases): subcommand -> {old: new}.
_READS = {"-s1": "--r1", "--sample1": "--r1", "-s2": "--r2", "--sample2": "--r2"}
REMOVED_OPTIONS = {
    "run": {
        **_READS,
        "-reference": "--reference",
        "-ref": "--reference",
        "-gtf": "--gtf",
        "-fasta": "--fasta",
        "-v": "--visual / --no-visual",
        "-mm": "--multimapping / --no-multimapping",
        "-umap": "--umap",
        "-acc": "--ncbi-accession",
        "--data-cache-dir": "--cache-dir",
        "--cell-types": "--cell-type-labels",
        "--hostresponse-control-mito": "--hostresponse-mito-control",
        "--no-hostresponse-control-mito": "--no-hostresponse-mito-control",
        "--programme-min-umi": "--program-min-molecules",
        "--programme-min-breadth": "--program-min-breadth",
        "--programme-latent-min-breadth": "--program-latent-min-breadth",
        "--programme-min-molecules": "--program-min-molecules",
        "--programme-productive-min-molecules": "--program-productive-min-molecules",
        "--programme-mixed-veto": "--program-mixed-veto",
        "--programme-mixed-veto-alpha": "--program-mixed-veto-alpha",
        "--hostresponse-min-umi": "--hostresponse-min-molecules",
        "--overwrite": "--force",
    },
    "rerun-programs": {
        "--programme-min-umi": "--program-min-molecules",
        "--programme-min-breadth": "--program-min-breadth",
        "--programme-latent-min-breadth": "--program-latent-min-breadth",
        "--programme-min-molecules": "--program-min-molecules",
        "--programme-productive-min-molecules": "--program-productive-min-molecules",
        "--programme-mixed-veto": "--program-mixed-veto",
        "--programme-mixed-veto-alpha": "--program-mixed-veto-alpha",
    },
    "hostresponse": {
        "--hostresponse-min-umi": "--min-molecules",
        "--min-umi": "--min-molecules",
        "--detection-threshold": "--min-molecules",
    },
    "discover": {
        "--host-subtract": "--host-filter",
        "--called-cells": "--called-cells-file",
        "--threads": "--cores / -c",
    },
    "translated": {
        "--cells": "--called-cells-file",
        "--index-dir": "--index / -i",
        "--threads": "--cores / -c",
    },
    "fetch-sra": {"--t2g": "--transcripts / -t"},
    "star-index": {
        "--out-dir": "--output / -o",
        "--kb-t2g": "--transcripts / -t",
        "--threads": "--cores / -c",
    },
    "translated-index": {"--out-dir": "--output / -o", "--threads": "--cores / -c"},
    "validate-run": {"--json-output": "--json"},
    "check-whitelist": _READS,
    "check-chemistry": _READS,
}
# Options removed in 1.0.0rc1 because they changed nothing (PLAN FLAGS-01): subcommand -> {option: why}.
# There is no alias; the message says what to do instead of argparse's "unrecognized arguments".
_F1_WHY = (
    "it had no effect: `--reference` writes its own cdna.fa into <output>/index and a prebuilt "
    "index needs no cDNA FASTA. Drop the flag."
)
REMOVED_NO_EFFECT = {
    "run": {
        "--f1": _F1_WHY,
        "-f1": _F1_WHY,
        "--se-threshold": (
            "it never changed a call or a count. It only drew the cut-off line of the "
            "exploratory high-burden plot, which is now fixed at 10 molecules. Drop the flag."
        ),
        "--multimap-primary-call": (
            "its only accepted value was 'selected-method', which is the v3 count contract. "
            "Drop the flag."
        ),
    },
}
# Option values removed the same way: subcommand -> {(option, value): why}.
REMOVED_VALUES = {
    "run": {
        ("--positive-control-scope", "virus_key"): (
            "'virus_key' needs an approved transfer calibration (VAL-RA-CAL) that this "
            "release does not provide. Use exact_sequence (with --positive-control-virus-key) "
            "for one declared target, or panel_mechanics."
        ),
    },
}
# Renamed options: kept empty in 3.0 (all previous aliases moved to REMOVED_OPTIONS).
DEPRECATED_OPTIONS: dict[str, dict[str, str]] = {}
# The original CLI's value form (`--visual False`); BooleanOptionalAction takes no value.
_BOOL_WORDS = frozenset({"true", "false", "1", "0", "yes", "no"})
_BOOL_FLAGS = frozenset({"--reference", "--visual", "--multimapping"})


class _NoAbbrevParser(argparse.ArgumentParser):
    """Subcommand parser without prefix matching: a removed option never resolves to a surviving one."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        kwargs.setdefault("allow_abbrev", False)
        super().__init__(*args, **kwargs)


class _CommaListAction(argparse.Action):
    """Store a list given as space- or comma-separated tokens (``A B`` and ``A,B`` are the same)."""

    def __call__(self, parser: Any, namespace: Any, values: Any, option_string: Any = None) -> None:
        setattr(namespace, self.dest, [v for token in values for v in token.split(",") if v])


def _multimap_method(value: str) -> str:
    """argparse ``type=`` for ``--multimap-method``: short alias or canonical name -> canonical name.

    Everything downstream (RunConfig, run manifest, h5ad, protocol) sees the canonical engine name
    (Q74). Canonical names that are not listed in ``--help`` (unique-weighted, sibling-weighted,
    em-global, ...) are accepted silently.
    """
    method = MULTIMAP_METHOD_ALIASES.get(value, value)
    if method not in MULTIMAP_METHODS:
        raise argparse.ArgumentTypeError(
            f"invalid method {value!r} (choose from {', '.join(MULTIMAP_METHOD_ALIASES)})"
        )
    return method


_MULTIMAP_METHOD_METAVAR = "{" + ",".join(MULTIMAP_METHOD_ALIASES) + "}"


def _add_force_arg(parser: Any) -> None:
    parser.add_argument(
        "--force",
        action="store_true",
        help="Write into --output although it already holds files (same-named files are replaced; nothing is deleted).",
    )


def _add_verbosity_args(parser: Any) -> None:
    """Add the --verbose/--quiet pair shared by every subcommand."""
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--verbose", action="store_true", default=False, help="Enable DEBUG-level logging."
    )
    group.add_argument(
        "--quiet", action="store_true", default=False, help="Suppress INFO messages."
    )


def _add_tchem_args(parser: Any) -> None:
    """Add the TusslChemistry second-opinion options (CHEM-02), shared by the run and check-chemistry."""
    parser.add_argument(
        "--tchem",
        choices=["auto", "require", "off"],
        default="auto",
        help=(
            "TusslChemistry (tchem) second opinion on the chemistry. auto (default): use it "
            "when a tchem binary is found, otherwise skip silently; require: stop when it is "
            "missing or unusable; off: skip. A disagreement with -x, or a tchem verdict of "
            "ambiguous/no_match, stops the run unless --force-technology."
        ),
    )
    parser.add_argument(
        "--tchem-bin",
        default=None,
        metavar="PATH",
        help="tchem executable (default: $VIRALSCAN_TCHEM, then PATH).",
    )
    parser.add_argument(
        "--tchem-whitelists",
        default=None,
        metavar="DIR",
        help="Directory of tchem barcode lists (default: $VIRALSCAN_TCHEM_WHITELISTS).",
    )


def _build_data_fetch_parser(subparsers: Any) -> None:
    """Register the 'data fetch' leaf subcommand."""
    fetch = subparsers.add_parser(
        "fetch",
        help="Download bundled viral GTF annotations from GitHub Releases.",
        description=(
            "Download the ViralScan viral annotation panel from GitHub Releases, verify the "
            "archive checksum, and unpack GTF files into ~/.cache/viralscan/data/."
        ),
    )
    fetch.add_argument(
        "--cache-dir",
        default=None,
        help="Root cache directory. Default: ~/.cache/viralscan/",
    )
    fetch.add_argument(
        "--url",
        default=None,
        help=(
            "Override archive URL (mirrors, tests). Requires --sha256; defaults to GitHub Releases."
        ),
    )
    fetch.add_argument(
        "--sha256",
        default=None,
        help="Expected SHA-256 digest of the archive. Required with --url.",
    )
    fetch.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Re-download and replace cached GTF files even if data already exists.",
    )
    _add_verbosity_args(fetch)
    fetch.set_defaults(_subcommand="data-fetch")


def _build_install_tchem_parser(subparsers: Any) -> None:
    """Register the 'data install-tchem' subcommand."""
    p = subparsers.add_parser(
        "install-tchem",
        help="Download and install the pinned tchem chemistry detector binary.",
        description=(
            "Download the SHA-256-verified tchem v0.1.0 release asset into "
            "<prefix>/opt/tchem/ and symlink <prefix>/bin/tchem. Defaults to "
            "$CONDA_PREFIX or the active Python prefix."
        ),
    )
    p.add_argument(
        "--prefix",
        default=None,
        metavar="DIR",
        help="Target prefix directory (default: $CONDA_PREFIX or sys.prefix).",
    )
    p.add_argument(
        "--target",
        default=None,
        choices=[
            "aarch64-apple-darwin",
            "aarch64-unknown-linux-musl",
            "x86_64-apple-darwin",
            "x86_64-unknown-linux-musl",
        ],
        help="Release target triple (default: auto-detected from this host).",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="install-tchem")


_build_data_parser = _build_data_fetch_parser  # kept for frozen-oracle test import


def _build_fetch_sra_parser(subparsers: Any) -> None:
    """Register the 'fetch-sra' subcommand (PLAN FETCH-SRA-01)."""
    p = subparsers.add_parser(
        "fetch-sra",
        help="Resolve an SRA/ENA/GEO accession, advise kb parameters, download the reads.",
        description=(
            "Resolve an accession to runs (ENA; GSM/GSE through NCBI), pull the first 1,000,000\n"
            "spots of one run per experiment, name the barcode read R1 and the cDNA read R2 from\n"
            "read length, and run the kb parameter advice (chemistry, tchem, strand pilot).\n"
            "The fetch refuses (exit 1) unless every parameter is accepted. Otherwise it downloads\n"
            "every run in full (ENA FASTQ with md5 check, else SRA Toolkit) and writes\n"
            "fetch_manifest.json with the sha256 of each decompressed FASTQ, then prints the\n"
            "`viralscan run` command. A failed download removes its partial files; there is no\n"
            "truncated fallback. The strand pilot needs -i/-t; without them nothing is downloaded.\n\n"
            "Example:\n"
            "  viralscan data fetch-sra SRR12682296 -o reads/ -i index.idx -t t2g.txt"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "accession", metavar="ACCESSION", help="SRR/ERR/DRR, SRX, SRP, SRS, PRJ, SAMN, GSM or GSE."
    )
    p.add_argument("--output", "-o", required=True, metavar="DIR", help="Output directory.")
    p.add_argument("--index", "-i", default=None, help="kallisto index (enables the strand pilot).")
    p.add_argument(
        "--transcripts", "-t", dest="t2g", default=None, help="t2g file (enables the strand pilot)."
    )
    p.add_argument("--cores", "-c", type=int, default=4, help="Threads for the strand pilot.")
    p.add_argument(
        "--max-sra-gb",
        type=float,
        default=None,
        metavar="N",
        help="Refuse when the expected download exceeds N GB (default: no cap).",
    )
    p.add_argument(
        "--tmp-dir",
        default=None,
        metavar="DIR",
        help="Scratch space for subsets and SRA Toolkit temp files (default: $TMPDIR).",
    )
    p.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Skip the free-space check and replace a finished fetch in --output.",
    )
    _add_tchem_args(p)
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="fetch-sra")


def _build_star_index_parser(subparsers: Any) -> None:
    """Register the 'star-index' subcommand."""
    p = subparsers.add_parser(
        "star-index",
        help="Build the STAR host + viral-panel index used by STARsolo host-virus alignment.",
        description=(
            "Prefix the host and viral FASTA/GTF with HOST| / VIRUS|, run STAR genomeGenerate "
            "and write star_hostvirus_index.json (input sha256, STAR version, exact arguments, "
            "contig counts, viral exons synthesized) next to the index. Genes with no exon line "
            "(CDS-only viral genes) get one over their gene row, as kb does. Output: "
            "<out-dir>/reference/ and <out-dir>/index/."
        ),
    )
    for name in ("host-fasta", "host-gtf", "viral-fasta", "viral-gtf"):
        p.add_argument(f"--{name}", required=True, metavar="PATH")
    p.add_argument(
        "--output",
        "-o",
        dest="out_dir",
        default="viralscan_star_ref",
        metavar="PATH",
        help="Output directory (writes <output>/reference/ and <output>/index/). Default: viralscan_star_ref/.",
    )
    p.add_argument(
        "--cores",
        "-c",
        dest="threads",
        metavar="N",
        type=int,
        default=4,
        help="STAR threads. Default: 4.",
    )
    p.add_argument(
        "--ram-bytes",
        type=int,
        default=85_000_000_000,  # = star_hostvirus.DEFAULT_RAM_BYTES (kept literal: light import)
        help=(
            "STAR --limitGenomeGenerateRAM in bytes. GRCh38 + 2,343 viral genomes needed about "
            "77 GB RAM and ~50 min. Default: 85000000000."
        ),
    )
    p.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Rebuild over an existing <out-dir>/index (only if it holds a star-index manifest).",
    )
    p.add_argument(
        "--transcripts",
        "-t",
        dest="kb_t2g",
        metavar="PATH",
        default=None,
        help=(
            "t2g of the kb index built from the same viral GTF (<ref>/panel.t2g). The viral "
            "gene set STAR will see must equal kb's, or the build stops before STAR runs."
        ),
    )
    p.add_argument(
        "--prepare-only",
        action="store_true",
        default=False,
        help=(
            "Write <out-dir>/reference/ (hostvirus.fa and hostvirus.gtf, with an exon for every "
            "CDS-only viral gene) and stop; no STAR run, no index."
        ),
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="star-index")


def _build_translated_index_parser(subparsers: Any) -> None:
    """Register the 'translated-index' subcommand (PLAN AA-09)."""
    p = subparsers.add_parser(
        "translated-index",
        help="Build the kallisto translated-search (protein) index for `viralscan discover translated`.",
        description=(
            "Build a translated (protein-space) kallisto index over annotated viral proteins "
            "(proteins.faa, viruses.t2g, proteins.tsv), optionally combined with the PalmDB RdRP set "
            "and a nucleotide host D-list. Writes <output>/index/{index.idx,t2g.txt,proteins.tsv,"
            "translated_index.json}. Requires kallisto >= 0.51.1."
        ),
    )
    p.add_argument(
        "--proteins-dir",
        required=True,
        metavar="DIR",
        help="Directory containing viral protein inputs.",
    )
    p.add_argument(
        "--host-mask", required=True, metavar="FASTA", help="Host cDNA/DNA FASTA for the D-list."
    )
    p.add_argument(
        "--output",
        "-o",
        dest="out_dir",
        default="viralscan_translated_ref",
        metavar="DIR",
        help="Output directory (writes <output>/index/). Default: viralscan_translated_ref/.",
    )
    p.add_argument(
        "--palmdb",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Add the PalmDB RdRP proteins (downloaded, sha256-pinned). Default: on.",
    )
    p.add_argument(
        "--palmdb-adapter-filter",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Leave out PalmDB members that share 9 amino acids with a translated sequencing "
            "adapter or 10x primer, or 7 amino acids within their first or last 10 residues "
            "(they give hits in nearly every barcode of a library with adapter read-through). "
            "The dropped members are listed in reference/reference.json. Default: on."
        ),
    )
    p.add_argument(
        "--cores",
        "-c",
        dest="threads",
        metavar="N",
        type=int,
        default=4,
        help="kb ref threads. Default: 4.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="translated-index")


def _build_translated_parser(subparsers: Any) -> None:
    """Register the 'translated' subcommand (PLAN AA-09)."""
    p = subparsers.add_parser(
        "translated",
        help="Run six-frame translated protein-level kallisto search on a completed run.",
        description=(
            "Run six-frame translated alignment on a completed run's FASTQ pair against an index "
            "built by `viralscan build translated-index`, and summarise per-virus/protein UMI counts "
            "across all barcodes and called cells. Writes <run-dir>/<sample>/posthoc/translated/ "
            "unless --output is given. Exploratory: never alters primary calls or evidence tiers."
        ),
    )
    p.add_argument("--run-dir", required=True, help="Completed run root (holds run_manifest.json).")
    p.add_argument("--sample", default=None, help="Sample subdirectory when the run has several.")
    p.add_argument(
        "--index",
        "-i",
        dest="index_dir",
        required=True,
        metavar="DIR",
        help="Translated index directory (the --output folder of `viralscan build translated-index` or its index/ subdir).",
    )
    p.add_argument(
        "--counts-dir",
        default=None,
        metavar="DIR",
        help="Existing kb count --aa output to summarise.",
    )
    p.add_argument(
        "--called-cells-file",
        dest="cells",
        default=None,
        metavar="FILE",
        help="Called-cell list; default results/called_cells.tsv.",
    )
    p.add_argument(
        "--expected-taxa",
        default=None,
        help="Taxon ids to report first, comma-separated, e.g. 10376,37296 (';' also works).",
    )
    p.add_argument(
        "--output", "-o", default=None, help="Default <run-dir>/<sample>/posthoc/translated."
    )
    p.add_argument(
        "--cores",
        "-c",
        dest="threads",
        metavar="N",
        type=int,
        default=4,
        help="kb count threads. Default: 4.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="translated")


def _build_ref_parser(subparsers: Any) -> None:
    """Register the 'build-ref' subcommand."""
    p = subparsers.add_parser(
        "build-ref",
        help="Build a combined host + virus kallisto reference from Ensembl + NCBI.",
        description=(
            "Download a host cDNA FASTA + GTF from Ensembl and viral sequences from NCBI, "
            "concatenate them, and optionally run 'kb ref' to build a kallisto index. "
            "This is the recommended host-aware reference setup for ViralScan.\n\n"
            "Example:\n"
            "  viralscan build ref --host human \\\n"
            "      --virus-accessions NC_045512.2 NC_002021.1 \\\n"
            "      --output ref_human_covid/ --ncbi-email you@example.org\n\n"
            "  viralscan build ref --list-species"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--host",
        default=None,
        help="Host species, e.g. 'human', 'mouse'. Run --list-species for all options.",
    )
    p.add_argument(
        "--virus-accessions",
        nargs="+",
        action=_CommaListAction,
        metavar="ACCESSION",
        default=None,
        help="One or more NCBI nucleotide accessions, space- or comma-separated, "
        "e.g. NC_045512.2,NC_001806.2.",
    )
    p.add_argument(
        "--profile",
        choices=["curated", "broad-discovery"],
        default="curated",
        help="Frozen combined-reference profile. Default: curated.",
    )
    p.add_argument(
        "--output",
        "-o",
        default="viralscan_ref",
        help="Output directory for reference files. Default: viralscan_ref/",
    )
    p.add_argument(
        "--ncbi-email",
        default=None,
        help="Contact e-mail for NCBI E-utilities (avoids throttling).",
    )
    p.add_argument(
        "--ncbi-api-key",
        default=None,
        help="NCBI API key for higher request rates.",
    )
    p.add_argument(
        "--cache-dir",
        default=None,
        help="Root directory for download cache. Default: ~/.cache/viralscan/",
    )
    p.add_argument(
        "--ensembl-release",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Pin the Ensembl release used for the host cDNA/GTF (e.g. 116). Default: the "
            "current release from ftp.ensembl.org/pub/VERSION (an error if unreachable). "
            "Cached per release and recorded in the reference manifest."
        ),
    )
    p.add_argument(
        "--no-kb-ref",
        action="store_true",
        default=False,
        help="Skip running 'kb ref'; only produce concatenated FASTA and GTF.",
    )
    p.add_argument(
        "--genome-dlist",
        default=None,
        metavar="FASTA",
        help=(
            "Full host-genome FASTA passed to kallisto as a D-list and used for raw "
            "viral host-homology annotation. Requires minimap2 and the full tool profile."
        ),
    )
    p.add_argument(
        "--strict-reference",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Fail the build when two reference records are near-copies of each other on either strand "
            "(under 5%% of one record's 31-mers lie outside the other) and are not declared catalogue "
            "siblings. Default: log a warning and continue."
        ),
    )
    p.add_argument(
        "--anellovirus",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Include the full packaged Anelloviridae accession table (2,041 accessions) "
            "in the combined host+viral reference (explicit opt-in; default: off). "
            "When --reference-panel anellovirus is used instead, builds an "
            "Anelloviridae-only reference without a host transcriptome; combine with "
            "--no-mask / --cluster for masking/clustering options."
        ),
    )
    p.add_argument(
        "--allow-partial-panel",
        action="store_true",
        default=False,
        help="Allow an incomplete expanded panel and write missing_accessions.tsv; default fails closed.",
    )
    p.add_argument(
        "--no-mask",
        action="store_true",
        default=False,
        help="Skip dustmasker hard-masking of low-complexity viral sequence; the k-mer gate then allows a few.",
    )
    p.add_argument(
        "--cluster",
        action="store_true",
        default=False,
        help="(--anellovirus) Run cd-hit-est clustering at 95%% identity after masking.",
    )
    p.add_argument(
        "--reference-panel",
        choices=["anellovirus"],
        default=None,
        metavar="PANEL",
        help=(
            "Build a pre-defined reference panel. Currently supported: 'anellovirus'. "
            "Uses the bundled FASTA from `viralscan data fetch` when available, "
            "otherwise falls back to NCBI accession download (same as --anellovirus). "
            "Combine with --no-mask / --cluster for masking/clustering options."
        ),
    )
    p.add_argument(
        "--list-species",
        action="store_true",
        default=False,
        help="Print all supported host species and exit.",
    )
    p.add_argument(
        "--cores",
        "-c",
        type=int,
        default=4,
        metavar="N",
        help=(
            "Total CPU budget for kb ref, minimap2 homology and cd-hit-est. "
            "Native workers are bounded to N (kb ref min(8, N), minimap2 min(3, N), "
            "cd-hit-est -T N). Default: 4."
        ),
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="build-ref")


def _build_evidence_parser(subparsers: Any) -> None:
    """Register the 'evidence' subcommand."""
    p = subparsers.add_parser(
        "evidence",
        help="Extract, visualize (IGV) and score the reads behind viral calls.",
        description=(
            "Trace reads supporting selected viral CB-UMI molecules in a COMPLETED ViralScan "
            "run, extract them, competitively align against host plus target for IGV, and score "
            "coverage and BLAST evidence. These outputs are diagnostic and do not by themselves "
            "confirm infection.\n\n"
            "Example:\n"
            "  viralscan evidence run --run-dir output/ --sample S1 --viral-fasta viruses.fa \\\n"
            "      --virus EBV --blast\n\n"
            "Writes to <run-dir>/<sample>/posthoc/evidence/<virus>/ unless --output is given."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--review-candidates",
        action="store_true",
        help="Review all Anelloviridae candidates, including below-gate and STAR-only rows; write evidence_review.tsv under the output directory.",
    )
    p.add_argument(
        "--run-dir",
        required=True,
        help="Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME.",
    )
    p.add_argument(
        "--sample",
        default=None,
        help="Sample subdirectory of --run-dir; needed only when the run has several samples.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        help="Directory for evidence outputs (default: <run-dir>/<sample>/posthoc/evidence/<virus>).",
    )
    p.add_argument(
        "--viral-fasta",
        default=None,
        help="Viral genome FASTA to align extracted reads against (enables BAM/coverage/BLAST). "
        "Omit for read-extraction only.",
    )
    p.add_argument(
        "--host-fasta",
        default=None,
        help="Full host-genome FASTA required with --viral-fasta for competitive v3 "
        "alignment and BLAST.",
    )
    p.add_argument(
        "--host-gtf",
        default=None,
        help="Host annotation GTF (exon rows) used to calibrate strand_qc.tsv on host reads. "
        "Without it strand_qc.tsv is written as not_assessed.",
    )
    p.add_argument(
        "--competitor-fasta",
        default=None,
        help="Explicit alternate/related/decoy FASTA; requires --competitor-manifest.",
    )
    p.add_argument(
        "--competitor-manifest",
        default=None,
        help="Checksum-pinned TSV covering target, host and competitor FASTA records.",
    )
    p.add_argument(
        "--blast-tie-delta",
        type=float,
        default=0.0,
        help="Nonnegative bitscore distance retaining top BLAST ties (default: 0).",
    )
    p.add_argument(
        "--virus",
        default=None,
        help="Exact target (required unless --review-candidates): accession/gene ID, canonical "
        "detected virus label, or registered alias (for example EBV or HHV6B). Substring matching "
        "is not used.",
    )
    p.add_argument(
        "--blast",
        action="store_true",
        default=False,
        help="BLAST a sample of extracted reads against the viral reference (requires blast+).",
    )
    p.add_argument(
        "--read-start-profile",
        action="store_true",
        default=False,
        help="Write a per-position 5' read-start distribution along the viral genome "
        "(read_start_profile.tsv). Requires --viral-fasta.",
    )
    p.add_argument(
        "--cell-tags",
        action="store_true",
        default=False,
        help="Write viral_reads.tagged.bam with CB/UB cell-barcode tags (from read names) "
        "for per-cell IGV inspection (group by tag CB). Requires --viral-fasta.",
    )
    p.add_argument(
        "--splice",
        action="store_true",
        default=False,
        help="Realign the member reads of counted virus-best molecules to the viral genome alone with "
        "minimap2 -ax splice:sr (needs minimap2 >= 2.29) and write splice/ (splice.bam, junctions.tsv, "
        "splice_summary.tsv, splice_manifest.json). Supports viral RNA processing; it does not "
        "establish origin, infection or reactivation. Requires --viral-fasta.",
    )
    p.add_argument(
        "--html",
        action="store_true",
        default=False,
        help="Write igv_browser.html: one self-contained igv.js page (no network) with a seeded sample of the "
        "member reads of counted virus-best molecules, the viral genome, genes and, with --splice, splice "
        "reads. The page states its sampling rule and shows no metric. Requires --viral-fasta. "
        "Not available in competitor mode.",
    )
    p.add_argument(
        "--dedup",
        choices=("umi", "markdup", "none"),
        default="umi",
        help="PCR-duplicate handling for --read-start-profile: umi (collapse per CB+UMI; "
        "default), markdup (samtools markdup), or none. Default: umi.",
    )
    p.add_argument(
        "--bin-size",
        type=int,
        default=1,
        help="Bin width (bp) for the read-start profile. Default: 1.",
    )
    p.add_argument(
        "--sampling-seed",
        type=int,
        default=42,
        help="Seed for deterministic BLAST read sampling. Default: 42.",
    )
    p.add_argument(
        "--cores", "-c", type=int, default=4, help="Threads for minimap2/samtools/blast."
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="evidence")


def _build_evidence_plot_parser(subparsers: Any) -> None:
    """Register the 'evidence-plot' subcommand."""
    p = subparsers.add_parser(
        "evidence-plot",
        help="Plot UMI-deduplicated viral-call alignments against host versus virus.",
        description=(
            "Draw competitive_alignment.png/.pdf (UMI molecule lanes or aligned-length histogram, host-vs-virus score scatter, human "
            "loci hit) for each 'viralscan evidence' directory; the evidence files are only read. "
            "With --cross-call, also pool the alignments of all given directories into one TSV "
            "and figure of host loci (1 kb bins) and viral positions, recurrent ones first.\n\n"
            "Example:\n"
            "  viralscan evidence plot --evidence-dir ev/callA ev/callB -o plots/ \\\n"
            "      --cross-call plots/cross_call_loci"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--evidence-dir",
        nargs="+",
        required=True,
        help="One or more 'viralscan evidence' output directories.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        help="Write <output>/<evidence dir name>/competitive_alignment.{png,pdf}; a name "
        "given by two samples becomes <sample>_<name>. "
        "Default: inside each evidence directory.",
    )
    p.add_argument(
        "--cross-call",
        default=None,
        metavar="PREFIX",
        help="Also write PREFIX.tsv and PREFIX.png pooling all --evidence-dir directories.",
    )
    p.add_argument(
        "--layer",
        choices=("umi", "raw"),
        default="umi",
        help="Count post-alignment UMI representatives (default) or diagnostic raw reads.",
    )
    p.add_argument(
        "--max-lanes",
        type=int,
        default=60,
        help="Draw the lane block (panel A) only up to this many molecules; the aligned-length histogram (panel D) is always drawn. Default: 60.",
    )
    p.add_argument(
        "--coverage-map",
        action="store_true",
        help="Draw coverage and optional gene track from retained BAMs.",
    )
    p.add_argument(
        "--target", help="Exact BAM reference; optional only for one explicit viral reference."
    )
    p.add_argument(
        "--annotation",
        help="GTF annotation; seqid = target, or the bare accession for viral CLASS|ACC targets.",
    )
    p.add_argument(
        "--html",
        action="store_true",
        help="Instead of the figures, write igv_browser.html (self-contained igv.js page) from the "
        "evidence directory's BAM and tables. Needs the viral genome: --viral-fasta, or splice/target_genome.fa "
        "from an earlier --splice run. --annotation adds the gene track. The evidence manifest is not rewritten.",
    )
    p.add_argument(
        "--viral-fasta",
        help="Viral FASTA for --html (contig names as in the evidence BAM, without the VIRUS| prefix).",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="evidence-plot")


def _build_rerun_multimap_parser(subparsers: Any) -> None:
    """Register the 'rerun-multimap' subcommand."""
    p = subparsers.add_parser(
        "rerun-multimap",
        help="Switch multimapping method on a completed run without redoing kb count.",
        description=(
            "Re-run the multimapping step with a different algorithm for an existing run,\n"
            "skipping the expensive pseudoalignment (kb count).\n\n"
            "For conservative / equal: the layers are pre-stored in every multimap h5ad,\n"
            "so the switch is instant (no bus-file reprocessing). For em and conservative-em,\n"
            "the BUS file is\n"
            "reprocessed (slower, still skips\n"
            "kb count). Detection and UMAP are regenerated in the new result directory; "
            "host-response analyses must be rerun separately.\n\n"
            "Methods: conservative-em (default; keeps host-virus ambiguous mass off viral\n"
            "genes and shares the rest by a per-cell EM), conservative (same host-virus rule,\n"
            "equal split elsewhere), em (iterated, cell-local allocation), equal (equal split).\n\n"
            "Examples:\n"
            "  viralscan rerun multimap --run-dir out/ --multimap-method conservative\n"
            "  viralscan rerun multimap --run-dir out/ -o out_em/ "
            "--multimap-method em --cores 8\n\n"
            "The new result directory is <run-dir>/posthoc/multimap_<method>/ unless --output is given."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--run-dir",
        required=True,
        help="Completed source RUN ROOT (holds run_manifest.json and one folder per sample), not a sample folder. The whole run is copied into the new result directory; the source is never modified.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        help="New result directory; must not already be non-empty "
        "(default: <run-dir>/posthoc/multimap_<method>).",
    )
    p.add_argument(
        "--multimap-method",
        required=True,
        type=_multimap_method,
        metavar=_MULTIMAP_METHOD_METAVAR,
        help=(
            "Multimapping resolution method to apply: conservative-em, conservative, em or equal "
            "(see 'viralscan run --help' for what each does)."
        ),
    )
    p.add_argument(
        "--cores",
        "-c",
        default=6,
        type=int,
        help="Number of cores for snakemake workers. Default: 6.",
    )
    p.add_argument(
        "--multimap-em-max-iter",
        type=_positive_int,
        default=None,
        metavar="N",
        help="(EM methods) Maximum EM iterations. Default: preserves existing config value.",
    )
    p.add_argument(
        "--multimap-em-tol",
        type=_positive_float,
        default=None,
        metavar="TOL",
        help="(EM methods) EM convergence tolerance. Default: preserves existing config value.",
    )
    p.add_argument(
        "--multimap-af-small-thresh",
        type=_nonneg_int,
        default=None,
        metavar="N",
        help=(
            "(conservative-em) Cells with fewer than N molecules are not fitted: their ambiguous "
            "molecules are split equally. alevin-fry's --small-thresh analogue (its default is 100). "
            "0 disables. Default: preserves existing config value (off)."
        ),
    )
    p.add_argument(
        "--multimap-af-resolution",
        choices=AF_RESOLUTIONS,
        default=None,
        metavar="{cb-umi,parsimony}",
        help=(
            "(conservative-em) Molecule resolution: cb-umi or parsimony. Default: preserves the "
            "existing config value. A change re-reads the BUS file (no layer swap)."
        ),
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="rerun-multimap")


def _unit_interval(value: str) -> float:
    number = float(value)
    if not 0.0 <= number <= 1.0:
        raise argparse.ArgumentTypeError(f"must be in [0, 1], got {value}")
    return number


def _positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError(f"must be >= 1, got {value}")
    return number


def _nonneg_int(value: str) -> int:
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError(f"must be >= 0, got {value}")
    return number


def _positive_float(value: str) -> float:
    number = float(value)
    if not number > 0:  # also rejects nan
        raise argparse.ArgumentTypeError(f"must be > 0, got {value}")
    return number


def _build_discover_parser(subparsers: Any) -> None:
    """Register the 'discover' subcommand (PLAN DISC; in development)."""
    p = subparsers.add_parser(
        "discover",
        help="Kraken2 taxonomic discovery on a completed run's host-unmapped reads.",
        description=(
            "Classify a completed run's STAR host-unmapped cDNA reads with Kraken2 and attribute\n"
            "them to cells. The source run is never modified; results are candidate taxonomic\n"
            "observations, not infection calls, and never change viral counts or detection.\n\n"
            "Example:\n"
            "  viralscan discover run --run-dir out/ --sample S1 -o out_discovery/S1/ "
            "--kraken2-db /shared/k2db/"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--run-dir",
        required=True,
        help="Completed run root (holds run_manifest.json). It is never modified.",
    )
    p.add_argument(
        "--sample",
        default=None,
        help="Sample subdirectory to classify; required when the run has more than one.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        help=(
            "Discovery output directory; default <run-dir>/<sample>/posthoc/discovery. Outside "
            "--run-dir or under its posthoc/ folder; must be empty, absent or a previous publication."
        ),
    )
    p.add_argument(
        "--kraken2-db",
        required=True,
        help="Kraken2 database directory (hash.k2d, opts.k2d, taxo.k2d). Never downloaded or modified.",
    )
    p.add_argument(
        "--host-filter",
        dest="host_subtract",
        choices=["starsolo"],
        metavar="ALIGNER",
        default=None,
        help=(
            "Run a discovery-only STAR host subtraction when the source run has no "
            "host_filtered/ output. Its reads go under --output; the source run is not changed."
        ),
    )
    p.add_argument("--host-index", default=None, help="STAR genomeDir for --host-filter.")
    p.add_argument(
        "--called-cells-file",
        dest="called_cells",
        default=None,
        metavar="FILE",
        help=(
            "Use this called_cells.tsv instead of the sample's own (e.g. the EmptyDrops cells of a "
            "full-matrix run of the same library). Its barcode space is read from the "
            "cell_calling_input.json beside it; its sha256 enters the provenance and fingerprint."
        ),
    )
    p.add_argument(
        "--host-filter-star-params",
        choices=["pinned", "star-default"],
        default="pinned",
        help="STAR filter parameter set for --host-filter (as in the main run). Default: pinned.",
    )
    p.add_argument(
        "--confidence",
        type=_unit_interval,
        default=DEFAULTS["discover_confidence"],
        help=(
            "Kraken2 --confidence (a k-mer fraction threshold, not a probability). "
            f"Default: {DEFAULTS['discover_confidence']}, the Cellsnake documented default; "
            "not calibrated here (Kraken2's own default is 0.0)."
        ),
    )
    p.add_argument(
        "--minimum-hit-groups",
        type=_positive_int,
        default=DEFAULTS["discover_minimum_hit_groups"],
        help=(
            f"Kraken2 --minimum-hit-groups. Default: {DEFAULTS['discover_minimum_hit_groups']}, "
            "the Cellsnake documented default; not calibrated here (Kraken2's own default is 2)."
        ),
    )
    p.add_argument(
        "--memory-mapping",
        action="store_true",
        help="Pass --memory-mapping to Kraken2 (no full database load into RAM; needs fast storage).",
    )
    p.add_argument(
        "--polya-trim",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Cut a 3' polyA tail (first run of >= 15 A) and a 5' polyT head (leading run of >= 15 T) "
            "from R2 before Kraken2 (reads.tsv.gz records r2_trim). Default: on."
        ),
    )
    p.add_argument(
        "--force",
        action="store_true",
        help=(
            "Replace a previously published --output whose fingerprint differs. Without it a "
            "matching output is a no-op and a differing one is refused."
        ),
    )
    p.add_argument(
        "--cores",
        "-c",
        dest="threads",
        metavar="N",
        type=int,
        default=4,
        help="Kraken2 and STAR threads. Default: 4.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="discover")


def _build_discover_collapse_parser(subparsers: Any) -> None:
    """Register the 'discover-collapse' subcommand (PLAN DISC-11)."""
    p = subparsers.add_parser(
        "discover-collapse",
        help="Project a discovery's cell_taxon.h5ad onto species, genus or family.",
        description=(
            "Sum each cell_taxon.h5ad column into its ancestor at the chosen rank, using the\n"
            "published taxonomy.tsv. Taxa above the rank stay as themselves (above_rank = True);\n"
            "nothing is reclassified and every cell's total is conserved.\n\n"
            "Example:\n"
            "  viralscan discover collapse --discovery-dir out_discovery/S1/ --rank genus"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--discovery-dir",
        dest="discovery_dir",
        default=None,
        metavar="DIR",
        help="Published discovery output directory (default: <run-dir>/<sample>/posthoc/discovery).",
    )
    p.add_argument(
        "--run-dir", default=None, help="Completed run root (used when --discovery-dir is omitted)."
    )
    p.add_argument("--sample", default=None, help="Sample subdirectory when the run has several.")
    p.add_argument("--rank", required=True, choices=("species", "genus", "family"))
    p.add_argument(
        "-o",
        "--output",
        dest="output_file",
        metavar="FILE",
        default=None,
        help="Output .h5ad. Default: OUT/cell_taxon_<rank>.h5ad.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="discover-collapse")


def _build_host_loss_parser(subparsers: Any) -> None:
    """Register the 'host-loss' subcommand (PLAN HOST-05a)."""
    p = subparsers.add_parser(
        "host-loss",
        help="Truth-read loss at the STAR host filter of a completed run (lower bound).",
        description=(
            "Join a truth list (read_id, label[, molecule_id]) to the run's "
            "intermediate/host_filtered/fragment_lineage.tsv.gz and report the truth-viral fragments "
            "and molecules the host filter removed, plus the host-virus-mixed boundary "
            "count with --mixed-manifest. The figure is a lower bound on the sensitivity cost "
            "of --host-filter starsolo: truth reads the lineage never saw make the "
            "row not estimable. Writes <run-dir>/<sample>/posthoc/host_loss/host_loss.json; nothing in "
            "the run changes."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--run-dir",
        required=True,
        metavar="DIR",
        help="Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME.",
    )
    p.add_argument(
        "--sample",
        default=None,
        help="Sample subdirectory of --run-dir; needed only when the run has several samples.",
    )
    p.add_argument(
        "--truth", required=True, metavar="TSV", help="read_id, label[, molecule_id] table."
    )
    p.add_argument(
        "--viral-label", default="viral", help="Truth label of viral reads. Default: viral."
    )
    p.add_argument(
        "--mixed-manifest",
        default=None,
        metavar="TSV",
        help="mixed_host_virus_manifest.tsv (read_id column).",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        metavar="DIR",
        help="Default <run-dir>/<sample>/posthoc/host_loss.",
    )
    _add_force_arg(p)
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="host-loss")


def _build_discover_states_parser(subparsers: Any) -> None:
    """Register the 'discover-states' subcommand (PLAN DISC-15)."""
    p = subparsers.add_parser(
        "discover-states",
        help="Assign a candidate state to every taxon of a published discovery.",
        description=(
            "Write candidate_states.tsv beside candidates.tsv. Route (i) corroboration uses the\n"
            "run's STAR host+virus BAM when present, else kb molecule assignments\n"
            "(--multimap-molecule-assignments), else stays not_assessed. Route (ii) read support\n"
            "runs only with --minimap2. States never change the primary run, detected or tiers.\n"
            "Cut-offs are documented constants, not calibrated.\n\n"
            "Example:\n"
            "  viralscan discover states --discovery-dir run/S1/posthoc/discovery --run-dir run/"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--discovery-dir",
        dest="discovery_dir",
        default=None,
        metavar="DIR",
        help="Published discovery output directory (default: <run-dir>/<sample>/posthoc/discovery).",
    )
    p.add_argument("--run-dir", default=None, help="The primary run OUT was built from.")
    p.add_argument("--sample", default=None, help="Sample subdirectory when the run has several.")
    p.add_argument(
        "--minimap2",
        action="store_true",
        help="Route (ii): align the taxon's reads competitively (needs --run-dir, --host-fasta, --candidate-fasta).",
    )
    p.add_argument(
        "--host-fasta", default=None, help="Host genome/transcriptome FASTA for --minimap2."
    )
    p.add_argument(
        "--candidate-fasta",
        action="append",
        default=[],
        metavar="TAXID=FASTA",
        help="Candidate genome for --minimap2; repeatable, at most 3.",
    )
    p.add_argument("--panel-fasta", default=None, help="Optional viral panel FASTA competitor.")
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="discover-states")


def _build_rerun_programs_parser(subparsers: Any) -> None:
    """Register the 'rerun-programs' subcommand."""
    p = subparsers.add_parser(
        "rerun-programs",
        help="Infer viral gene programmes on a completed run (writes under posthoc/).",
        description=(
            "Run layer 2 (latent vs productive gene programme) over an existing run,\n"
            "writing gene_program_summary.tsv and gene_program_cells.tsv directly\n"
            "under <run-dir>/<sample>/posthoc/programs/ unless --output is given.\n\n"
            "Layer 2 only reads the count matrices and layer 1's viral_summary.tsv. It\n"
            "changes no counts and modifies nothing of the run's own outputs, so there is\n"
            "no need to copy the run.\n\n"
            "Scope is the viruses layer 1 detected. A virus layer 1 did not call gets\n"
            "no programme row -- that is layer 1's detection-limit problem, not one this\n"
            "command can repair."
        ),
    )
    p.add_argument(
        "--run-dir",
        required=True,
        metavar="DIR",
        help="Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME.",
    )
    p.add_argument(
        "--sample",
        default=None,
        help="Sample subdirectory of --run-dir; needed only when the run has several samples.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        metavar="DIR",
        help="Directory to write gene_program_*.tsv under (default: <run-dir>/<sample>/posthoc/programs).",
    )
    p.add_argument(
        "--program-min-breadth",
        dest="programme_min_breadth",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Distinct non-overlapping overlap groups required before a program is "
            "called. Must be >= 1. Default: the run's own config "
            f"({DEFAULTS['programme_min_breadth']} if it set none)."
        ),
    )
    p.add_argument(
        "--program-latent-min-breadth",
        dest="programme_latent_min_breadth",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Distinct latent overlap groups required before 'latent' is called. "
            "Must be >= 1. Default: the run's own config "
            f"({DEFAULTS['programme_latent_min_breadth']} if it set none)."
        ),
    )
    p.add_argument(
        "--program-min-molecules",
        dest="programme_min_umi",
        type=float,
        default=None,
        metavar="X",
        help=(
            "A marker counts as evidence only at >= X molecules; 0 means any nonzero "
            "value. Must be >= 0. Default: the run's own config "
            f"({DEFAULTS['programme_min_umi']} if it set none)."
        ),
    )
    p.add_argument(
        "--program-productive-min-molecules",
        dest="programme_productive_min_molecules",
        type=int,
        default=None,
        metavar="N",
        help=(
            "A productive marker counts toward productive breadth only at >= N molecules "
            "in the cell; latent markers are unaffected. 1 means any nonzero value. "
            "Must be >= 1. Default: the run's own config "
            f"({DEFAULTS['programme_productive_min_molecules']} if it set none)."
        ),
    )
    p.add_argument(
        "--program-mixed-veto",
        dest="programme_mixed_veto",
        choices=["catalogue", "any", "betabinomial"],
        default=None,
        help=(
            "How a latent molecule turns a productive cell into mixed: catalogue (each "
            "virus's shipped rule in gene_program_vetoes.tsv: betabinomial for HHV-8/KSHV, "
            "any otherwise), any (one latent-veto "
            "molecule), or betabinomial (only when the latent load is improbably high for a "
            "lytic cell at its depth; needs a fitted veto in gene_program_vetoes.tsv). "
            "Default: the run's own config "
            f"({DEFAULTS['programme_mixed_veto']} if it set none)."
        ),
    )
    p.add_argument(
        "--program-mixed-veto-alpha",
        dest="programme_mixed_veto_alpha",
        type=float,
        default=None,
        metavar="A",
        help=(
            "Per-cell significance level of the beta-binomial mixed veto, in (0, 1). "
            "Default: the run's own config "
            f"({DEFAULTS['programme_mixed_veto_alpha']} if it set none)."
        ),
    )
    _add_force_arg(p)
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="rerun-programs")


def _build_doctor_parser(subparsers: Any) -> None:
    p = subparsers.add_parser("doctor", help="Check Python and full-workflow dependencies.")
    p.add_argument("--profile", choices=("pip", "full", "discovery", "coverage"), default="full")
    p.add_argument("--json", default=None, metavar="PATH", help="Also write the report as JSON.")
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="doctor")


def _build_demo_parser(subparsers: Any) -> None:
    p = subparsers.add_parser(
        "demo",
        help="Run the bundled tiny dataset and check it against pinned digests.",
        description=(
            "Copy the bundled two-read-pair demo into a new directory, run it through "
            "`viralscan run`, run `check run` on it and compare the deterministic outputs with "
            "the pinned sha256 digests. Prints PASS or FAIL per file. Exit 0 when all pass, 1 on "
            "a mismatch or a failed step, 2 when a tool is missing or the output exists. Needs "
            "the full tier (`viralscan check env --profile full`). The demo names --strand "
            "unstranded and --tchem off; a real run chooses its own."
        ),
    )
    p.add_argument(
        "--output",
        "-o",
        default="viralscan_demo",
        help="New directory for the demo; an existing non-empty one is refused without --force.",
    )
    p.add_argument(
        "--cores", "-c", type=int, default=2, help="CPU budget passed to `viralscan run`."
    )
    p.add_argument(
        "--keep",
        action="store_true",
        default=False,
        help="Keep the inputs and the run after a PASS. Without it only demo_report.json stays.",
    )
    p.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Write into an existing output; its inputs/ and run/ are replaced.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="demo")


def _build_validate_run_parser(subparsers: Any) -> None:
    p = subparsers.add_parser("validate-run", help="Validate v3 schemas and count invariants.")
    p.add_argument(
        "--run-dir",
        required=True,
        help="ViralScan output directory containing run_manifest.json.",
    )
    p.add_argument("--no-verify-inputs", action="store_true", default=False)
    p.add_argument("--json", default=None, metavar="PATH", help="Also write the report as JSON.")
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="validate-run")


def _build_status_parser(subparsers: Any) -> None:
    p = subparsers.add_parser(
        "status",
        help="List the post-hoc steps run on a completed run.",
        description=(
            "Rebuild <run-dir>/posthoc/records/index.json from the per-attempt records and print one "
            "line per post-hoc invocation: verb, state (succeeded, failed, interrupted, unfinished), "
            "sample, target and output. Attempts written with --output outside the run keep their "
            "records beside that output (<output>.records/) and are not listed here."
        ),
    )
    p.add_argument(
        "--run-dir",
        required=True,
        help="Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use the run root.",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="status")


def _add_hostresponse_evaluation_args(parser: Any, prefix: str = "") -> None:
    """Keep rerun and initial-run evaluation options on the same public contract."""
    for name, kwargs in (
        (
            "cv",
            dict(
                choices=("auto", "cell", "group"),
                help=(
                    "CV scheme (default: auto). auto = group-disjoint CV on --groups, or on the one "
                    "donor/sample-like obs column if there is exactly one, else cell-level CV with a "
                    "leakage warning (also if group CV cannot run on that auto-selected column); "
                    "cell = legacy cell-level CV (a donor can span train and test); group = "
                    "group-disjoint CV, requires --groups, fails closed."
                ),
            ),
        ),
        (
            "groups",
            dict(
                help="obs column declaring donor/sample groups; used by --cv group and --cv auto (ignored, with a warning, under --cv cell)."
            ),
        ),
        ("cv-folds", dict(type=int, help="Number of group-disjoint folds (default: 5).")),
        ("cell-type-column", dict(help="obs column used for cell-type baselines and strata.")),
        (
            "cell-types",
            dict(
                nargs="+",
                action=CellTypesAction,
                help="Declared cell types to analyze separately (space- or comma-separated).",
            ),
        ),
        (
            "panel-in-fold",
            dict(
                action=argparse.BooleanOptionalAction,
                help="Fit the selection-frequency panel within each training fold.",
            ),
        ),
        ("permutations", dict(type=int, help="Structured-null replicates (default: 0).")),
        (
            "permutation-unit",
            dict(
                choices=("cell_within_block", "group"),
                help="Explicit exchangeability unit for the null.",
            ),
        ),
        ("permutation-block", dict(help="obs column restricting label exchangeability.")),
        (
            "min-negative-cells",
            dict(type=int, help="Minimum negative cells per stratum (default: 10)."),
        ),
        ("min-groups", dict(type=int, help="Minimum groups per stratum (default: 2).")),
    ):
        parser.add_argument(f"--{prefix}{name}", default=None, **kwargs)


def _build_hostresponse_parser(subparsers: Any) -> None:
    """Register the 'hostresponse' subcommand."""
    p = subparsers.add_parser(
        "hostresponse",
        help="Run host-response analysis on an existing viralscan output directory.",
        description=(
            "Associate viral presence with host gene expression via logistic regression\n"
            "(Luebbert et al. 2025 approach) on a completed viralscan run.\n\n"
            "The viralscan output directory must already contain a config.yaml and a\n"
            "completed multimap step (log/multimap.done).  Results are written to\n"
            "<run-dir>/<sample>/posthoc/hostresponse/ unless --output is given.\n\n"
            "Examples:\n"
            "  viralscan rerun hostresponse --run-dir out/ --sample S1 --host-h5ad host.h5ad\n"
            "  viralscan rerun hostresponse --run-dir out/ --sample S1 --host-h5ad host.h5ad \\\n"
            "    --n-stab-iter 200 --enrichment"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--run-dir",
        required=True,
        help="Completed run root (holds run_manifest.json). A sample directory still works but is deprecated: use --run-dir RUN --sample NAME.",
    )
    p.add_argument(
        "--sample",
        default=None,
        help="Sample subdirectory of --run-dir; needed only when the run has several samples.",
    )
    p.add_argument(
        "--output",
        "-o",
        default=None,
        metavar="DIR",
        help="Directory hostresponse writes to (default: <run-dir>/<sample>/posthoc/hostresponse).",
    )
    p.add_argument(
        "--host-h5ad",
        required=True,
        metavar="PATH",
        help=(
            "Host gene-expression h5ad (cells × genes, matched to the viralscan run). Only the "
            "run's called cells (results/called_cells.tsv) are used; other barcodes are ignored."
        ),
    )
    p.add_argument(
        "--n-seeds",
        type=int,
        default=None,
        metavar="N",
        help="Random seeds for multi-seed L2 regression, 1-6 (default: from config or 6).",
    )
    p.add_argument(
        "--n-stab-iter",
        type=int,
        default=None,
        metavar="N",
        help="Selection-frequency (randomized-Lasso) iterations (default: from config or 100).",
    )
    p.add_argument(
        "--use-hvg",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Use highly variable genes as features (default: on). --no-use-hvg uses all genes.",
    )
    p.add_argument(
        "--stab-min-prob",
        type=float,
        default=None,
        metavar="P",
        help="Min uncalibrated selection frequency to flag a gene; a ranking threshold, not an error rate (default: 0.6).",
    )
    p.add_argument(
        "--top-n-genes",
        type=int,
        default=None,
        metavar="N",
        help="Top N above-threshold genes to pass to pathway enrichment (default: 50).",
    )
    p.add_argument(
        "--min-molecules",
        dest="hostresponse_min_umi",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Minimum selected-method viral molecule estimate for the per-cell positive label "
            f"(default: from config or {DEFAULTS['hostresponse_min_umi']})."
        ),
    )
    p.add_argument(
        "--label",
        choices=("raw", "cpm", "fraction"),
        default="raw",
        help=(
            "Candidate-support label: 'raw' (default, depth-confounded estimate>=threshold) or "
            "depth-normalized 'cpm'/'fraction' (prevalence-matched burden per host molecule)."
        ),
    )
    p.add_argument(
        "--depth-match",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["hostresponse_depth_match"],
        help=(
            "Restrict analysis to a coarsened-exact depth-matched cohort to remove measured "
            "total-depth imbalance (default: on; --no-depth-match to disable)."
        ),
    )
    p.add_argument(
        "--mito-control",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Add %%mito as a covariate to the per-gene E-values (default: on; --no-mito-control to disable).",
    )
    p.add_argument(
        "--gene-symbols",
        action="store_true",
        default=False,
        help="Annotate output CSVs with HGNC symbols from Ensembl IDs via mygene.info (network).",
    )
    p.add_argument(
        "--differential",
        action="store_true",
        default=False,
        help="Write a genome-wide depth/%%mito-adjusted differential table (<virus>_differential.csv).",
    )
    p.add_argument(
        "--enrichment",
        action="store_true",
        default=False,
        help="Run pathway enrichment via gget (requires viralscan[enrichment]).",
    )
    p.add_argument(
        "--enrichment-db",
        default=None,
        metavar="DB",
        help="gget.enrichr database. Default when unset: GO_Biological_Process_2023.",
    )
    _add_force_arg(p)
    _add_verbosity_args(p)
    _add_hostresponse_evaluation_args(p)
    p.set_defaults(_subcommand="hostresponse")


def _build_check_whitelist_parser(subparsers: Any) -> None:
    """Register the 'check-whitelist' diagnostic subcommand."""
    p = subparsers.add_parser(
        "check-whitelist",
        help="Check that R1 barcodes match a whitelist (chemistry-mismatch preflight).",
        description=(
            "Sample the first reads of R1, extract the cell barcode with the given\n"
            "technology's geometry, and report the fraction that match the whitelist.\n"
            "A low match rate means --technology/--whitelist do not match the library\n"
            "chemistry, which makes bustools silently discard most reads.\n\n"
            "Example:\n"
            "  viralscan check whitelist --r1 R1.fastq.gz -w 3M-february-2018.txt -x 10xv3"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--r1", dest="sample1", required=True, metavar="R1", help="R1 FASTQ (barcode read)."
    )
    p.add_argument(
        "--whitelist",
        "-w",
        required=True,
        metavar="PATH",
        help="Barcode whitelist (optionally .gz).",
    )
    p.add_argument(
        "--technology",
        "-x",
        required=True,
        help="Single-cell technology (sets the barcode geometry, e.g. 10xv2, 10xv3, 10xv4, dropseq).",
    )
    p.add_argument(
        "--min-match-rate",
        type=float,
        default=0.5,
        metavar="F",
        help="Minimum acceptable barcode match rate (default: 0.5).",
    )
    p.add_argument(
        "--n-sample",
        type=int,
        default=100_000,
        metavar="N",
        help="Number of R1 reads to sample (default: 100000).",
    )
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="check-whitelist")


def _build_check_chemistry_parser(subparsers: Any) -> None:
    """Register the 'check-chemistry' diagnostic subcommand (CHEM-01)."""
    p = subparsers.add_parser(
        "check-chemistry",
        help="Diagnose single-cell vs bulk, chemistry, 3'/5' end and strand before a run.",
        description=(
            "Read-only library check. From the first R1 reads it reports bulk vs single-cell,\n"
            "the on-list/chemistry call and UMI length. With -i/-t/--r2 it also runs the\n"
            "1M-pair strand pilot, which tells 3' from 5' on trimmed R1 and picks --strand.\n"
            "Prints the -x/-w/--strand to use. Exit 1 when the chemistry is unresolved or\n"
            "the evidence conflicts.\n\n"
            "Example:\n"
            "  viralscan check chemistry --r1 R1.fq.gz --r2 R2.fq.gz -i index.idx -t t2g.txt"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--r1", dest="sample1", required=True, metavar="R1", help="R1 FASTQ (barcode read)."
    )
    p.add_argument(
        "--r2", dest="sample2", default=None, metavar="R2", help="R2 FASTQ (for the pilot)."
    )
    p.add_argument("--index", "-i", default=None, help="kallisto index (enables the strand pilot).")
    p.add_argument("--transcripts", "-t", default=None, help="t2g file (enables the strand pilot).")
    p.add_argument("--whitelist", "-w", default=None, metavar="PATH", help="Barcode on-list.")
    p.add_argument("--technology", "-x", default=None, help="Technology you plan to use; checked.")
    p.add_argument("--cores", "-c", type=int, default=4, help="Threads for the pilot.")
    p.add_argument("--json", default=None, metavar="PATH", help="Also write the report as JSON.")
    _add_tchem_args(p)
    _add_verbosity_args(p)
    p.set_defaults(_subcommand="check-chemistry")


# Grouped CLI verbs. Each entry is group -> {subcommand word: canonical internal verb}.
# The canonical verb is the name handlers, ``rundir.SAMPLE_VERBS`` and ``posthoc_record.VERBS``
# key on (stored on ``args._subcommand``). Flat legacy aliases were removed in 3.0.
COMMAND_GROUPS: dict[str, dict[str, str]] = {
    "data": {"fetch": "data-fetch", "fetch-sra": "fetch-sra", "install-tchem": "install-tchem"},
    "evidence": {"run": "evidence", "plot": "evidence-plot"},
    "check": {
        "chemistry": "check-chemistry",
        "run": "validate-run",
        "env": "doctor",
        "whitelist": "check-whitelist",
    },
    "discover": {
        "run": "discover",
        "collapse": "discover-collapse",
        "states": "discover-states",
        "translated": "translated",
    },
    "rerun": {
        "multimap": "rerun-multimap",
        "programs": "rerun-programs",
        "hostresponse": "hostresponse",
    },
    "build": {
        "ref": "build-ref",
        "star-index": "star-index",
        "translated-index": "translated-index",
    },
    "dev": {"host-loss": "host-loss"},
}
_GROUP_HELP = {
    "data": "Download bundled viral annotations or SRA/ENA/GEO sequencing reads.",
    "evidence": "Extract, visualize (IGV), plot, and score reads behind viral calls.",
    "check": "Check chemistry, a finished run, the environment or a barcode whitelist.",
    "discover": "Taxonomic (Kraken2) and translated protein-level discovery on a completed run.",
    "rerun": "Redo a post-hoc step on a completed run.",
    "build": "Build a reference or an index.",
    "dev": "Developer and benchmark verbs; not part of the supported interface.",
}


class _Slot:
    """Hands a verb's builder the subcommand word used inside its group."""

    def __init__(self, subparsers: Any, name: str) -> None:
        self._subparsers, self._name = subparsers, name

    def add_parser(self, _canonical: str, **kwargs: Any) -> Any:
        return self._subparsers.add_parser(self._name, **kwargs)


def _build_command_groups(subparsers: Any) -> None:
    """Register the data/evidence/check/discover/rerun/build/dev subcommand groups."""
    builders = {
        "data-fetch": _build_data_fetch_parser,
        "fetch-sra": _build_fetch_sra_parser,
        "install-tchem": _build_install_tchem_parser,
        "evidence": _build_evidence_parser,
        "evidence-plot": _build_evidence_plot_parser,
        "check-chemistry": _build_check_chemistry_parser,
        "validate-run": _build_validate_run_parser,
        "doctor": _build_doctor_parser,
        "check-whitelist": _build_check_whitelist_parser,
        "discover": _build_discover_parser,
        "discover-collapse": _build_discover_collapse_parser,
        "discover-states": _build_discover_states_parser,
        "translated": _build_translated_parser,
        "rerun-multimap": _build_rerun_multimap_parser,
        "rerun-programs": _build_rerun_programs_parser,
        "hostresponse": _build_hostresponse_parser,
        "build-ref": _build_ref_parser,
        "star-index": _build_star_index_parser,
        "translated-index": _build_translated_index_parser,
        "host-loss": _build_host_loss_parser,
    }
    for group, words in COMMAND_GROUPS.items():
        g = subparsers.add_parser(
            group,
            help=_GROUP_HELP[group],
            description=_GROUP_HELP[group],
        )
        g.set_defaults(_subcommand=None, _missing_group=group)  # a child sets _subcommand
        gsub = g.add_subparsers(
            dest="_group_command", metavar="<command>", parser_class=_NoAbbrevParser
        )
        for word, verb in words.items():
            builders[verb](_Slot(gsub, word))


def _build_bulk_parser(subparsers: Any) -> None:
    """Register the ``viralscan bulk`` subcommand for bulk RNA-seq quantification."""
    from viralscan._internal.bulk import (
        BULK_STRANDS,
        DEFAULT_EVIDENCE_MAX_VIRUSES,
        DEFAULT_FRAGMENT_LENGTH,
        DEFAULT_FRAGMENT_SD,
        DEFAULT_MIN_COUNTS,
        DEFAULT_MIN_GENES,
        DEFAULT_MIN_RPM,
    )

    p = subparsers.add_parser(
        "bulk",
        help="Quantify viral load from bulk RNA-seq FASTQ samples.",
        description=(
            "Quantify viral RNA from paired-end or single-end bulk RNA-seq FASTQs using "
            "ViralScan's combined host + virus kallisto index, gene-to-virus rollup, "
            "fragment-level LOD95 sensitivity, and optional competitive minimap2 read evidence."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.set_defaults(_subcommand="bulk")
    p.add_argument("-o", "--output", required=True, metavar="DIR", help="Output run directory.")
    p.add_argument("-i", "--index", required=True, metavar="IDX", help="Combined kallisto index.")
    p.add_argument(
        "-t", "--transcripts", required=True, metavar="T2G", help="Transcript-to-gene (t2g) map."
    )
    p.add_argument(
        "--gtf",
        default=None,
        metavar="GTF",
        help="Viral panel GTF (optional when index build manifest is present).",
    )
    p.add_argument("--r1", default=None, metavar="FASTQ", help="R1 (or single-end) FASTQ file.")
    p.add_argument("--r2", default=None, metavar="FASTQ", help="R2 FASTQ file (paired-end).")
    p.add_argument("--sample", default=None, metavar="NAME", help="Sample name (single-sample).")
    p.add_argument(
        "--samplesheet",
        default=None,
        metavar="TSV",
        help="Multi-sample TSV/CSV with columns: sample, r1[, r2].",
    )
    p.add_argument(
        "--single",
        action="store_true",
        help="Single-end bulk RNA-seq (uses --fragment-length and --fragment-sd).",
    )
    p.add_argument(
        "--fragment-length",
        type=float,
        default=DEFAULT_FRAGMENT_LENGTH,
        metavar="BP",
        help=f"Estimated mean fragment length for --single. Default: {DEFAULT_FRAGMENT_LENGTH}.",
    )
    p.add_argument(
        "--fragment-sd",
        type=float,
        default=DEFAULT_FRAGMENT_SD,
        metavar="BP",
        help=f"Estimated fragment length SD for --single. Default: {DEFAULT_FRAGMENT_SD}.",
    )
    p.add_argument(
        "--strand",
        choices=BULK_STRANDS,
        default="unstranded",
        help="Library strandedness for kallisto quant. Default: unstranded.",
    )
    p.add_argument(
        "-c", "--cores", type=int, default=4, metavar="N", help="CPU threads. Default: 4."
    )
    p.add_argument(
        "--min-counts",
        type=float,
        default=DEFAULT_MIN_COUNTS,
        metavar="N",
        help=f"Minimum kallisto est_counts for detected=True. Default: {DEFAULT_MIN_COUNTS}.",
    )
    p.add_argument(
        "--min-genes",
        type=int,
        default=DEFAULT_MIN_GENES,
        metavar="N",
        help=f"Minimum expressed viral genes for detected=True. Default: {DEFAULT_MIN_GENES}.",
    )
    p.add_argument(
        "--min-rpm",
        type=float,
        default=DEFAULT_MIN_RPM,
        metavar="N",
        help=(
            "Minimum viral reads-per-million pseudoaligned fragments (RPM) for detected=True "
            f"(scales with sequencing depth). Default: {DEFAULT_MIN_RPM}."
        ),
    )
    p.add_argument(
        "--force",
        action="store_true",
        help="Overwrite an existing ViralScan bulk output directory (requires run_manifest.json).",
    )
    p.add_argument(
        "--evidence",
        action="store_true",
        help="Run competitive minimap2 viral-vs-host read evidence on detected viruses.",
    )
    p.add_argument(
        "--viral-fasta",
        default=None,
        metavar="FASTA",
        help="Viral reference FASTA for --evidence (auto-discovered beside --index if omitted).",
    )
    p.add_argument(
        "--host-fasta",
        default=None,
        metavar="FASTA",
        help="Host genome FASTA for competitive --evidence alignment.",
    )
    p.add_argument(
        "--evidence-max-viruses",
        type=int,
        default=DEFAULT_EVIDENCE_MAX_VIRUSES,
        metavar="N",
        help=(
            "Maximum detected viruses to validate with --evidence per sample. "
            f"Default: {DEFAULT_EVIDENCE_MAX_VIRUSES}."
        ),
    )
    log_group = p.add_mutually_exclusive_group()
    log_group.add_argument("--verbose", action="store_true", help="Enable DEBUG logging.")
    log_group.add_argument("--quiet", action="store_true", help="Suppress INFO logging.")


def _usage() -> str:
    """Figlet banner on a colour TTY; plain usage when piped or NO_COLOR is set."""
    if not (sys.stdout.isatty() and sys.stderr.isatty()) or os.environ.get("NO_COLOR"):
        return "viralscan <subcommand> [options]  (viralscan <subcommand> --help)"
    banner = figlet_format("Welcome to ViralScan", font="big", width=200)
    return f"\n\033[96m{banner}\033[0m"


def build_parser(*, essential_help: bool = False) -> argparse.ArgumentParser:
    """Build the full argument parser (all subcommands) without parsing.

    With ``essential_help`` the ``run`` parser lists only ``RUN_ESSENTIAL_DESTS`` in ``--help``
    (``--help-all`` lists the rest). Every option parses either way; the default lists all of
    them, which is what the CLI reference generator and the tests read.
    """
    parser = argparse.ArgumentParser(
        usage=_usage(),
        prog="viralscan",
        allow_abbrev=False,
        description=(
            "ViralScan — viral load quantification from single-cell and bulk RNA-seq.\n\n"
            "Subcommands:\n"
            "  run                  Quantify viral load from single-cell FASTQ samples.\n"
            "  bulk                 Quantify viral load from bulk RNA-seq FASTQ samples.\n"
            "  data fetch           Download the viral annotation panel from GitHub Releases.\n"
            "  data fetch-sra       Resolve an SRA/ENA/GEO accession and download reads.\n"
            "  data install-tchem   Download and install the pinned tchem chemistry binary.\n"
            "  build ref            Build a combined host + virus kallisto reference.\n"
            "  build star-index     Build the STAR host + viral-panel index.\n"
            "  build translated-index  Build the kallisto translated-search protein index.\n"
            "  evidence run         Trace/extract the reads behind viral calls.\n"
            "  evidence plot        Plot molecule-level host versus virus alignments.\n"
            "  rerun multimap       Switch multimapping method without redoing kb count.\n"
            "  rerun programs       Re-score gene programmes on a completed run.\n"
            "  rerun hostresponse   Run host-response analysis on a completed run.\n"
            "  discover run         Kraken2 taxonomic discovery on a completed run.\n"
            "  discover collapse    Project a discovery to species/genus/family.\n"
            "  discover states      Assign candidate states to a published discovery.\n"
            "  discover translated  Run six-frame translated protein search on a completed run.\n"
            "  check chemistry      Diagnose bulk/single-cell, chemistry, 3'/5' and strand.\n"
            "  check whitelist      Check barcode whitelist/chemistry compatibility.\n"
            "  check env            Check Python and full-workflow dependencies.\n"
            "  check run            Validate v3 schemas and count invariants.\n"
            "  status               List the post-hoc steps run on a completed run.\n"
            "  demo                 Run the bundled tiny dataset and check it (needs the full tier).\n\n"
            "Recommended host-aware workflow: run 'viralscan build ref' once, "
            "then quantify with the generated -i/-t files.\n\n"
            "There are 3 ways to run quantification:\n"
            "  1. Provide a pre-built kallisto index (-t / -i).\n"
            "  2. Provide FASTA + GTF (--reference --fasta ... --gtf ...).\n"
            "  3. Provide NCBI accession numbers (--ncbi-accession ...) — ViralScan fetches + builds.\n\n"
            "Examples:\n"
            "  viralscan run -t t2g.txt -i index.idx -o out/ --r1 R1.fastq.gz --r2 R2.fastq.gz\n"
            "  viralscan build ref --host human --virus-accessions NC_045512.2 -o ref/\n\n"
            "Run 'viralscan <subcommand> --help' for full options."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    from viralscan import __version__

    parser.add_argument("--version", action="version", version=f"viralscan {__version__}")

    subparsers = parser.add_subparsers(
        dest="_subcommand",
        prog="viralscan",
        title="subcommands",
        metavar="<subcommand>",
        parser_class=_NoAbbrevParser,
    )
    _build_run_parser(subparsers, essential_help=essential_help)
    _build_bulk_parser(subparsers)
    _build_status_parser(subparsers)
    _build_demo_parser(subparsers)
    _build_command_groups(subparsers)
    return parser


# The `run` options that `viralscan run --help` lists (PLAN FLAGS-01): the three inputs, the
# reference choices, chemistry and strand, cell calling, parallelism and `--resume`. These are the
# flags the README, the quickstart and the CLI reference use. Everything else is in `--help-all`.
RUN_ESSENTIAL_DESTS = frozenset(
    {
        "output",
        "sample1",
        "sample2",
        "transcripts",
        "index",
        "cores",
        "technology",
        "strand",
        "kb_params",
        "whitelist",
        "reference",
        "gtf",
        "fasta",
        "ncbi_accession",
        "cell_calling",
        "resume",
    }
)


class _HelpAllAction(argparse._HelpAction):
    """``--help-all``: print the help of the run parser with every option listed."""

    def __init__(
        self, option_strings: Sequence[str], dest: str = "help_all", **kwargs: Any
    ) -> None:
        super().__init__(option_strings, dest=dest, **kwargs)

    def __call__(self, parser: Any, namespace: Any, values: Any, option_string: Any = None) -> None:
        root = build_parser()
        subparsers = next(a for a in root._actions if isinstance(a, argparse._SubParsersAction))
        subparsers.choices["run"].print_help()
        parser.exit()


def _build_run_parser(subparsers: Any, *, essential_help: bool = False) -> None:
    """Register the 'run' (quantification) subcommand."""
    parser = subparsers.add_parser(
        "run",
        help="Quantify viral load from FASTQ samples.",
        description="Quantify viral load from paired-end FASTQ samples with kb count.",
    )
    parser.add_argument(
        "--help-all",
        action=_HelpAllAction,
        help="Show every option, not only the essential ones, and exit.",
    )
    parser.add_argument(
        "--output",
        "-o",
        required=True,
        help="The path to the output directory.",
    )
    parser.add_argument(
        "--r1",
        dest="sample1",
        required=True,
        metavar="R1",
        help="The path to the forward FASTQ sample (gunzipped is preferred).",
    )
    parser.add_argument(
        "--r2",
        dest="sample2",
        required=True,
        metavar="R2",
        help="The path to the backward FASTQ sample (gunzipped is preferred).",
    )

    parser.add_argument(
        "--transcripts",
        "-t",
        default=None,
        help="The path to the transcripts (t2g) file produced by kb ref.",
    )
    parser.add_argument(
        "--index", "-i", default=None, help="The path to the reference index created by kb ref."
    )
    parser.add_argument(
        "--cores",
        "-c",
        default=DEFAULTS["cores"],
        type=int,
        help=f"The amount of cores the workflow can use. Default: {DEFAULTS['cores']}.",
    )
    parser.add_argument(
        "--reference",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Build a kb ref index from --fasta and --gtf into the output directory.",
    )
    parser.add_argument(
        "--reference-host-species",
        default=None,
        metavar="NAME",
        help="With --reference: host species label recorded in reference_manifest.json "
        "(for example 'Homo sapiens'). A label only; it does not change the index. "
        "Default: 'unspecified'.",
    )
    parser.add_argument(
        "--gtf",
        default=None,
        help="Path to GTF files (comma-delimited, without space in-between).",
    )
    parser.add_argument(
        "--fasta",
        default=None,
        help="Path to FASTA files (comma-delimited, without space in-between).",
    )
    parser.add_argument(
        "--visual",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Add visualizations to the output. Use --no-visual to disable. Default: True.",
    )
    parser.add_argument(
        "--technology",
        "-x",
        default=None,
        help=(
            "Single-cell technology (`kb --list` to view). Default: detected from the "
            "first 100k R1 reads of each sample (on-list match, TSO/poly-T position). "
            "An explicit -x that the reads contradict, or reads that fit no single "
            "chemistry, stop the run. GEM-X 5' needs its on-list via -w."
        ),
    )
    parser.add_argument(
        "--force-technology",
        action="store_true",
        help="Run with the explicit -x even when the chemistry check disagrees or "
        "cannot decide. The detection is still logged.",
    )
    _add_tchem_args(parser)
    parser.add_argument(
        "--require-chemistry-sanity",
        action="store_true",
        help="Stop after kb count if library sanity reports an error or cannot be checked. "
        "Diagnostics are retained; warnings alone do not stop the run.",
    )
    parser.add_argument(
        "--whitelist",
        "-w",
        default=None,
        help="Path to file of whitelisted barcodes. If absent, kb-python's bundled whitelist is used.",
    )
    parser.add_argument(
        "--strand",
        choices=["forward", "reverse", "unstranded", "auto"],
        default=None,
        help=(
            "Read strandedness passed to `kb count --strand`. Required unless tchem "
            "confirms a 3' chemistry (a 10x 3' or Drop-seq layout); with 10x 5' or an "
            "unconfirmed chemistry the run stops and prints advice, because the wrong "
            "strand loses reads (forward pseudoaligns only 6.5-8.9%% of reads on 10x 5'). "
            "Confirmed 3' without the flag keeps the old behaviour: the pinned "
            "kallisto 0.52.0 runs `unstranded`. `auto` (opt-in) pilots "
            "forward/reverse/unstranded on the first 1M read pairs of each sample and "
            "picks one; the choice is recorded in run_manifest.json."
        ),
    )
    parser.add_argument(
        "--kb-params",
        choices=["off", "auto"],
        default=DEFAULTS["kb_params"],
        help="`auto` fills -x (when absent) and --strand (when absent or `auto`) from the "
        "built-in detector, tchem and the strand pilot. It stops the run "
        "unless every signal agrees. Default `off`.",
    )
    parser.add_argument(
        "--multimapping",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Take multimapping into account. Use --no-multimapping to disable. Default: True.",
    )
    parser.add_argument(
        "--umap",
        action="store_true",
        help="Generate a UMAP plot. Significantly increases runtime. Default: off.",
    )
    parser.add_argument(
        "--scautoqc",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Add optional SCTK scAutoQC cell/cluster flags and QC-space UMAP coordinates "
            "to H5AD outputs in place. Cells are retained. Requires viralscan[scautoqc]. Default: off."
        ),
    )

    parser.add_argument(
        "--ncbi-accession",
        default=None,
        help="One or more NCBI nucleotide accessions (e.g. 'NC_002021.3'), comma-separated. "
        "ViralScan will download FASTA + GTF for each and build the index. "
        "Mutually exclusive with --reference / --fasta / --gtf.",
    )
    parser.add_argument(
        "--ncbi-email",
        default=None,
        help="Contact email for NCBI E-utilities. Falls back to $NCBI_EMAIL.",
    )
    parser.add_argument(
        "--ncbi-api-key",
        default=None,
        help="NCBI API key for higher E-utilities request rates with "
        "--ncbi-accession. Falls back to $NCBI_API_KEY.",
    )
    parser.add_argument(
        "--cache-dir",
        dest="data_cache_dir",
        default=None,
        metavar="PATH",
        help=(
            "Root cache directory for ViralScan's fetched viral annotation panel. "
            "Default: $VIRALSCAN_CACHE or ~/.cache/viralscan/."
        ),
    )

    # Reporting / threshold parameters
    parser.add_argument(
        "--detection-threshold",
        type=int,
        default=DEFAULTS["detection_threshold"],
        help=(
            "Minimum selected-method viral molecule estimate, summed over the called cells, "
            "required for a virus to pass the called-cell detection gate (see "
            "--detection-min-cells). Molecules in non-called barcodes (empty droplets) do not "
            "count and are reported as background_molecules. "
            f"Default: {DEFAULTS['detection_threshold']}."
        ),
    )
    parser.add_argument(
        "--detection-min-cells",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Minimum number of distinct called cells that must be infected (see "
            "--infected-min-molecules) for a virus to pass the detection gate. A virus seen "
            "only in the all-barcode screen is listed as a candidate, never dropped. With "
            "--cell-calling none every barcode counts as a called cell. "
            f"Default: {DEFAULTS['detection_min_cells']}."
        ),
    )
    parser.add_argument(
        "--infected-min-molecules",
        type=float,
        default=DEFAULTS["infected_min_molecules"],
        metavar="X",
        help=(
            "A cell is infected for a virus when its summed allocated molecules across that "
            "virus's genes reach X. One rule for detection, cell-type enrichment and the UMAP. "
            "Cells with 0 < weight < X are counted as sub-threshold "
            "(infected_subthreshold_cells), not dropped. Fractional EM or multimapper weights "
            "make a bare 'greater than 0' rule too permissive. "
            f"Default: {DEFAULTS['infected_min_molecules']}."
        ),
    )
    parser.add_argument(
        "--positive-control-gene",
        default=None,
        metavar="GENE_ID",
        help=(
            "Gene ID of a spike-in planted at a known molecule count. It is the only "
            "way to measure the k-mer capture term, and therefore the only way to turn "
            "'no virus detected' into a certifiable negative rather than a sampling "
            "statement. Must be given together with --positive-control-molecules."
        ),
    )
    parser.add_argument(
        "--positive-control-molecules",
        type=float,
        default=None,
        metavar="N",
        help=(
            "Molecules of --positive-control-gene planted in the library. Capture is "
            "measured as observed/N and reported in results/positive_control.json; "
            "capture=1.0 means no loss was measurable and implies nothing about "
            "sequence divergence."
        ),
    )
    parser.add_argument(
        "--positive-control-scope",
        choices=[scope for scope in CAPTURE_SCOPES if scope != "virus_key"],
        default=None,
        help=(
            "What the positive control may certify. exact_sequence: only the virus row "
            "named by --positive-control-virus-key, and only that exact sequence. "
            "panel_mechanics: the pipeline recovers a planted molecule; certifies no "
            "virus. Unset on a configured control behaves as panel_mechanics and "
            "warns once."
        ),
    )
    parser.add_argument(
        "--positive-control-virus-key",
        default=None,
        metavar="VIRUS_KEY",
        help=(
            "Virus row (the name in results/sensitivity.tsv) an exact_sequence control "
            "was measured on. Required with --positive-control-scope exact_sequence."
        ),
    )
    parser.add_argument(
        "--positive-control-receipt",
        default=None,
        metavar="JSON",
        help="Pinned control identity/measurement receipt required for exact-sequence certification.",
    )
    parser.add_argument(
        "--require-positive-control",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["require_positive_control"],
        help=(
            "Fail the run when nothing is detected and no positive control could "
            "measure a capture term. A mechanics/recovery gate: passing it does not "
            "certify any virus outside the control's declared scope. "
            f"Default: {DEFAULTS['require_positive_control']}."
        ),
    )
    parser.add_argument(
        "--anellovirus-gene-ids",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["anellovirus_gene_ids"],
        help=(
            "Treat the expanded anellovirus panel's {accession}_geneN IDs as viral. "
            "Required for any reference built with `viralscan build ref "
            "--reference-panel anellovirus` (or the bundled-panel builder), because "
            "those GTFs are materialized into the index rather than the panel "
            "directory. Off means 2,021 of 2,041 anellovirus genomes are counted but "
            "never reported. "
            f"Default: {DEFAULTS['anellovirus_gene_ids']}."
        ),
    )
    parser.add_argument(
        "--gene-programs",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["gene_programs"],
        help=(
            "Second layer: for viruses the detection rule already called, infer the "
            "viral gene programme (latent vs productive) per cell from uniquely-placing "
            "molecules, and write results/gene_program_summary.tsv and "
            "results/gene_program_cells.tsv. Only nine viruses have a programme model; "
            "for the rest a 'not_applicable' row is emitted so silence is not read as "
            "'programme not detected'. Off by default. "
            f"Default: {DEFAULTS['gene_programs']}."
        ),
    )
    parser.add_argument(
        "--anello-align",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["anello_align"],
        help=(
            "Anellovirus alignment branch: align every host-unmapped "
            "read to the panel's anellovirus genomes with STARsolo, independent of "
            "kallisto, and add alignment_* evidence columns plus detection_source to "
            "viral_summary.tsv. Runs only with --host-filter starsolo and an "
            "anello_star/ index next to the kb index (built by "
            "scripts/build_bundled_panel_ref.py); otherwise alignment_status records "
            "why it was skipped. The columns are labels, never filters. "
            f"Default: {DEFAULTS['anello_align']}."
        ),
    )
    parser.add_argument(
        "--star-confirm",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["star_confirm"],
        help=(
            "STARsolo confirmation arm: align the host-filtered reads to the "
            "host+virus index given by --star-hostvirus-index (built by `viralscan build "
            "star-index`) and add star_* per-virus support columns to viral_summary.tsv, "
            "plus results/star_support_by_virus.tsv. Labels only: no call, tier or "
            "threshold changes. Requires --host-filter starsolo and STAR/samtools on PATH. "
            f"Default: {DEFAULTS['star_confirm']}."
        ),
    )
    parser.add_argument(
        "--star-hostvirus-index",
        default=None,
        metavar="PATH",
        help=(
            "Directory of a finished `viralscan build star-index` index (must hold "
            "star_hostvirus_index.json). Required by --star-confirm."
        ),
    )
    parser.add_argument(
        "--discover",
        action="store_true",
        default=False,
        help=(
            "After the run completes, run `viralscan discover run` on every sample (Kraken2 on the "
            "host-unmapped reads, defaults --confidence 0.05 --minimum-hit-groups 4 --polya-trim), "
            "writing <output>/<sample>/posthoc/discovery/. Requires --host-filter "
            "and --kraken2-db; kraken2 and k2 on PATH. Never changes the primary results."
        ),
    )
    parser.add_argument(
        "--kraken2-db",
        default=None,
        metavar="DIR",
        help="Kraken2 database directory for --discover (hash.k2d, opts.k2d, taxo.k2d).",
    )
    parser.add_argument(
        "--auto-evidence",
        action=argparse.BooleanOptionalAction,
        # None (not False) when unset, so default runs keep their --resume fingerprint.
        default=None,
        help=(
            "After detection, run `viralscan evidence` with host confirmation (minimap2 "
            "against host + viral) for every detected Anelloviridae genus, writing "
            "results/evidence/<genus>/. Needs --host-fasta, a viral-only FASTA "
            "(--viral-fasta, or viral.fa next to the index, as written by "
            "scripts/build_bundled_panel_ref.py), minimap2 and samtools, and multimapping. "
            "Re-reads the FASTQs once per genus. Opt-in, and stays so until ANELLO-PRIOR.3 "
            "closes. Default: off."
        ),
    )
    parser.add_argument(
        "--host-fasta",
        default=None,
        metavar="FASTA",
        help="Full host-genome FASTA for --auto-evidence's competitive alignment.",
    )
    parser.add_argument(
        "--viral-fasta",
        default=None,
        metavar="FASTA",
        help="Viral-only FASTA for --auto-evidence. Default: viral.fa next to the kb index.",
    )
    parser.add_argument(
        "--program-min-breadth",
        dest="programme_min_breadth",
        type=int,
        default=DEFAULTS["programme_min_breadth"],
        metavar="N",
        help=(
            "Distinct non-overlapping overlap groups required before a program is "
            "called. Counted in overlap groups rather than genes because EBV's latent "
            "and lytic ORFs share exonic sequence: on the EBV LCL run a naive per-gene "
            "comparison gives a latent:lytic ratio of 1.15 in a cell line defined by "
            "latency. Must be >= 1. "
            f"Default: {DEFAULTS['programme_min_breadth']}."
        ),
    )
    parser.add_argument(
        "--program-latent-min-breadth",
        dest="programme_latent_min_breadth",
        type=int,
        default=DEFAULTS["programme_latent_min_breadth"],
        metavar="N",
        help=(
            "Distinct latent overlap groups required before 'latent' is called. "
            f"Must be >= 1. Default: {DEFAULTS['programme_latent_min_breadth']}."
        ),
    )
    parser.add_argument(
        "--program-min-molecules",
        dest="programme_min_umi",
        type=float,
        default=DEFAULTS["programme_min_umi"],
        metavar="X",
        help=(
            "A marker counts as evidence only at >= X molecules; 0 means any nonzero "
            f"value. Must be >= 0. Default: {DEFAULTS['programme_min_umi']}."
        ),
    )
    parser.add_argument(
        "--program-productive-min-molecules",
        dest="programme_productive_min_molecules",
        type=int,
        default=DEFAULTS["programme_productive_min_molecules"],
        metavar="N",
        help=(
            "A productive marker counts toward productive breadth only at >= N molecules "
            "in the cell; latent markers are unaffected. 1 means any nonzero value. "
            f"Must be >= 1. Default: {DEFAULTS['programme_productive_min_molecules']}."
        ),
    )
    parser.add_argument(
        "--program-mixed-veto",
        dest="programme_mixed_veto",
        choices=["catalogue", "any", "betabinomial"],
        # None (not the default string) when unset, so default runs keep their --resume fingerprint.
        default=None,
        help=(
            "How a latent molecule turns a productive cell into mixed: catalogue (each "
            "virus's shipped rule in gene_program_vetoes.tsv: betabinomial for HHV-8/KSHV, "
            "any otherwise), any (one latent-veto "
            "molecule), or betabinomial (only when the latent load is improbably high for a "
            "lytic cell at its depth; needs a fitted veto in gene_program_vetoes.tsv). "
            f"Default: {DEFAULTS['programme_mixed_veto']}."
        ),
    )
    parser.add_argument(
        "--program-mixed-veto-alpha",
        dest="programme_mixed_veto_alpha",
        type=float,
        default=None,
        metavar="A",
        help=(
            "Per-cell significance level of the beta-binomial mixed veto, in (0, 1). "
            f"Default: {DEFAULTS['programme_mixed_veto_alpha']}."
        ),
    )
    parser.add_argument(
        "--min-counts",
        type=int,
        default=DEFAULTS["min_counts"],
        help=(
            f"Minimum total molecule count per cell (for UMAP QC). Default: {DEFAULTS['min_counts']}."
        ),
    )
    parser.add_argument(
        "--min-genes",
        type=int,
        default=DEFAULTS["min_genes"],
        help=(
            "Minimum detected genes per cell (for UMAP QC filter). "
            f"Default: {DEFAULTS['min_genes']}."
        ),
    )
    parser.add_argument(
        "--hvg-min-mean",
        type=float,
        default=DEFAULTS["hvg_min_mean"],
        help=(
            f"Scanpy highly-variable-gene min_mean parameter. Default: {DEFAULTS['hvg_min_mean']}."
        ),
    )
    parser.add_argument(
        "--hvg-max-mean",
        type=float,
        default=DEFAULTS["hvg_max_mean"],
        help=(
            f"Scanpy highly-variable-gene max_mean parameter. Default: {DEFAULTS['hvg_max_mean']}."
        ),
    )
    parser.add_argument(
        "--hvg-min-disp",
        type=float,
        default=DEFAULTS["hvg_min_disp"],
        help=(
            f"Scanpy highly-variable-gene min_disp parameter. Default: {DEFAULTS['hvg_min_disp']}."
        ),
    )
    parser.add_argument(
        "--umap-n-neighbors",
        type=int,
        default=DEFAULTS["umap_n_neighbors"],
        help=(
            "Number of neighbors for Scanpy graph construction before UMAP. "
            f"Default: {DEFAULTS['umap_n_neighbors']}."
        ),
    )
    parser.add_argument(
        "--cell-calling",
        choices=CELL_CALLING_METHODS,
        default=DEFAULTS["cell_calling"],
        help=(
            "How to identify real (non-empty-droplet) cells so viral rates are reported "
            "over called cells (primary) as well as all barcodes (secondary). "
            "'auto' uses --called-cells-file when supplied, otherwise EmptyDrops; "
            "'external' requires that called-cell list; "
            "'emptydrops' runs DropletUtils::emptyDrops (needs R) on the host transcriptome only, "
            "never on viral reads; "
            "'knee' is a sensitivity-only barcode-rank approximation, not for reported "
            "numbers (it calls empty droplets as cells on real libraries); 'none' = all barcodes. "
            "'none' and 'knee' are refused with --host-index. "
            f"Default: {DEFAULTS['cell_calling']}."
        ),
    )
    parser.add_argument(
        "--called-cells-file",
        default=None,
        help=(
            "Path to an external called-cell barcode list (one per line, optional -1 suffix) "
            "used when --cell-calling external. Typically a CellRanger/STARsolo "
            "filtered barcodes.tsv(.gz)."
        ),
    )
    parser.add_argument(
        "--emptydrops-seed",
        type=int,
        default=DEFAULTS["emptydrops_seed"],
        help=(
            "Random seed for DropletUtils::emptyDrops. It is a Monte-Carlo test, so "
            "this decides which borderline barcodes are called. Set it from the "
            "preregistered seed when running under a frozen protocol. "
            f"Default: {DEFAULTS['emptydrops_seed']}."
        ),
    )
    parser.add_argument(
        "--emptydrops-niters",
        type=int,
        default=DEFAULTS["emptydrops_niters"],
        help=(
            "Monte-Carlo iterations for DropletUtils::emptyDrops. "
            f"Default: {DEFAULTS['emptydrops_niters']}."
        ),
    )
    parser.add_argument(
        "--emptydrops-fdr",
        type=float,
        default=DEFAULTS["emptydrops_fdr"],
        help=(
            "FDR cut-off for DropletUtils::emptyDrops: a barcode is a called cell when its "
            "adjusted p-value is at or below it. Must be in (0, 1). Only used with "
            f"emptyDrops cell calling. Default: {DEFAULTS['emptydrops_fdr']}."
        ),
    )
    parser.add_argument(
        "--emptydrops-lower",
        type=int,
        default=DEFAULTS["emptydrops_lower"],
        help=(
            "Total-UMI ceiling below which a barcode is taken as ambient RNA by "
            "DropletUtils::emptyDrops (its `lower` argument). Only used with emptyDrops "
            f"cell calling. Default: {DEFAULTS['emptydrops_lower']}."
        ),
    )
    parser.add_argument(
        "--knee-min-umi",
        type=float,
        default=DEFAULTS["knee_min_umi"],
        help=(
            "Lowest total UMI count a barcode needs to enter the barcode-rank knee estimate. "
            "Must be > 0. Only used with --cell-calling knee, which is sensitivity-only. "
            f"Default: {DEFAULTS['knee_min_umi']}."
        ),
    )
    parser.add_argument(
        "--cell-caller-rscript",
        default=DEFAULTS["cell_caller_rscript"],
        help=(
            "Rscript executable that runs emptyDrops (needs R and DropletUtils). Only used "
            f"with emptyDrops cell calling. Default: {DEFAULTS['cell_caller_rscript']}."
        ),
    )
    parser.add_argument(
        "--multimap-method",
        type=_multimap_method,
        metavar=_MULTIMAP_METHOD_METAVAR,
        default=DEFAULTS["multimap_method"],
        help=(
            "How to allocate multi-gene EC counts. "
            "'conservative-em' excludes host-virus ambiguous EC mass from viral genes and "
            "shares virus-virus and host-host ambiguous mass by a per-cell EM that follows each "
            "gene's unique support (recommended for combined host+virus references); "
            "'conservative' excludes host-virus ambiguous EC mass from viral genes and splits "
            "the rest equally (the default before 2026-12-01); "
            "'em' iterates the allocation using cell-local evidence; "
            "'equal' splits reads equally (fast, unbiased first pass). "
            "Use 'viralscan rerun multimap' to switch methods after the run without "
            "redoing the pseudoalignment. Default: conservative-em."
        ),
    )
    parser.add_argument(
        "--multimap-pseudocount",
        type=float,
        default=DEFAULTS["multimap_pseudocount"],
        help=(
            "Positive pseudocount for weighted multimap allocation. "
            "em-cell spreads it as one prior of this total mass over the cell; "
            "the other weighted methods add it to each gene; em-cell-af ignores it. "
            f"Default: {DEFAULTS['multimap_pseudocount']}."
        ),
    )
    parser.add_argument(
        "--multimap-em-max-iter",
        type=int,
        default=DEFAULTS["multimap_em_max_iter"],
        help=(
            "Maximum EM iterations for the EM methods (conservative-em, em). "
            f"Default: {DEFAULTS['multimap_em_max_iter']}."
        ),
    )
    parser.add_argument(
        "--multimap-em-tol",
        type=float,
        default=DEFAULTS["multimap_em_tol"],
        help=(
            "EM convergence tolerance for the EM methods (conservative-em, em). "
            f"Default: {DEFAULTS['multimap_em_tol']}."
        ),
    )
    parser.add_argument(
        "--multimap-af-small-thresh",
        type=_nonneg_int,
        default=None,
        metavar="N",
        help=(
            "(conservative-em) Cells with fewer than N molecules are not fitted: their "
            "ambiguous molecules are split equally, as alevin-fry resolves cells below its "
            "--small-thresh (default 100) without EM. Default: off (every cell is fitted)."
        ),
    )
    parser.add_argument(
        "--multimap-af-resolution",
        choices=AF_RESOLUTIONS,
        default=None,
        metavar="{cb-umi,parsimony}",
        help=(
            "How --multimap-method conservative-em resolves molecules. 'cb-umi' (the default when "
            "unset) intersects the equivalence classes of one corrected CB-UMI. 'parsimony' ports "
            "alevin-fry's per-cell UMI graph: Hamming-1 UMIs with overlapping classes are merged "
            "and each component is covered by the fewest genes (see "
            "(see docs/results.md). Explore option; conservative-em only."
        ),
    )
    parser.add_argument(
        "--multimap-molecule-assignments",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["multimap_molecule_assignments"],
        help=(
            "Write results/molecule_assignments.tsv.gz: one row per corrected CB-UMI molecule "
            "with its EC ids, status (unique/ambiguous/unresolved), compatible genes and the "
            "selected --multimap-method's per-gene weights. Optional, off by default, and it "
            "changes no count. Needs one extra pass over the BUS text; the file is large on "
            "deep samples. "
            f"Default: {DEFAULTS['multimap_molecule_assignments']}."
        ),
    )
    parser.add_argument(
        "--cell-type-labels",
        dest="cell_types",
        default=None,
        help="Path to a CSV (barcode,cell_type) providing cell-type labels for per-type viral "
        "enrichment in the HTML report. Optional.",
    )
    parser.add_argument(
        "--host-filter",
        choices=["starsolo"],
        default=None,
        metavar="ALIGNER",
        help=(
            "Optional advanced host-subtraction pre-step before viral quantification. "
            "Removes reads that align to the host genome, reducing false positives. "
            "V3 supports 'starsolo' (full-genome STAR alignment) because it preserves exact "
            "fragment identity. Requires --host-index. "
            "Usually not needed when using a combined host+virus reference."
        ),
    )
    parser.add_argument(
        "--read-filter",
        choices=["off", "artefact", "tso-trim"],
        default=None,
        help=(
            "Read-artefact filter before kb count (after --host-filter, if any). 'off' "
            "(the default) counts every read. 'artefact' drops pairs whose R1 carries the "
            "10x TSO in the barcode/UMI span, whose R2 is reagent (TSO|poly-T, TruSeq "
            "chimera), or whose R2 has no complex body before its first >=15 nt "
            "homopolymer in either orientation. It also drops genuine low-complexity "
            "viral reads. 'tso-trim' keeps every pair but cuts the 10x TSO (30 nt) from "
            "the start of R2, because TSO-led host reads that STAR's host filter misses "
            "pseudoalign to viral CAG tracts. Writes "
            "read_filtered/read_filter_audit.tsv and fragment_lineage.tsv.gz."
        ),
    )
    parser.add_argument(
        "--host-filter-star-params",
        choices=["pinned", "star-default"],
        default=None,
        help=(
            "STAR filter parameter set for --host-filter starsolo. 'pinned' (the default) "
            "removes only near-identical, near-full-length host alignments (at most 4 "
            "mismatches, 90%% of the read aligned, up to 20 loci). 'star-default' uses "
            "STAR's own defaults (10 mismatches, 66%% aligned, up to 10 loci). Both are "
            "passed explicitly and recorded in host_filter_audit.tsv."
        ),
    )
    parser.add_argument(
        "--host-index",
        default=None,
        metavar="PATH",
        help=(
            "Path to the STAR host-genome directory required by --host-filter, built with "
            "STAR --runMode genomeGenerate."
        ),
    )

    # ── Host-response module (optional) ──────────────────────────────────────
    parser.add_argument(
        "--host-h5ad",
        default=None,
        metavar="PATH",
        help=(
            "Path to a host gene-expression h5ad file (cells × host genes, log-normalised or raw). "
            "When provided, ViralScan trains per-virus logistic regression models predicting virus "
            "presence from host gene expression (Luebbert et al. 2025 approach) and writes results "
            "to <output>/results/hostresponse/. Only the run's called cells (results/called_cells.tsv) are used."
        ),
    )
    _add_hostresponse_evaluation_args(parser, "hostresponse-")
    parser.add_argument(
        "--hostresponse-n-seeds",
        type=int,
        default=None,
        metavar="N",
        help="Number of random seeds for the multi-seed L2 logistic regression, 1-6 (default: 6).",
    )
    parser.add_argument(
        "--hostresponse-n-stab-iter",
        type=int,
        default=None,
        metavar="N",
        help="Iterations for randomized Lasso selection frequency (uncalibrated; default: 100).",
    )
    parser.add_argument(
        "--hostresponse-min-molecules",
        dest="hostresponse_min_umi",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Per-cell positive label for host-response: a cell is virus-positive when its viral "
            "molecule estimate is >= N. Separate from --detection-threshold, which is the "
            f"sample-level gate (default: {DEFAULTS['hostresponse_min_umi']})."
        ),
    )
    parser.add_argument(
        "--hostresponse-use-hvg",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Use highly variable genes as features (default: on). --no-hostresponse-use-hvg uses all genes.",
    )
    parser.add_argument(
        "--hostresponse-stab-min-prob",
        type=float,
        default=None,
        metavar="PROB",
        help="Minimum uncalibrated selection frequency to flag a gene; a ranking threshold, not an error rate (default: 0.6).",
    )
    parser.add_argument(
        "--hostresponse-top-n-genes",
        type=int,
        default=None,
        metavar="N",
        help="Top N above-threshold genes to pass to pathway enrichment (default: 50).",
    )
    parser.add_argument(
        "--hostresponse-label",
        choices=("raw", "cpm", "fraction"),
        default=None,
        help=(
            "Virus-support labeling strategy for hostresponse (default: raw = selected-method "
            "molecule estimate >= detection_threshold). 'cpm'/'fraction' normalize by measured "
            "host molecule depth but do not remove all depth confounding."
        ),
    )
    parser.add_argument(
        "--hostresponse-depth-match",
        action=argparse.BooleanOptionalAction,
        default=DEFAULTS["hostresponse_depth_match"],
        help=(
            "Restrict hostresponse to a coarsened-exact depth-matched cohort to remove measured "
            "sequencing-depth confounding (default: on; --no-hostresponse-depth-match to disable)."
        ),
    )
    parser.add_argument(
        "--hostresponse-mito-control",
        dest="hostresponse_control_mito",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Include %%mito as a covariate in hostresponse depth-adjusted E-values (default: on). "
            "Disable with --no-hostresponse-mito-control if the host h5ad has no mitochondrial genes."
        ),
    )
    parser.add_argument(
        "--hostresponse-differential",
        action="store_true",
        default=False,
        help=(
            "Run a genome-wide depth-and-mito-adjusted differential expression test alongside "
            "the selection-frequency model (written to <output>/results/hostresponse/<virus>_differential.csv)."
        ),
    )
    parser.add_argument(
        "--enrichment",
        action="store_true",
        default=False,
        help="Run pathway enrichment on above-threshold host genes via gget.enrichr (requires gget; install with pip install 'ViralScan[enrichment]').",
    )
    parser.add_argument(
        "--enrichment-db",
        default=None,
        metavar="DB",
        help="Enrichment database for gget.enrichr. Default when unset: GO_Biological_Process_2023.",
    )

    output_mode = parser.add_mutually_exclusive_group()
    output_mode.add_argument(
        "--resume",
        action="store_true",
        default=False,
        help="Resume only when run_manifest.json exactly matches this invocation and the run was made by the same ViralScan version.",
    )
    output_mode.add_argument(
        "--force",
        dest="overwrite",
        action="store_true",
        default=False,
        help="Explicitly replace a non-empty output directory after confirmation.",
    )
    parser.add_argument(
        "--yes",
        "-y",
        action="store_true",
        default=False,
        help="Answer the --force confirmation; does not imply force or resume.",
    )

    _add_verbosity_args(parser)
    # Fixed since FLAGS-01 removed --se-threshold and --multimap-primary-call. They stay on the
    # namespace so the run manifest still hashes them: a run that uses only kept flags keeps its
    # run_fingerprint (tests/test_flags_removed.py).
    parser.set_defaults(
        _subcommand="run",
        se_threshold=DEFAULTS["se_threshold"],
        multimap_primary_call=DEFAULTS["multimap_primary_call"],
    )
    if essential_help:
        hidden = [
            a
            for a in parser._actions
            if a.option_strings
            and a.dest not in RUN_ESSENTIAL_DESTS
            and not isinstance(a, argparse._HelpAction)
        ]
        for action in hidden:
            action.help = argparse.SUPPRESS
        parser.description = (
            "Quantify viral load from paired-end FASTQ samples with kb count.\n\n"
            f"This lists the {len(RUN_ESSENTIAL_DESTS)} essential options. "
            f"`viralscan run --help-all` lists all {len(hidden) + len(RUN_ESSENTIAL_DESTS)}."
        )
        parser.formatter_class = argparse.RawDescriptionHelpFormatter


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse ``argv`` (default ``sys.argv[1:]``), naming the replacement of a removed option.

    A bare ``viralscan --r1 ...`` (options, no subcommand) still runs ``run``, with a warning.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser(essential_help=True)
    if argv and argv[0].startswith("-") and argv[0] not in ("-h", "--help", "--version"):
        print(
            "viralscan: warning: "
            + deprecation_message("quantification without a subcommand", "`viralscan run ...`"),
            file=sys.stderr,
        )
        argv.insert(0, "run")
    sub = argv[0] if argv else None
    typed, first = sub, 1  # `typed` names the verb in messages; `sub` is its canonical name
    if sub in COMMAND_GROUPS and len(argv) > 1 and argv[1] in COMMAND_GROUPS[sub]:
        typed, sub, first = f"{sub} {argv[1]}", COMMAND_GROUPS[sub][argv[1]], 2
    removed = REMOVED_OPTIONS.get(sub or "", {})
    no_effect = REMOVED_NO_EFFECT.get(sub or "", {})
    removed_values = REMOVED_VALUES.get(sub or "", {})
    renamed = DEPRECATED_OPTIONS.get(sub or "", {})
    for i, token in enumerate(argv[first:], start=first):
        option, eq, tail = token.partition("=")
        if option in removed:
            parser.exit(
                2, f"viralscan {typed}: error: {option} was removed; use {removed[option]}\n"
            )
        if option in no_effect:
            parser.exit(2, f"viralscan {typed}: error: {option} was removed: {no_effect[option]}\n")
        given = tail if eq else (argv[i + 1] if i + 1 < len(argv) else "")
        if (option, given) in removed_values:
            parser.exit(
                2,
                f"viralscan {typed}: error: {option} {given} was removed: "
                f"{removed_values[(option, given)]}\n",
            )
        if option in renamed:  # the old spelling is rewritten, so it is never listed in --help
            print(
                f"viralscan {typed}: warning: " + deprecation_message(option, renamed[option]),
                file=sys.stderr,
            )
            argv[i] = renamed[option] + eq + tail
            option = renamed[option]
        nxt = argv[i + 1] if i + 1 < len(argv) else ""
        if (
            sub == "run"
            and option in _BOOL_FLAGS
            and "=" not in token
            and nxt.lower() in _BOOL_WORDS
        ):
            parser.exit(
                2,
                f"viralscan run: error: {option} takes no value; use {option} or "
                f"--no-{option[2:]}\n",
            )
    # After the option loop, so a removed option of a removed command is named first.
    if argv and argv[0] in REMOVED_COMMANDS:
        old = argv[0]
        parser.exit(
            2, f"viralscan: error: '{old}' was removed; use 'viralscan {REMOVED_COMMANDS[old]}'\n"
        )
    return parser.parse_args(argv)
