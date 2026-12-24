"""STARsolo alignment of host-unmapped reads against one host + viral-panel index.

The host filter drops reads that STAR aligns to the host, so a coverage map built
from the kallisto/competitive BAMs never shows host competition for the reads that
survive. This module aligns the *host-unmapped* read pairs to a single STAR index
that holds the host genome (contigs ``HOST|<name>``) and the full viral panel
(``VIRUS|<accession>``) together, so the coordinate-sorted BAM carries CB/UB and the
prefixes ``plot_coverage_maps`` / ``is_viral_reference`` expect (PLAN STAR-HOSTVIRUS-01).

Python standard library only at import time; ``evidence`` is imported lazily.
Command line: ``python -m viralscan._internal.star_hostvirus {reference,index,align} ...``.
"""

import argparse
import csv
import datetime
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, TextIO, cast

from viralscan._internal.chemistry import cb_umi_geometry, onlist_path_or_none
from viralscan._internal.sam import tag_value, view_fields
from viralscan._internal.star_run import plain_whitelist, run_star, starsolo_barcode_args

#: ``--genomeSAindexNbases 14`` is STAR's value for a 3 Gb genome (the host filter
#: index uses it too). ``--genomeChrBinNbits 15``: with ~2,500 contigs STAR's
#: default of 18 pads each ~5 kb viral contig to 262 kb (~0.6 Gb wasted); 2^15 bins
#: cost 77 Mb. The suffix array is not sparse (host filter used ``SAsparseD 3``)
#: so seed search on divergent viral reads is as sensitive as STAR allows.
GENOME_GENERATE_ARGS: tuple[str, ...] = (
    "--genomeChrBinNbits",
    "15",
    "--sjdbOverhang",
    "100",
)

#: ``--limitGenomeGenerateRAM``. Observed for GRCh38 + 2,343 viral genomes: about 77 GB RAM, ~50 min.
DEFAULT_RAM_BYTES = 85_000_000_000

#: Alignment settings. Host-unmapped reads are the input, so the aim is to keep every
#: placement a read has: ``--outFilterMultimapNmax 100`` (host filter used 20) with
#: ``--outSAMmultNmax 100`` writes all of them (HI/NH tell them apart) and
#: ``--winAnchorMultimapNmax 200`` lets seeds find that many loci; reads over 100 loci
#: are "mapped to too many loci" and absent from the BAM. Mismatch/score filters are the
#: relaxed anello_align values (8 % of read length, 80 % matched) so a divergent strain
#: still aligns, and, being applied against the host too, lets host compete.
#: No ``--alignIntronMax``: it must stay open or spliced host reads would be lost to the
#: viral contigs only because host introns were forbidden.
ALIGN_ARGS: tuple[str, ...] = (
    "--outFilterMultimapNmax",
    "100",
    "--outSAMmultNmax",
    "100",
    "--winAnchorMultimapNmax",
    "200",
    "--outFilterMismatchNmax",
    "999",
    "--outFilterMismatchNoverLmax",
    "0.08",
    "--outFilterMatchNminOverLread",
    "0.80",
    "--outFilterScoreMinOverLread",
    "0.80",
    "--outSAMattributes",
    "NH",
    "HI",
    "AS",
    "nM",
    "CR",
    "CY",
    "UR",
    "UY",
    "CB",
    "UB",
    "--outSAMtype",
    "BAM",
    "SortedByCoordinate",
    "--soloFeatures",
    "GeneFull",
)


#: viralscan strand -> ``--soloStrand``. STAR's own help: ``Forward`` = "read strand same as the
#: original RNA molecule", ``Reverse`` = "opposite to the original RNA molecule". The cDNA read
#: (R2, STAR mate 1) is what is aligned, so viralscan ``forward`` (R2 sense, 10x 3', kb
#: ``--strand forward``) is ``Forward`` and ``reverse`` (R2 antisense, 10x 5' kits; forward there
#: pseudoaligns only 6.5-8.9 % of reads, F-020) is ``Reverse``.
SOLO_STRAND: dict[str, str] = {
    "forward": "Forward",
    "reverse": "Reverse",
    "unstranded": "Unstranded",
}


def _prefixed_gtf(source: str | Path, prefix: str, target: TextIO) -> None:
    with open(source, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                target.write(line)
            else:
                target.write(f"{prefix}|{line}")


def _gene_key(gene_id: str) -> str:
    """kb removes whitespace inside a gene_id (``RVA_s4_g p1`` is ``RVA_s4_gp1`` in t2g)."""
    return "".join(gene_id.split())


def prepare_viral_gtf(
    source: str | Path,
    target: TextIO,
    prefix: str | None = "VIRUS",
    stats: dict[str, Any] | None = None,
) -> set[tuple[str, str]]:
    """Write *source* to *target* with an ``exon`` for every gene that has none (STAR-CDS-EXON-01).

    STAR (``--sjdbGTFfeatureExon exon``) builds genes from ``exon`` lines only, and most viral
    GTFs are CDS-only (the cat42d panel: 2,458 of 6,115 genes). ``kb ref`` (ngs_tools) makes
    one transcript per such gene spanning its ``gene`` row, ID = ``gene_id``; the exon added
    here is that same span, so STAR and kb count the same genes. A second ``gene`` row of one
    gene (terminal repeats) gets its own exon with transcript ``<gene_id>-c2`` and so on. A
    gene with neither exon nor ``gene`` row is dropped by kb too and stays absent, counted in
    ``viral_genes_skipped_no_gene_row``. Other lines are copied unchanged, then prefixed with
    ``<prefix>|`` on the seqid (``prefix=None`` writes the seqids as they are).

    Returns the ``(seqid, gene_id)`` set STAR will see. *stats* gets ``viral_genes``,
    ``viral_genes_cds_only``, ``viral_exons_synthesized`` and
    ``viral_genes_skipped_no_gene_row``.
    """
    from viralscan._internal.gtf_reader import parse_attributes

    has_exon: set[tuple[str, str]] = set()
    gene_rows: dict[tuple[str, str], list[list[str]]] = {}
    seen: set[tuple[str, str]] = set()
    with open(source, encoding="utf-8") as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(cols) != 9:
                continue
            gid = parse_attributes(cols[8]).get("gene_id")
            if not gid:
                continue
            key = (cols[0], gid)
            seen.add(key)
            if cols[2] == "exon":
                has_exon.add(key)
            elif cols[2] == "gene":
                gene_rows.setdefault(key, []).append(cols)
    missing = seen - has_exon
    synth = {k: v for k, v in gene_rows.items() if k in missing}
    with open(source, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip() or prefix is None:
                target.write(line)
            else:
                target.write(f"{prefix}|{line}")
    n_exons = 0
    for key in sorted(synth):
        for copy, cols in enumerate(synth[key], start=1):
            tid = key[1] if copy == 1 else f"{key[1]}-c{copy}"
            attrs = f'gene_id "{key[1]}"; transcript_id "{tid}"; viralscan_norm "star_exon";'
            seqid = cols[0] if prefix is None else f"{prefix}|{cols[0]}"
            row = [seqid, cols[1], "exon", cols[3], cols[4], ".", cols[6], ".", attrs]
            target.write("\t".join(row) + "\n")
            n_exons += 1
    if stats is not None:
        stats.update(
            viral_genes=len(has_exon | set(synth)),
            viral_genes_cds_only=len(synth),
            viral_exons_synthesized=n_exons,
            viral_genes_skipped_no_gene_row=len(missing - set(synth)),
        )
    return has_exon | set(synth)


def compare_gene_sets_to_t2g(star_genes: set[tuple[str, str]], t2g: str | Path) -> dict[str, Any]:
    """Compare the STAR viral ``(seqid, gene_id)`` set with a kb ``t2g`` over the same seqids.

    Whitespace in gene IDs is ignored on both sides (kb strips it). Returns the counts and the
    first differences; ``only_star`` and ``only_kb`` are empty when the sets agree.
    """
    seqids = {s for s, _ in star_genes}
    kb: set[tuple[str, str]] = set()
    with open(t2g, encoding="utf-8") as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 5 and cols[4] in seqids:
                kb.add((cols[4], _gene_key(cols[1])))
    star = {(s, _gene_key(g)) for s, g in star_genes}
    only_star, only_kb = sorted(star - kb), sorted(kb - star)
    return {
        "viral_genes_star": len(star),
        "viral_genes_kb": len(kb),
        "only_star": [f"{s}:{g}" for s, g in only_star[:20]],
        "only_kb": [f"{s}:{g}" for s, g in only_kb[:20]],
        "n_only_star": len(only_star),
        "n_only_kb": len(only_kb),
    }


def write_reference(
    host_fasta: str | Path,
    viral_fasta: str | Path,
    host_gtf: str | Path,
    viral_gtf: str | Path,
    out_dir: str | Path,
    kb_t2g: str | Path | None = None,
    stats: dict[str, Any] | None = None,
) -> tuple[Path, Path]:
    """Write ``hostvirus.fa`` and ``hostvirus.gtf`` with ``HOST|`` / ``VIRUS|`` seqids.

    The viral GTF gets an ``exon`` for every gene without one (:func:`prepare_viral_gtf`); the
    host GTF is copied as given. With *kb_t2g*, the viral gene set is compared with kb's and a
    difference raises ``ValueError``. *stats* receives the preparation counts (and the
    comparison under ``kb_t2g``).
    """
    from viralscan._internal.evidence import write_competitive_fasta

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fasta = out / "hostvirus.fa"
    gtf = out / "hostvirus.gtf"
    write_competitive_fasta(str(host_fasta), str(viral_fasta), str(fasta))
    stats = {} if stats is None else stats
    with open(gtf, "w", encoding="utf-8") as target:
        _prefixed_gtf(host_gtf, "HOST", target)
        genes = prepare_viral_gtf(viral_gtf, target, "VIRUS", stats)
    if kb_t2g is not None:
        cmp = compare_gene_sets_to_t2g(genes, kb_t2g)
        stats["kb_t2g"] = cmp
        if cmp["n_only_star"] or cmp["n_only_kb"]:
            raise ValueError(
                f"STAR viral genes differ from {kb_t2g}: {cmp['n_only_star']} only in the GTF "
                f"(first {cmp['only_star'][:5]}), {cmp['n_only_kb']} only in kb "
                f"(first {cmp['only_kb'][:5]}). The index would count other genes than kb."
            )
    return fasta, gtf


def genome_generate_cmd(
    star: str,
    index_dir: str | Path,
    fasta: str | Path,
    gtf: str | Path,
    threads: int,
    ram_bytes: int,
    sa_index_nbases: int = 14,
) -> list[str]:
    """STAR genomeGenerate command (pure)."""
    return [
        star, "--runMode", "genomeGenerate", "--runThreadN", str(threads),
        "--genomeDir", str(index_dir), "--genomeFastaFiles", str(fasta),
        "--sjdbGTFfile", str(gtf), "--limitGenomeGenerateRAM", str(ram_bytes),
        "--genomeSAindexNbases", str(sa_index_nbases),
        *GENOME_GENERATE_ARGS,
    ]  # fmt: skip


def build_star_hostvirus_index(
    fasta: str | Path,
    gtf: str | Path,
    index_dir: str | Path,
    threads: int = 8,
    ram_bytes: int = DEFAULT_RAM_BYTES,
    star: str = "STAR",
    sa_index_nbases: int = 14,
) -> Path:
    """Run STAR genomeGenerate for the combined reference; returns *index_dir*."""
    index = Path(index_dir)
    index.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        genome_generate_cmd(star, index, fasta, gtf, threads, ram_bytes, sa_index_nbases),
        check=True,
    )
    return index


# ── index orchestration + manifest (STAR-03) ────────────────────────────────────────
INDEX_MANIFEST = "star_hostvirus_index.json"
#: /2 (STAR-CDS-EXON-01): the viral GTF got an exon for every CDS-only gene. A /1 index has
#: only the exon-annotated viral genes, so it is refused and must be rebuilt.
INDEX_MANIFEST_SCHEMA = "viralscan.star_hostvirus_index/2"
_INPUT_KEYS = ("host_fasta", "host_gtf", "viral_fasta", "viral_gtf")
_MANIFEST_KEYS = (
    "schema", "viralscan_version", "created_utc", "star_version", "genome_generate_args",
    "inputs", "contigs", "threads", "ram_bytes", "viral_gtf_prep",
)  # fmt: skip
#: Files a finished ``genomeGenerate`` always leaves in the index directory.
_INDEX_FILES = ("Genome", "SA", "SAindex", "chrName.txt")


def star_version(star: str = "STAR") -> str:
    """``STAR --version`` (e.g. ``2.7.11b``)."""
    out = subprocess.run([star, "--version"], capture_output=True, text=True, check=True)
    return out.stdout.strip()


def count_contigs(fasta: str | Path) -> dict[str, int]:
    """FASTA headers per prefix: ``{"host": n(HOST|), "virus": n(VIRUS|)}``."""
    counts = {"host": 0, "virus": 0}
    with open(fasta, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">HOST|"):
                counts["host"] += 1
            elif line.startswith(">VIRUS|"):
                counts["virus"] += 1
    return counts


def write_index_manifest(
    index_dir: str | Path,
    inputs: dict[str, str | Path],
    contigs: dict[str, int],
    cmd: Sequence[str],
    version: str,
    threads: int,
    ram_bytes: int,
    now: datetime.datetime | None = None,
    viral_gtf_prep: dict[str, Any] | None = None,
) -> Path:
    """Write ``star_hostvirus_index.json`` into *index_dir*; returns its path.

    *inputs* maps ``host_fasta``/``host_gtf``/``viral_fasta``/``viral_gtf`` to paths; each is
    recorded with its streamed sha256. *cmd* is the exact ``genomeGenerate`` command.
    *viral_gtf_prep* is the :func:`prepare_viral_gtf` count dict (``viral_exons_synthesized``,
    ``viral_genes_cds_only`` ...) plus the optional kb t2g comparison.
    """
    from viralscan import __version__
    from viralscan._internal.run_safety import sha256_file

    if set(inputs) != set(_INPUT_KEYS):
        raise ValueError(f"inputs must have exactly the keys {_INPUT_KEYS}, got {sorted(inputs)}")
    stamp = now or datetime.datetime.now(datetime.timezone.utc)
    manifest = {
        "schema": INDEX_MANIFEST_SCHEMA,
        "viralscan_version": __version__,
        "created_utc": stamp.isoformat(timespec="seconds"),
        "star_version": version,
        "genome_generate_args": list(cmd),
        "inputs": {
            k: {"path": str(Path(inputs[k]).resolve()), "sha256": sha256_file(inputs[k])}
            for k in _INPUT_KEYS
        },
        "contigs": contigs,
        "threads": threads,
        "ram_bytes": ram_bytes,
        "viral_gtf_prep": viral_gtf_prep or {},
    }
    path = Path(index_dir) / INDEX_MANIFEST
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)
    return path


def resolve_index_dir(index_dir: str | Path) -> Path:
    """Resolve a STAR host+virus index directory, accepting either ``DIR`` or ``DIR/index``.

    ``viralscan build star-index -o DIR`` writes ``star_hostvirus_index.json`` into
    ``DIR/index/``; callers may pass either ``DIR`` or ``DIR/index``.
    """
    path = Path(index_dir)
    if (path / INDEX_MANIFEST).is_file():
        return path
    nested = path / "index"
    if (nested / INDEX_MANIFEST).is_file():
        return nested
    return path


def read_index_manifest(index_dir: str | Path) -> dict[str, Any]:
    """The manifest dict of *index_dir*; ``FileNotFoundError`` if the build never finished."""
    resolved = resolve_index_dir(index_dir)
    return cast(
        dict[str, Any],
        json.loads((resolved / INDEX_MANIFEST).read_text(encoding="utf-8")),
    )


def validate_index_manifest(index_dir: str | Path, verify_inputs: bool = False) -> list[str]:
    """Problems with *index_dir* as a finished host+virus index (empty list = usable).

    Checks the manifest exists and has its fields, both contig classes are non-empty, and
    the STAR index files exist. ``verify_inputs`` also re-hashes the recorded input files
    (slow: the host FASTA is ~3 GB) and reports any that moved or changed.
    """
    index = resolve_index_dir(index_dir)
    try:
        m = read_index_manifest(index)
    except FileNotFoundError:
        return [f"{INDEX_MANIFEST} missing in {index} (build unfinished or not a viralscan index)"]
    except ValueError as exc:
        return [f"{INDEX_MANIFEST} is not valid JSON: {exc}"]
    problems = [f"manifest field {k!r} missing" for k in _MANIFEST_KEYS if k not in m]
    if m.get("schema") != INDEX_MANIFEST_SCHEMA:
        problems.append(
            f"schema {m.get('schema')!r} != {INDEX_MANIFEST_SCHEMA!r}; indexes built before "
            "STAR-CDS-EXON-01 lack the CDS-only viral genes, rebuild with "
            "`viralscan build star-index --force`"
        )
    for k in ("host", "virus"):
        if not m.get("contigs", {}).get(k):
            problems.append(f"manifest records no {k.upper()}| contigs")
    problems += [f"index file {f} missing" for f in _INDEX_FILES if not (index / f).exists()]
    if verify_inputs:
        from viralscan._internal.run_safety import sha256_file

        for k, rec in (m.get("inputs") or {}).items():
            try:
                if sha256_file(rec["path"]) != rec["sha256"]:
                    problems.append(f"input {k} changed since the index was built")
            except OSError:
                problems.append(f"input {k} not readable at {rec.get('path')}")
    return problems


def star_index(
    host_fasta: str | Path,
    host_gtf: str | Path,
    viral_fasta: str | Path,
    viral_gtf: str | Path,
    out_dir: str | Path,
    threads: int = 8,
    ram_bytes: int = DEFAULT_RAM_BYTES,
    force: bool = False,
    star: str = "STAR",
    now: datetime.datetime | None = None,
    sa_index_nbases: int = 14,
    kb_t2g: str | Path | None = None,
    prepare_only: bool = False,
) -> Path:
    """Build the host+virus index under ``out_dir/index`` (reference in ``out_dir/reference``).

    The viral GTF is prepared first (:func:`prepare_viral_gtf`: an exon for every CDS-only
    gene) and, with *kb_t2g*, its gene set must equal kb's. *prepare_only* stops after writing
    ``out_dir/reference`` and returns that directory; no index and no manifest are made.

    The manifest is written last, so a missing manifest means an unfinished build. An existing
    ``out_dir/index`` raises ``FileExistsError`` unless *force*, which removes it (and
    ``out_dir/reference``) only if it holds one of our manifests or the STAR files of an
    unfinished build (``Genome``, ``SA`` and ``genomeParameters.txt`` without a manifest).
    """
    out = Path(out_dir)
    index, ref = out / "index", out / "reference"
    if not prepare_only and index.exists() and any(index.iterdir()):
        if not force:
            raise FileExistsError(f"{index} is not empty; pass --force to rebuild it")
        unfinished = all((index / n).exists() for n in ("Genome", "SA", "genomeParameters.txt"))
        if not (index / INDEX_MANIFEST).exists() and not unfinished:
            raise FileExistsError(f"{index} has no {INDEX_MANIFEST}; refusing to delete it")
        shutil.rmtree(index)
        shutil.rmtree(ref, ignore_errors=True)
    prep: dict[str, Any] = {}
    fasta, gtf = write_reference(host_fasta, viral_fasta, host_gtf, viral_gtf, ref, kb_t2g, prep)
    if prepare_only:
        return ref
    build_star_hostvirus_index(fasta, gtf, index, threads, ram_bytes, star, sa_index_nbases)
    write_index_manifest(
        index,
        {
            "host_fasta": host_fasta, "host_gtf": host_gtf,
            "viral_fasta": viral_fasta, "viral_gtf": viral_gtf,
        },
        count_contigs(fasta),
        genome_generate_cmd(star, index, fasta, gtf, threads, ram_bytes, sa_index_nbases),
        star_version(star),
        threads,
        ram_bytes,
        now,
        prep,
    )  # fmt: skip
    return index


def align_cmd(
    star: str,
    index: str | Path,
    r1: str | Path,
    r2: str | Path,
    technology: str,
    prefix: str,
    threads: int,
    whitelist: str | Path | None = None,
    bam_sort_ram: int = 30_000_000_000,
    strand: str = "unstranded",
) -> list[str]:
    """STARsolo command (pure). cDNA (R2) first, barcode+UMI (R1) second.

    ``--soloBarcodeReadLength 0``: R1 can be longer than barcode+UMI (5' libraries ship
    150 bp). ``whitelist=None`` passes STAR's literal ``None`` (CB is the raw barcode, no
    correction); ``align_host_unmapped`` resolves the chemistry's on-list before calling
    this. ``strand`` is a viralscan strand, see ``SOLO_STRAND``.
    """
    if strand not in SOLO_STRAND:
        raise ValueError(f"strand must be one of {sorted(SOLO_STRAND)}, got {strand!r}")
    gz = str(r1).endswith(".gz") or str(r2).endswith(".gz")
    return [
        star, "--runThreadN", str(threads), "--genomeDir", str(index),
        "--readFilesIn", str(r2), str(r1),
        "--readFilesCommand", "zcat" if gz else "-",
        "--outFileNamePrefix", prefix,
        *starsolo_barcode_args(technology, whitelist),
        "--limitBAMsortRAM", str(bam_sort_ram),
        "--soloStrand", SOLO_STRAND[strand],
        *ALIGN_ARGS,
    ]  # fmt: skip


def resolve_whitelist(
    technology: str, whitelist: str | Path | None, work_dir: str | Path
) -> str | None:
    """The STAR whitelist: an explicit one wins, else kb's on-list (gunzipped), else None.

    None (STAR's literal ``None``) only for chemistries with no list (Drop-seq, explicit
    geometry strings), as ``chemistry.kb_whitelist_arg`` does (SW-21).
    """
    if whitelist:
        return plain_whitelist(str(whitelist), Path(work_dir))
    found = onlist_path_or_none(technology)
    return plain_whitelist(found, Path(work_dir)) if found else None


def align_host_unmapped(
    r1: str | Path,
    r2: str | Path,
    index: str | Path,
    out_dir: str | Path,
    technology: str,
    whitelist: str | Path | None = None,
    threads: int = 8,
    star: str = "STAR",
    samtools: str = "samtools",
    strand: str = "unstranded",
    prune: bool = False,
    bam_sort_ram: int = 30_000_000_000,
    virus_of: Mapping[str, str] | None = None,
) -> Path:
    """Align host-unmapped pairs; returns the indexed ``Aligned.sortedByCoord.out.bam``.

    With ``prune=True`` the per-virus summary is written to ``star_support_by_virus.tsv`` in
    *out_dir* first, then the full BAM and ``_STARtmp`` are replaced by a ``VIRUS|``-only BAM,
    whose path is returned (``prune_to_viral``).
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    prefix = str(out) + "/"  # STAR concatenates; the trailing slash is the directory form
    wl = resolve_whitelist(technology, whitelist, out)
    cmd = align_cmd(star, index, r1, r2, technology, prefix, threads, wl, bam_sort_ram, strand)
    run_star(cmd, out, cb_len=cb_umi_geometry(technology)[0])
    bam = out / "Aligned.sortedByCoord.out.bam"
    subprocess.run([samtools, "index", str(bam)], check=True)
    if prune:
        reads = _collect_viral_reads(bam, samtools)
        # STAR-FATE-01: per-read fates survive the prune (host partners are lost with the full BAM).
        write_read_fates(reads, out / READ_FATES_TSV)
        write_summary(
            summarise_by_virus(bam, samtools, virus_of, reads=reads),
            out / "star_support_by_virus.tsv",
        )
        return prune_to_viral(bam, samtools)
    return bam


READ_FATES_TSV = "star_read_fates.tsv.gz"
READ_FATE_COLUMNS = ("read_id", "cb", "ub", "primary", "viral_contigs", "host_competing")


def _collect_viral_reads(bam: Path, samtools: str = "samtools") -> dict[str, dict[str, object]]:
    """Every read with a ``VIRUS|`` record: its contig set (host partners included), primary, CB, UB."""
    reads: dict[str, dict[str, object]] = {}
    with tempfile.TemporaryDirectory() as tmp:
        bed = Path(tmp) / "viral.bed"
        if not _viral_bed(bam, samtools, bed):
            return reads
        multi: set[str] = set()
        for f in view_fields(bam, "-L", str(bed), samtools=samtools):
            r = reads.setdefault(f[0], {"contigs": set(), "primary": None, "cb": None, "ub": None})
            r["contigs"].add(f[2])  # type: ignore[attr-defined]
            if not int(f[1]) & 0x100:
                r["primary"] = f[2]
            r["cb"], r["ub"] = tag_value(f, "CB:Z:"), tag_value(f, "UB:Z:")
            if int(tag_value(f, "NH:i:") or 1) > 1:
                multi.add(f[0])
        if multi:
            names = Path(tmp) / "names.txt"
            names.write_text("".join(f"{q}\n" for q in sorted(multi)), encoding="utf-8")
            for f in view_fields(bam, "-N", str(names), samtools=samtools):
                if f[0] in multi and f[2] != "*":
                    r = reads[f[0]]
                    r["contigs"].add(f[2])  # type: ignore[attr-defined]
                    if not int(f[1]) & 0x100:
                        r["primary"] = f[2]
    return reads


def write_read_fates(reads: Mapping[str, Mapping[str, object]], path: str | Path) -> Path:
    """One row per viral read (STAR-FATE-01): ``READ_FATE_COLUMNS``, sorted by read id.

    ponytail: only reads with at least one ``VIRUS|`` record appear; a spiked read STAR placed on
    the host alone is invisible here and needs a truth list (``viralscan dev host-loss``).
    """
    path = Path(path)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        w = csv.writer(handle, delimiter="\t")
        w.writerow(READ_FATE_COLUMNS)
        for q in sorted(reads):
            r = reads[q]
            contigs: set[str] = r["contigs"]  # type: ignore[assignment]
            w.writerow(
                [
                    q,
                    r["cb"] or "-",
                    r["ub"] or "-",
                    r["primary"] or "-",
                    ";".join(
                        sorted(c.removeprefix("VIRUS|") for c in contigs if c.startswith("VIRUS|"))
                    ),
                    int(any(c.startswith("HOST|") for c in contigs)),
                ]
            )
    return path


# ── per-virus summary ───────────────────────────────────────────────────────────────
#: One row per VIRUS| contig (= viral accession, the key ``detection`` uses for kb's targets).
STAR_SUMMARY_COLUMNS: tuple[str, ...] = (
    "accession",
    "star_reads_primary",
    "star_reads_any",
    "star_molecules",
    "star_host_competing",
    "star_other_virus",
)


def _viral_bed(bam: Path, samtools: str, bed: Path) -> int:
    """Write a BED of the VIRUS| contigs with mapped reads (idxstats); returns their count."""
    stats = subprocess.run(
        [samtools, "idxstats", str(bam)], capture_output=True, text=True, check=True
    ).stdout
    rows = [ln.split("\t") for ln in stats.splitlines()]
    viral = [(r[0], r[1]) for r in rows if r[0].startswith("VIRUS|") and int(r[2]) > 0]
    bed.write_text("".join(f"{c}\t0\t{n}\n" for c, n in viral), encoding="utf-8")
    return len(viral)


def summarise_by_virus(
    bam: str | Path,
    samtools: str = "samtools",
    virus_of: Mapping[str, str] | None = None,
    reads: Mapping[str, Mapping[str, object]] | None = None,
) -> list[dict[str, object]]:
    """Per-``VIRUS|`` contig support of a STAR host+virus BAM (rows keyed by STAR_SUMMARY_COLUMNS).

    With *virus_of* (accession -> virus name) rows are per virus instead: the ``accession``
    field holds the virus name (an accession missing from the map keeps its own name), each
    read counts once per virus however many of its accessions it hits, and
    ``star_other_virus`` means a record on a different virus, not a sibling accession.

    Unit is the read (QNAME; the STAR BAM is single-end, only the cDNA mate is aligned). STAR
    writes one record per locus (NH records, same QNAME). For a read with a record on contig
    ``c`` (any record, secondary included, ``star_reads_any``):

    * ``star_reads_primary``: the read's primary record (flag 0x100 clear) is on ``c``;
    * ``star_molecules``: distinct Solo-assigned (CB, UB) among those reads. STARsolo sets UB
      only for reads it counts to a GeneFull feature (Unique mode, ``--soloStrand`` respected),
      so intergenic, wrong-strand and multimapping reads have ``-`` and are dropped: this is
      not read support (use ``star_reads_any``) and shifts with ``--strand`` and the GTF;
    * ``star_host_competing``: the read also has a ``HOST|`` record;
    * ``star_other_virus``: the read also has a record on another ``VIRUS|`` contig.

    Two passes: (1) viral contigs only (BED from idxstats, uses the index) collects the reads;
    (2) for those with NH > 1 only, ``samtools view -N`` over the whole BAM fetches the other
    loci. Memory is one small record per viral read plus the contig set of each viral
    multimapper; host-only reads are never held. Rows are sorted by accession.
    """
    if reads is None:
        reads = _collect_viral_reads(Path(bam), samtools)
    if not reads:
        return []

    def name(contig: str) -> str:
        acc = contig.removeprefix("VIRUS|")
        return virus_of.get(acc, acc) if virus_of else acc

    acc: dict[str, dict[str, object]] = {}
    for r in reads.values():
        contigs: set[str] = r["contigs"]  # type: ignore[assignment]
        viral = {name(c) for c in contigs if c.startswith("VIRUS|")}
        primary = name(r["primary"]) if r["primary"] else None  # type: ignore[arg-type]
        host = any(c.startswith("HOST|") for c in contigs)
        for c in viral:
            row = acc.setdefault(
                c,
                {k: 0 for k in STAR_SUMMARY_COLUMNS[1:]} | {"_mol": set()},
            )
            row["star_reads_any"] += 1  # type: ignore[operator]
            row["star_reads_primary"] += primary == c  # type: ignore[operator]
            row["star_host_competing"] += host  # type: ignore[operator]
            row["star_other_virus"] += len(viral) > 1  # type: ignore[operator]
            if r["cb"] not in (None, "-") and r["ub"] not in (None, "-"):
                row["_mol"].add((r["cb"], r["ub"]))  # type: ignore[attr-defined]
    out = []
    for c in sorted(acc):
        row = acc[c]
        row["star_molecules"] = len(row.pop("_mol"))  # type: ignore[arg-type]
        out.append({"accession": c} | {k: row[k] for k in STAR_SUMMARY_COLUMNS[1:]})
    return out


def write_summary(rows: Sequence[dict[str, object]], path: str | Path) -> Path:
    """Write ``summarise_by_virus`` rows as a TSV with the STAR_SUMMARY_COLUMNS header."""
    path = Path(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=STAR_SUMMARY_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return path


def prune_to_viral(bam: str | Path, samtools: str = "samtools") -> Path:
    """Keep a ``VIRUS|``-only BAM (+ index) next to *bam*; delete *bam*, its index and ``_STARtmp``.

    Call after ``summarise_by_virus``: the HOST| partners of viral multimappers go with the
    full BAM, so competition categories can no longer be rebuilt from the pruned file.
    """
    bam = Path(bam)
    viral = bam.with_name("Aligned.viral.bam")
    with tempfile.TemporaryDirectory() as tmp:
        bed = Path(tmp) / "viral.bed"
        _viral_bed(bam, samtools, bed)
        subprocess.run(
            [samtools, "view", "-b", "-L", str(bed), "-o", str(viral), str(bam)], check=True
        )
    subprocess.run([samtools, "index", str(viral)], check=True)
    bam.unlink()
    bam.with_name(bam.name + ".bai").unlink(missing_ok=True)
    shutil.rmtree(bam.parent / "_STARtmp", ignore_errors=True)
    return viral


def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="python -m viralscan._internal.star_hostvirus")
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("prepare-gtf", help="write a viral GTF with an exon for every CDS-only gene")
    g.add_argument("--viral-gtf", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--prefix", default=None, help="seqid prefix, e.g. VIRUS (default: none)")
    r = sub.add_parser("reference")
    for a in ("host-fasta", "viral-fasta", "host-gtf", "viral-gtf", "out-dir"):
        r.add_argument(f"--{a}", required=True)
    i = sub.add_parser("index")
    for a in ("fasta", "gtf", "index-dir"):
        i.add_argument(f"--{a}", required=True)
    i.add_argument("--threads", type=int, default=8)
    i.add_argument("--ram-bytes", type=int, default=DEFAULT_RAM_BYTES)
    a_ = sub.add_parser("align")
    for a in ("r1", "r2", "index", "out-dir"):
        a_.add_argument(f"--{a}", required=True)
    a_.add_argument(
        "--chem-json", help="chem/<lib>.json; its chemistry.chemistry is the technology"
    )
    a_.add_argument("--technology")
    a_.add_argument("--whitelist")
    a_.add_argument("--threads", type=int, default=8)
    a_.add_argument("--strand", choices=sorted(SOLO_STRAND), default="unstranded")
    a_.add_argument(
        "--prune", action="store_true", help="write the per-virus TSV, keep only a VIRUS| BAM"
    )
    args = p.parse_args(argv)
    if args.cmd == "prepare-gtf":
        prep: dict[str, Any] = {}
        with open(args.out, "w", encoding="utf-8") as target:
            prepare_viral_gtf(args.viral_gtf, target, args.prefix, prep)
        print(json.dumps(prep, sort_keys=True))
    elif args.cmd == "reference":
        fa, gtf = write_reference(
            args.host_fasta, args.viral_fasta, args.host_gtf, args.viral_gtf, args.out_dir
        )
        print(fa, gtf)
    elif args.cmd == "index":
        build_star_hostvirus_index(
            args.fasta, args.gtf, args.index_dir, args.threads, args.ram_bytes
        )
    else:
        tech = args.technology
        if args.chem_json:
            tech = json.loads(Path(args.chem_json).read_text())["chemistry"]["chemistry"]
        if not tech:
            p.error("give --technology or --chem-json")
        from viralscan._internal.validation import missing_tools

        if missing_tools(("STAR",)):
            sys.exit("STAR not on PATH")
        print(align_host_unmapped(
            args.r1, args.r2, args.index, args.out_dir, tech, args.whitelist, args.threads,
            strand=args.strand, prune=args.prune,
        ))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
