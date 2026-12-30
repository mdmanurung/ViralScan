"""kallisto translated search ("arm P"): protein index build and a post-hoc per-run summary.

Ported from the reproducibility repo's ``analysis/translated_search`` scripts (PLAN AA-08).
Method: Luebbert et al., Nature Biotechnology 2025 (doi:10.1038/s41587-025-02614-y); PalmDB:
Edgar et al., Nature 2022 (doi:10.1038/s41586-021-04332-2). The arm is exploratory: it never
changes ``detected``, tiers or any primary output, and writes only under ``<sample>/posthoc/translated/``.

Host masking is a plain nucleotide D-list (AA-05 decision). kallisto below 0.51.1 does not
translate the D-list, so the mask was inactive (Q155); the index builder refuses such a binary.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import logging
import re
import shutil
import subprocess
import sys
import tempfile
import zlib
from collections import Counter, defaultdict
from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, NoReturn

from viralscan._internal import validation
from viralscan._internal.run_safety import RunSafetyError, require_fresh_output, sha256_file
from viralscan._internal.utils import open_maybe_gzip, strip_gem_group
from viralscan._internal.validation import MIN_KALLISTO
from viralscan._internal.validation import kallisto_translated_ok as kallisto_translated_ok
from viralscan.errors import ViralScanError

log = logging.getLogger(__name__)

PALMDB_RAW = "https://raw.githubusercontent.com/pachterlab/LSCHWCP_2023/main/PalmDB/"
#: sha256 of the files the tutorial downloads (fetched 2026-10-14).
PALMDB_SHA256 = {
    "palmdb_rdrp_seqs.fa": "6a774cad43022f801e5dc1015a66344205d0d4c125c487a762706ea9687dcb09",
    "palmdb_clustered_t2g.txt": "3c4d468dcaacdbbd34bfa3ad502f9aac06def0d41f2b5c4a4f603622d68d5248",
    "ID_to_taxonomy_mapping.csv": "a9366dc0a4c271b59cef08643f2158eaa1fb296b250d9c689b6bcb20018e4ee8",
}
RANKS = ("phylum", "class", "order", "family", "genus", "species")
INDEX_MANIFEST = "translated_index.json"
RECEIPT_JSON = "translated_receipt.json"
COMPLETE_JSON = "translated_complete.json"
BARCODE_ABORT_BELOW = 0.9

_SUFFIX = re.compile(r"-\d+$")
_COMP = str.maketrans("ACGTN", "TGCAN")


class TranslatedError(ViralScanError, RuntimeError):
    """A user-facing failure of the translated-search verbs."""


# ── barcodes (check_barcodes.py) ─────────────────────────────────────────────


def normalize_barcode(barcode: str) -> str:
    return strip_gem_group(barcode.strip().upper())


def read_barcodes(path: Path) -> list[str]:
    if str(path).endswith(".h5ad"):
        import anndata as ad

        adata = ad.read_h5ad(path, backed="r")
        try:
            return [str(b) for b in adata.obs_names]
        finally:
            adata.file.close()
    with open_maybe_gzip(path) as handle:
        return [
            line.split("\t")[0].strip()
            for line in handle
            if line.strip() and not line.startswith("#")
        ]


def _shape(barcodes: list[str]) -> dict[str, Any]:
    return {
        "n": len(barcodes),
        "with_suffix": sum(bool(_SUFFIX.search(b)) for b in barcodes),
        "lowercase": sum(b != b.upper() for b in barcodes),
        "lengths": dict(Counter(len(normalize_barcode(b)) for b in barcodes).most_common(5)),
    }


def compare(observed: list[str], frozen: list[str]) -> dict[str, Any]:
    """Overlap of two barcode lists before/after normalising; ``format_differs`` flags a mismatch."""
    obs, fro = {normalize_barcode(b) for b in observed}, {normalize_barcode(b) for b in frozen}
    raw = len(set(observed) & set(frozen))
    both = len(obs & fro)
    rc = len({b.translate(_COMP)[::-1] for b in obs} & fro)
    return {
        "observed": _shape(observed),
        "frozen": _shape(frozen),
        "raw_overlap": raw,
        "normalized_overlap": both,
        "frozen_found_fraction": both / len(fro) if fro else 0.0,
        "observed_in_frozen_fraction": both / len(obs) if obs else 0.0,
        "revcomp_overlap": rc,
        "format_differs": raw != both,
    }


# ── summary (summarize_translated.py) ────────────────────────────────────────


def taxon_ids(spec: str) -> list[str]:
    return [
        t if t.startswith("taxon_") else f"taxon_{t}"
        for t in spec.replace(",", ";").split(";")
        if t.strip()
    ]


def read_proteins(path: Path) -> dict[str, tuple[str, str, str, str]]:
    with open(path, newline="") as handle:
        return {
            r["target"]: (r["virus_id"], r["species"], r["product"], r["gene"])
            for r in csv.DictReader(handle, delimiter="\t")
        }


def summarize(
    adata: Any,
    transcripts: list[str],
    ec_lines: Iterable[str],
    bus_rows: Iterable[list[str]],
    proteins: dict[str, tuple[str, str, str, str]],
    expected: list[str],
    cells: set[str] | None = None,
    top: int = 10,
) -> dict[str, Any]:
    """``bus_rows``: ``bustools text`` rows (barcode, umi, ec, count); ``cells``: normalised barcodes."""
    if cells is not None:
        adata = adata[[normalize_barcode(b) in cells for b in adata.obs_names]]
    ec = {
        int(a): [transcripts[int(i)] for i in b.split(",")]
        for a, b in (line.rstrip("\n").split("\t")[:2] for line in ec_lines)
    }
    X = adata.X.tocsc() if hasattr(adata.X, "tocsc") else adata.X
    per_virus = {}
    for i, v in enumerate(adata.var_names):
        col = X[:, i]
        total = int(col.sum())
        if total > 0:
            per_virus[v] = (total, int((col > 0).sum()), int((col >= 10).sum()))
    prot_umi: dict[str, Counter[str]] = defaultdict(Counter)
    prot_cells: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    ambiguous: Counter[tuple[str, ...]] = Counter()
    n_records = 0
    for barcode, _umi, e, _count in (r[:4] for r in bus_rows):
        if cells is not None and normalize_barcode(barcode) not in cells:
            continue
        n_records += 1
        targets = ec[int(e)]
        viruses = {proteins[t][0] for t in targets}
        if len(viruses) == 1:
            v = next(iter(viruses))
            for t in targets:
                prot_umi[v][t] += 1
                prot_cells[v][t].add(barcode)
        else:
            ambiguous[tuple(sorted(viruses))] += 1
    label = {v: next((p[1] for p in proteins.values() if p[0] == v), "-") for v in per_virus}

    def top_proteins(v: str, n: int = 4) -> list[list[Any]]:
        return [
            [t.split("__")[-1], proteins[t][2] or proteins[t][3], c, len(prot_cells[v][t])]
            for t, c in prot_umi[v].most_common(n)
        ]

    return {
        "restricted_to_cells": cells is not None,
        "barcodes_in_matrix": int(adata.n_obs),
        "expected": {
            v: {
                "label": label.get(v, "-"),
                "umis": per_virus.get(v, (0, 0, 0))[0],
                "barcodes": per_virus.get(v, (0, 0, 0))[1],
                "barcodes_ge10_umis": per_virus.get(v, (0, 0, 0))[2],
                "distinct_proteins": len(prot_umi[v]),
                "top_proteins": top_proteins(v),
            }
            for v in expected
        },
        "total_virus_umis": int(X.sum()),
        "barcodes_any_virus": int((X.sum(axis=1) > 0).sum()),
        "viruses_nonzero": len(per_virus),
        "bus_records": n_records,
        "ambiguous_multi_virus_records": sum(ambiguous.values()),
        "top_ambiguous": [[list(k), n] for k, n in ambiguous.most_common(5)],
        "top_viruses": [
            [v, label[v], *c, top_proteins(v, 2)]
            for v, c in sorted(per_virus.items(), key=lambda kv: -kv[1][0])[:top]
        ],
    }


def bus_text_rows(bus: Path) -> Iterable[list[str]]:
    """Stream ``bustools text`` rows with the bustools that ``kb`` runs (REL-16)."""
    bustools = validation.tool_path("bustools")
    if bustools is None:
        raise TranslatedError("bustools (via kb) is not available.")
    with subprocess.Popen(
        [bustools, "text", "-p", str(bus)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL if _quiet() else None,  # "Read in N BUS records"
        text=True,
    ) as proc:
        assert proc.stdout is not None
        for line in proc.stdout:
            yield line.rstrip("\n").split("\t")
    if proc.returncode:
        raise TranslatedError(f"bustools text failed for {bus} (exit {proc.returncode})")


def summarize_counts_dir(
    counts_dir: Path,
    proteins_tsv: Path,
    expected: list[str],
    cells: set[str] | None = None,
    top: int = 10,
    bus_rows: Iterable[list[str]] | None = None,
) -> dict[str, Any]:
    """``summarize`` over one ``kb count --aa`` output directory."""
    import anndata as ad

    d = Path(counts_dir)
    for rel in (
        "counts_unfiltered/adata.h5ad",
        "transcripts.txt",
        "matrix.ec",
        "output.unfiltered.bus",
    ):
        if not (d / rel).is_file():
            raise TranslatedError(f"{d} is not a kb count --aa output: {rel} missing.")
    with (d / "matrix.ec").open() as ec_lines:
        return summarize(
            ad.read_h5ad(d / "counts_unfiltered" / "adata.h5ad"),
            (d / "transcripts.txt").read_text().split(),
            ec_lines,
            bus_rows if bus_rows is not None else bus_text_rows(d / "output.unfiltered.bus"),
            read_proteins(proteins_tsv),
            expected,
            cells,
            top,
        )


# ── reference (combine_palmdb_reference.py) ──────────────────────────────────


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in seqs:
                    raise TranslatedError(f"Duplicate sequence ID {name} in {path.name}")
                seqs[name] = ""
            elif name is None:
                if line.strip():
                    raise TranslatedError(f"Sequence before header in {path.name}")
            else:
                seqs[name] += line.strip()
    if any(not s for s in seqs.values()):
        raise TranslatedError(f"Empty sequence in {path.name}")
    return seqs


def _read_tsv(path: Path, delimiter: str = "\t") -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def _write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _label(row: dict[str, str], rep: str) -> str:
    """Third t2g column: lowest classified rank ('.' means unclassified), else the gene id."""
    return next((row[k] for k in reversed(RANKS) if row[k] not in ("", ".")), f"palmdb_{rep}")


def fetch_palmdb(dest: Path) -> dict[str, Path]:
    """Download the three pinned PalmDB tutorial files into *dest* (skips files already verified)."""
    from viralscan._internal.scripts.build_reference import _download

    dest.mkdir(parents=True, exist_ok=True)
    out = {}
    for name, digest in PALMDB_SHA256.items():
        path = dest / name
        if not (path.is_file() and sha256_file(path) == digest):
            _download(PALMDB_RAW + name, path)
            if sha256_file(path) != digest:
                raise TranslatedError(f"{name} does not match the pinned tutorial checksum")
        out[name] = path
    return out


# Sequencing adapters and 10x primers that PalmDB assemblies can carry (PLAN PALMDB-ADAPTER-01).
# Read-through of these in R2 matched PalmDB member u226460 in 93,056 of 4 M reads of HHV-6B
# SRR20710641 and gave a "Picornaviridae" hit in 92% of barcodes. Poly-dT/poly-A is left out on
# purpose. Oligos under 27 nt (tenx_read1_primer, nextera_me) give no 9-aa word, so they add
# nothing at ADAPTER_KMER_AA; they stay listed for a shorter k.
TECHNICAL_SEQUENCES = {
    "truseq_read1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    "truseq_read2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    "tenx_read1_primer": "CTACACGACGCTCTTCCGATCT",
    "tenx_read2_primer": "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
    "tenx_tso": "AAGCAGTGGTATCAACGCAGAGTACATGGG",
    "nextera_me": "CTGTCTCTTATACACATCT",
    "nextera_read1": "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    "nextera_read2": "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
}
# A PalmDB member is dropped when it shares this many consecutive amino acids with the six-frame
# translation of any sequence above. On the 296,561 PalmDB members, 19 match at 9 aa where chance
# predicts about 0.02 from PalmDB's own composition (23 at 8 aa against 0.4; 48 at 7 aa against
# 9.5), so a hit is a technical sequence. Exact matching misses mutated copies.
ADAPTER_KMER_AA = 9
# Short adapter fragments sit at a member's ends (read-through stops where the assembly stops).
# Within the first or last ADAPTER_TERMINAL_WINDOW_AA residues a 7-aa word is rare by chance: 21
# members match where PalmDB's composition predicts 0.7 (20 of them are not caught at 9 aa). At
# 8 aa the same window adds only 2 members, and anywhere in the sequence 7 aa predicts 9.5.
ADAPTER_TERMINAL_KMER_AA = 7
ADAPTER_TERMINAL_WINDOW_AA = 10
_CODONS = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        itertools.product("TCAG", repeat=3),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        strict=True,
    )
}


def _revcomp(nt: str) -> str:
    return nt[::-1].translate(str.maketrans("ACGT", "TGCA"))


def technical_kmers(k: int = ADAPTER_KMER_AA) -> dict[str, set[str]]:
    """Every *k*-mer of the six-frame translation of :data:`TECHNICAL_SEQUENCES` -> source names."""
    out: dict[str, set[str]] = defaultdict(set)
    for name, nt in TECHNICAL_SEQUENCES.items():
        for strand in (nt, _revcomp(nt)):
            for frame in range(3):
                prot = "".join(_CODONS[strand[i : i + 3]] for i in range(frame, len(strand) - 2, 3))
                for i in range(len(prot) - k + 1):
                    word = prot[i : i + k]
                    if "*" not in word:
                        out[word].add(name)
    return dict(out)


def adapter_members(seqs: dict[str, str], k: int = ADAPTER_KMER_AA) -> dict[str, list[str]]:
    """``id -> sorted technical-sequence names`` for the members sharing a *k*-aa word with one."""
    words = technical_kmers(k)
    hits: dict[str, set[str]] = {}
    for sid, raw in seqs.items():
        seq = raw.upper()
        for i in range(len(seq) - k + 1):
            sources = words.get(seq[i : i + k])
            if sources:
                hits.setdefault(sid, set()).update(sources)
    return {sid: sorted(v) for sid, v in sorted(hits.items())}


def terminal_adapter_members(
    seqs: dict[str, str],
    k: int = ADAPTER_TERMINAL_KMER_AA,
    window: int = ADAPTER_TERMINAL_WINDOW_AA,
) -> dict[str, list[str]]:
    """``id -> sorted technical-sequence names`` for members with a *k*-aa technical word that lies
    wholly inside their first or last *window* residues."""
    words = technical_kmers(k)
    hits: dict[str, set[str]] = {}
    for sid, raw in seqs.items():
        seq = raw.upper()
        for end in (seq[:window], seq[-window:]):
            for i in range(len(end) - k + 1):
                sources = words.get(end[i : i + k])
                if sources:
                    hits.setdefault(sid, set()).update(sources)
    return {sid: sorted(v) for sid, v in sorted(hits.items())}


def combine_palmdb(
    annotated_dir: Path,
    palmdb_dir: Path,
    output: Path,
    adapter_k: int | None = ADAPTER_KMER_AA,
    terminal_k: int | None = ADAPTER_TERMINAL_KMER_AA,
    terminal_window: int = ADAPTER_TERMINAL_WINDOW_AA,
) -> dict[str, Any]:
    """Annotated proteins + PalmDB RdRP in one FASTA/t2g/proteins.tsv under *output*; returns the receipt.

    Gene names: annotated proteins keep ``taxon_<taxid>``; PalmDB sequences map to ``palmdb_<rep_ID>``.
    No sequence is altered. A PalmDB identifier colliding with an annotated one gets the prefix
    ``palmdb_``; any other duplicate is fatal. With *adapter_k* (default
    :data:`ADAPTER_KMER_AA`; ``None`` keeps everything) PalmDB members that share *adapter_k*
    amino acids with a translated sequencing adapter are left out and listed in the receipt
    (PLAN ``PALMDB-ADAPTER-01``). With *terminal_k* (default :data:`ADAPTER_TERMINAL_KMER_AA`;
    ``None`` switches it off) a member is also left out when a *terminal_k*-aa technical word lies
    in its first or last *terminal_window* residues. Both rules are off when *adapter_k* is ``None``.
    """
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise TranslatedError(f"Output already exists; use a new directory: {output}")
    palm = {n: palmdb_dir / n for n in PALMDB_SHA256}
    ann_seqs = read_fasta(annotated_dir / "proteins.faa")
    ann_t2g = [
        line.split("\t") for line in (annotated_dir / "viruses.t2g").read_text().splitlines()
    ]
    if {t[0] for t in ann_t2g} != set(ann_seqs) or len(ann_t2g) != len(ann_seqs):
        raise TranslatedError("Annotated proteins.faa and viruses.t2g do not list the same targets")
    pal_seqs = read_fasta(palm["palmdb_rdrp_seqs.fa"])
    pal_t2g = [
        line.split("\t") for line in palm["palmdb_clustered_t2g.txt"].read_text().splitlines()
    ]
    pal_rep = {t[0]: t[1] for t in pal_t2g}
    if len(pal_rep) != len(pal_t2g) or set(pal_rep) != set(pal_seqs):
        raise TranslatedError("PalmDB FASTA and clustered t2g do not list the same unique targets")
    tax_rows = _read_tsv(palm["ID_to_taxonomy_mapping.csv"], ",")
    if any(pal_rep.get(r["ID"]) != r["rep_ID"] for r in tax_rows) or len(tax_rows) != len(pal_rep):
        raise TranslatedError("ID_to_taxonomy_mapping.csv disagrees with palmdb_clustered_t2g.txt")
    if adapter_k is not None and adapter_k < 1:
        raise TranslatedError(
            f"adapter_k must be a positive number of amino acids, got {adapter_k}"
        )
    if adapter_k is not None and terminal_k is not None:
        if terminal_k < 1 or terminal_window < terminal_k:
            raise TranslatedError(
                "terminal_k must be positive and terminal_window at least terminal_k, "
                f"got {terminal_k} and {terminal_window}"
            )
    else:
        terminal_k = None
    dropped = adapter_members(pal_seqs, adapter_k) if adapter_k is not None else {}
    terminal = (
        terminal_adapter_members(pal_seqs, terminal_k, terminal_window)
        if terminal_k is not None
        else {}
    )
    terminal_only = sorted(set(terminal) - set(dropped))
    for sid in terminal_only:
        dropped[sid] = terminal[sid]
    dropped = dict(sorted(dropped.items()))
    all_pal_seqs = pal_seqs
    pal_seqs = {i: s for i, s in pal_seqs.items() if i not in dropped}
    if not pal_seqs:
        raise TranslatedError(
            "No PalmDB member is left to index "
            f"({len(dropped)} dropped by the adapter filter of {len(all_pal_seqs)})"
        )
    pal_id = {i: (f"palmdb_{i}" if i in ann_seqs else i) for i in pal_seqs}
    final_ids = [*ann_seqs, *pal_id.values()]
    if len(set(final_ids)) != len(final_ids):
        raise TranslatedError("Sequence IDs are still not unique after prefixing")
    tax: dict[str, dict[str, str]] = {}
    sizes: dict[str, int] = defaultdict(int)
    for r in tax_rows:
        sizes[r["rep_ID"]] += 1
        if r["ID"] == r["rep_ID"]:
            tax[r["rep_ID"]] = r
    kept_sizes: dict[str, int] = defaultdict(int)
    for i in pal_seqs:
        kept_sizes[pal_rep[i]] += 1
    if set(tax) != set(sizes):
        raise TranslatedError("A PalmDB cluster representative is missing from its own mapping")
    for r in tax_rows:
        if any(r[k] != tax[r["rep_ID"]][k] for k in RANKS):
            raise TranslatedError(
                f"{r['ID']} taxonomy differs from its representative {r['rep_ID']}"
            )
    gene_rows = [
        {
            "gene": f"palmdb_{rep}",
            "rep_ID": rep,
            "n_sequences": kept_sizes[rep],
            **{k: tax[rep][k] for k in RANKS},
            "strandedness": tax[rep]["strandedness"],
        }
        for rep in sorted(tax, key=lambda x: (len(x), x))
        if kept_sizes[rep]
    ]
    pal_values = set(pal_seqs.values())
    overlap = {
        "annotated": {"sequences": len(ann_seqs), "virus_genes": len({t[1] for t in ann_t2g})},
        "palmdb": {
            "sequences": len(pal_seqs),
            "clusters": len(gene_rows),
            "clusters_without_species": sum(
                1 for rep, r in tax.items() if kept_sizes[rep] and r["species"] == "."
            ),
            "id_collisions_prefixed": sum(1 for i in pal_seqs if pal_id[i] != i),
        },
        "annotated_proteins_identical_to_a_palmdb_sequence": sum(
            1 for s in ann_seqs.values() if s in pal_values
        ),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{output.name}-", dir=output.parent))
    try:
        with (stage / "combined_proteins.faa").open("w") as handle:
            for i, s in ann_seqs.items():
                handle.write(f">{i}\n{s}\n")
            for i, s in pal_seqs.items():
                handle.write(f">{pal_id[i]}\n{s}\n")
        with (stage / "combined.t2g").open("w") as handle:
            for t in ann_t2g:
                handle.write("\t".join(t) + "\n")
            for i in pal_seqs:
                rep = pal_rep[i]
                handle.write(f"{pal_id[i]}\tpalmdb_{rep}\t{_label(tax[rep], rep)}\n")
        _write_tsv(stage / "palmdb_taxonomy.tsv", gene_rows)
        ann_prot = _read_tsv(annotated_dir / "proteins.tsv")
        ann_cols = list(ann_prot[0])
        _write_tsv(
            stage / "proteins.tsv",
            ann_prot
            + [
                {
                    **dict.fromkeys(ann_cols, ""),
                    "target": pal_id[i],
                    "protein_id": i,
                    "virus_id": f"palmdb_{pal_rep[i]}",
                    "species": _label(tax[pal_rep[i]], pal_rep[i]),
                    "family": tax[pal_rep[i]]["family"],
                    "length_aa": len(pal_seqs[i]),
                }
                for i in pal_seqs
            ],
        )
        receipt: dict[str, Any] = {
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "adapter_filter": {
                "k_aa": adapter_k,
                "terminal_k_aa": terminal_k,
                "terminal_window_aa": terminal_window if terminal_k is not None else None,
                "dropped_terminal_only": terminal_only,
                "technical_sequences": sorted(TECHNICAL_SEQUENCES) if adapter_k is not None else [],
                "members_before": len(all_pal_seqs),
                "members_dropped": len(dropped),
                "dropped": dropped,
            },
            "palmdb_files": {
                n: {"url": PALMDB_RAW + n, "sha256": sha256_file(p)} for n, p in palm.items()
            },
            "annotated_sha256": {
                n: sha256_file(annotated_dir / n) for n in ("proteins.faa", "viruses.t2g")
            },
            "overlap": overlap,
        }
        receipt["output_sha256"] = {p.name: sha256_file(p) for p in sorted(stage.iterdir())}
        (stage / "reference.json").write_text(json.dumps(receipt, indent=2) + "\n")
        stage.rename(output)
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    return receipt


# ── index and count (kb --aa) ────────────────────────────────────────────────


def _kb() -> str:
    kb = shutil.which("kb")
    if kb is None:
        raise TranslatedError("kb (kb-python) is not on PATH.")
    return kb


def _quiet() -> bool:
    """True after ``configure_logging(quiet=True)`` (it sets the "viralscan" logger to WARNING)."""
    return logging.getLogger("viralscan").level >= logging.WARNING


def _run_kb(cmd: list[str]) -> None:
    """Run kb; under ``--quiet`` hold its INFO chatter back and show it only if kb fails."""
    if not _quiet():
        subprocess.run(cmd, check=True)
        return
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        sys.stderr.write((exc.stdout or "") + (exc.stderr or ""))
        raise


def build_translated_index(
    proteins_faa: Path, host_mask_fa: Path, index: Path, threads: int = 4
) -> list[str]:
    """``kb ref --aa`` with a plain nucleotide D-list; returns the command run. Fails closed on old kallisto."""
    ok, version = kallisto_translated_ok()
    if not ok:
        raise TranslatedError(
            f"kallisto {version or 'missing'} does not translate the D-list; "
            f">= {'.'.join(map(str, MIN_KALLISTO))} is required (Q155)."
        )
    kallisto = validation.kb_tools()["kallisto"][1]
    cmd = [
        _kb(), "ref", "--kallisto", kallisto, "--aa", "-k", "31", "--workflow", "custom",
        "--d-list", str(host_mask_fa), "-t", str(threads), "-i", str(index), str(proteins_faa),
    ]  # fmt: skip
    _run_kb(cmd)
    return cmd


def count_translated(
    r1: str,
    r2: str,
    technology: str,
    whitelist: str | None,
    index: Path,
    t2g: Path,
    out: Path,
    threads: int,
) -> list[str]:
    """``kb count --aa --parity single`` (six-frame search, so no strand flag); returns the command."""
    from viralscan._internal.chemistry import kb_whitelist_arg
    from viralscan._internal.star_run import plain_whitelist

    wl = kb_whitelist_arg(technology, whitelist)
    if wl and wl != "None":
        wl = plain_whitelist(wl, out.parent, name="translated_whitelist.txt") or wl
    cmd = [
        _kb(), "count", "--aa", "--parity", "single", "-x", technology, "-t", str(threads),
        *(["-w", wl] if wl else []), "--num", "--tmp", str(out.with_name(out.name + "_tmp")),
        "-i", str(index), "-g", str(t2g), "--h5ad", "-o", str(out), r1, r2,
    ]  # fmt: skip
    _run_kb(cmd)
    return cmd


# ── verbs ────────────────────────────────────────────────────────────────────


def require_fasta(path: str | Path, flag: str) -> None:
    """Refuse a file that is not a FASTA. Gzip is detected by content, as kallisto does."""
    with open(path, "rb") as probe:
        gzipped = probe.read(2) == b"\x1f\x8b"
    try:
        with (gzip.open if gzipped else open)(path, "rb") as stream:
            first = next((ln for ln in stream if ln.strip()), b"")
    except (EOFError, zlib.error, gzip.BadGzipFile) as exc:
        raise TranslatedError(f"{flag} {path} is a damaged gzip file: {exc}") from exc
    if not first.lstrip(b"\xef\xbb\xbf").startswith(b">"):
        raise TranslatedError(f"{flag} {path} is not a FASTA file (no '>' header line).")


def run_translated_index(args: argparse.Namespace) -> Path:
    """``translated-index``: annotated proteins (+ PalmDB) -> ``kb ref --aa`` index with a manifest."""
    out = Path(args.out_dir).resolve()
    index_dir = out / "index"
    if index_dir.exists() and any(index_dir.iterdir()):
        raise TranslatedError(f"{index_dir} is not empty; use a new --out-dir.")
    proteins_dir = Path(args.proteins_dir).resolve()
    if not proteins_dir.is_dir():  # check inputs before any download
        raise TranslatedError(f"--proteins-dir {proteins_dir} is not a directory.")
    if not Path(args.host_mask).is_file():
        raise TranslatedError(f"--host-mask {args.host_mask} is not a file.")
    require_fasta(args.host_mask, "--host-mask")
    reference = proteins_dir
    adapter_filter: dict[str, Any] = {}
    if args.palmdb:
        palm = fetch_palmdb(out / "palmdb")
        receipt = combine_palmdb(
            proteins_dir,
            palm["palmdb_rdrp_seqs.fa"].parent,
            out / "reference",
            adapter_k=ADAPTER_KMER_AA if getattr(args, "palmdb_adapter_filter", True) else None,
        )
        adapter_filter = {
            k: receipt["adapter_filter"][k]
            for k in (
                "k_aa",
                "terminal_k_aa",
                "terminal_window_aa",
                "members_before",
                "members_dropped",
            )
        }
        reference = out / "reference"
        fasta, t2g = reference / "combined_proteins.faa", reference / "combined.t2g"
    else:
        fasta, t2g = reference / "proteins.faa", reference / "viruses.t2g"
    for p in (fasta, t2g, reference / "proteins.tsv"):
        if not p.is_file():
            raise TranslatedError(f"{p} is missing.")
    index_dir.mkdir(parents=True, exist_ok=True)
    index = index_dir / "index.idx"
    cmd = build_translated_index(fasta, Path(args.host_mask).resolve(), index, args.threads)
    shutil.copy(t2g, index_dir / "t2g.txt")
    shutil.copy(reference / "proteins.tsv", index_dir / "proteins.tsv")
    manifest = {
        "schema_version": 1,
        "command": cmd,
        "kallisto_version": kallisto_translated_ok()[1],
        "host_mask": {
            "path": str(Path(args.host_mask).resolve()),
            "sha256": sha256_file(args.host_mask),
        },
        "palmdb": bool(args.palmdb),
        "palmdb_adapter_filter": adapter_filter,
        "inputs_sha256": {"proteins": sha256_file(fasta), "t2g": sha256_file(t2g)},
        "index_sha256": sha256_file(index),
        "created_utc": datetime.now(timezone.utc).isoformat(),
    }
    (index_dir / INDEX_MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")  # last
    return index_dir


def _sample_config(run_dir: Path, sample: str | None) -> tuple[Path, Any]:
    from viralscan._internal.discovery import resolve_sample_dir
    from viralscan._internal.runconfig import RunConfig
    from viralscan._internal.rundir import is_sample_dir

    # The CLI has already replaced --run-dir by the sample directory (rundir.use_sample_dir,
    # `translated` is a SAMPLE_VERB); a direct call may still pass the run root.
    sample_dir = run_dir if is_sample_dir(run_dir) else resolve_sample_dir(run_dir, sample)
    return sample_dir, RunConfig.load_here(sample_dir / "config.yaml")


def resolve_index_dir(index_dir: str | Path) -> Path:
    """Resolve a translated index directory, accepting either ``DIR`` or ``DIR/index``.

    ``viralscan build translated-index -o DIR`` writes ``translated_index.json`` into
    ``DIR/index/``; callers may pass either ``DIR`` or ``DIR/index``.
    """
    path = Path(index_dir).resolve()
    if (path / INDEX_MANIFEST).is_file():
        return path
    nested = path / "index"
    if (nested / INDEX_MANIFEST).is_file():
        return nested
    return path


def _starsolo_nonzero_barcodes(sample_dir: Path) -> list[str]:
    """Non-zero barcodes from a two-step STARsolo raw host matrix, if present."""
    from viralscan._internal.outputs import intermediate_dir

    hf_dir = intermediate_dir(sample_dir, "host_filtered")
    for rel in ("star_tmp/Solo.out/GeneFull/raw", "Solo.out/GeneFull/raw"):
        raw_dir = hf_dir / rel
        bc_path = next(
            (
                raw_dir / name
                for name in ("barcodes.tsv", "barcodes.tsv.gz")
                if (raw_dir / name).is_file()
            ),
            None,
        )
        mtx_path = next(
            (
                raw_dir / name
                for name in ("matrix.mtx", "matrix.mtx.gz")
                if (raw_dir / name).is_file()
            ),
            None,
        )
        if bc_path is None or mtx_path is None:
            continue
        all_barcodes = read_barcodes(bc_path)
        nonzero_cols: set[int] = set()
        with open_maybe_gzip(mtx_path) as handle:
            saw_dims = False
            for line in handle:
                stripped = line.strip()
                if not stripped or stripped.startswith("%"):
                    continue
                if not saw_dims:
                    saw_dims = True
                    continue
                parts = stripped.split()
                if len(parts) >= 3 and float(parts[2]) > 0:
                    nonzero_cols.add(int(parts[1]))
        return [
            all_barcodes[idx - 1] for idx in sorted(nonzero_cols) if 1 <= idx <= len(all_barcodes)
        ]
    return []


def _primary_or_host_barcodes(sample_dir: Path) -> list[str] | None:
    """Barcodes observed in the primary kb matrix and/or two-step STARsolo host matrix."""
    from viralscan._internal.kb_outputs import KbCountOutputs

    kb_out = KbCountOutputs(sample_dir)
    primary_h5ad = kb_out.adata_multimap if kb_out.adata_multimap.is_file() else kb_out.adata
    kb_barcodes = read_barcodes(primary_h5ad) if primary_h5ad.is_file() else []
    host_barcodes = _starsolo_nonzero_barcodes(sample_dir)
    if not kb_barcodes and not host_barcodes:
        return None
    if not host_barcodes:
        return kb_barcodes
    if not kb_barcodes:
        return host_barcodes
    return list(dict.fromkeys([*kb_barcodes, *host_barcodes]))


def run_translated(args: argparse.Namespace) -> Path:
    """``translated``: count (or reuse ``--counts-dir``) and summarise into ``posthoc/translated``."""
    from viralscan._internal.outputs import posthoc_dir

    run_dir = Path(args.run_dir).resolve()
    index_dir = resolve_index_dir(args.index_dir)
    if not (index_dir / INDEX_MANIFEST).is_file():
        raise TranslatedError(
            f"{index_dir} is not a finished translated-index ({INDEX_MANIFEST} missing)."
        )
    sample_dir, config = _sample_config(run_dir, getattr(args, "sample", None))
    output = (
        Path(args.output).resolve()
        if getattr(args, "output", None)
        else posthoc_dir(sample_dir, "translated")
    )
    args._posthoc_output = output
    try:
        require_fresh_output(output, forceable=False)
    except RunSafetyError as exc:
        raise TranslatedError(str(exc)) from exc
    output.mkdir(parents=True, exist_ok=True)
    counts = Path(args.counts_dir).resolve() if getattr(args, "counts_dir", None) else None
    cmd: list[str] | None = None
    if counts is None:
        counts = output / "counts"
        cmd = count_translated(
            config.sample1, config.sample2, config.technology, config.whitelist,
            index_dir / "index.idx", index_dir / "t2g.txt", counts, args.threads,
        )  # fmt: skip
    cells_file = (
        Path(args.cells).resolve()
        if getattr(args, "cells", None)
        else sample_dir / "results" / "called_cells.tsv"
    )
    observed = read_barcodes(counts / "counts_unfiltered" / "adata.h5ad")
    frozen = [b for b in read_barcodes(cells_file) if b.lower() != "barcode"]  # header row
    check = compare(observed, frozen)

    def _abort(message: str) -> NoReturn:
        # The counts took the longest step; say how to reuse them (the output is not forceable).
        raise TranslatedError(
            f"{message} The counts are kept in {counts}; rerun into a new --output "
            f"with --counts-dir {counts}."
        )

    primary_barcodes = _primary_or_host_barcodes(sample_dir)
    if primary_barcodes is not None:
        primary_check = compare(observed, primary_barcodes)
        cells_check = compare(frozen, primary_barcodes)
        check["primary_space"] = primary_check
        check["cells_in_primary"] = cells_check
    (output / "barcode_check.json").write_text(json.dumps(check, indent=1) + "\n")

    if (
        primary_barcodes is not None
        and frozen
        and cells_check["observed_in_frozen_fraction"] < BARCODE_ABORT_BELOW
    ):
        reason = (
            "barcode formats differ"
            if cells_check["format_differs"]
            else f"only {cells_check['normalized_overlap']}/{len(frozen)} called cells "
            f"appear in the primary run ({len(primary_barcodes)} barcodes), "
            "and the barcode formats match"
        )
        _abort(
            f"only {cells_check['observed_in_frozen_fraction']:.1%} of called cells appear "
            f"in the primary run (threshold {BARCODE_ABORT_BELOW:.0%}); {reason} "
            "(see barcode_check.json)."
        )
    if observed:
        fmt_diff = check["format_differs"] or (
            primary_barcodes is not None and primary_check["format_differs"]
        )
        candidates = [check["frozen_found_fraction"], check["observed_in_frozen_fraction"]]
        if primary_barcodes is not None:
            candidates.append(primary_check["observed_in_frozen_fraction"])
        best_frac = max(candidates)
        if best_frac < BARCODE_ABORT_BELOW:
            if primary_barcodes is not None:
                reason = (
                    "barcode formats differ"
                    if fmt_diff
                    else f"only {primary_check['normalized_overlap']}/{len(observed)} translated "
                    f"barcodes appear in the primary run ({len(primary_barcodes)} barcodes) and "
                    f"{check['normalized_overlap']}/{len(frozen)} called cells appear in translated, "
                    "and the barcode formats match"
                )
                _abort(
                    f"only {primary_check['observed_in_frozen_fraction']:.1%} of translated barcodes "
                    f"appear in the primary run (threshold {BARCODE_ABORT_BELOW:.0%}); {reason} "
                    "(see barcode_check.json)."
                )
            reason = (
                "barcode formats differ"
                if fmt_diff
                else f"only {check['normalized_overlap']}/{len(observed)} translated barcodes "
                f"appear in the {len(frozen)} called cells, and the barcode formats match"
            )
            _abort(
                f"only {check['observed_in_frozen_fraction']:.1%} of translated barcodes appear in "
                f"called cells (threshold {BARCODE_ABORT_BELOW:.0%}); {reason} "
                "(see barcode_check.json)."
            )
    expected = taxon_ids(args.expected_taxa) if getattr(args, "expected_taxa", None) else []
    proteins_tsv = index_dir / "proteins.tsv"
    summary_all = summarize_counts_dir(counts, proteins_tsv, expected)
    summary_cells = summarize_counts_dir(
        counts, proteins_tsv, expected, {normalize_barcode(b) for b in frozen}
    )
    (output / "summary.all.json").write_text(json.dumps(summary_all, indent=1) + "\n")
    (output / "summary.cells.json").write_text(json.dumps(summary_cells, indent=1) + "\n")
    receipt = {
        "schema_version": 1,
        "sample": sample_dir.name,
        "command": cmd,
        "counts_dir": str(counts),
        "index_manifest": json.loads((index_dir / INDEX_MANIFEST).read_text()),
        "cells_file": str(cells_file),
        "kallisto_translated": dict(zip(("ok", "version"), kallisto_translated_ok())),
        "exploratory": True,
    }
    (output / RECEIPT_JSON).write_text(json.dumps(receipt, indent=2) + "\n")
    (output / COMPLETE_JSON).write_text(
        json.dumps({"outputs": sorted(p.name for p in output.iterdir())}, indent=2) + "\n"
    )  # last
    log.info("Translated search summary written to %s", output)
    return output
