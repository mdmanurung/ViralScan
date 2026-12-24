"""Review 2026-12-24 performance fixes: same output, no whole-file or per-virus recompute."""

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from viralscan._internal.scripts import build_reference as builder
from viralscan._internal.scripts import detection
from viralscan._internal.scripts.detection import compute_stats, detect_genes

KW = dict(
    infected_min_molecules=1.0,
    detection_threshold=1,
    detection_min_cells=1,
    ambient_max_molecules=100,
)


def _inputs(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(
        f">ENST1 host desc\n{'A' * 60}\n>V1 viral desc\n{'ACGTTGCAAGCTTCGAATCG' * 3}\n"
    )
    gtf = tmp_path / "ref.gtf"
    gtf.write_text(
        '# comment\n\nENST1\ts\texon\t1\t60\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1";\n'
        'V1\ts\texon\t1\t60\t.\t+\t.\tgene_id "V1_g"; transcript_id "V1_tx";\n'
    )
    return fasta, gtf


def test_prepare_reference_inputs_streams_fasta_headers_and_gtf(tmp_path, monkeypatch):
    # performance-6: no whole-file read() of the FASTA, no read_text() of the GTF
    fasta, gtf = _inputs(tmp_path)
    monkeypatch.setattr(builder, "mask_low_complexity", lambda *args: False)
    real_open = builder.open_maybe_gzip

    class NoRead:
        def __init__(self, handle):
            self._h = handle

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            self._h.close()

        def __iter__(self):
            return iter(self._h)

        def read(self, *a):
            raise AssertionError("whole-file read of the FASTA")

    monkeypatch.setattr(
        builder, "open_maybe_gzip", lambda p, *a, **k: NoRead(real_open(p, *a, **k))
    )
    real_read_text = type(gtf).read_text

    def guarded(self, *a, **k):
        if self == gtf:
            raise AssertionError("whole-file read_text of the GTF")
        return real_read_text(self, *a, **k)

    monkeypatch.setattr(type(gtf), "read_text", guarded)
    prepared, _ = builder.prepare_reference_inputs(
        fasta, gtf, tmp_path / "out", viral_gene_ids={"V1_g"}, mask=False
    )
    heads = [ln for ln in prepared.read_text().splitlines() if ln.startswith(">")]
    assert heads == [">ENST1 host desc", ">V1 viral desc"]


def test_detect_genes_duplicate_check_is_not_quadratic():
    # performance-12: the error path built its message with list.count per name
    comparisons = 0

    class Name(str):
        def __eq__(self, other):
            nonlocal comparisons
            comparisons += 1
            return str.__eq__(self, other)

        __hash__ = str.__hash__

    names = [Name(f"g{i}") for i in range(1500)] + [Name("g0")]
    try:
        detect_genes(names, sp.csr_matrix((3, len(names))), ["g1"])
    except ValueError as err:
        assert "g0" in str(err)
    else:
        raise AssertionError("duplicates must raise")
    assert comparisons < 20 * len(names)


def test_comparable_cells_are_computed_once_for_all_viruses(monkeypatch):
    # performance-3: the mask does not depend on the virus
    adata = ad.AnnData(
        X=sp.csr_matrix(
            np.array([[500.0, 3.0, 0.0], [400.0, 0.0, 2.0], [30.0, 1.0, 1.0]], np.float32)
        ),
        obs=pd.DataFrame(index=["c0", "c1", "c2"]),
        var=pd.DataFrame({"gene_role": ["host", "viral", "viral"]}, index=["h1", "v1", "v2"]),
    )
    calls = []
    real = detection._comparable_called_cells
    monkeypatch.setattr(
        detection, "_comparable_called_cells", lambda *a: calls.append(1) or real(*a)
    )
    stats, _ = compute_stats(
        adata,
        {"v1", "v2"},
        {"VirusA": ["v1"], "VirusB": ["v2"]},
        {"v1", "v2"},
        cell_calling_method="external",
        **KW,
    )
    assert len(calls) == 1
    assert stats["VirusA"]["infected_comparable"] == 1
    assert stats["VirusB"]["infected_comparable"] == 1
