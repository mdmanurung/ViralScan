"""UMI count conservation through the real multimapper allocation (audit 3.4).

The tests build a small BUS table with hand-counted molecules, run
``build_multimap_layers`` and check that mass is conserved in its output:
unique molecules land in ``unique``, ambiguous ones are shared out in
``corrected``, and ``unique + corrected`` (the detection ``X``) never exceeds
the resolved input molecules.

Audit trace: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md section 3.4
"""

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from viralscan._internal.multimapping import build_multimap_layers

# Equivalence classes: ec -> genes. Genes 2 and 3 are the viral genes.
ECS = {0: [0], 1: [1], 2: [0, 1], 3: [3], 4: [1, 3]}

# (barcode, umi, ec, read count). Each barcode-UMI pair is one molecule.
ROWS = [
    ("A", "u1", 0, 5),  # unique gene 0
    ("A", "u2", 0, 2),  # unique gene 0
    ("A", "u3", 1, 1),  # unique gene 1
    ("A", "u4", 2, 3),  # ambiguous genes 0,1
    ("A", "u5", 4, 1),  # ambiguous gene 1 and viral gene 3
    ("B", "u1", 3, 4),  # unique viral gene 3
    ("B", "u2", 2, 1),  # ambiguous genes 0,1
]
N_UNIQUE = 4
N_AMBIGUOUS = 3


@pytest.fixture(params=["equal", "unique-weighted", "host-conservative"])
def layers(request):
    frame = pd.DataFrame(ROWS, columns=["barcode", "umi", "ec", "count"])
    return build_multimap_layers(
        frame,
        {"A": 0, "B": 1},
        ECS,
        2,
        4,
        {2, 3},
        sparse.csr_matrix((2, 4)),
        method=request.param,
    )


@pytest.mark.integration
class TestEndToEndCountConservation:
    def test_audit_counts_every_molecule_once(self, layers) -> None:
        audit = layers.audit
        assert audit.input_molecules == len(ROWS)
        assert audit.unique_molecules == N_UNIQUE
        assert audit.ambiguous_molecules == N_AMBIGUOUS
        assert audit.unresolved_molecules == 0

    def test_unique_layer_is_the_hand_counted_matrix(self, layers) -> None:
        expected = [[2, 1, 0, 0], [0, 0, 0, 1]]
        np.testing.assert_allclose(layers.unique.toarray(), expected)

    def test_ambiguous_mass_is_shared_not_added(self, layers) -> None:
        # Three ambiguous molecules: total allocated mass is 3, one row each.
        assert layers.corrected.sum() == pytest.approx(N_AMBIGUOUS)
        np.testing.assert_allclose(layers.corrected.toarray().sum(axis=1), [2, 1])

    def test_x_mass_is_not_inflated(self, layers) -> None:
        x = layers.unique + layers.corrected
        assert x.sum() == pytest.approx(N_UNIQUE + N_AMBIGUOUS)
        assert x.sum() <= layers.audit.resolved_molecules + 1e-9

    def test_no_negative_counts(self, layers) -> None:
        for matrix in (layers.unique, layers.corrected):
            assert matrix.data.size == 0 or matrix.data.min() >= 0.0
