"""PROG-MIXED-VETO-01 PR B: the binomial latent veto is off by default and never silent."""

import pytest
from scipy import sparse

from viralscan.gene_programs import (
    Marker,
    call_cell_programme,
    catalogue_virus_facts,
    load_catalogue,
)

MARKERS = [
    Marker("p1", "productive", "g1", True, True, "early"),
    Marker("p2", "productive", "g2", True, True, "late"),
    Marker("lat", "latent", "g3", True, True, "latent"),
]
# cells: lytic with 1 latent molecule, lytic with 300 latent molecules, same two at depth 10x
UNIQUE = sparse.csr_matrix([[10, 10, 1], [10, 10, 300]])
TOTALS = [1000, 1000]


def states(**kw):
    return [c["state"] for c in call_cell_programme(UNIQUE, MARKERS, **kw)]


def test_any_is_the_default_and_vetoes_one_latent_molecule():
    assert states() == ["mixed", "mixed"]


def test_binomial_keeps_productive_when_load_explains_the_latent_molecule():
    got = states(mixed_veto="binomial", mixed_veto_p0=0.1, cell_virus_molecules=TOTALS)
    assert got == ["productive", "mixed"]


def test_binomial_p_value_uses_alpha():
    # P(X >= 1 | 1000, 0.001) = 0.63, so alpha 0.01 does not veto; 300 of 1000 still does
    got = states(
        mixed_veto="binomial",
        mixed_veto_p0=0.001,
        mixed_veto_alpha=0.01,
        cell_virus_molecules=TOTALS,
    )
    assert got == ["productive", "mixed"]
    # a cell with 1 of 3 molecules at p0 0.001 is vetoed (P = 0.003)
    small = call_cell_programme(
        sparse.csr_matrix([[1, 1, 1]]),
        MARKERS,
        mixed_veto="binomial",
        mixed_veto_p0=0.001,
        cell_virus_molecules=[3],
    )
    assert small[0]["state"] == "mixed"


def test_binomial_applies_to_the_unique_layer_only():
    calls = call_cell_programme(
        UNIQUE,
        MARKERS,
        selected_matrix=UNIQUE,
        mixed_veto="binomial",
        mixed_veto_p0=0.1,
        cell_virus_molecules=TOTALS,
    )
    assert [c["selected_state"] for c in calls] == ["mixed", "mixed"]


@pytest.mark.parametrize(
    "kw",
    [
        {"mixed_veto": "binomial", "cell_virus_molecules": TOTALS},  # no p0
        {"mixed_veto": "binomial", "mixed_veto_p0": 1.0, "cell_virus_molecules": TOTALS},
        {"mixed_veto": "binomial", "mixed_veto_p0": 0.1},  # no totals
        {
            "mixed_veto": "binomial",
            "mixed_veto_p0": 0.1,
            "cell_virus_molecules": [1],
        },  # wrong length
        {"mixed_veto": "nope"},
    ],
)
def test_binomial_without_its_inputs_fails_loudly(kw):
    with pytest.raises(ValueError):
        call_cell_programme(UNIQUE, MARKERS, **kw)


def test_every_shipped_virus_still_uses_the_any_rule():
    facts = catalogue_virus_facts(load_catalogue())
    assert {f["mixed_veto_rule"] for f in facts.values()} == {"any"}
