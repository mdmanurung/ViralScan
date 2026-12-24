"""LOD95 floor label (detection-1, science-1, science-2) and capture interval (science-4).

The LOD95 is a pooled Poisson depth floor: about 3 expected observed molecules in the
whole library. Detection needs ``detection_min_cells`` called cells that each reach
``infected_min_molecules``. When that rule asks for more than one molecule in one cell,
the floor is not the detection limit, so the row is labelled (``lod95_is_floor``) and is
never an informative negative. Every LOD95 number stays as it was.

Capture is ``observed / expected`` for a planted control, a binomial proportion when both
counts are whole; ``capture_lo`` / ``capture_hi`` are its exact (Clopper-Pearson) 95 %
interval, blank when capture is not measured.
"""

import math

import pandas as pd
import pytest
from scipy.stats import binomtest

from tests._exact_control import exact_control_kwargs
from tests.test_detection_sensitivity_contract import (
    DEEP,
    GENES,
    SPIKE,
    TARGET,
    _adata,
)
from viralscan._internal.runconfig import RunConfig
from viralscan._internal.scripts import detection as D
from viralscan._internal.sensitivity import (
    SENSITIVITY_COLUMNS,
    sensitivity_record,
    sensitivity_statement,
)

DEPTH = 1.0e7  # capture 0.5 gives LOD95 0.006/10k, inside the informative band
NEW_COLUMNS = ("lod95_is_floor", "capture_lo", "capture_hi")


def _measured(**kw):
    return sensitivity_record("X", 0.0, DEPTH, capture=0.5, capture_measured=True, **kw)


# ---------------------------------------------------------------- A: record level
def test_default_record_is_not_a_floor():
    r = _measured()
    assert r.lod95_is_floor is False
    assert r.informative is True and r.negative_blockers == ()
    assert r.as_row()["lod95_is_floor"] is False


@pytest.mark.parametrize("kw", [{"infected_min_molecules": 2.0}, {"detection_min_cells": 2}])
def test_cell_rule_above_one_makes_the_lod_a_floor_and_blocks_the_negative(kw):
    plain, floor = _measured(), _measured(**kw)
    assert floor.lod95_is_floor is True
    assert floor.informative is False and floor.as_row()["informative_negative"] is False
    assert floor.negative_blockers == ("lod95-is-floor",)
    # the floor label changes no number and does not touch eligibility
    assert floor.sensitivity_eligible is plain.sensitivity_eligible is True
    for field in ("lod95_per_10k", "lod95_molecules", "expected_observed_molecules_at_lod95"):
        assert getattr(floor, field) == getattr(plain, field)


def test_one_molecule_in_one_cell_is_not_a_floor():
    r = _measured(infected_min_molecules=1.0, detection_min_cells=1)
    assert r.lod95_is_floor is False and r.informative is True


def test_floor_token_is_listed_last_after_the_other_blockers():
    r = sensitivity_record("X", 0.0, 1000.0, infected_min_molecules=2.0)
    assert r.negative_blockers == ("capture-not-measured", "depth-insufficient", "lod95-is-floor")


def test_statement_says_the_limit_is_a_floor_and_names_no_informative_negative():
    text = sensitivity_statement([_measured(infected_min_molecules=2.0)], DEPTH)
    assert "Informative negative for" not in text
    assert "floor" in text and "infected_min_molecules" in text
    plain = sensitivity_statement([_measured()], DEPTH)
    assert "Informative negative for X only" in plain and "pooled-library floor" not in plain


# ------------------------------------------------------------ A and B: table level
def _table(tmp_path, infected_min_molecules, expected=100.0, spike=50.0):
    cfg = RunConfig(
        detection_threshold=1,
        infected_min_molecules=infected_min_molecules,
        positive_control_gene=SPIKE,
        positive_control_expected_molecules=expected,
        **exact_control_kwargs(tmp_path, SPIKE, TARGET),
    )
    adata = _adata(DEEP, spike=spike)
    depth = float(D._sum_axis(adata.X, 1).sum())
    _, detail = D.measure_positive_control(adata, cfg, depth=depth)
    return D.build_sensitivity_table(adata, {}, cfg, depth, detail, index_viruses=GENES)


def test_table_columns_end_with_the_new_columns():
    assert SENSITIVITY_COLUMNS[-3:] == NEW_COLUMNS
    assert SENSITIVITY_COLUMNS[:-3][-1] == "notes"


def test_table_default_gate_differs_from_one_molecule_gate_only_in_two_columns(tmp_path):
    one = _table(tmp_path, 1.0).set_index("virus_name")
    two = _table(tmp_path, 2.0).set_index("virus_name")
    assert bool(one.loc[TARGET, "informative_negative"]) is True
    assert bool(two.loc[TARGET, "informative_negative"]) is False
    assert bool(two.loc[TARGET, "lod95_is_floor"]) and not bool(one.loc[TARGET, "lod95_is_floor"])
    assert "lod95-is-floor" in two.loc[TARGET, "negative_blockers"]
    changed = {"informative_negative", "negative_blockers", "lod95_is_floor"}
    same = [c for c in SENSITIVITY_COLUMNS if c not in changed | {"virus_name", "notes"}]
    pd.testing.assert_frame_equal(one[same], two[same])
    assert "pooled-library floor" in two.loc[TARGET, "notes"]


def test_capture_interval_is_the_exact_binomial_interval(tmp_path):
    t = _table(tmp_path, 1.0).set_index("virus_name")
    ci = binomtest(50, 100).proportion_ci(confidence_level=0.95, method="exact")
    assert t.loc[TARGET, "capture"] == 0.5
    assert t.loc[TARGET, "capture_lo"] == pytest.approx(ci.low)
    assert t.loc[TARGET, "capture_hi"] == pytest.approx(ci.high)
    # rows with no capture term carry no interval
    others = t.drop(index=TARGET)
    assert others["capture_lo"].isna().all() and others["capture_hi"].isna().all()


def test_capture_interval_is_blank_when_the_recovered_count_is_not_whole(tmp_path):
    t = _table(tmp_path, 1.0, spike=50.5).set_index("virus_name")
    assert t.loc[TARGET, "capture"] == pytest.approx(0.505)
    assert pd.isna(t.loc[TARGET, "capture_lo"]) and pd.isna(t.loc[TARGET, "capture_hi"])


def test_capture_does_not_change_with_the_interval(tmp_path):
    t = _table(tmp_path, 1.0).set_index("virus_name")
    assert t.loc[TARGET, "lod95_molecules"] == pytest.approx(2 * math.log(20.0))
