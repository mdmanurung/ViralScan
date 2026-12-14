"""E2E-ENRICHR-01: ``_run_enrichment`` calls ``gget.enrichr`` with arguments it accepts.

No test here reaches Enrichr: ``gget.enrichr`` is always a fake with a real signature.
"""

import inspect
import sys
import types
from pathlib import Path
from unittest import mock

import pandas as pd
import pytest

from viralscan.scripts import hostresponse as hr


def _enrichr_0_27_9(
    genes: object,
    database: str,
    background_list: object = None,
    background: bool = False,
    ensembl: bool = False,
    ensembl_bkg: bool = False,
    plot: bool = False,
    figsize: tuple[int, int] = (10, 10),
    ax: object = None,
    json: bool = False,
    save: bool = False,
    verbose: bool = True,
) -> None:
    """Signature of gget 0.27.9, the oldest release the `enrichment` extra allows."""


@pytest.fixture(params=["oldest_allowed", "installed"])
def gget_fake(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> mock.MagicMock:
    if request.param == "installed":
        gget = pytest.importorskip("gget")
        fake: mock.MagicMock = mock.create_autospec(gget.enrichr)
    else:
        gget = types.ModuleType("gget")
        fake = mock.create_autospec(_enrichr_0_27_9)
        monkeypatch.setitem(sys.modules, "gget", gget)
    fake.return_value = pd.DataFrame({"path_name": ["term"], "adj_p_val": [0.01]})
    monkeypatch.setattr(gget, "enrichr", fake, raising=False)
    return fake


def test_enrichment_writes_results(gget_fake: mock.MagicMock, tmp_path: Path) -> None:
    hr._run_enrichment(["STAT1"], ["STAT1", "ACTB"], "EBV", str(tmp_path), "db")

    out = tmp_path / "EBV_enrichment_db.csv"
    assert pd.read_csv(out)["path_name"].tolist() == ["term"]
    call = inspect.signature(_enrichr_0_27_9).bind(
        *gget_fake.call_args.args, **gget_fake.call_args.kwargs
    )
    assert call.arguments["background_list"] == ["STAT1", "ACTB"]
