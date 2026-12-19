"""API-BOUNDARY-01: the documented stable names are exactly the public modules' ``__all__``."""

import importlib
import re
from pathlib import Path

import pytest

DOC = (Path(__file__).resolve().parents[1] / "docs" / "api.md").read_text(encoding="utf-8")

STABLE = {
    "viralscan": {
        "Run",
        "RunOpenError",
        "ViralScanDataError",
        "ViralScanError",
        "__version__",
        "list_samples",
        "open_run",
        "open_runs",
        "references",
    },
    "viralscan.run": {"Run", "list_samples", "open_run", "open_runs"},
    "viralscan.errors": {"RunOpenError", "ViralScanDataError", "ViralScanError"},
    "viralscan.references": {
        "build_combined_reference",
        "cache_valid",
        "ensure_viral_data",
        "fetch_host_cdna",
        "fetch_reference",
        "fetch_viral_data",
        "install_tchem",
    },
}

INTERNAL_NO_PUBLIC_ALL = [
    "viralscan._internal.compute",
    "viralscan._internal.constants",
    "viralscan._internal.data_fetch",
    "viralscan._internal.enrichment",
    "viralscan._internal.scripts.build_reference",
    "viralscan._internal.scripts.ncbi_fetch",
    "viralscan._internal.utils",
]


@pytest.mark.parametrize("module_name, names", sorted(STABLE.items()))
def test_all_matches_the_stable_list(module_name: str, names: set[str]) -> None:
    module = importlib.import_module(module_name)
    assert set(module.__all__) == names
    for name in names:
        assert hasattr(module, name)


@pytest.mark.parametrize("module_name", INTERNAL_NO_PUBLIC_ALL)
def test_internal_modules_do_not_advertise_public_all(module_name: str) -> None:
    module = importlib.import_module(module_name)
    assert not hasattr(module, "__all__")


def test_every_documented_stable_name_has_a_heading() -> None:
    headings = set(re.findall(r"^### `(\w+)`", DOC, re.M))
    stable = set().union(*STABLE.values()) - {"__version__"}
    assert stable <= headings, stable - headings


def test_no_private_or_missing_names_are_documented() -> None:
    headings = set(re.findall(r"^### `(\w+)`", DOC, re.M))
    assert not {h for h in headings if h.startswith("_")}
    assert "load_config" not in headings
    assert "## Stability" in DOC


def test_references_facade_reexports_without_copying() -> None:
    """The references facade re-exports the canonical callables."""
    from viralscan import references
    from viralscan._internal import data_fetch, tchem
    from viralscan._internal.scripts import build_reference, ncbi_fetch

    assert references.build_combined_reference is build_reference.build_combined_reference
    assert references.fetch_host_cdna is build_reference.fetch_host_cdna
    assert references.fetch_reference is ncbi_fetch.fetch_reference
    assert references.fetch_viral_data is data_fetch.fetch_viral_data
    assert references.ensure_viral_data is data_fetch.ensure_viral_data
    assert references.cache_valid is data_fetch.cache_valid
    assert references.install_tchem is tchem.install_tchem
