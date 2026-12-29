"""Public reference-fetching and index-building API.

Consolidates the user-facing reference and viral-panel helpers under one stable
namespace with lean signatures exposing only user-tunable parameters. Heavy
dependencies are imported lazily inside each helper so ``import viralscan`` stays
light and dependency-free.
"""

from __future__ import annotations

import importlib
import os
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from viralscan._internal.data_fetch import cache_valid, ensure_viral_data
    from viralscan._internal.scripts.build_reference import fetch_host_cdna
    from viralscan._internal.scripts.ncbi_fetch import fetch_reference
    from viralscan._internal.tchem import install_tchem

__all__ = [
    "build_combined_reference",
    "cache_valid",
    "ensure_viral_data",
    "fetch_host_cdna",
    "fetch_reference",
    "fetch_viral_data",
    "install_tchem",
]

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "cache_valid": ("viralscan._internal.data_fetch", "cache_valid"),
    "ensure_viral_data": ("viralscan._internal.data_fetch", "ensure_viral_data"),
    "fetch_host_cdna": ("viralscan._internal.scripts.build_reference", "fetch_host_cdna"),
    "fetch_reference": ("viralscan._internal.scripts.ncbi_fetch", "fetch_reference"),
    "install_tchem": ("viralscan._internal.tchem", "install_tchem"),
}


def fetch_viral_data(
    cache_dir: str | Path | None = None,
    *,
    force: bool = False,
) -> Path:
    """Download and SHA-256-verify the bundled viral GTF panel from GitHub Releases."""
    from viralscan._internal.data_fetch import fetch_viral_data as _fetch

    return _fetch(cache_dir=cache_dir, force=force)


def build_combined_reference(
    host_species: str,
    virus_accessions: Iterable[str],
    out_dir: os.PathLike[str] | str,
    *,
    cores: int | None = None,
    email: str | None = None,
    api_key: str | None = None,
    cache_dir: os.PathLike[str] | str | None = None,
    ensembl_release: int | None = None,
    include_anellovirus: bool = False,
) -> dict[str, Path | None]:
    """Build a combined host + viral kallisto reference (equivalent to ``viralscan build ref``)."""
    from viralscan._internal.scripts.build_reference import (
        build_combined_reference as _build,
    )

    return _build(
        host_species=host_species,
        virus_accessions=virus_accessions,
        out_dir=out_dir,
        email=email,
        api_key=api_key,
        cache_dir=cache_dir,
        include_anellovirus=include_anellovirus,
        ensembl_release=ensembl_release,
        cores=cores,
    )


def __getattr__(name: str) -> Any:
    target = _LAZY_EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    value = getattr(importlib.import_module(module_name), attr_name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
