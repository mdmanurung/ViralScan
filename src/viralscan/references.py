"""Public reference-fetching and index-building API.

Consolidates the user-facing reference and viral-panel helpers under one stable
namespace so callers do not need to import from internal ``viralscan._internal.scripts.*``
modules. Symbols are resolved lazily on first attribute access so ``import viralscan``
stays light and dependency-free.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from viralscan._internal.data_fetch import cache_valid, ensure_viral_data, fetch_viral_data
    from viralscan._internal.scripts.build_reference import (
        build_combined_reference,
        fetch_host_cdna,
    )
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
    "build_combined_reference": (
        "viralscan._internal.scripts.build_reference",
        "build_combined_reference",
    ),
    "cache_valid": ("viralscan._internal.data_fetch", "cache_valid"),
    "ensure_viral_data": ("viralscan._internal.data_fetch", "ensure_viral_data"),
    "fetch_host_cdna": ("viralscan._internal.scripts.build_reference", "fetch_host_cdna"),
    "fetch_reference": ("viralscan._internal.scripts.ncbi_fetch", "fetch_reference"),
    "fetch_viral_data": ("viralscan._internal.data_fetch", "fetch_viral_data"),
    "install_tchem": ("viralscan._internal.tchem", "install_tchem"),
}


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
