"""Public reference-fetching and index-building API.

Consolidates the user-facing reference and viral-panel helpers under one stable
namespace so callers do not need to import from internal ``viralscan.scripts.*``
modules. Symbols are resolved lazily on first attribute access so ``import viralscan``
stays light and dependency-free.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from viralscan.data_fetch import cache_valid, ensure_viral_data, fetch_viral_data
    from viralscan.scripts.build_reference import build_combined_reference, fetch_host_cdna
    from viralscan.scripts.ncbi_fetch import fetch_reference

__all__ = [
    "build_combined_reference",
    "cache_valid",
    "ensure_viral_data",
    "fetch_host_cdna",
    "fetch_reference",
    "fetch_viral_data",
]

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "build_combined_reference": ("viralscan.scripts.build_reference", "build_combined_reference"),
    "cache_valid": ("viralscan.data_fetch", "cache_valid"),
    "ensure_viral_data": ("viralscan.data_fetch", "ensure_viral_data"),
    "fetch_host_cdna": ("viralscan.scripts.build_reference", "fetch_host_cdna"),
    "fetch_reference": ("viralscan.scripts.ncbi_fetch", "fetch_reference"),
    "fetch_viral_data": ("viralscan.data_fetch", "fetch_viral_data"),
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
