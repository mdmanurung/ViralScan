"""Stable import path for the compute helpers that notebooks and tests call.

Each name is re-exported from its worker module (no copy, no behaviour change), so
``viralscan._internal.compute.compute_stats is viralscan._internal.scripts.detection.compute_stats``. The
worker modules stay workflow internals; import these names instead of ``scripts.*``.
"""

from viralscan._internal.scripts.cellcalling import CellCallingError, external_cells
from viralscan._internal.scripts.detection import check_sibling_crossmapping, compute_stats

# Kept for internal tests/notebooks; not part of the stable 3.x public API.
_EXPORTS = (CellCallingError, check_sibling_crossmapping, compute_stats, external_cells)
