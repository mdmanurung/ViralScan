"""Public exceptions raised by ViralScan.

Each exception inherits :class:`ViralScanError` and retains its standard built-in base
(:class:`ValueError` or :class:`RuntimeError`) so callers catching either continue to work.
"""

from __future__ import annotations

__all__ = ["RunOpenError", "ViralScanDataError", "ViralScanError"]


class ViralScanError(Exception):
    """Base exception for user-facing ViralScan failures."""


class RunOpenError(ViralScanError, ValueError):
    """The path is not a finished run, or the sample is missing or ambiguous."""


class ViralScanDataError(ViralScanError, RuntimeError):
    """Raised when ViralScan's external annotation data cannot be used."""
