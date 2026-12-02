"""fGetBands.py — Python twin of fGetBands() (src/fGetBands.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_cube

__all__ = ["fGetBands"]


def fGetBands(bootirf, conf: float = 90.0) -> dict:
    """Confidence bands from a bootstrap IRF array (N x H x nboot).

    Percentiles follow R's ``quantile(type = 7)``. Returns
    ``{"upper", "lower", "median"}``, each N x H, like R.
    """
    return _core.fGetBands(as_cube(bootirf, "bootirf"), float(conf))
