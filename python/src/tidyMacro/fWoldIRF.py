"""fWoldIRF.py — Python twin of fWoldIRF() (src/fWoldIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix

__all__ = ["fWoldIRF"]


def fWoldIRF(fVAR: dict, horizon: int) -> np.ndarray:
    """Wold (reduced-form) impulse responses of a fitted VAR.

    ``fVAR`` is the result of :func:`tidyMacro.fVAR`. Returns an
    N x N x (horizon + 1) array; ``irf[:, :, h]`` is the response at h.
    Same as ``fWoldIRF(fVAR, horizon)`` in R.
    """
    return _core.fWoldIRF_into_cpp(as_matrix(fVAR["beta"], "beta"), int(fVAR["c"]),
                                   int(fVAR["p"]), int(horizon))
