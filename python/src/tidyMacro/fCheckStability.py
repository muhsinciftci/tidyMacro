"""fCheckStability.py — Python twin of fCheckStability() (src/fCheckStability.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fCheckStability"]


def fCheckStability(var_model: dict) -> None:
    """Print the largest companion-matrix eigenvalue modulus and whether the
    VAR is stable. Returns None, like the R function."""
    max_eig, stable = _core.fCheckStability_cpp(
        as_matrix(var_model["beta"], "beta"), int(var_model["c"]), int(var_model["p"]))
    print(f"Maximum eigenvalue (modulus): {max_eig:.6g}")
    if stable:
        print("The VAR is stable (all |lambda_i| < 1).")
    else:
        print("The VAR is unstable (at least one |lambda_i| >= 1).")
