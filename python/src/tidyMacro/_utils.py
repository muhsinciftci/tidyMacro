"""Small conversion helpers shared by the tidyMacro modules (no R twin)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def as_frame(data, fn: str = "tidyMacro") -> pd.DataFrame:
    """Data argument as a pandas DataFrame with a 0..n-1 row index (R's
    as.data.frame). Polars or other frames: convert first with ``.to_pandas()``."""
    if not isinstance(data, pd.DataFrame):
        try:
            data = pd.DataFrame(data)
        except Exception as e:  # noqa: BLE001
            raise ValueError(f"{fn}: 'data' must be a pandas DataFrame.") from e
    return data.reset_index(drop=True)


def num_col(df: pd.DataFrame, name: str) -> np.ndarray:
    """One column as float64 numpy."""
    return df[name].to_numpy(dtype=float)


def num_mat(df: pd.DataFrame, cols) -> np.ndarray:
    """Columns as a Fortran-ordered float64 matrix."""
    return np.asfortranarray(df[list(cols)].to_numpy(dtype=float).reshape(len(df), -1))


def mat_frame(mat, cols, index_name: str | None = None, index=None) -> pd.DataFrame:
    """Matrix -> DataFrame; R's row names become the (named) row index."""
    idx = None if index is None else pd.Index(list(index), name=index_name)
    return pd.DataFrame(np.asarray(mat), index=idx, columns=list(cols))


def frame_values(df: pd.DataFrame) -> np.ndarray:
    """Numeric block of a result frame."""
    return df.to_numpy()


def as_matrix(x, name: str) -> np.ndarray:
    """2-D float64 Fortran-ordered array (R's as.matrix). Accepts numpy
    arrays, pandas DataFrames/Series and nested lists."""
    if isinstance(x, (pd.DataFrame, pd.Series)):
        x = x.to_numpy(dtype=float)
    a = np.asarray(x, dtype=float)
    if a.ndim == 1:
        a = a[:, None]
    if a.ndim != 2:
        raise ValueError(f"'{name}' must be a matrix (2-D array).")
    return np.asfortranarray(a)


def as_cube(x, name: str) -> np.ndarray:
    a = np.asarray(x, dtype=float)
    if a.ndim != 3:
        raise ValueError(f"'{name}' must be a 3-D array (N x N x horizon).")
    return np.asfortranarray(a)


def var_dict(var_result) -> dict:
    """fVAR() result with float64 Fortran arrays (R: fVARResultFromList_cpp)."""
    d = dict(var_result)
    for k in ("beta", "residuals", "sigma"):
        if k in d and d[k] is not None:
            d[k] = as_matrix(d[k], k)
    return d


def resolve_seed(seed) -> int:
    """Seed for the C++ generator. None draws one from numpy's global RNG,
    so np.random.seed() makes an unseeded call reproducible (as set.seed()
    does in R)."""
    if seed is None:
        return int(np.random.randint(0, 2**31 - 1))
    seed = int(seed)
    if seed < 0:
        raise ValueError("'seed' must be a non-negative integer.")
    return seed


def svar_boot_list(r: dict, draws_name: str, dims: tuple) -> dict:
    """fSVARBootList_cpp in R: {<draws_name>, upper, lower, upper2, lower2,
    boot_beta, conf}; `dims` are the dimensions of one draw."""
    dims = tuple(int(d) for d in dims)
    flat, bands = r["flat"], r["bands"]
    return {
        draws_name: flat.reshape(dims + (flat.shape[1],), order="F"),
        "upper": bands[:, 0].reshape(dims, order="F"),
        "lower": bands[:, 1].reshape(dims, order="F"),
        "upper2": bands[:, 2].reshape(dims, order="F"),
        "lower2": bands[:, 3].reshape(dims, order="F"),
        "boot_beta": r["boot_beta"],
        "conf": np.asarray(r["conf"]).ravel(),
    }


def as_cumulate(cumulate) -> list[int]:
    """R's integer `cumulate` (1-based variable indices); None or [] = none."""
    if cumulate is None:
        return []
    return [int(v) for v in np.atleast_1d(cumulate)]


def as_scaling(scaling):
    """R's `scaling = c(variable, size)`; None = no scaling."""
    if scaling is None:
        return None
    return np.ascontiguousarray(np.atleast_1d(np.asarray(scaling, dtype=float)))


def as_vector(x, name: str) -> np.ndarray:
    """1-D float64 array (R numeric vector)."""
    a = np.asarray(x, dtype=float)
    if a.ndim == 2 and 1 in a.shape:
        a = a.ravel()
    if a.ndim != 1:
        raise ValueError(f"'{name}' must be a vector.")
    return np.ascontiguousarray(a)


def as_index(x) -> list[int]:
    """Integer index vector (1-based, as in R)."""
    return [int(v) for v in np.atleast_1d(x)]
