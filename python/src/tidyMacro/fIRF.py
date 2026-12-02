"""fIRF.py — one data format for every impulse response. Python twin of R/fIRF.R.

    fIRF(point, bands=boot)     Cholesky (VAR + bootstrap)
    fIRF(fit)                   fLP fits

Every input becomes the same long DataFrame:

    model | shock | variable | horizon | band | point | lower | upper

one row per (model, shock, variable, horizon, band); ``band`` labels a
confidence band ("90%", "68%"); a result without bands has band = NaN.
:func:`tidyMacro.fPlotIRF` draws this format.

Also: fBootstrapIVMBB and fMSW result dicts and fSignRestr fits.

``normalize={"variable": .., "shock": .., "size": ..}`` rescales the responses to
one shock so that the impact response of `variable` equals `size`; the bands
are recomputed from the rescaled draws (R/fIRF-normalize.R).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .fLP import fLPResult, _fLP_format_conf
from .fLPPanel import fLPPanelResult
from .fSignRestr import fSignRestrResult, _fmt
from ._fIRF_normalize import (_fIRF_norm_default, _fIRF_norm_fixed, _fIRF_norm_lp,
                              _fIRF_norm_sign)

__all__ = ["fIRF"]

_COLS = ["model", "shock", "variable", "horizon", "band", "point", "lower", "upper"]


def fIRF(x, bands: dict | None = None, varnames=None, shocknames=None,
         cumulate=None, scale=1, conf=None, model=None, normalize=None,
         variables=None) -> pd.DataFrame:
    """Impulse responses in a common tidy format (see module docstring).

    Same arguments as ``fIRF()`` in R. ``x`` is an N x N x H (or N x H)
    point estimate with optional bootstrap ``bands``, an :func:`fLP` fit, or
    an existing fIRF table.
    """
    if isinstance(x, (fLPResult, fLPPanelResult)):
        return _fIRF_fLP(x, variables=variables, scale=scale, model=model,
                         normalize=normalize)
    if isinstance(x, fSignRestrResult):
        return _fIRF_fSignRestr(x, conf, varnames, shocknames, scale, model, normalize)
    if _fIRF_is_fIRF(x):
        if normalize is not None:
            raise ValueError("fIRF: `normalize` needs the draws behind the bands. Pass it "
                             "when converting the original result, not an fIRF table.")
        d = x.copy()
        if model is not None:
            d["model"] = model
        return _fIRF_scale(d, scale)
    if isinstance(x, dict):
        return _fIRF_list(x, varnames, shocknames, scale, conf, model, normalize)
    return _fIRF_default(x, bands, varnames, shocknames, cumulate, scale, conf, model,
                         normalize)


# ---------------------------------------------------------------------------
# methods
# ---------------------------------------------------------------------------
def _fIRF_default(x, bands, varnames, shocknames, cumulate, scale, conf, model,
                  normalize=None):
    if isinstance(x, pd.DataFrame):
        if varnames is None:
            varnames = list(x.index)
        x = x.to_numpy()
    point = _fIRF_cube(np.asarray(x, dtype=float), "x").copy()
    N = point.shape[0]
    if normalize is not None:
        point, b, shocknames = _fIRF_norm_default(point, bands, normalize, varnames,
                                                  shocknames, conf)
    else:
        b = _fIRF_boot_bands(bands, conf)
    if cumulate is not None and len(np.atleast_1d(cumulate)):
        idx = _fIRF_index(cumulate, _fIRF_names(varnames, N, "varnames", "y"), "cumulate")
        for i in idx:
            point[i - 1] = np.cumsum(point[i - 1], axis=-1)
    d = _fIRF_build(point, b, varnames, shocknames, model=model)
    return _fIRF_scale(d, scale)


def _fIRF_list(x: dict, varnames, shocknames, scale, conf, model, normalize=None):
    """R's fIRF.list: fBootstrapIVMBB / fBootstrapHetero and fMSW results."""
    nm = set(x)
    if {"IRF", "MSWlbound", "MSWubound", "Dmlbound", "Dmubound"} <= nm:
        # MSW: weak-IV robust (Anderson-Rubin) set outside the delta method
        b = {"Anderson-Rubin": {"lower": x["MSWlbound"], "upper": x["MSWubound"]},
             "Delta method": {"lower": x["Dmlbound"], "upper": x["Dmubound"]}}
        point = x["IRF"]
    elif x.get("point") is not None and x.get("upper") is not None:
        # `point` is the estimate on the original sample, never a summary of
        # the bootstrap draws.
        point = x["point"]
        b = _fIRF_boot_bands(x, conf)
    elif any(k in nm for k in ("bootchol", "bootbq", "bootmax", "bootuhlig")):
        raise ValueError("fIRF: bootstrap results contain bands only. Pass the point "
                         "estimate too: fIRF(point, bands = <bootstrap result>).")
    else:
        raise ValueError("fIRF: unrecognised result list. Expected the output of "
                         "fBootstrapIVMBB(), fBootstrapHetero() or fMSW().")
    point = _fIRF_cube(np.asarray(point, dtype=float), "point")
    if normalize is not None:
        point, b, shocknames = _fIRF_norm_fixed(point, b, normalize, varnames, shocknames)
    d = _fIRF_build(point, b, varnames, shocknames, model=model)
    return _fIRF_scale(d, scale)


def _fIRF_fLP(x, variables=None, scale=1, model=None, normalize=None):
    irf = x.irfs.to_numpy()                          # H x K
    cols = list(x.irfs.columns)
    H, K = irf.shape
    # fLPPanel columns are shock terms of one outcome; otherwise columns are
    # outcomes responding to one shock.
    panel = isinstance(x, fLPPanelResult)

    def to_cube(m):                                  # K x 1 x H, or 1 x K x H (panel)
        m = np.asarray(m, dtype=float).T
        return m.reshape(1, K, H) if panel else m.reshape(K, 1, H)

    varnames, shocknames = ([x.lhs_vars[0]], cols) if panel else (cols, [x.shock])

    if isinstance(x.irfs_upper, dict):
        keys = list(x.irfs_upper)
        pairs = [(x.irfs_lower[k], x.irfs_upper[k]) for k in keys]
    else:
        keys = _fLP_format_conf(x.conf)
        pairs = [(x.irfs_lower, x.irfs_upper)]
    b = {_fIRF_label(k): {"lower": to_cube(lo), "upper": to_cube(up)}
         for k, (lo, up) in zip(keys, pairs)}
    d = _fIRF_build(to_cube(irf), b, varnames, shocknames, horizons=x.horizons, model=model)
    if normalize is not None:
        d = _fIRF_new(_fIRF_norm_lp(d, x, normalize, panel))
    if variables is not None:
        variables = list(np.atleast_1d(variables))
        miss = [v for v in variables if v not in set(d["variable"])]
        if miss:
            raise ValueError(f"fIRF: variable(s) not found in LP result: {', '.join(miss)}")
        d = d[d["variable"].isin(variables)].reset_index(drop=True)
    return _fIRF_scale(d, scale)


def _fIRF_fSignRestr(x: fSignRestrResult, conf=None, varnames=None, shocknames=None,
                     scale=1, model=None, normalize=None):
    """R's fIRF.fSignRestr: point = posterior median, bands at each level."""
    levels = sorted((float(v) for v in np.atleast_1d(x["conf"] if conf is None else conf)),
                    reverse=True)
    if varnames is None:
        varnames = x["varnames"]
    if normalize is not None:
        med, nb, shockname = _fIRF_norm_sign(x, normalize, levels, varnames, shocknames)
        return _fIRF_scale(_fIRF_build(med, nb, varnames, shockname, model=model), scale)
    b = {}
    for level in levels:
        bb = x["bands"].get(_fmt(level))
        if bb is None:
            have = list(dict.fromkeys([*map(float, np.atleast_1d(x["conf"])), level]))
            raise ValueError(f"Band {_fmt(level)}% is not available; refit with "
                             f"conf = c({', '.join(_fmt(v) for v in have)}).")
        b[_fIRF_label(level)] = {"lower": bb["IRinf"], "upper": bb["IRsup"]}
    d = _fIRF_build(_fIRF_cube(np.asarray(x["IRmed"], dtype=float), "IRmed"), b,
                    varnames, shocknames, model=model)
    return _fIRF_scale(d, scale)


# ---------------------------------------------------------------------------
# helpers (R: .fIRF_*)
# ---------------------------------------------------------------------------
def _fIRF_is_fIRF(x) -> bool:
    return isinstance(x, pd.DataFrame) and x.attrs.get("fIRF", False)


def _fIRF_cube(a: np.ndarray, what: str) -> np.ndarray:
    """N x S x H from N x S x H, N x H (one shock) or length H."""
    if a.ndim == 3:
        return a
    if a.ndim == 2:
        return a.reshape(a.shape[0], 1, a.shape[1])
    if a.ndim == 1:
        return a.reshape(1, 1, -1)
    raise ValueError(f"fIRF: `{what}` must be an N x H matrix or an N x S x H array.")


def _fIRF_names(nm, n: int, arg: str, prefix: str) -> list[str]:
    if nm is None:
        if n == 1 and prefix == "Shock":
            return [prefix]
        return [f"{prefix}{' ' if prefix == 'Shock' else ''}{i + 1}" for i in range(n)]
    nm = [str(v) for v in np.atleast_1d(nm)]
    if len(nm) != n:
        raise ValueError(f"fIRF: `{arg}` must have length {n}.")
    return nm


def _fIRF_index(which, names: list[str], arg: str) -> list[int]:
    """1-based positions of `which` (indices or names), as in R."""
    out = []
    for w in np.atleast_1d(which):
        i = names.index(w) + 1 if isinstance(w, str) and w in names else (
            int(w) if not isinstance(w, str) else 0)
        if i < 1 or i > len(names):
            raise ValueError(f"fIRF: `{arg}` must be indices between 1 and {len(names)} "
                             "or variable names.")
        out.append(i)
    return out


def _fIRF_label(level) -> str:
    return (level if isinstance(level, str) else _fLP_format_conf([level])[0]) + "%"


def _fIRF_boot_bands(b: dict | None, conf=None) -> dict:
    if b is None:
        return {}
    if "upper" not in b or "lower" not in b:
        raise ValueError("fIRF: `bands` must contain `upper` and `lower`.")
    if conf is not None:
        lev = list(np.atleast_1d(conf))
    elif b.get("conf") is not None:
        lev = list(np.atleast_1d(b["conf"]))
    else:
        lev = [90, 68]
    inner = b.get("upper2") is not None and b.get("lower2") is not None
    if inner and len(lev) < 2:
        raise ValueError("fIRF: two bands found; `conf` needs two levels.")
    out = [{"lower": b["lower"], "upper": b["upper"]}]
    if inner:
        out.append({"lower": b["lower2"], "upper": b["upper2"]})
    labels = _fLP_format_conf([float(v) for v in lev[: len(out)]])
    return {f"{lab}%": o for lab, o in zip(labels, out)}


def _fIRF_build(point, bands: dict, varnames, shocknames, horizons=None, model=None):
    N, S, H = point.shape
    varnames = _fIRF_names(varnames, N, "varnames", "y")
    shocknames = _fIRF_names(shocknames, S, "shocknames", "Shock")
    if horizons is None:
        horizons = np.arange(H)
    horizons = np.asarray(horizons, dtype=int)
    if horizons.size != H:
        raise ValueError("fIRF: `horizons` does not match the number of horizons.")

    def flat(a):  # horizon fastest, then variable, then shock
        return np.transpose(np.asarray(a, dtype=float), (2, 0, 1)).ravel(order="F")

    base = pd.DataFrame({
        "model": model if model is not None else np.nan,
        "shock": np.repeat(shocknames, N * H),
        "variable": np.tile(np.repeat(varnames, H), S),
        "horizon": np.tile(horizons, N * S),
        "band": np.nan,
        "point": flat(point),
        "lower": np.nan,
        "upper": np.nan,
    })
    base["model"] = base["model"].astype(object)
    base["band"] = base["band"].astype(object)
    if bands:
        parts = []
        for lab, bb in bands.items():
            lo = _fIRF_cube(np.asarray(bb["lower"], dtype=float), "lower")
            up = _fIRF_cube(np.asarray(bb["upper"], dtype=float), "upper")
            if lo.shape != point.shape or up.shape != point.shape:
                raise ValueError(f"fIRF: band '{lab}' does not match the point estimate "
                                 f"({' x '.join(map(str, point.shape))}).")
            p = base.copy()
            p["band"] = lab
            p["lower"] = flat(lo)
            p["upper"] = flat(up)
            parts.append(p)
        base = pd.concat(parts, ignore_index=True)
    return _fIRF_new(base)


def _fIRF_new(d: pd.DataFrame) -> pd.DataFrame:
    d = d[_COLS].reset_index(drop=True)
    d.attrs["fIRF"] = True
    return d


def _fIRF_scale(d: pd.DataFrame, scale) -> pd.DataFrame:
    """Multiply point and bands by `scale` (scalar, dict by variable, or one
    value per variable in order of appearance); keeps lower <= upper."""
    if isinstance(scale, dict):
        vals = list(scale.values())
    else:
        vals = list(np.atleast_1d(scale))
    if not vals or not np.all(np.isfinite(np.asarray(vals, dtype=float))):
        raise ValueError("fIRF: `scale` must be finite numeric.")
    if not isinstance(scale, dict) and len(vals) == 1 and vals[0] == 1:
        return d
    vars_ = list(dict.fromkeys(d["variable"]))
    if isinstance(scale, dict):
        miss = [v for v in vars_ if v not in scale]
        if miss:
            raise ValueError(f"fIRF: `scale` has no value for: {', '.join(miss)}")
        sc = d["variable"].map(scale).to_numpy(dtype=float)
    elif len(vals) == 1:
        sc = np.full(len(d), float(vals[0]))
    else:
        if len(vals) != len(vars_):
            raise ValueError(f"fIRF: `scale` must be a scalar or have length {len(vars_)}.")
        sc = d["variable"].map(dict(zip(vars_, vals))).to_numpy(dtype=float)
    d = d.copy()
    lo, up = d["lower"].to_numpy() * sc, d["upper"].to_numpy() * sc
    d["point"] = d["point"].to_numpy() * sc
    d["lower"] = np.fmin(lo, up)
    d["upper"] = np.fmax(lo, up)
    return _fIRF_new(d)
