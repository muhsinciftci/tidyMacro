"""_fIRF_normalize.py — unit effect normalisation for fIRF(normalize=...).
Python twin of R/fIRF-normalize.R.

Responses to one shock are rescaled so that the impact response of a chosen
variable equals ``size``. Every bootstrap / posterior draw is scaled by its
own impact response and the bands are recomputed from the scaled draws.
``normalize`` is a dict ``{"variable": .., "shock": .., "size": ..}``;
variable and shock are names or 1-based indices, as in R.
"""

from __future__ import annotations

import math
import warnings

import numpy as np

_TOL = 1e-10      # relative threshold below which an impact response counts as zero


def _names(nm, n, arg, prefix):
    from .fIRF import _fIRF_names
    return _fIRF_names(nm, n, arg, prefix)


def _label(level):
    from .fIRF import _fIRF_label
    return _fIRF_label(level)


def _cube(a, what):
    from .fIRF import _fIRF_cube
    return _fIRF_cube(np.asarray(a, dtype=float), what)


def _fIRF_norm_spec(normalize, varnames, shocknames, N, S, need_variable=True):
    """Validate `normalize`; returns 0-based variable / shock indices."""
    if not isinstance(normalize, dict):
        raise ValueError("fIRF: `normalize` must be a list(variable = , shock = , size = ).")
    if any(k not in ("variable", "shock", "size") for k in normalize):
        raise ValueError("fIRF: `normalize` may only contain named elements `variable`, "
                         "`shock` and `size`.")
    size = normalize.get("size")
    if size is None:
        raise ValueError("fIRF: `normalize$size` is required (e.g. 0.25 for 25 basis points "
                         "on a rate in percent).")
    if (isinstance(size, bool) or not isinstance(size, (int, float, np.integer, np.floating))
            or not math.isfinite(size) or size == 0):
        raise ValueError("fIRF: `normalize$size` must be a single finite, nonzero number.")

    def resolve(val, nm, n, what):
        if isinstance(val, str):
            if val not in nm:
                raise ValueError(f"fIRF: `normalize${what}` = \"{val}\" not found. "
                                 f"Available: {', '.join(nm)}.")
            return nm.index(val)
        if (isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating))
                or (isinstance(val, float) and math.isnan(val))):
            raise ValueError(f"fIRF: `normalize${what}` must be one name or index.")
        if val != round(val) or val < 1 or val > n:
            raise ValueError(f"fIRF: `normalize${what}` must be an index between 1 and {n}.")
        return int(val) - 1

    var_idx = None
    if need_variable:
        if normalize.get("variable") is None:
            raise ValueError("fIRF: `normalize$variable` is required.")
        var_idx = resolve(normalize["variable"], _names(varnames, N, "varnames", "y"), N,
                          "variable")
    shock = normalize.get("shock")
    if shock is None:
        if S > 1:
            raise ValueError(f"fIRF: the result has {S} shocks; set `normalize$shock`.")
        shock = 1
    shock_nm = _names(shocknames, S, "shocknames", "Shock")
    j = resolve(shock, shock_nm, S, "shock")
    return {"variable": var_idx, "shock": j, "size": float(size), "shockname": shock_nm[j]}


def _check_b0(b0, impact_scale, what):
    b0 = np.atleast_1d(b0)
    tiny = ~(np.abs(b0) > _TOL * np.asarray(impact_scale))
    if tiny.any():
        raise ValueError(f"fIRF: the impact response of the normalisation variable is zero in "
                         f"{int(tiny.sum())} of {b0.size} {what}, so they cannot be "
                         "normalised. Choose another variable or restrict its impact response.")


def _sign_warn(b0, ref_sign, what):
    flip = np.sign(b0) != ref_sign
    if flip.any():
        warnings.warn(f"fIRF: the impact response of the normalisation variable has the "
                      f"opposite sign in {int(flip.sum())} of {b0.size} {what}; their responses "
                      "change sign after normalisation and widen the bands. An impact sign "
                      "restriction on that variable avoids this.", stacklevel=4)


def _wpct(v, w, pct):
    """Weighted percentile of src/fSR.cpp (nth_pct_w); equal weights = type 7."""
    o = np.argsort(v, kind="stable")
    v, w = v[o], w[o]
    n = v.size
    if n == 1:
        return np.repeat(v, len(pct))
    c_mid = np.cumsum(w) - 0.5 * w
    c_first, c_last = c_mid[0], c_mid[-1]
    if not c_last > c_first:
        return np.repeat(v[n // 2], len(pct))
    out = []
    for p in pct:
        target = c_first + (p / 100) * (c_last - c_first)
        hit = np.flatnonzero(c_mid >= target)
        if hit.size == 0:
            out.append(v[-1])
            continue
        i = hit[0]
        if i == 0 or not c_mid[i] > c_mid[i - 1]:
            out.append(v[i])
            continue
        frac = (target - c_mid[i - 1]) / (c_mid[i] - c_mid[i - 1])
        out.append(v[i - 1] + frac * (v[i] - v[i - 1]))
    return np.array(out)


def _norm_bands(m, levels, dims, weights=None):
    """Bands (outer first) and median from a cells x draws matrix; `dims` is
    the N x 1 x H shape (cells are column-major over it, as in R)."""
    pct = [50.0] + [q for lv in levels for q in (50 - lv / 2, 50 + lv / 2)]
    if weights is None or np.all(weights == weights[0]):
        q = np.quantile(m, np.array(pct) / 100, axis=1, method="linear").T
    else:
        q = np.vstack([_wpct(row, weights, pct) for row in m])

    def shape(j):
        return q[:, j].reshape(dims, order="F")
    bands = {_label(lv): {"lower": shape(2 * i + 1), "upper": shape(2 * i + 2)}
             for i, lv in enumerate(levels)}
    return shape(0), bands


def _cells(draws_jk, N, H):
    """N x H x B draws -> (N*H) x B matrix, column-major like R's matrix()."""
    B = draws_jk.shape[-1]
    return draws_jk.reshape(N * H, B, order="F")


# --- Cholesky / BQ / LR-max / Uhlig: point estimate + bootstrap draws -------
def _fIRF_norm_default(point, bands, normalize, varnames, shocknames, conf):
    N, S, H = point.shape
    sp = _fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k, j = sp["variable"], sp["shock"]
    b0 = point[k, j, 0]
    _check_b0(b0, np.max(np.abs(point[:, j, 0])), "point estimates")
    pt = point[:, j:j + 1, :] * (sp["size"] / b0)
    if bands is None:
        return pt, {}, [sp["shockname"]]

    draws = next((bands[n] for n in ("bootchol", "bootbq", "bootmax", "bootuhlig")
                  if bands.get(n) is not None), None)
    if draws is None:
        raise ValueError("fIRF: `normalize` needs the bootstrap draws (bootchol, bootbq, "
                         "bootmax or bootuhlig) in `bands`; percentile bands alone cannot be "
                         "normalised.")
    draws = np.asarray(draws, dtype=float)
    if draws.ndim == 4:
        if draws.shape[:3] != (N, S, H):
            raise ValueError("fIRF: bootstrap draws do not match the point estimate.")
        draws = draws[:, j, :, :]
    elif draws.ndim == 3:
        if S != 1 or draws.shape[:2] != (N, H):
            raise ValueError("fIRF: bootstrap draws do not match the point estimate.")
    else:
        raise ValueError("fIRF: unrecognised bootstrap draw array.")
    m = _cells(draws, N, H)
    m = m[:, np.isfinite(m).all(axis=0)]                       # failed draws
    if m.shape[1] == 0:
        raise ValueError("fIRF: no valid bootstrap draws to normalise.")
    b0_d = m[k]                                                # variable k at horizon 0
    _check_b0(b0_d, np.abs(m[:N]).max(axis=0), "bootstrap draws")
    _sign_warn(b0_d, np.sign(b0), "bootstrap draws")
    m = m * (sp["size"] / b0_d)

    lev = conf if conf is not None else bands.get("conf", [90, 68])
    lev = [float(v) for v in np.atleast_1d(lev)]
    inner = bands.get("upper2") is not None and bands.get("lower2") is not None
    if inner and len(lev) < 2:
        raise ValueError("fIRF: two bands found; `conf` needs two levels.")
    lev = lev[: 2 if inner else 1]
    _, nb = _norm_bands(m, lev, (N, 1, H))
    return pt, nb, [sp["shockname"]]


# --- IV-MBB / heteroskedasticity / MSW: draws already normalised -----------
def _fIRF_norm_fixed(point, bands, normalize, varnames, shocknames):
    N, S, _ = point.shape
    sp = _fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k, j = sp["variable"], sp["shock"]
    b0 = point[k, j, 0]
    _check_b0(b0, np.max(np.abs(point[:, j, 0])), "point estimates")
    tol = 1e-8 * abs(b0)
    for b in bands.values():
        lo = _cube(b["lower"], "lower")[k, j, 0]
        up = _cube(b["upper"], "upper")[k, j, 0]
        if (not np.isfinite(lo) or not np.isfinite(up)
                or abs(lo - b0) > tol or abs(up - b0) > tol):
            raise ValueError(
                "fIRF: this result was normalised on another variable (its band for "
                f"'{_names(varnames, N, 'varnames', 'y')[k]}' does not collapse on impact). "
                "Use that variable (`policyvar` / `nvar` of the estimation) in `normalize`, "
                "or re-estimate with the desired variable.")
    f = sp["size"] / b0
    pt = point[:, j:j + 1, :] * f
    out = {}
    for lab, b in bands.items():
        lo = _cube(b["lower"], "lower")[:, j:j + 1, :] * f
        up = _cube(b["upper"], "upper")[:, j:j + 1, :] * f
        out[lab] = {"lower": np.fmin(lo, up), "upper": np.fmax(lo, up)}
    return pt, out, [sp["shockname"]]


# --- fSignRestr: posterior draws IRall (+ importance weights) ---------------
def _fIRF_norm_sign(x, normalize, levels, varnames, shocknames):
    IRall = x.get("IRall") if hasattr(x, "get") else None
    if IRall is None:
        raise ValueError("fIRF: `normalize` needs the posterior draws; refit fSignRestr() "
                         "with store_draws = TRUE.")
    IRall = np.asarray(IRall, dtype=float)
    N, S, H, B = IRall.shape
    sp = _fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k, j = sp["variable"], sp["shock"]
    m = _cells(IRall[:, j, :, :], N, H)
    b0_d = m[k]
    _check_b0(b0_d, np.abs(m[:N]).max(axis=0), "posterior draws")
    _sign_warn(b0_d, np.sign(np.median(b0_d)), "posterior draws")
    m = m * (sp["size"] / b0_d)
    w = x.get("weights")
    if w is not None:
        w = np.asarray(w, dtype=float).ravel()
        if w.size != B:
            w = None
    med, nb = _norm_bands(m, levels, (N, 1, H), weights=w)
    return med, nb, [sp["shockname"]]


# --- Local projections: responses per unit of the shock ---------------------
def _fIRF_norm_lp(d, x, normalize, panel: bool):
    if not isinstance(normalize, dict):
        raise ValueError("fIRF: `normalize` must be a list(variable = , shock = , size = ).")
    if getattr(x, "shock_size", "unit") == "sd":
        raise ValueError("fIRF: this LP was estimated with shock_size = \"sd\". Re-estimate "
                         "with shock_size = \"unit\" to normalise the responses.")
    shocks = list(dict.fromkeys(d["shock"]))
    norm = dict(normalize)
    if norm.get("variable") is not None and not panel:
        if str(norm["variable"]) != str(x.shock):
            raise ValueError(
                f"fIRF: LP responses are per unit of the shock '{x.shock}'. To normalise on "
                f"'{norm['variable']}', estimate fLPIV() with '{norm['variable']}' as the "
                "endogenous treatment.")
    norm.pop("variable", None)
    sp = _fIRF_norm_spec(norm, None, shocks, 1, len(shocks), need_variable=False)
    d = d[d["shock"] == shocks[sp["shock"]]].copy()
    lo, up = d["lower"].to_numpy() * sp["size"], d["upper"].to_numpy() * sp["size"]
    d["point"] = d["point"] * sp["size"]
    d["lower"] = np.fmin(lo, up)
    d["upper"] = np.fmax(lo, up)
    return d.reset_index(drop=True)
