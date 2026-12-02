"""fSignRestr.py — Python twin of fSignRestr() (R/fSignRestr.R, src/fSR.cpp).

Bayesian sign, narrative and sign+external-instrument restrictions (port of
SR.m from Cesa-Bianchi's VAR Toolbox). The draws come from the package's
platform-stable generator, so R and Python return the same draws for the
same ``seed``.
"""

from __future__ import annotations

import math
import sys

import numpy as np
import datetime as _dt

import pandas as pd

from . import _core
from ._utils import as_matrix
from .fVAR import fVAR

__all__ = ["fSignRestr", "fSignRestrResult"]


class fSignRestrResult(dict):
    """Result of :func:`fSignRestr` (R class ``fSignRestr``): a dict with the
    R list's elements. ``IRall``/``VDall`` are N x N x nsteps x draws."""

    def __repr__(self) -> str:  # print.fSignRestr
        return _fSignRestr_print(self)

    def summary(self) -> str:
        return _fSignRestr_print(self)


def _int_arg(value, name, minimum=0):
    ok = np.ndim(value) == 0 and isinstance(value, (int, float, np.integer, np.floating)) \
        and not isinstance(value, bool)
    if ok:
        v = float(value)
        ok = math.isfinite(v) and v == math.trunc(v) and minimum <= v <= 2147483647
    if not ok:
        raise ValueError(f"`{name}` must be a finite integer >= {minimum}.")
    return int(value)


def _fmt(x) -> str:
    """R's format() of one number (shortest representation, no trailing .0)."""
    return format(float(x), "g") if float(x) != int(x) else str(int(x))


def fSignRestr(y, p, c=1, sign=None, nsteps=40, ndraws=500, sr_hor=1, sr_rot=500,
               max_post_draws=1000, conf=90, inference=1, narrative=None, dates=None,
               instrument=None, narr_weight_mc=0, resid_from_draw=False,
               store_draws=True, exog=None, varnames=None, n_threads=0, seed=42,
               verbose=False) -> fSignRestrResult:
    """Sign-restricted SVAR, optionally with narrative restrictions and an
    external instrument (``sign+iv``). Same arguments and result as R.

    ``narrative`` is a dict with ``sign`` (``shock``, ``period``, ``sign``)
    and/or ``dom`` (``shock``, ``period``, ``var``) entries; periods are rows
    of ``y`` (1-based) or dates matched against ``dates``. ``instrument`` is
    a dict with ``Z`` (one row per row of ``y``, NaN outside its span).
    """
    if isinstance(y, pd.DataFrame) and varnames is None:
        varnames = [str(v) for v in y.columns]
    y = as_matrix(y, "y")
    if not np.all(np.isfinite(y)):
        raise ValueError("`y` must contain only finite values.")

    N = y.shape[1]
    p = _int_arg(p, "p", 1)
    c = _int_arg(c, "c")
    ndraws = _int_arg(ndraws, "ndraws", 1)
    nsteps = _int_arg(nsteps, "nsteps", 1)
    sr_hor = _int_arg(sr_hor, "sr_hor", 1)
    sr_rot = _int_arg(sr_rot, "sr_rot", 1)
    max_post_draws = _int_arg(max_post_draws, "max_post_draws", 1)
    narr_weight_mc = _int_arg(narr_weight_mc, "narr_weight_mc")
    inference = _int_arg(inference, "inference")
    if inference not in (0, 1):
        raise ValueError("`inference` must be 0 or 1.")
    if dates is not None and len(dates) != y.shape[0]:
        raise ValueError("`dates` must have nrow(y) entries.")
    if c not in (0, 1):
        raise ValueError("`c` must be 0 or 1.")

    if sign is None:
        raise ValueError("`sign` is required.")
    sign = as_matrix(sign, "sign")
    if sign.shape[0] != N:
        raise ValueError(f"`sign` must have {N} rows, one per variable.")
    if not np.all(np.isin(sign, (-1, 0, 1))):
        raise ValueError("`sign` entries must be -1, 0 or 1.")

    conf = np.atleast_1d(np.asarray(conf, dtype=float))
    if conf.size < 1 or np.any(np.isnan(conf)) or np.any(conf <= 0) or np.any(conf >= 100):
        raise ValueError("`conf` entries must lie strictly between 0 and 100.")
    if np.any(conf < 1):
        bad = conf[conf < 1]
        raise ValueError("`conf` is in percent, not a fraction. Use "
                         + ", ".join(_fmt(v * 100) for v in bad) + " instead of "
                         + ", ".join(_fmt(v) for v in bad) + ".")
    conf = np.array(list(dict.fromkeys(conf.tolist())), dtype=float)   # unique(conf)

    if varnames is None:
        varnames = [f"V{i + 1}" for i in range(N)]
    varnames = [str(v) for v in varnames]
    if len(varnames) != N:
        raise ValueError(f"`varnames` must have length {N}.")

    if exog is not None:
        exog = as_matrix(exog, "exog")

    var_ols = None
    nobs = y.shape[0] - p
    nexog = 0 if exog is None else exog.shape[1]
    if N < 1 or nobs <= N * p + c + nexog:
        raise ValueError("Too few observations for the VAR coefficients.")
    if exog is not None and (exog.shape[0] != y.shape[0] or not np.all(np.isfinite(exog))):
        raise ValueError("`exog` must be numeric and finite with nrow(y) rows.")

    # ---- external instrument ---------------------------------------------
    Bfix = None
    iv_info = None
    ident = "sign"
    if instrument is not None:
        ident = "sign+iv"
        if instrument.get("refit") is not None:
            raise ValueError(
                "`instrument$refit` is no longer supported. The instrument column "
                "is always held at its OLS estimate, as the VAR Toolbox does; "
                "propagating first-stage uncertainty requires a proxy-augmented "
                "likelihood (Caldara and Herbst 2019), which is not implemented.")
        Z = as_matrix(instrument["Z"], "instrument$Z")
        if Z.shape[0] != y.shape[0]:
            raise ValueError("`instrument$Z` must have as many rows as `y`.")
        if Z.shape[1] < 1 or Z.shape[1] >= N or np.any(np.isinf(Z)):
            raise ValueError("`instrument$Z` must be numeric, have 1 to N-1 columns, "
                             "and contain no infinite values.")
        Zres = Z[p:, :]
        okrow = ~np.any(np.isnan(Zres), axis=1)
        if not okrow.any():
            raise ValueError("`instrument$Z` has no observations inside the VAR sample.")
        idx = np.flatnonzero(okrow)
        lo, hi = idx.min(), idx.max()
        if not okrow[lo:hi + 1].all():
            raise ValueError("`instrument$Z` has gaps inside its sample; only a "
                             "contiguous span is supported.")
        Z_sub = np.asfortranarray(Zres[lo:hi + 1, :])
        var_ols = fVAR(y, p=p, c=c, exog=exog)
        resid_sub = np.asfortranarray(var_ols["residuals"][lo:hi + 1, :])
        k = Z_sub.shape[1]
        ntot = var_ols["beta"].shape[0]
        if k == 1:
            iv_info = _core.fRecoverBIV_cpp(resid_sub, Z_sub, as_matrix(var_ols["sigma"], "sigma"), ntot)
            Bfix = np.asfortranarray(iv_info["b1"].reshape(-1, 1))
        else:
            iv_info = _core.fRecoverBIVMulti_cpp(resid_sub, Z_sub, ntot)
            Bfix = iv_info["B"]
        if sign.shape[1] != N - k:
            raise ValueError(f"With a {k}-column instrument, `sign` must have {N - k} "
                             f"columns (shocks 1:{k} are the instrumented ones).")
    elif sign.shape[1] != N:
        raise ValueError(f"`sign` must have {N} columns.")

    # ---- narrative restrictions ------------------------------------------
    nr = _fSR_narrative(narrative, dates, p, nobs, N)

    res = _core.fSR_cpp(
        y, p, c, sign, nsteps=nsteps, ndraws=ndraws, sr_hor=sr_hor, sr_rot=sr_rot,
        max_post_draws=max_post_draws, conf=float(conf[0]), inference=inference,
        Bfix=Bfix, narr_sign_shock=nr["ns_shock"], narr_sign_period=nr["ns_period"],
        narr_sign_sign=nr["ns_sign"], narr_dom_shock=nr["nd_shock"],
        narr_dom_period=nr["nd_period"], narr_dom_var=nr["nd_var"],
        narr_weight_mc=narr_weight_mc, resid_from_draw=bool(resid_from_draw),
        store_draws=bool(store_draws), exog=exog, n_threads=int(n_threads),
        seed=int(seed), verbose=bool(verbose), bands_conf=conf,
        fitted_var=None if var_ols is None else dict(var_ols))
    sys.stdout.flush()

    dims = (N, N, nsteps)
    if store_draws:
        n_ok = res["IRall"].shape[1]
        res["IRall"] = res["IRall"].reshape(dims + (n_ok,), order="F")
        res["VDall"] = res["VDall"].reshape(dims + (n_ok,), order="F")
    res["weights"] = np.asarray(res["weights"], dtype=float).ravel()
    res["n_tried"] = np.asarray(res["n_tried"]).ravel().astype(int)
    res["bands"] = {_fmt(lv): b for lv, b in zip(conf, res["bands"])}

    res["varnames"] = varnames
    res["ident"] = ident
    res["p"] = p
    res["c"] = c
    res["nsteps"] = nsteps
    res["conf"] = conf
    res["iv"] = iv_info
    res["narrative_active"] = nr["active"]
    return fSignRestrResult(res)


def _fSR_narrative(narrative, dates, p, nobs, N) -> dict:
    """R's .fSR_narrative: 1-based residual-sample periods for fSR_cpp."""
    out = {"ns_shock": None, "ns_period": None, "ns_sign": None,
           "nd_shock": None, "nd_period": None, "nd_var": None, "active": False}
    if narrative is None:
        return out
    if not isinstance(narrative, dict):
        raise ValueError("`narrative` must be a list.")

    def is_date_like(v):
        a = np.atleast_1d(np.asarray(v, dtype=object))
        return any(isinstance(e, (str, np.str_, np.datetime64, _dt.date)) for e in a)

    def key(e):
        if isinstance(e, (str, np.str_)):
            return str(e)
        if isinstance(e, np.datetime64):
            return str(np.datetime64(e, "D"))
        if isinstance(e, _dt.datetime):
            return e.date().isoformat()
        return e.isoformat()                       # datetime.date

    def resolve(period, what):
        if is_date_like(period):
            if dates is None:
                raise ValueError(f"`narrative${what}$period` is a date, so `dates` must be supplied.")
            keys = [key(e) for e in np.atleast_1d(np.asarray(period, dtype=object))]
            dl = list(dates)
            ref = [key(e) for e in dl]
            pos = []
            missing = []
            for k in keys:
                if k in ref:
                    pos.append(ref.index(k) + 1)
                else:
                    missing.append(k)
            if missing:
                raise ValueError("Date(s) " + ", ".join(f"‘{m}’" for m in missing)
                                 + " not found in `dates`.")
            pos = np.array(pos)
        else:
            a = np.atleast_1d(np.asarray(period, dtype=float))
            if not np.all(np.isfinite(a)) or np.any(a != np.trunc(a)):
                raise ValueError(f"`narrative${what}$period` must contain integer rows or dates.")
            pos = a.astype(int)
        idx = pos - p
        if np.any(idx < 1):
            raise ValueError(f"`narrative${what}$period` falls inside the {p}-observation lag window.")
        if np.any(idx > nobs):
            raise ValueError(f"`narrative${what}$period` lies beyond the estimation sample.")
        return [int(i) for i in idx]

    def int_ok(v, lo, hi):
        a = np.atleast_1d(np.asarray(v, dtype=float))
        return np.all(np.isfinite(a)) and np.all(a == np.trunc(a)) and np.all((a >= lo) & (a <= hi))

    s = narrative.get("sign")
    if s is not None:
        if not all(k in s for k in ("shock", "period", "sign")):
            raise ValueError("`narrative$sign` needs components `shock`, `period` and `sign`.")
        if not np.all(np.isin(np.atleast_1d(s["sign"]), (-1, 1))):
            raise ValueError("`narrative$sign$sign` entries must be -1 or 1.")
        if not int_ok(s["shock"], 1, N):
            raise ValueError("`narrative$sign$shock` is out of range.")
        out["ns_shock"] = [int(v) for v in np.atleast_1d(s["shock"])]
        out["ns_period"] = resolve(s["period"], "sign")
        out["ns_sign"] = np.ascontiguousarray(np.atleast_1d(s["sign"]).astype(float))
    d = narrative.get("dom")
    if d is not None:
        if not all(k in d for k in ("shock", "period", "var")):
            raise ValueError("`narrative$dom` needs components `shock`, `period` and `var`.")
        if not int_ok(d["shock"], 1, N):
            raise ValueError("`narrative$dom$shock` is out of range.")
        if not int_ok(d["var"], 1, N):
            raise ValueError("`narrative$dom$var` is out of range.")
        out["nd_shock"] = [int(v) for v in np.atleast_1d(d["shock"])]
        out["nd_period"] = resolve(d["period"], "dom")
        out["nd_var"] = [int(v) for v in np.atleast_1d(d["var"])]
    out["active"] = out["ns_shock"] is not None or out["nd_shock"] is not None
    return out


def _fSignRestr_print(x) -> str:
    n_acc = x["Ball"].shape[2]
    lines = [f"Sign-restricted SVAR ({x['ident']})",
             "  Variables      : " + ", ".join(x["varnames"]),
             f"  Lags           : {x['p']}   Intercept: {x['c']}",
             f"  Accepted draws : {n_acc} of {n_acc + x['n_failed']} slots "
             f"({x['n_failed']} failed)",
             f"  Rotations tried: {x['ndraws_tried']:,.0f}   acceptance: "
             f"{100 * x['accept_rate']:.3f}%",
             f"  Horizons       : {x['nsteps']}   bands: "
             + ", ".join(_fmt(v) for v in x["conf"]) + "%"]
    if x["n_ruled_out"] > 0:
        lines.append(f"  Ruled out      : {x['n_ruled_out']:,.0f} of {x['n_param_draws']:,.0f}"
                     " parameter draws (impact signs infeasible)")
    if x["narrative_active"]:
        lines.append("  Narrative restrictions: active")
    iv = x.get("iv")
    if iv is not None:
        F = np.atleast_1d(iv["fs_F"])
        r2 = np.atleast_1d(iv["fs_r2"])
        lines.append("  Instrument     : first-stage F = " + ", ".join(f"{v:.2f}" for v in F)
                     + ", R2 = " + ", ".join(f"{v:.3f}" for v in r2) + f", n = {iv['n_iv']}")
        lines.append("  IV first stage : estimated once at OLS (VAR Toolbox convention)")
    return "\n".join(lines)
