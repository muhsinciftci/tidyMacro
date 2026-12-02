"""fLPIV.py — local projections with an external instrument (2SLS per
horizon). Python twin of R/fLPIV.R; engine ``_core.fLPIV_cpp``."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping

import numpy as np
import pandas as pd

from . import _core
from ._utils import as_frame, frame_values, mat_frame, num_col, num_mat
from .fLP import (fLPResult, _fLP_caller_env, _fLP_check_nobs, _fLP_estimation_sample,
                  _fLP_format_conf, _fLP_horizon_nobs, _fLP_parse,
                  _fLP_validate_conf_vector, _fLP_validate_horizon_max,
                  _fLP_validate_scalar_int)

__all__ = ["fLPIV", "fLPIVResult"]


@dataclass
class fLPIVResult(fLPResult):
    """Result of :func:`fLPIV` (R class ``c("fLPIV", "fLP")``); works with
    :func:`fIRF` like an fLP fit."""

    Fstat_fs: pd.DataFrame = None
    rsqr_fs: pd.DataFrame = None
    endog: str = ""
    ctrl_vars: list = field(default_factory=list)
    instrument_vars: list = field(default_factory=list)
    nw_lags_iv: int = 0
    instruments: str = ""

    def __repr__(self) -> str:
        n = frame_values(self.nobs)
        nobs = (str(int(n.flat[0])) if np.unique(n).size == 1 else
                f"{int(n.min())} to {int(n.max())} (varies by horizon"
                + (" and outcome)" if n.shape[1] > 1 else ")"))
        hac = (f"fixed = {self.nw_lags_iv} (vce(hac nw {self.nw_lags_iv}))"
               if self.nw_lags_iv > 0 else "horizon-varying = h (just-identified rule)")
        lines = ["", "Local Projections — IV (fLPIV)", "-" * 45,
                 f"Original formula :  {self.formula_orig}",
                 f"Expanded formula :  {self.formula}",
                 f"Instruments      :  {self.instruments}",
                 f"Endogenous       :  {self.endog}",
                 "Controls         :  " + (", ".join(self.ctrl_vars) or "(none)"),
                 f"LHS variables    :  {', '.join(self.lhs_vars)}",
                 f"Horizons         : 0 to {int(self.horizons.max())}",
                 f"Cumulative       :  {str(self.cumulative).upper()}",
                 "Confidence       :  " + ", ".join(s + "%" for s in _fLP_format_conf(self.conf)),
                 f"HAC bandwidth    :  {hac}"]
        if self.nw_prewhite:
            lines.append("Prewhitening     :  VAR(1) (Andrews-Monahan)")
        lines += [f"Observations     :  {nobs}", "", f"IRF (endog = '{self.endog}'):",
                  self.irfs.round(4).to_string()]
        Fs = frame_values(self.Fstat_fs)
        shared = all(np.allclose(Fs[:, j], Fs[:, 0]) for j in range(Fs.shape[1]))
        for j in ([0] if shared else range(Fs.shape[1])):
            lbl = "" if shared else f" [{self.lhs_vars[j]}]"
            lines.append(f"\nFirst-stage F{lbl} (h = 0..H):  "
                         + ", ".join(str(round(v, 2)) for v in Fs[:, j]))
        return "\n".join(lines)


def fLPIV(formula: str, instruments: str, data: pd.DataFrame, endog: str | None = None,
          horizons=12, conf=90, nw_lags_iv: int | None = None, nw_prewhite: bool = False,
          cumulative: bool = True, shock_size: str = "unit", n_threads: int = 0,
          macros: Mapping[str, Any] | None = None) -> fLPIVResult:
    """LP-IV: at each horizon, 2SLS of the outcome on the endogenous
    treatment ``endog`` instrumented by ``instruments`` (a one-sided
    formula string such as ``"~ l(z, 0:6)"``), with the other RHS terms as
    controls. Same arguments and defaults as ``fLPIV()`` in R."""
    env = _fLP_caller_env()
    if macros:
        env.update(macros)
    if shock_size is None:
        shock_size = "unit"
    if shock_size not in ("unit", "sd"):
        raise ValueError("fLPIV: 'shock_size' must be \"unit\" or \"sd\".")
    if endog is None:
        raise ValueError("fLPIV: 'endog' is required (name of the endogenous treatment RHS term).")
    if not isinstance(endog, str):
        raise ValueError("fLPIV: 'endog' must be a single character string.")
    if not isinstance(instruments, str) or not instruments.strip().startswith("~"):
        raise ValueError("fLPIV: 'instruments' must be a one-sided formula, e.g. ~ l(z, 0:6).")

    H = _fLP_validate_horizon_max(horizons)
    conf = _fLP_validate_conf_vector(conf)
    data = as_frame(data, "fLPIV")

    lhs_vars, rhs_vars, data, fmla_full = _fLP_parse(formula, data, env, "fLPIV")
    _, iv_vars, data, iv_exp = _fLP_parse("__iv__ " + instruments.strip(), data, env, "fLPIV")
    iv_full = "~" + iv_exp.split("~", 1)[1]
    if not iv_vars:
        raise ValueError("fLPIV: 'instruments' must contribute at least one instrument.")

    if endog not in rhs_vars:
        raise ValueError(f"fLPIV: endogenous treatment '{endog}' not on the RHS. "
                         f"RHS terms: {', '.join(rhs_vars)}")
    ctrl_vars = [v for v in rhs_vars if v != endog]
    x_vars = list(dict.fromkeys([endog] + ctrl_vars + iv_vars))
    miss = [v for v in lhs_vars + x_vars if v not in data.columns]
    if miss:
        raise ValueError(f"fLPIV: variable(s) not in data: {', '.join(dict.fromkeys(miss))}")
    if not isinstance(cumulative, (bool, np.bool_)):
        raise ValueError("fLPIV: 'cumulative' must be TRUE or FALSE.")

    samp = _fLP_estimation_sample(data, x_vars, lhs_vars, H, bool(cumulative), "fLPIV")
    non_num = [c for f in (samp["X"], samp["Y"]) for c in f.columns
               if not pd.api.types.is_numeric_dtype(f[c])]
    if non_num:
        raise ValueError("fLPIV: all variables must be numeric. Non-numeric: "
                         + ", ".join(dict.fromkeys(non_num)))
    raw = samp["X"]
    Y = num_mat(samp["Y"], lhs_vars)
    D = np.ascontiguousarray(num_col(raw, endog))
    Z = num_mat(raw, iv_vars)
    C = num_mat(raw, ctrl_vars)
    Y_pre = None if samp["pre"] is None else num_mat(samp["pre"], lhs_vars)
    T_eff = len(raw)

    if nw_lags_iv is None:
        nw_lags_iv = max(0, Z.shape[1] - 1)          # toolbox default
    else:
        nw_lags_iv = _fLP_validate_scalar_int(nw_lags_iv, "nw_lags_iv")
    if not isinstance(nw_prewhite, (bool, np.bool_)):
        raise ValueError("fLPIV: 'nw_prewhite' must be TRUE or FALSE.")
    n_threads = _fLP_validate_scalar_int(n_threads, "n_threads")

    nobs = _fLP_horizon_nobs(Y, Y_pre, T_eff, H, bool(cumulative))
    _fLP_check_nobs(nobs, C.shape[1] + Z.shape[1] + 3, lhs_vars, "fLPIV")

    res = _core.fLPIV_cpp(Y, D, Z, C, H, conf[0] / 100.0, int(nw_lags_iv),
                          cumulative=bool(cumulative), n_threads=n_threads, verbose=False,
                          Y_pre=Y_pre, nw_prewhite=bool(nw_prewhite))
    irfs, se = res["irfs"], res["irfs_se"]
    if shock_size == "sd":
        d_norm = float(np.std(D, ddof=1)) if D.size > 1 else float("nan")
        if not math.isfinite(d_norm) or d_norm <= 0:
            raise ValueError('fLPIV: shock_size = "sd" requires a treatment with positive variance.')
        irfs, se = irfs * d_norm, se * d_norm

    h_seq = np.arange(H + 1)
    frame = lambda a: mat_frame(a, lhs_vars, "horizon", h_seq)   # noqa: E731
    irfs_df, se_df = frame(irfs), frame(se)

    def band(level):
        q = _core.qnorm(0.5 * (1 + level / 100))
        return frame(irfs + q * se), frame(irfs - q * se)

    if len(conf) == 1:
        upper, lower = band(conf[0])
    else:
        keys = _fLP_format_conf(conf)
        bl = [band(c) for c in conf]
        upper = {k: b[0] for k, b in zip(keys, bl)}
        lower = {k: b[1] for k, b in zip(keys, bl)}

    return fLPIVResult(
        irfs=irfs_df, irfs_se=se_df, irfs_upper=upper, irfs_lower=lower,
        nobs=frame(res["nobs"].astype(int)), lhs_vars=lhs_vars, rhs_vars=rhs_vars,
        shock=endog, horizons=h_seq, conf=conf, nw_lags=int(nw_lags_iv), nw_offset=0,
        nw_prewhite=bool(nw_prewhite), store_full=False, cumulative=bool(cumulative),
        shock_size=shock_size, n_threads=n_threads, formula=fmla_full,
        formula_orig=formula, Fstat_fs=frame(res["Fstat_fs"]),
        rsqr_fs=frame(res["rsqr_fs"]), endog=endog, ctrl_vars=ctrl_vars,
        instrument_vars=iv_vars, nw_lags_iv=int(nw_lags_iv), instruments=iv_full)
