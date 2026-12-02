"""fPlotVarDec.py — forecast error variance decomposition as stacked areas.
Python twin of R/fPlotVarDec.R, drawn with plotnine.

    fevd = tm.fFEVDChol(irf)["fevd"]                       # N x N x H
    tm.fPlotVarDec(fevd, ["GDP", "P", "R"], ["s1", "s2", "s3"])
    tm.fPlotVarDec(tm.fFEVDChol(irf, shock=2)["fevd"], ["GDP", "P", "R"], "s2")
"""

from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = ["fPlotVarDec"]


def fPlotVarDec(fevd, varnames, shocknames, return_df: bool = False):
    """``fevd``: N x N_shocks x H array (all shocks) or N x H matrix (one
    shock, shown against "Other Shocks"). Same arguments as R;
    ``return_df=True`` gives the long table (horizon, variable, shock, value)."""
    fevd = np.asarray(fevd)
    if not np.issubdtype(fevd.dtype, np.number):
        raise ValueError("fevd must be a numeric array or matrix")
    if isinstance(varnames, str) or not all(isinstance(v, str) for v in varnames):
        raise ValueError("varnames must be a character vector")
    shocknames = [shocknames] if isinstance(shocknames, str) else list(shocknames)
    if not all(isinstance(v, str) for v in shocknames):
        raise ValueError("shocknames must be a character vector")
    varnames = list(varnames)

    if fevd.ndim == 3:
        N, n_shocks, H = fevd.shape
        multiple = True
        if len(varnames) != N:
            raise ValueError(f"Length of varnames ({len(varnames)}) must equal first "
                             f"dimension of fevd ({N})")
        if len(shocknames) != n_shocks:
            raise ValueError(f"Length of shocknames ({len(shocknames)}) must equal second "
                             f"dimension of fevd ({n_shocks})")
        cols = shocknames
    elif fevd.ndim == 2:
        N, H = fevd.shape
        multiple = False
        if len(varnames) != N:
            raise ValueError(f"Length of varnames ({len(varnames)}) must equal first "
                             f"dimension of fevd ({N})")
        if len(shocknames) != 1:
            raise ValueError("For 2D fevd, shocknames must be a single character string")
        cols = shocknames + ["Other Shocks"]
    else:
        raise ValueError("fevd must be a 2D matrix or 3D array")

    parts = []
    for i in range(N):
        block = fevd[i].T if multiple else np.column_stack([fevd[i], 1 - fevd[i]])
        k = len(cols)
        parts.append(pd.DataFrame({"horizon": np.repeat(np.arange(H), k),
                                   "variable": varnames[i],
                                   "shock": np.tile(cols, H),
                                   "value": block.ravel()}))
    df = pd.concat(parts, ignore_index=True)
    df["variable"] = pd.Categorical(df["variable"], categories=varnames)
    df["shock"] = pd.Categorical(df["shock"], categories=shocknames if multiple
                                 else ["Other Shocks"] + shocknames)
    if return_df:
        return df

    import plotnine as p9
    return (p9.ggplot(df, p9.aes(x="horizon", y="value", fill="shock"))
            + p9.geom_area()
            + p9.facet_wrap("variable", nrow=1)
            + p9.coord_cartesian(ylim=(0, 1))
            + p9.labs(y="% FEVD", x="Horizon", fill="Shock"))
