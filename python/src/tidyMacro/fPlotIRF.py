"""fPlotIRF.py — one plot function for impulse responses. Python twin of
R/fPlotIRF.R, drawn with plotnine (the ggplot2 grammar in Python).

    fPlotIRF(fit)                                  one result
    fPlotIRF(Cholesky=irf_chol, LP=lp_fit)         several results, one colour each
    fPlotIRF(lp_fit, return_data=True)             the tidy data (fIRF format)

Each result is converted with :func:`tidyMacro.fIRF`.
"""

from __future__ import annotations

import difflib

import numpy as np
import pandas as pd

from .fIRF import _fIRF_is_fIRF, _fIRF_new, _fIRF_scale, fIRF

__all__ = ["fPlotIRF"]

_fPlotIRF_palette = ["#910048", "#407EC9", "#FF8200", "#00B0B9", "#001E60",
                     "#78BE20", "#8031A7", "#F2A900"]

_KNOWN = ["bands", "varnames", "shocknames", "cumulate", "conf", "shock",
          "variables", "scale", "colors", "ribbon_fill", "line_color",
          "ribbon_alpha", "zero_line_color", "facet_scales", "facet_ncol",
          "return_data"]


def fPlotIRF(*results, bands=None, varnames=None, shocknames=None, cumulate=None,
             conf=None, normalize=None, shock=None, variables=None, scale=1,
             colors=None, ribbon_fill="#407EC9", line_color="#910048",
             ribbon_alpha=None, zero_line_color="#707372", facet_scales="free",
             facet_ncol=None, return_data=False, **named_results):
    """Plot impulse responses with confidence bands.

    Same arguments as ``fPlotIRF()`` in R. Results passed by keyword are
    labelled by the keyword (``fPlotIRF(Cholesky=irf, LP=fit)``). Returns a
    plotnine ``ggplot`` (or the fIRF table with ``return_data=True``).
    """
    objs = [(None, r) for r in results] + list(named_results.items())
    if not objs:
        raise ValueError("fPlotIRF: supply at least one result.")
    _fPlotIRF_check_names([k for k, _ in objs if k])
    conv = {k: v for k, v in dict(varnames=varnames, shocknames=shocknames,
                                  cumulate=cumulate, conf=conf).items() if v is not None}
    if normalize is not None:
        # fIRF() returns only the normalised shock: `shock` names it here
        # instead of selecting among several.
        if isinstance(normalize, dict) and normalize.get("shock") is None \
                and shock is not None and np.atleast_1d(shock).size == 1:
            normalize = {**normalize, "shock": np.atleast_1d(shock)[0].item()
                         if hasattr(np.atleast_1d(shock)[0], "item") else np.atleast_1d(shock)[0]}
        conv["normalize"] = normalize
        shock = None
    rebuild_only = [k for k in conv if k not in ("varnames", "shocknames")]
    if bands is not None:
        if len(objs) > 1:
            raise ValueError(
                "fPlotIRF: `bands` applies to one result only. With several results "
                "attach the bands to each one first, e.g.\n"
                "  fPlotIRF(Standard=fIRF(point, bands=boot_a),\n"
                "           Corrected=fIRF(point, bands=boot_b))")
        conv["bands"] = bands

    parts = []
    for k, (lab, x) in enumerate(objs, start=1):
        if _fIRF_is_fIRF(x):
            if rebuild_only:
                raise ValueError(f"fPlotIRF: {', '.join(rebuild_only)} cannot be applied to a "
                                 "result that fIRF() already built; pass them to fIRF() instead.")
            x = _fPlotIRF_relabel(x, varnames, shocknames)
        else:
            x = fIRF(x, **conv)
        x = x.copy()
        if lab:
            x["model"] = lab
        elif x["model"].isna().any():
            x.loc[x["model"].isna(), "model"] = "" if len(objs) == 1 else f"Model {k}"
        parts.append(_fPlotIRF_pick_shock(x, shock))
    d = _fIRF_new(pd.concat(parts, ignore_index=True))

    if variables is not None:
        variables = list(np.atleast_1d(variables))
        miss = [v for v in variables if v not in set(d["variable"])]
        if miss:
            raise ValueError(f"fPlotIRF: variable(s) not found: {', '.join(miss)}")
        d = _fIRF_new(d[d["variable"].isin(variables)])
    d = _fIRF_scale(d, scale)

    if return_data:
        return d
    return _fPlotIRF_draw(d, colors, ribbon_fill, line_color, ribbon_alpha,
                          zero_line_color, facet_scales, facet_ncol)


# ---------------------------------------------------------------------------
# helpers (R: .fPlotIRF_*)
# ---------------------------------------------------------------------------
def _fPlotIRF_pick_shock(x: pd.DataFrame, shock) -> pd.DataFrame:
    if shock is None:
        return x
    sh = list(dict.fromkeys(x["shock"]))
    shock = list(np.atleast_1d(shock))
    if all(isinstance(s, (int, np.integer)) for s in shock):
        if any(s < 1 or s > len(sh) for s in shock):
            raise ValueError(f"fPlotIRF: shock must be between 1 and {len(sh)}.")
        keep = [sh[s - 1] for s in shock]
    else:
        miss = [s for s in shock if s not in sh]
        if miss:
            raise ValueError(f"fPlotIRF: shock(s) not found: {', '.join(map(str, miss))} "
                             f"(available: {', '.join(sh)}).")
        keep = shock
    x = x[x["shock"].isin(keep)]
    order = x["shock"].map({s: i for i, s in enumerate(keep)})
    return x.iloc[np.argsort(order.to_numpy(), kind="stable")]


def _fPlotIRF_band_levels(band: pd.Series) -> list[str]:
    lev = list(dict.fromkeys(band.dropna()))
    num = {}
    for b in lev:
        try:
            num[b] = float(str(b).rstrip("%"))
        except ValueError:
            pass
    labelled = [b for b in lev if b not in num]
    return labelled + sorted(num, key=lambda b: -num[b])


def _fPlotIRF_alphas(alpha, k: int, multi: bool = False) -> list[float]:
    if alpha is None:
        lo, hi = (0.12, 0.22) if multi else (0.20, 0.35)
        return [lo] if k == 1 else list(np.linspace(lo, hi, k))
    alpha = list(np.atleast_1d(alpha))
    if len(alpha) == k:
        return alpha
    if len(alpha) == 1:
        a = alpha[0]
        return [a + i * min(a, (1 - a) / k) for i in range(k)]
    raise ValueError(f"fPlotIRF: `ribbon_alpha` must have length 1 or {k}.")


def _fPlotIRF_pretty(lo: float, hi: float, n: int = 5) -> np.ndarray:
    """R's pretty(): breaks at 1, 2 or 5 x 10^k covering [lo, hi]."""
    dx = hi - lo
    if not np.isfinite(dx) or dx <= 0:
        return np.array([lo])
    cell = dx / n
    U = 10.0 ** np.floor(np.log10(cell))
    unit, h, h5 = U, 1.5, 0.5 + 1.5 * 1.5
    if 2 * U - cell < h * (cell - unit):
        unit = 2 * U
        if 5 * U - cell < h5 * (cell - unit):
            unit = 5 * U
            if 10 * U - cell < h * (cell - unit):
                unit = 10 * U
    start = np.floor(lo / unit + 1e-7) * unit
    end = np.ceil(hi / unit - 1e-7) * unit
    return np.arange(start, end + unit / 2, unit)


def _fPlotIRF_breaks(lim):
    """Integer horizon breaks: unique(round(pretty(lim))) as in R."""
    return np.unique(np.round(_fPlotIRF_pretty(*lim))).tolist()


def _fPlotIRF_draw(d, colors, ribbon_fill, line_color, ribbon_alpha,
                   zero_line_color, facet_scales, facet_ncol):
    import plotnine as p9

    d = d.copy()
    for col in ("model", "variable", "shock"):
        d[col] = pd.Categorical(d[col], categories=list(dict.fromkeys(d[col])))
    models = list(d["model"].cat.categories)
    multi = len(models) > 1
    if multi:
        pal = list(colors) if colors is not None else _fPlotIRF_palette
        pal = [pal[i % len(pal)] for i in range(len(models))]
        fill_values = line_values = dict(zip(models, pal))
    else:
        fills = (list(ribbon_fill.values()) if isinstance(ribbon_fill, dict) else list(np.atleast_1d(ribbon_fill)))
        fill_values = {models[0]: fills[0]}
        line_values = {models[0]: line_color}

    band_levels = _fPlotIRF_band_levels(d["band"])
    bands = d[d["band"].notna()].copy()

    fills = (list(ribbon_fill.values()) if isinstance(ribbon_fill, dict) else list(np.atleast_1d(ribbon_fill)))
    by_band = (not multi) and len(fills) > 1 and len(bands) > 0
    if by_band:
        if isinstance(ribbon_fill, dict):
            miss = [b for b in band_levels if b not in ribbon_fill]
            if miss:
                raise ValueError(f"fPlotIRF: `ribbon_fill` has no colour for: {', '.join(miss)}")
            fill_values = {b: ribbon_fill[b] for b in band_levels}
        else:
            if len(fills) != len(band_levels):
                raise ValueError("fPlotIRF: `ribbon_fill` needs one colour per band "
                                 f"({', '.join(band_levels)}).")
            fill_values = dict(zip(band_levels, fills))

    lines = d.drop_duplicates(["model", "shock", "variable", "horizon"])

    p = p9.ggplot(mapping=p9.aes(x="horizon"))
    if len(bands):
        bands["band"] = pd.Categorical(bands["band"], categories=band_levels)
        bands["grp"] = bands["model"].astype(str) + "::" + bands["band"].astype(str)
        alphas = dict(zip(band_levels, _fPlotIRF_alphas(ribbon_alpha, len(band_levels), multi)))
        show_alpha = len(band_levels) > 1 and not by_band
        p = (p
             + p9.geom_ribbon(data=bands,
                              mapping=p9.aes(ymin="lower", ymax="upper",
                                             fill="band" if by_band else "model",
                                             alpha="band", group="grp"),
                              color="none")
             + p9.scale_alpha_manual(
                 values=alphas, name=" ",
                 guide=p9.guide_legend(override_aes={
                     "fill": "#666666" if multi else fills[0]}) if show_alpha else None))
    p = (p
         + p9.geom_line(data=lines, mapping=p9.aes(y="point", color="model"), size=0.8)
         + p9.geom_hline(yintercept=0, color=zero_line_color, linetype="dashed", size=0.6)
         + p9.scale_fill_manual(values=fill_values, name=" ",
                                guide=p9.guide_legend() if (multi or by_band) else None)
         + p9.scale_color_manual(values=line_values, name=" ",
                                 guide=p9.guide_legend() if multi else None))

    one_shock = all(g["shock"].nunique() == 1
                    for _, g in d.groupby("model", observed=True))
    n_var = len(d["variable"].cat.categories)
    if one_shock:
        ncol = facet_ncol if facet_ncol is not None else int(np.ceil(np.sqrt(n_var)))
        p = p + p9.facet_wrap("variable", scales=facet_scales, ncol=ncol)
    else:
        ncol = facet_ncol if facet_ncol is not None else n_var
        p = p + p9.facet_wrap(["shock", "variable"], scales=facet_scales, ncol=ncol)
    return (p
            + p9.scale_x_continuous(breaks=_fPlotIRF_breaks)
            + p9.labs(x="Horizon", y=""))


def _fPlotIRF_relabel(x: pd.DataFrame, varnames, shocknames) -> pd.DataFrame:
    def swap(col, new, what):
        old = list(dict.fromkeys(col))
        new = [str(v) for v in np.atleast_1d(new)]
        if len(new) != len(old):
            raise ValueError(f"fPlotIRF: `{what}` must have length {len(old)}, to match "
                             f"the {what} in the result.")
        return col.map(dict(zip(old, new)))
    x = x.copy()
    if varnames is not None:
        x["variable"] = swap(x["variable"], varnames, "varnames")
    if shocknames is not None:
        x["shock"] = swap(x["shock"], shocknames, "shocknames")
    return _fIRF_new(x)


def _fPlotIRF_check_names(labs) -> None:
    """A misspelled option would otherwise become a model label."""
    known_l = [k.lower() for k in _KNOWN]
    for nm in labs:
        hit = [k for k in _KNOWN if k.lower() == nm.lower()]
        if not hit:
            close = difflib.get_close_matches(nm.lower(), known_l, n=1, cutoff=0.8)
            hit = [_KNOWN[known_l.index(close[0])]] if close else []
        if hit:
            raise ValueError(f"fPlotIRF: '{nm}' is not an argument of fPlotIRF(); did you "
                             f"mean '{hit[0]}'? Named arguments that are not options become "
                             "model labels.")
