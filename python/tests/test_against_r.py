"""Cross-language check: Python results must equal the R package's.

The reference inputs and outputs in tests/reference/ were written by
tools/make_baseline.R from the CRAN version of tidyMacro (1.1.2). Each case
in tests/testthat/helper-baseline-cases.R has a twin below that makes the
same call in Python.

Tolerance: R and Python run the same C++ code, but R links R's BLAS/LAPACK
and Python links OpenBLAS, so the last few bits can differ.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import tidyMacro as tm

REF = Path(__file__).parent / "reference"
RTOL, ATOL = 1e-9, 1e-11
# exact float parsing: needs `float_precision` before pandas 3 (deprecated there)
EXACT_FLOATS = ({"float_precision": "round_trip"}
                if int(pd.__version__.split(".")[0]) < 3 else {})


# ---------------------------------------------------------------------------
# reference loader
# ---------------------------------------------------------------------------
def load_case(name: str) -> dict:
    d = REF / name
    out = {}
    for e in json.loads((d / "manifest.json").read_text()):
        if e["type"] == "data.frame":
            v = pd.read_csv(d / e["file"], **EXACT_FLOATS)
        elif e["type"] in ("character", "logical"):
            v = e["value"]
        else:
            dt = "<f8" if e["type"] == "float64" else "<i4"
            v = np.fromfile(d / e["file"], dtype=dt).reshape(e["dim"], order="F")
        out[e["path"]] = v
    return out


def _np(x):
    """Numbers of a result (pandas frames/series -> numpy)."""
    if isinstance(x, (pd.DataFrame, pd.Series)):
        return x.to_numpy(dtype=float, na_value=np.nan)
    return x


def close(py, r, what="", rtol=RTOL, atol=ATOL):
    py, r = _np(py), _np(r)
    py = np.asarray(py, dtype=float)
    r = np.asarray(r, dtype=float)
    if r.ndim == 1 and py.ndim == 2 and 1 in py.shape:
        py = py.ravel(order="F")
    if py.ndim == 1 and r.ndim == 2 and 1 in r.shape:     # arma::vec -> N x 1 in R
        r = r.ravel(order="F")
    if py.size == 1 and r.size == 1:                      # R scalars are length-1 vectors
        py, r = py.reshape(()), r.reshape(())
    assert py.shape == r.shape, f"{what}: shape {py.shape} vs R {r.shape}"
    np.testing.assert_allclose(py, r, rtol=rtol, atol=atol, err_msg=what)


def scalar(x):
    return np.asarray(x).ravel()[0]


# ---------------------------------------------------------------------------
# utilities and VAR
# ---------------------------------------------------------------------------
def test_lag_matrix():
    c = load_case("lag_matrix")
    close(tm.fLagMakerMatrix(c["inputs/y"], int(scalar(c["inputs/p"]))), c["output"])


@pytest.mark.parametrize("name", ["var_p2_c1", "var_p4_c0", "var_exog", "var_gali"])
def test_var(name):
    c = load_case(name)
    ex = c.get("inputs/exog")
    v = tm.fVAR(c["inputs/y"], int(scalar(c["inputs/p"])), int(scalar(c["inputs/c"])), ex)
    for k in ("beta", "residuals", "sigma"):
        close(v[k], c[f"output/{k}"], f"{name}:{k}")
    for k in ("p", "c", "n_exog"):
        assert v[k] == scalar(c[f"output/{k}"])


def _var_from(c):
    return tm.fVAR(c["inputs/y"], int(scalar(c["inputs/p"])), int(scalar(c["inputs/c"])))


def test_wold_irf():
    c = load_case("wold_irf")
    w = tm.fWoldIRF(_var_from(c), int(scalar(c["inputs/horizon"])))
    close(w, c["output"])


def test_chol_irf():
    c = load_case("chol_irf")
    v = _var_from(c)
    w = tm.fWoldIRF(v, int(scalar(c["inputs/horizon"])))
    S = np.linalg.cholesky(v["sigma"])          # = t(chol(sigma)) in R
    close(S, c["inputs/S"], "S")
    close(tm.fCholeskyIRF(w, S), c["output"])


@pytest.mark.parametrize("name", ["fevd_full", "fevd_shock2"])
def test_fevd(name):
    c = load_case(name)
    r = tm.fFEVDChol(c["inputs/chol_irf"], int(scalar(c["inputs/shock"])))
    close(r["fevd"], c["output/fevd"])


# ---------------------------------------------------------------------------
# LP engine (matrix level)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("name", ["lp_engine_basic", "lp_engine_full_prewhite",
                                  "lp_engine_cumulative_pre", "lp_engine_na_leads"])
def test_lp_engine(name):
    c = load_case(name)
    i = {k[len("inputs/"):]: v for k, v in c.items() if k.startswith("inputs/")}
    kw = {}
    for k in ("store_full", "cumulative", "nw_prewhite"):
        if k in i:
            kw[k] = bool(scalar(i[k]))
    if "nw_offset" in i:
        kw["nw_offset"] = int(scalar(i["nw_offset"]))
    if "Y_pre" in i:
        kw["Y_pre"] = np.asfortranarray(i["Y_pre"])
    r = tm._core.fLP_cpp(np.asfortranarray(i["Y"]), np.asfortranarray(i["X"]),
                         int(scalar(i["H"])), int(scalar(i["shock_col"])),
                         float(scalar(i["conf_level"])), int(scalar(i["nw_lags_base"])),
                         n_threads=2, **kw)
    for k in ("irfs", "irfs_upper", "irfs_lower", "irfs_se", "nobs"):
        close(r[k], c[f"output/{k}"], f"{name}:{k}")
    if kw.get("store_full"):
        for h, (b, s) in enumerate(zip(r["betas"], r["ses"])):
            close(b, c[f"output/betas/{h + 1}"], f"{name}:betas[{h}]")
            close(s, c[f"output/ses/{h + 1}"], f"{name}:ses[{h}]")


# ---------------------------------------------------------------------------
# LP user level: same formula, same data, same call as in R
# ---------------------------------------------------------------------------
def _check_flp(fit, c, name):
    close(fit.irfs, c["output/irfs"], f"{name}:irfs")
    close(fit.irfs_se, c["output/irfs_se"], f"{name}:irfs_se")
    close(fit.nobs, c["output/nobs"], f"{name}:nobs")
    assert fit.nw_lags == scalar(c["output/nw_lags"])
    assert fit.rhs_vars == list(np.atleast_1d(c["output/rhs_vars"]))
    assert fit.lhs_vars == list(np.atleast_1d(c["output/lhs_vars"]))
    if isinstance(fit.irfs_upper, dict):
        for k in fit.irfs_upper:
            close(fit.irfs_upper[k], c[f"output/irfs_upper/{k}"], f"{name}:upper{k}")
            close(fit.irfs_lower[k], c[f"output/irfs_lower/{k}"], f"{name}:lower{k}")
    else:
        close(fit.irfs_upper, c["output/irfs_upper"], f"{name}:upper")
        close(fit.irfs_lower, c["output/irfs_lower"], f"{name}:lower")


def test_flp_sim_lags():
    c = load_case("flp_sim_lags")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = tm.fLP("y ~ x + z + l(y, 1:2)", data=c["inputs/data"], horizons=8,
                     shock="x", conf=[68, 90], n_threads=2)
    _check_flp(fit, c, "flp_sim_lags")


def test_flp_jt_cumulative_sd():
    c = load_case("flp_jt_cumulative_sd")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = tm.fLP("c(dLogCPI, dLogGDP) ~ RRShock + l(dLogCPI, 1:3) + l(dSTIR, 1:2)",
                     data=c["inputs/data"], horizons=12, shock="RRShock",
                     cumulative=True, shock_size="sd", nw_offset=0, n_threads=2)
    _check_flp(fit, c, "flp_jt_cumulative_sd")


# ---------------------------------------------------------------------------
# shared error messages and quantile
# ---------------------------------------------------------------------------
def test_errors_match_r():
    y = np.random.default_rng(1).normal(size=(100, 2))
    with pytest.raises(RuntimeError, match=r"fVAR: 'p' must be at least 1, got 0\."):
        tm.fVAR(y, 0, 1)
    with pytest.raises(RuntimeError, match=r"conf_level must be in \(0, 1\)"):
        tm._core.fLP_cpp(y, y[:, :1], 3, 0, 1.5, 1)
    with pytest.raises(ValueError, match="not a fraction"):
        tm.fLP("y ~ x", pd.DataFrame({"y": y[:, 0], "x": y[:, 1]}), shock="x", conf=0.9)


def test_qnorm_is_r_qnorm():
    # R: sprintf("%.17g", qnorm(c(0.5 * (1 + c(68, 90, 95, 99) / 100), 1e-10)))
    r = [0.99445788320975348, 1.6448536269514715, 1.9599639845400536,
         2.5758293035488999, -6.3613409024040557]
    p = [0.5 * (1 + c / 100) for c in (68, 90, 95, 99)] + [1e-10]
    # Bit-identical on x86_64; on ARM (aarch64, Apple Silicon) the compiler's
    # fused multiply-add can move the tail branch (p = 1e-10) by one ulp.
    np.testing.assert_array_max_ulp(np.array([tm._core.qnorm(x) for x in p]),
                                    np.array(r), maxulp=2)


# ---------------------------------------------------------------------------
# slice 2: companion form, bands, bootstraps
# ---------------------------------------------------------------------------
def test_companion():
    c = load_case("companion")
    r = tm.fCompanionMatrix(c["inputs/beta"], 1, 2)
    close(r["comp"], c["output/comp"])
    assert r["N"] == scalar(c["output/N"])


def test_get_bands():
    c = load_case("get_bands")
    r = tm.fGetBands(c["inputs/bootirf"], float(scalar(c["inputs/conf"])))
    for k in ("upper", "lower", "median"):
        close(r[k], c[f"output/{k}"], k)


@pytest.mark.parametrize("name", ["boot_chol", "boot_chol_wild_exog", "boot_chol_corrected"])
def test_boot_bands_from_r_draws(name):
    """The band step is exact: Python's percentiles of R's draws = R's bands."""
    c = load_case(name)
    draws = c["output/bootchol"]                       # N x N x H x B
    N, _, H, B = draws.shape
    flat = draws.reshape((N * N * H, 1, B), order="F")
    ok = np.isfinite(flat).all(axis=(0, 1))
    conf, conf2 = np.asarray(c["output/conf"]).ravel()
    b1 = tm.fGetBands(flat[:, :, ok], conf)
    b2 = tm.fGetBands(flat[:, :, ok], conf2)
    close(b1["upper"].reshape((N, N, H), order="F"), c["output/upper"], "upper")
    close(b1["lower"].reshape((N, N, H), order="F"), c["output/lower"], "lower")
    close(b2["upper"].reshape((N, N, H), order="F"), c["output/upper2"], "upper2")
    close(b2["lower"].reshape((N, N, H), order="F"), c["output/lower2"], "lower2")


def test_boot_chol_matches_r_in_distribution():
    """Python and R draw different random numbers, so with 2000 draws the
    bands agree up to Monte Carlo error (a few % of the band width)."""
    c = load_case("boot_chol_large")
    v = tm.fVAR(c["inputs/y"], 4, 1)
    r = tm.fBootstrapChol(c["inputs/y"], v, 2000, 12, conf=90, conf2=68,
                          n_threads=2, seed=2026)
    w = c["output/upper"] - c["output/lower"]
    m = w > 1e-10                       # zero responses (above the diagonal)
    for k in ("upper", "lower", "upper2", "lower2"):
        assert np.all(r[k][~m] == 0)
        d = np.abs(r[k] - c[f"output/{k}"])[m] / w[m]
        assert d.max() < 0.15 and np.median(d) < 0.04, (k, d.max(), np.median(d))


def test_boot_chol_seed_and_threads():
    c = load_case("boot_chol")
    y = c["inputs/y"]
    v = tm.fVAR(y, 2, 1)
    a = tm.fBootstrapChol(y, v, 200, 12, seed=7, n_threads=1)
    b = tm.fBootstrapChol(y, v, 200, 12, seed=7, n_threads=2)
    d = tm.fBootstrapChol(y, v, 200, 12, seed=8, n_threads=2)
    np.testing.assert_array_equal(a["bootchol"], b["bootchol"])
    assert not np.array_equal(a["bootchol"], d["bootchol"])
    assert a["bootchol"].shape == (3, 3, 13, 200)
    assert a["boot_beta"].shape == (3, 7, 200)
    assert np.all(a["upper"] >= a["upper2"] - 1e-12)
    assert np.all(a["lower"] <= a["lower2"] + 1e-12)
    np.random.seed(5)
    e = tm.fBootstrapChol(y, v, 50, 4)
    np.random.seed(5)
    f = tm.fBootstrapChol(y, v, 50, 4)
    np.testing.assert_array_equal(e["bootchol"], f["bootchol"])


def test_boot_chol_corrected_and_exog():
    c = load_case("boot_chol_wild_exog")
    y, ex = c["inputs/y"], c["inputs/exog"]
    v = tm.fVAR(y, 2, 1, ex)
    r = tm.fBootstrapChol(y, v, 120, 10, conf=95, bootscheme="wild", exog=ex, seed=1)
    assert r["bootchol"].shape == (3, 3, 11, 120)
    with pytest.raises(RuntimeError, match="must provide the 'exog'"):
        tm.fBootstrapChol(y, v, 10, 4, seed=1)
    g = load_case("boot_chol_corrected")
    vg = tm.fVAR(g["inputs/y"], 4, 1)
    rc = tm.fBootstrapCholCorrected(g["inputs/y"], vg, 100, 150, 16, seed=3)
    assert rc["bootchol"].shape == (2, 2, 17, 150)
    assert np.isfinite(rc["upper"]).all()


@pytest.mark.parametrize("scheme", ["residual", "wild"])
def test_boot_var_draws_are_resampled_residuals(scheme):
    c = load_case("boot_var_residual")
    y = c["inputs/y"]
    v = tm.fVAR(y, 2, 1)
    r = tm.fBootstrapVAR(y, v, scheme, seed=11)
    yn = r["ynext"]
    np.testing.assert_array_equal(yn[:2], y[:2])            # first p rows kept
    X = np.hstack([np.ones((len(yn) - 2, 1)), tm.fLagMakerMatrix(yn, 2)])
    shocks = yn[2:] - X @ v["beta"]                          # implied shocks
    res = v["residuals"]
    if scheme == "residual":
        d = np.abs(shocks[:, None, :] - res[None, :, :]).max(axis=2).min(axis=1)
        assert d.max() < 1e-9
    else:
        np.testing.assert_allclose(shocks, res * r["rademacher"].reshape(-1, 1), atol=1e-9)
        assert set(np.unique(r["rademacher"])) <= {-1.0, 1.0}


# ---------------------------------------------------------------------------
# tidy IRF tables (fIRF / fPlotIRF(return_data = TRUE))
# ---------------------------------------------------------------------------
def _strs(col):
    return [("" if (v is None or v != v) else str(v)) for v in col]


def _same_table(py: pd.DataFrame, r: pd.DataFrame, what: str):
    assert isinstance(py, pd.DataFrame), what
    assert list(py.columns) == list(r.columns), what
    assert len(py) == len(r), what
    for col in ("shock", "variable", "band"):
        assert _strs(py[col]) == _strs(r[col]), f"{what}:{col}"
    np.testing.assert_array_equal(py["horizon"].to_numpy(), r["horizon"].to_numpy())
    for col in ("point", "lower", "upper"):
        close(py[col], r[col], f"{what}:{col}")


def test_firf_chol():
    c = load_case("firf_chol")
    bands = {k: c[f"inputs/{k}"] for k in ("upper", "lower", "upper2", "lower2", "conf")}
    d = tm.fIRF(c["inputs/point"], bands=bands, varnames=["a", "b", "c"],
                cumulate="b", scale=[1, 2, -1])
    _same_table(d, c["output"], "firf_chol")
    assert (d["lower"] <= d["upper"]).all()


def test_firf_lp_and_plot():
    c = load_case("firf_lp")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = tm.fLP("c(y, y2) ~ x + z + l(y, 1:2)", data=c["inputs/data"], horizons=8,
                   shock="x", conf=[68, 90], n_threads=2)
    d = tm.fPlotIRF(LP=f, return_data=True)
    r = c["output"]
    assert (d["model"] == "LP").all() and (r["model"] == "LP").all()
    _same_table(d, r, "firf_lp")
    p = tm.fPlotIRF(LP=f)                       # builds a plotnine figure
    assert type(p).__name__ == "ggplot"
    with pytest.raises(ValueError, match="did you mean 'scale'"):
        tm.fPlotIRF(f, Scale=2)


# ---------------------------------------------------------------------------
# slice 3: Blanchard-Quah, LR-max, Uhlig max-share
# ---------------------------------------------------------------------------
def _wold(c, horizon_key="horizon"):
    v = _var_from(c)
    return v, tm.fWoldIRF(v, int(scalar(c[f"inputs/{horizon_key}"])))


def test_bq_irf():
    c = load_case("bq_irf")
    _, w = _wold(c)
    close(tm.fBQIRF(w, c["inputs/K"]), c["output/plain"], "plain")
    close(tm.fBQIRF(w, c["inputs/K"], scaling=[1, 1]), c["output/scaled"], "scaled")
    with pytest.raises(RuntimeError, match="variable index in 'scaling' is out of range"):
        tm.fBQIRF(w, c["inputs/K"], scaling=[5, 1])


def test_max_and_uhlig_point():
    c = load_case("max_irf")
    _, w = _wold(c)
    close(tm.fMaxIRF(w, c["inputs/S"], 2), c["output"], "fMaxIRF")
    u = load_case("uhlig")
    _, wu = _wold(u)
    close(tm.fUhligMaxShare(wu, u["inputs/S"], 1), u["output/share"], "share")
    close(tm.fUhligIRF(wu, u["inputs/S"], 1), u["output/irf"], "fUhligIRF")
    with pytest.raises(RuntimeError, match="'var_idx' is out of range"):
        tm.fMaxIRF(w, c["inputs/S"], 9)
    with pytest.raises(RuntimeError, match="'idx' is out of range"):
        tm.fUhligIRF(wu, u["inputs/S"], 0)


@pytest.mark.parametrize("name,draws,dims", [
    ("boot_bq", "bootbq", 3), ("boot_max", "bootmax", 2),
    ("boot_max_corrected", "bootmax", 2), ("boot_uhlig", "bootuhlig", 2),
    ("boot_uhlig_corrected", "bootuhlig", 2)])
def test_slice3_bands_from_r_draws(name, draws, dims):
    """Band step exact: Python's percentiles of R's draws = R's bands."""
    c = load_case(name)
    d = c[f"output/{draws}"]
    B = d.shape[-1]
    shape = d.shape[:-1]
    flat = d.reshape((int(np.prod(shape)), 1, B), order="F")
    ok = np.isfinite(flat).all(axis=(0, 1))
    conf, conf2 = np.asarray(c["output/conf"]).ravel()
    b1 = tm.fGetBands(flat[:, :, ok], conf)
    b2 = tm.fGetBands(flat[:, :, ok], conf2)
    for k, b, src in (("upper", b1, "upper"), ("lower", b1, "lower"),
                      ("upper2", b2, "upper"), ("lower2", b2, "lower")):
        close(b[src].reshape(shape, order="F"), c[f"output/{k}"], f"{name}:{k}")


def test_slice3_draws_match_r_in_distribution():
    g = load_case("boot_bq_large")
    vg = tm.fVAR(g["inputs/y"], 4, 1)
    rb = tm.fBootstrapBQ(g["inputs/y"], vg, 2000, 16, cumulate=[1], n_threads=2, seed=11)
    s = load_case("boot_uhlig_large")
    vs = tm.fVAR(s["inputs/y"], 2, 1)
    ru = tm.fBootstrapUhlig(s["inputs/y"], vs, 2000, 12, 1, n_threads=2, seed=12)
    for r, c, nm in ((rb, g, "BQ"), (ru, s, "Uhlig")):
        w = c["output/upper"] - c["output/lower"]
        m = w > 1e-10
        for k in ("upper", "lower", "upper2", "lower2"):
            d = np.abs(r[k] - c[f"output/{k}"])[m] / w[m]
            assert d.max() < 0.2 and np.median(d) < 0.05, (nm, k, d.max(), np.median(d))


def test_slice3_python_api():
    c = load_case("boot_max")
    y = c["inputs/y"]
    v = tm.fVAR(y, 2, 1)
    a = tm.fBootstrapMax(y, v, 100, 12, 2, cumulate=2, seed=3, n_threads=1)
    b = tm.fBootstrapMax(y, v, 100, 12, 2, cumulate=2, seed=3, n_threads=2)
    np.testing.assert_array_equal(a["bootmax"], b["bootmax"])
    assert a["bootmax"].shape == (3, 13, 100)
    mc = tm.fBootstrapMaxCorrected(y, v, 40, 60, 12, 2, scaling=(2, 0.5), seed=4)
    np.testing.assert_allclose(mc["upper"][1, 0], 0.5)      # impact fixed by scaling
    uc = tm.fBootstrapUhligCorrected(y, v, 40, 60, 12, 1, seed=5)
    assert uc["bootuhlig"].shape == (3, 13, 60)
    bq = tm.fBootstrapBQ(y, v, 50, 8, seed=6)
    assert bq["bootbq"].shape == (3, 3, 9, 50)
    with pytest.raises(RuntimeError, match="'cumulate' contains an out-of-range"):
        tm.fBootstrapUhlig(y, v, 10, 4, 1, cumulate=4, seed=1)
    with pytest.raises(RuntimeError, match="LR-Max identification requires at least two"):
        tm.fBootstrapMax(y[:, :1], tm.fVAR(y[:, :1], 2, 1), 10, 4, 1, seed=1)
    # fIRF takes these results like the Cholesky ones
    w = tm.fWoldIRF(v, 12)
    pt = tm.fUhligIRF(w, np.linalg.cholesky(v["sigma"]), 1)
    d = tm.fIRF(pt, bands=tm.fBootstrapUhlig(y, v, 50, 12, 1, seed=7), varnames=["a", "b", "c"])
    assert set(d["band"]) == {"90%", "68%"} and len(d) == 2 * 3 * 13


# ---------------------------------------------------------------------------
# slice 4: OLS, VAR utilities, external instruments
# ---------------------------------------------------------------------------
def test_ols():
    c = load_case("ols")
    y, X = c["inputs/y"], c["inputs/X"]
    for key, cc, lag in (("white", 1, 0), ("hac", 1, 4), ("noc", 0, 0)):
        r = tm.fOLS(y, X, cc, lag)
        for k in ("beta", "fitted", "err", "fitted_partial"):
            close(r[k], c[f"output/{key}/{k}"], f"ols:{key}:{k}")
        for k in ("r2", "r2adj", "F", "Frobust"):
            close([r[k]], c[f"output/{key}/{k}"], f"ols:{key}:{k}")


def test_var_utils():
    c = load_case("var_utils")
    y, s, ex, resid = c["inputs/y"], c["inputs/s"], c["inputs/ex"], c["inputs/resid"]
    v = tm.fVAR(y, 2, 1)
    S = np.linalg.cholesky(v["sigma"])
    w = tm.fWoldIRF(v, 40)
    D = tm.fCholeskyIRF(w, S)
    o = lambda k: c[f"output/{k}"]
    close(tm.fGetShock(v["residuals"], v["sigma"], s, 2.5, "unit"), o("shock_unit"), "unit")
    close(tm.fGetShock(v["residuals"], v["sigma"], s, 1, "sd"), o("shock_sd"), "sd")
    close(tm.fPolyConvolve(w[:, :, :6], D[:, :, :4], 7), o("poly"), "poly")
    close(tm.fSpectralFEVD(D, D[:, 0, :], [6, 32], 256, True), o("spec_f"), "spec_f")
    close(tm.fSpectralFEVD(D, D[:, 1, :], [6, 32], 64, False), o("spec_l"), "spec_l")
    close(tm.fGenerateVARData(y, 2, 1, v["beta"], resid), o("gen"), "gen")
    a = tm.fAICBIC(y, 6, 1)
    ae = tm.fAICBIC(y, 4, 1, ex)
    for k in ("aic", "bic", "hq"):
        assert a[k] == scalar(o(f"aic/{k}")) and ae[k] == scalar(o(f"aic_exog/{k}"))
    vx = tm.fVARX(y, ex, 2, 1)
    close(vx["beta"], o("varx/beta"), "varx beta")
    close(vx["residuals"], o("varx/residuals"), "varx resid")
    hd = tm.fHistDec(y, v, S, 2)
    close(hd["histdec"], o("histdec/histdec"), "histdec")
    close(hd["ystar"], o("histdec/ystar"), "ystar")
    with pytest.raises(RuntimeError, match=r"series must be between 1 and N \(3\)"):
        tm.fHistDec(y, v, S, 4)


def test_mbb_var_structure():
    c = load_case("mbb_var")
    eps, M = c["inputs/eps"], c["inputs/M"]
    r = tm.fMBBVAR(eps, 2, 12, M, seed=1)
    assert r["eps_boot"].shape == c["output/r2/eps_boot"].shape
    assert r["M_boot"].shape == c["output/r2/M_boot"].shape
    r0 = tm.fMBBVAR(eps, 2, 0, seed=1)
    assert r0["eps_boot"].shape == eps.shape and r0["M_boot"].size == 0
    # zeros of the instrument stay zero after centring
    assert set(np.flatnonzero(r["M_boot"][:, 0] == 0)) <= set(range(len(M)))


def test_iv_point_tools():
    c = load_case("iv")
    y, Z, rows, s = c["inputs/y"], c["inputs/Z"], c["inputs/rows"], c["inputs/s"]
    v = tm.fVAR(y, 2, 1)
    u = v["residuals"]
    w = tm.fWoldIRF(v, 20)
    f = tm.fFEVDIV(s, np.linalg.cholesky(v["sigma"]), w, 3, 20, v["sigma"], u, len(u), 2)
    for k in ("scaler", "ivirf_scaled", "oil_news_unit_var", "check_uv", "denom", "fFEVDIV"):
        close(f[k], c[f"output/fevd/{k}"], f"fevd:{k}")
    close(tm.fHDIV(u, v["sigma"], s, v["beta"], 1, 2)["HDshock"], c["output/hd/HDshock"], "hd")
    m = tm.fMSW(v, Z, y, rows, hor=12, nvar=1, NWlags=2)
    m2 = tm.fMSW(v, Z[19:250], y, [20, 250], hor=8, nvar=2, scale=0.5, confidence=0.68,
                 NWlags=0)
    for key, r in (("msw", m), ("msw2", m2)):
        for k in ("IRF", "IRFstderr", "Dmlbound", "Dmubound", "MSWlbound", "MSWubound"):
            close(r[k], c[f"output/{key}/{k}"], f"{key}:{k}")
        close([r["Waldstat"], r["Fstat"]],
              [scalar(c[f"output/{key}/Waldstat"]), scalar(c[f"output/{key}/Fstat"])], key)
    with pytest.raises(RuntimeError, match="single instrument"):
        tm.fMSW(v, np.hstack([Z, Z]), y, rows)


def test_boot_ivmbb():
    c = load_case("boot_ivmbb")
    y, Z, rows = c["inputs/y"], c["inputs/Z"], c["inputs/rows"]
    v = tm.fVAR(y, 2, 1)
    r = tm.fBootstrapIVMBB(y, v, Z, 150, 10, rows, rows, 1, 12, n_threads=2, seed=1)
    close(r["point"], c["output/point"], "point")          # no randomness
    np.testing.assert_allclose(r["conf"], [90, 68])
    g = load_case("boot_ivmbb_large")
    rg = tm.fBootstrapIVMBB(y, v, Z, 2000, 10, rows, rows, 1, 12, n_threads=2, seed=2)
    wdt = g["output/upper"] - g["output/lower"]
    m = wdt > 1e-10
    for k in ("upper", "lower", "upper2", "lower2"):
        d = np.abs(rg[k] - g[f"output/{k}"])[m] / wdt[m]
        assert d.max() < 0.25 and np.median(d) < 0.06, (k, d.max(), np.median(d))
    a = tm.fBootstrapIVMBB(y, v, Z, 60, 10, rows, rows, 1, 6, n_threads=1, seed=9)
    b = tm.fBootstrapIVMBB(y, v, Z, 60, 10, rows, rows, 1, 6, n_threads=2, seed=9)
    np.testing.assert_array_equal(a["upper"], b["upper"])
    with pytest.raises(RuntimeError, match="'policyvar' must be between 1 and 3"):
        tm.fBootstrapIVMBB(y, v, Z, 10, 5, rows, rows, 9, 4, seed=1)


def test_boot_hdiv():
    c = load_case("boot_hdiv")
    y, Z, rows, s = c["inputs/y"], c["inputs/Z"], c["inputs/rows"], c["inputs/s"]
    v = tm.fVAR(y, 2, 1)
    r = tm.fBootstrapHDIV(y, v, Z, s, 100, 10, rows, rows, 1, 90, n_threads=2, seed=1)
    close(r["HDshock"], c["output/HDshock"], "HDshock")
    assert r["upper"].shape == c["output/upper"].shape
    assert np.all(r["upper"] >= r["lower"] - 1e-12)


def test_firf_iv_and_msw():
    c = load_case("firf_iv")
    y = c["inputs/y"]
    v = tm.fVAR(y, 2, 1)
    u = v["residuals"]
    Z = load_case("iv")["inputs/Z"]
    rows = [1, len(u)]
    m = tm.fMSW(v, Z, y, rows, hor=12, nvar=1, NWlags=2)
    _same_table(tm.fIRF(m, varnames=["a", "b", "c"]), c["output/msw"], "firf_msw")
    # IV-MBB bands are random, but the table layout and point are fixed
    b = tm.fBootstrapIVMBB(y, v, Z, 150, 10, rows, rows, 1, 12, n_threads=2, seed=1)
    d = tm.fIRF(b, varnames=["a", "b", "c"])
    r = c["output/ivmbb"]
    assert list(d["band"].unique()) == list(r["band"].unique())
    close(d["point"], r["point"], "ivmbb point")
    assert type(tm.fPlotIRF(IV=b, MSW=m, varnames=["a", "b", "c"])).__name__ == "ggplot"


# ---------------------------------------------------------------------------
# slice 5: invertibility / recoverability, IV impact columns
# ---------------------------------------------------------------------------
def test_recover_biv():
    c = load_case("recover_biv")
    u, Z, Z2, sig = c["inputs/u"], c["inputs/Z"], c["inputs/Z2"], c["inputs/sigma"]
    a = tm._core.fRecoverBIV_cpp(u, Z, sig, 7)
    for k in ("b1", "B", "sigma_b", "fs_beta", "fs_F", "fs_r2", "shock_sd"):
        close(a[k], c[f"output/single/{k}"], f"single:{k}")
    assert a["n_iv"] == scalar(c["output/single/n_iv"])
    for nm, z in (("multi1", Z), ("multi2", Z2)):
        b = tm._core.fRecoverBIVMulti_cpp(u, np.asfortranarray(z), 7)
        for k in ("B", "sigma_b", "fs_beta", "fs_F", "fs_r2", "relEig"):
            close(b[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
    with pytest.raises(RuntimeError, match="too short for 400 VAR coefficients"):
        tm._core.fRecoverBIV_cpp(u, Z, sig, 400)


def test_iv_tests():
    c = load_case("iv_tests")
    z, eps = c["inputs/z"], c["inputs/eps"]
    for nm, r in (("inv1", 1), ("inv2", 2)):
        t = tm.fTestInvertibility(z, eps, r)
        for k in ("F_stat", "pval", "instr_relev", "delta", "fit", "vt"):
            close(t[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
        assert len(t["delta"]) == 1 + eps.shape[1] * (r + 1)
    rec = tm.fTestRecoverability(tm.fTestInvertibility(z, eps, 2)["fit"], 3)
    close(rec["statistic"], c["output/rec/statistic"], "LB stat")
    close(rec["pval"], c["output/rec/pval"], "LB pval")
    assert rec["lags"] == 3


def _band_keys():
    return ("upper", "lower", "upper2", "lower2", "median")


def test_boot_ivinv_and_ivrec():
    c = load_case("boot_ivinv")
    y, instr = c["inputs/y"], c["inputs/instr"]
    v = tm.fVAR(y, 2, 1)
    a = tm.fBootstrapIVInvertible(y, instr, v, 120, 2, 1, 12, cumu=[3], n_threads=2,
                                  store_draws=True, seed=3)
    for k in _band_keys():
        assert a[k].shape == c[f"output/b1/{k}"].shape
    assert a["draws"].shape == c["output/b1/draws"].shape
    assert np.all(a["upper"] >= a["upper2"] - 1e-12)
    # unit effect: impact response of variable 2 is `size` in every draw
    b = tm.fBootstrapIVInvertible(y, instr, v, 80, 2, 1, 8, conf=95, conf2=50,
                                  unit=True, size=0.25, unit_var=2, seed=4)
    np.testing.assert_allclose(b["median"][1, 0], 0.25)
    close(b["median"][1, 0], c["output/b2/median"][1, 0])
    # same seed => same draws, whatever the number of threads. Not bit-for-bit:
    # with macOS Accelerate, BLAS results can differ by 1 ulp from run to run
    # even at a fixed thread count; a different draw would differ far more.
    d1 = tm.fBootstrapIVInvertible(y, instr, v, 40, 2, 1, 4, store_draws=True,
                                   n_threads=1, seed=11)
    d2 = tm.fBootstrapIVInvertible(y, instr, v, 40, 2, 1, 4, store_draws=True,
                                   n_threads=2, seed=11)
    np.testing.assert_allclose(d1["draws"], d2["draws"], rtol=1e-14, atol=1e-15)

    r = load_case("boot_ivrec")
    noise, delta = r["inputs/noise"], r["inputs/delta"]
    e = tm.fBootstrapIVRecover(y, instr, v, noise, delta, 120, 2, 1, 1, 12, cumu=[3],
                               n_threads=2, store_draws=True, seed=5)
    assert e["draws"].shape == r["output/b1/draws"].shape
    f = tm.fBootstrapIVRecover(y, instr, v, noise, delta, 80, 2, 1, 1, 8,
                               unit=True, size=-1, unit_var=1, seed=6)
    np.testing.assert_allclose(f["median"][0, 0], -1.0)
    with pytest.raises(RuntimeError, match="'noise' must have T-p-r"):
        tm.fBootstrapIVRecover(y, instr, v, noise[:-1], delta, 10, 2, 1, 1, 4, seed=1)
    with pytest.raises(RuntimeError, match=r"'delta' must have 1 \+ N\*\(r\+1\) = 7 values"):
        tm.fBootstrapIVRecover(y, instr, v, noise, delta[:3], 10, 2, 1, 1, 4, seed=1)
    with pytest.raises(RuntimeError, match="one value per row"):
        tm.fBootstrapIVInvertible(y, instr[:-1], v, 10, 2, 1, 4, seed=1)
    with pytest.raises(RuntimeError, match="'unit_var' must be a variable index"):
        tm.fBootstrapIVInvertible(y, instr, v, 10, 2, 1, 4, unit=True, unit_var=9, seed=1)


def test_ivinv_ivrec_match_r_in_distribution():
    g = load_case("boot_ivinv_large")
    y, instr = g["inputs/y"], g["inputs/instr"]
    v = tm.fVAR(y, 2, 1)
    py = {
        "inv": tm.fBootstrapIVInvertible(y, instr, v, 2000, 2, 1, 12, n_threads=2, seed=21),
        "rec": tm.fBootstrapIVRecover(y, instr, v, g["inputs/noise"], g["inputs/delta"],
                                      2000, 2, 1, 1, 12, n_threads=2, seed=22),
    }
    for nm, r in py.items():
        wdt = g[f"output/{nm}/upper"] - g[f"output/{nm}/lower"]
        m = wdt > 1e-10
        for k in _band_keys():
            d = np.abs(r[k] - g[f"output/{nm}/{k}"])[m] / wdt[m]
            assert d.max() < 0.25 and np.median(d) < 0.06, (nm, k, d.max(), np.median(d))


# ---------------------------------------------------------------------------
# slice 6: sign / narrative / sign+IV restrictions. The draws come from the
# package's own generator, so Python reproduces R's draws exactly.
# ---------------------------------------------------------------------------
_SR_KEYS = ("IRmed", "IRinf", "IRsup", "VDmed", "VDinf", "VDsup", "Ball", "beta_all",
            "Bmed", "Bfp", "IRfp", "VDfp", "weights", "n_tried")


def _check_sr(py, c, prefix):
    for k in _SR_KEYS:
        close(py[k], c[f"{prefix}/{k}"], f"{prefix}:{k}")
    for k in ("fp_index", "accept_rate", "ndraws_tried", "n_param_draws", "n_ruled_out",
              "n_failed", "n_errors"):
        close(py[k], c[f"{prefix}/{k}"], f"{prefix}:{k}")
    for lab, b in py["bands"].items():
        for k in ("IRinf", "IRsup", "VDinf", "VDsup"):
            close(b[k], c[f"{prefix}/bands/{lab}/{k}"], f"{prefix}:bands/{lab}/{k}")
    for k in ("beta", "residuals", "sigma"):
        close(py["var"][k], c[f"{prefix}/var/{k}"], f"{prefix}:var/{k}")
    if f"{prefix}/IRall" in c:
        close(py["IRall"], c[f"{prefix}/IRall"], f"{prefix}:IRall")
        close(py["VDall"], c[f"{prefix}/VDall"], f"{prefix}:VDall")
    assert py["varnames"] == list(np.atleast_1d(c[f"{prefix}/varnames"]))
    assert py["ident"] == c[f"{prefix}/ident"]


def test_sign_tools():
    c = load_case("sign_tools")
    y, SIGN, irf = c["inputs/y"], c["inputs/SIGN"], c["inputs/irf"]
    Q = tm.fGenerateQ(3, seed=1)                  # R draws with R's RNG
    np.testing.assert_allclose(Q.T @ Q, np.eye(3), atol=1e-12)
    assert tm.fCheckRestrictions(irf, 1, [1, 1, 0], [1, 2, 3]) == scalar(c["output/chk1"])
    assert tm.fCheckRestrictions(irf, 2, [1, -1, 0], [1]) == scalar(c["output/chk2"])
    assert tm.fCheckRestrictions(irf, 3, [1, 1, 1], [1, 2, 3, 4, 5]) == scalar(c["output/chk3"])
    with pytest.raises(RuntimeError, match="shock must be between 1 and N"):
        tm.fCheckRestrictions(irf, 4, [1, 1, 0], [1])
    post = tm._core.fVARPosterior_cpp(y, 2, 1, 5, seed=9)
    close(post["beta_draws"], c["output/post/beta_draws"], "post beta")
    close(post["sigma_draws"], c["output/post/sigma_draws"], "post sigma")
    one = tm._core.fSignRestrictions_cpp(c["inputs/sigma"], SIGN, 3, 400,
                                         beta=c["inputs/beta"], p=2, c=1, seed=5)
    close(one["B"], c["output/one/B"], "one B")
    assert one["n_tried"] == scalar(c["output/one/n_tried"])
    al = tm._core.fSignRestrictionsAll_cpp(c["inputs/sigma"], np.column_stack([SIGN, [0, 0, 1]]), 1, 300, seed=6)
    close(al["Ball"], c["output/all/Ball"], "all Ball")
    assert al["n_found"] == scalar(c["output/all/n_found"])
    nr = tm._core.fCheckNarrative_cpp(c["inputs/B"], c["inputs/resid"], [1], [40], np.array([1.0]),
                                      [2], [41], [2], 200, 3)
    assert nr["pass"] == bool(scalar(c["output/narr/pass"]))
    close(nr["weight"], c["output/narr/weight"], "narr weight")


def test_sign_restr_matches_r():
    c = load_case("sr_basic")
    y, sign = c["inputs/y"], c["inputs/sign"]
    py = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, nsteps=12, ndraws=60, sr_rot=300, conf=[90, 68],
                       seed=7, n_threads=2)
    _check_sr(py, c, "output")
    # thread-count invariant
    one = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, nsteps=12, ndraws=60, sr_rot=300, conf=[90, 68],
                        seed=7, n_threads=1)
    np.testing.assert_array_equal(one["IRall"], py["IRall"])
    assert "Sign-restricted SVAR (sign)" in repr(py)


def test_sign_restr_narrative_and_iv():
    c = load_case("sr_narr")
    y, sign = c["inputs/y"], c["inputs/sign"]
    narr = {"sign": {"shock": 1, "period": 52, "sign": 1},
            "dom": {"shock": 2, "period": 90, "var": 2}}
    a = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, nsteps=8, ndraws=40, inference=0, narrative=narr,
                      narr_weight_mc=100, seed=11, n_threads=1, store_draws=False)
    _check_sr(a, c, "output/ols")
    assert "IRall" not in a
    b = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, nsteps=8, ndraws=30, sr_hor=2, narrative=narr,
                      resid_from_draw=True, seed=12, n_threads=2)
    _check_sr(b, c, "output/post")

    g = load_case("sr_iv")
    k1 = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=g["inputs/sign1"], nsteps=10, ndraws=40,
                       instrument={"Z": g["inputs/z"]}, seed=13, n_threads=2)
    _check_sr(k1, g, "output/k1")
    for k in ("b1", "fs_F", "fs_r2", "shock_sd"):
        close(k1["iv"][k], g[f"output/k1/iv/{k}"], f"iv {k}")
    k2 = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=g["inputs/sign2"], nsteps=10, ndraws=30,
                       instrument={"Z": g["inputs/z2"]}, seed=14, n_threads=2,
                       store_draws=False)
    _check_sr(k2, g, "output/k2")
    with pytest.raises(ValueError, match="must have 2 columns"):
        tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, instrument={"Z": g["inputs/z"]})
    with pytest.raises(ValueError, match="is in percent, not a fraction"):
        tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, conf=0.9)


def test_firf_sign():
    c = load_case("firf_sign")
    y = c["inputs/y"]
    sign = np.column_stack([[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    fit = tm.fSignRestr(y, 2, 1, varnames=list("abc"), sign=sign, nsteps=12, ndraws=60, sr_rot=300, conf=[90, 68],
                        seed=7, n_threads=2)
    for nm, d in (("d", tm.fIRF(fit, shocknames=["s1", "s2", "s3"])),
                  ("d68", tm.fIRF(fit, conf=68))):
        r = c[f"output/{nm}"]
        assert list(d["shock"]) == list(r["shock"])
        assert list(d["variable"]) == list(r["variable"])
        assert list(d["band"]) == list(r["band"])
        for k in ("point", "lower", "upper"):
            close(d[k], r[k], f"{nm}:{k}")
    with pytest.raises(ValueError, match="Band 95% is not available"):
        tm.fIRF(fit, conf=95)


# ---------------------------------------------------------------------------
# slice 7: LP-IV, nonlinear LP, HD of a shock, panel LP / LP-DiD engines
# ---------------------------------------------------------------------------
def _df(c, key):
    return c[key]


def test_lpiv():
    c = load_case("lpiv")
    df = c["inputs/df"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = tm.fLPIV("y ~ D + l(y, 1) + w", "~ z", df, endog="D", horizons=6,
                     conf=[90, 68], cumulative=False, n_threads=2)
        b = tm.fLPIV("c(y, y2) ~ D + l(y, 1:2)", "~ l(z, 0:1)", df, endog="D",
                     horizons=4, nw_lags_iv=2, nw_prewhite=True, shock_size="sd",
                     n_threads=1)
    for nm, f in (("a", a), ("b", b)):
        for k in ("irfs", "irfs_se", "Fstat_fs", "rsqr_fs", "nobs"):
            close(f[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
    for lab in ("90", "68"):
        close(a.irfs_upper[lab], c[f"output/a/irfs_upper/{lab}"], f"upper {lab}")
        close(a.irfs_lower[lab], c[f"output/a/irfs_lower/{lab}"], f"lower {lab}")
    close(b.irfs_upper, c["output/b/irfs_upper"], "b upper")
    assert "First-stage F" in repr(a)
    with pytest.raises(ValueError, match="'endog' is required"):
        tm.fLPIV("y ~ D", "~ z", df)
    d = tm.fIRF(a)                                   # fLPIV fits work with fIRF
    assert set(d["band"]) == {"90%", "68%"}


# Nonlinear LP with HAC SEs: the reference was generated on Linux and the
# HAC standard errors differ by ~1e-8 relative on other BLAS/platforms.
# atol covers band entries close to zero (abs. diff ~6e-9 seen on macOS).
NLLP_RTOL, NLLP_ATOL = 1e-7, 1e-8


def test_nllp():
    c = load_case("nllp")
    tt = c["inputs/tt"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = tm.fNLLP("GDP ~ RRShock + l(GDP, 1) + l(FFR, 1) + trend", tt, horizons=8,
                      shock="RRShock", type="state", state="Expansion", common="trend",
                      regimes=["Exp", "Rec"], balanced=True, n_threads=2, store_full=True)
        sg = tm.fNLLP("GDP ~ RRShock + l(GDP, 1) + l(FFR, 1)", tt, horizons=6,
                      shock="RRShock", type="sign", conf=[90, 68], n_threads=1)
        cu = tm.fNLLP("c(GDP, FFR) ~ RRShock + l(GDP, 1:2)", tt, horizons=5,
                      shock="RRShock", type="cubic", cumulative=True, nw_prewhite=True,
                      n_threads=2)
    for nm, f in (("state", st), ("sign", sg), ("cubic", cu)):
        for k in ("irfs", "irfs_se", "irfs_cov", "diff", "diff_se", "nobs"):
            close(f[k], c[f"output/{nm}/{k}"], f"{nm}:{k}", rtol=NLLP_RTOL, atol=NLLP_ATOL)
    close(st["irfs_upper"], c["output/state/irfs_upper"], "state upper", rtol=NLLP_RTOL, atol=NLLP_ATOL)
    close(sg["irfs_upper"]["68"], c["output/sign/irfs_upper/68"], "sign upper 68", rtol=NLLP_RTOL, atol=NLLP_ATOL)
    close(st["betas"]["h3"], c["output/state/betas/h3"], "betas h3", rtol=NLLP_RTOL, atol=NLLP_ATOL)
    for nm, d in (("tidy_state", st.tidy()), ("tidy_sign", sg.tidy(difference=False)),
                  ("pred", cu.predict(size=2)), ("pred_state", st.predict(state=0.3))):
        r = c[f"output/{nm}"]
        assert list(d.columns) == list(r.columns), (nm, list(d.columns), list(r.columns))
        for col in d.columns:
            if pd.api.types.is_numeric_dtype(r[col]):
                close(d[col], r[col], f"{nm}:{col}", rtol=NLLP_RTOL, atol=NLLP_ATOL)
            else:
                assert _strs(d[col]) == _strs(r[col]), (nm, col)
    assert "Nonlinear Local Projections" in repr(st)


def test_hd_shock():
    c = load_case("hd_shock")
    y = c["inputs/y"]
    sign = np.column_stack([[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    fit = tm.fSignRestr(y, 2, 1, sign, nsteps=6, ndraws=20, seed=7, n_threads=1,
                        varnames=list("abc"))
    a = tm.fHDShock(fit, y=y)
    b = tm.fHDShock(y, B=c["inputs/B"], beta=c["inputs/beta"], p=2, c=1)
    for nm, r in (("sr", a), ("raw", b)):
        for k in ("shock", "init", "const", "endo"):
            close(r[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
    with pytest.raises(ValueError, match="`y` must be supplied"):
        tm.fHDShock(fit)


def test_panel_engines():
    c = load_case("panel_engines")
    y, tr = c["inputs/y"], c["inputs/tr"]
    ii = [int(v) for v in c["inputs/ii"]]
    ti = [int(v) for v in c["inputs/ti"]]
    Xu = c["inputs/Xu"]
    X0 = np.zeros((len(y), 0), order="F")
    did = tm._core.fLPDID_cpp(y, tr, X0, ii, ti, ii, 3, 4, False, 0, 1, False, False, 2)
    didx = tm._core.fLPDID_cpp(y, tr, Xu, ii, ti, ii, 2, 3, True, 2, 2, True, False, 1)
    for nm, r in (("did", did), ("didx", didx)):
        for k in ("event_time", "estimate", "se", "nobs", "nclust", "ndrop"):
            close(r[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
    fe = np.asfortranarray(np.column_stack([ii, ti]).astype(np.int32))
    W0 = np.zeros((len(y), 0), order="F")
    Y1, S1 = np.asfortranarray(y[:, None]), np.asfortranarray(tr[:, None])
    p0 = tm._core.fLPPanel_cpp(Y1, S1, Xu, W0, fe, ii, ti, 3, 0, 0, False, 0, 2)
    p1 = tm._core.fLPPanel_cpp(Y1, S1, Xu, W0, fe, ii, ti, 2, 0, 1, True, 1, 1)
    for nm, r in (("pan0", p0), ("pan1", p1)):
        for k in ("estimate", "SE", "df", "status", "converged", "nobs"):
            close(r[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")


# ---------------------------------------------------------------------------
# panel local projections (fLPPanel) and LP-DiD (fLPDID)
# ---------------------------------------------------------------------------
def test_lppanel():
    c = load_case("lppanel")
    d = c["inputs/d"]
    pid = ["id", "year"]
    a = tm.fLPPanel("lshare ~ bank + l(lshare, 1) | id + year", d, panel_id=pid,
                    shock="bank", horizons=4, n_threads=2)
    b = tm.fLPPanel("lshare ~ bank + unionmem | id + year", d, panel_id=pid, shock="bank",
                    horizons=3, ssc="CR1", cluster="~ id", cumulative=True, conf=[95, 68],
                    n_threads=1)
    c2 = tm.fLPPanel("lshare ~ bank + l(lshare, 1) | id + year", d, panel_id=pid,
                     shock="bank", horizons=2, cluster="~ id + year", n_threads=2)
    for nm, f in (("a", a), ("b", b), ("c", c2)):
        for k in ("irfs", "irfs_se", "nobs"):
            close(f[k], c[f"output/{nm}/{k}"], f"{nm}:{k}")
        if isinstance(f.irfs_upper, dict):
            for k in f.irfs_upper:
                close(f.irfs_upper[k], c[f"output/{nm}/irfs_upper/{k}"], f"{nm}:upper{k}")
                close(f.irfs_lower[k], c[f"output/{nm}/irfs_lower/{k}"], f"{nm}:lower{k}")
        else:
            close(f.irfs_upper, c[f"output/{nm}/irfs_upper"], f"{nm}:upper")
            close(f.irfs_lower, c[f"output/{nm}/irfs_lower"], f"{nm}:lower")
    t, r = a.tidy(), c["output/tidy"]
    assert list(t.columns) == list(r.columns)
    for col in t.columns:
        if col == "shock":
            assert list(t[col]) == list(r[col])
        else:
            close(t[col], r[col], f"tidy:{col}")
    assert "Panel Local Projections" in repr(a)
    irf = tm.fIRF(a)                                 # panel: shock terms of one outcome
    assert set(irf["variable"]) == {"lshare"} and set(irf["shock"]) == {"bank"}
    with pytest.raises(ValueError, match="'shock' is required"):
        tm.fLPPanel("lshare ~ bank | id", d, panel_id=pid)
    with pytest.raises(ValueError, match="must be declared in 'panel_id'"):
        tm.fLPPanel("lshare ~ bank | id", d, panel_id=pid, shock="bank", cluster="~ bank")
    with pytest.raises(ValueError, match="only for time clustering"):
        tm.fLPPanel("lshare ~ bank | id", d, panel_id=pid, shock="bank", ssc="IK",
                    cluster="~ id")


def test_lppanel_terms():
    from tidyMacro.fLPPanel import _fLPPanel_terms
    lab = lambda s: [":".join(t) for t in _fLPPanel_terms(s, "t")]   # noqa: E731
    assert lab("a + b:c + a") == ["a", "b:c"]
    assert lab("a*b") == ["a", "b", "a:b"]
    assert lab("s:(x_l1 + x_l2) + w") == ["s:x_l1", "s:x_l2", "w"]
    assert lab("(a + b):(c + d)") == ["a:c", "b:c", "a:d", "b:d"]


def test_lpdid():
    c = load_case("lpdid")
    bd, dg = c["inputs/bd"], c["inputs/dg"]
    pid = ["id", "year"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fits = {
            "a": tm.fLPDID("lshare ~ bank", bd, panel_id=pid, treat="bank", post=5, pre=3,
                           n_threads=2),
            "b": tm.fLPDID("lshare ~ bank + l(lshare, 1:2)", bd, panel_id=pid, treat="bank",
                           post=4, pre=2, reweight=True, conf=95, n_threads=1),
            "c": tm.fLPDID("lgdp ~ dem + l(d(lgdp), 1:2)", dg, panel_id=pid, treat="dem",
                           post=4, pre=2, nonabsorbing=True, L=3, ccc=2, n_threads=2),
            "d": tm.fLPDID("lgdp ~ dem", dg, panel_id=pid, treat="dem", post=3, pre=2,
                           nonabsorbing=True, L=2, ccc=1, pmd=True, n_threads=2),
        }
    for nm, f in fits.items():
        r = c[f"output/{nm}"]
        assert list(f.columns) == list(r.columns), nm
        for col in f.columns:
            close(f[col], r[col], f"{nm}:{col}")
        assert tm.is_fLPDID(f)
    with pytest.warns(UserWarning, match="reweight = TRUE with controls"):
        tm.fLPDID("lshare ~ bank + l(lshare, 1)", bd, panel_id=pid, treat="bank", post=2,
                  pre=2, reweight=True)
    with pytest.raises(ValueError, match="'conf' is in percent"):
        tm.fLPDID("lshare ~ bank", bd, panel_id=pid, treat="bank", conf=0.9)
    with pytest.raises(ValueError, match="coded 0/1"):
        tm.fLPDID("lshare ~ bank", bd.assign(bank=bd["bank"] * 2), panel_id=pid,
                  treat="bank")


# ---------------------------------------------------------------------------
# plot data: fPlotHistDec / fPlotVarDec / fPlotNLLP (return_data) and drawing
# ---------------------------------------------------------------------------
def _same_frame(py: pd.DataFrame, r: pd.DataFrame, what: str, **tol):
    assert list(py.columns) == list(r.columns), (what, list(py.columns), list(r.columns))
    assert len(py) == len(r), what
    for col in py.columns:
        if pd.api.types.is_numeric_dtype(r[col]) and not isinstance(py[col].dtype,
                                                                    pd.CategoricalDtype):
            close(py[col], r[col], f"{what}:{col}", **tol)
        else:
            assert _strs(py[col]) == _strs(r[col]), f"{what}:{col}"


def _plot_data_fits(c):
    y = c["inputs/y"]
    v = tm.fVAR(y, 2, 1)
    S = np.linalg.cholesky(v["sigma"])
    hd = {"a": tm.fHistDec(y, v, S, 1)["histdec"], "b": tm.fHistDec(y, v, S, 2)["histdec"]}
    ci = tm.fCholeskyIRF(tm.fWoldIRF(v, 8), S)
    tt = c["inputs/tt"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = tm.fNLLP("GDP ~ RRShock + l(GDP, 1) + l(FFR, 1)", tt, horizons=6,
                      shock="RRShock", type="state", state="Expansion", n_threads=1)
        s2 = tm.fNLLP("FFR ~ RRShock + l(FFR, 1)", tt, horizons=6, shock="RRShock",
                      type="state", state="Expansion", n_threads=1)
        sg = tm.fNLLP("FFR ~ RRShock + l(FFR, 1)", tt, horizons=5, shock="RRShock",
                      type="sign", conf=[90, 68], n_threads=1)
    return hd, ci, st, s2, sg


def test_plot_data():
    c = load_case("plot_data")
    hd, ci, st, s2, sg = _plot_data_fits(c)
    out = {
        "hd_resid": tm.fPlotHistDec(hd, shock=2, shockname="Demand",
                                    dates=c["inputs/dates"], p=2, return_data=True),
        "hd_named": tm.fPlotHistDec(hd, shock=1, shockname="s1",
                                    shocknames=["s1", "s2", "s3"], return_data=True),
        "vd3": tm.fPlotVarDec(tm.fFEVDChol(ci, 0)["fevd"], ["a", "b", "c"],
                              ["s1", "s2", "s3"], return_df=True),
        "vd2": tm.fPlotVarDec(tm.fFEVDChol(ci, 2)["fevd"], ["a", "b", "c"], "s2",
                              return_df=True),
        "nllp_comp": tm.fPlotNLLP(st, return_data=True),
        "nllp_diff": tm.fPlotNLLP(sg, what="difference", scale=-2, return_data=True),
        "nllp_two": tm.fPlotNLLP(st, s2, variables=["FFR", "GDP"], return_data=True),
    }
    for nm, d in out.items():
        # nonlinear-LP bands carry HAC SEs: NLLP tolerance, as in test_nllp
        tol = dict(rtol=NLLP_RTOL, atol=NLLP_ATOL) if nm.startswith("nllp") else {}
        _same_frame(d, c[f"output/{nm}"], nm, **tol)
    with pytest.raises(ValueError, match="same type, components and conf"):
        tm.fPlotNLLP(st, sg)
    with pytest.raises(ValueError, match="shock must be between 1 and 3"):
        tm.fPlotHistDec(hd, shock=4, shockname="x")


def test_plots_draw():
    p9 = pytest.importorskip("plotnine")
    c = load_case("plot_data")
    hd, ci, st, _, sg = _plot_data_fits(c)
    bd = load_case("lpdid")["inputs/bd"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = tm.fLPDID("lshare ~ bank", bd, panel_id=["id", "year"], treat="bank",
                      post=3, pre=2)
        plots = [tm.fPlotHistDec(hd, shock=2, shockname="Demand"),
                 tm.fPlotHistDec(hd, shock=1, shockname="s1", shocknames=["s1", "s2", "s3"]),
                 tm.fPlotVarDec(tm.fFEVDChol(ci, 0)["fevd"], ["a", "b", "c"],
                                ["s1", "s2", "s3"]),
                 tm.fPlotNLLP(st), tm.fPlotNLLP(sg, what="difference"),
                 tm.fPlotLPDID(a), tm.fPlotLPDID(**{"A": a, "B": a}, ci="bars")]
        for p in plots:
            assert isinstance(p, p9.ggplot)
            p.draw()
    with pytest.raises(ValueError, match="All inputs must be fLPDID results"):
        tm.fPlotLPDID(bd)


# ---------------------------------------------------------------------------
# fIRF(normalize = ): unit effect normalisation
# ---------------------------------------------------------------------------
def test_firf_normalize():
    c = load_case("firf_norm")
    y, ci, vn = c["inputs/y"], c["inputs/ci"], ["a", "b", "c"]
    draws = c["inputs/bootchol"]
    z = np.zeros((3, 3, 9))
    boot = {"bootchol": draws, "upper": z, "lower": z, "upper2": z, "lower2": z}
    ivm = {k: c[f"inputs/ivm/{k}"] for k in ("point", "upper", "lower", "upper2", "lower2")}
    sign = np.column_stack([[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sr = tm.fSignRestr(y, 2, 1, sign, nsteps=8, ndraws=30, seed=3, n_threads=1,
                           conf=[90, 68], varnames=vn)
        srw = tm.fSignRestr(y, 2, 1, sign, nsteps=8, ndraws=30, seed=4, n_threads=1,
                            narrative={"sign": {"shock": 1, "period": 52, "sign": 1}},
                            narr_weight_mc=50, varnames=vn)
        assert np.unique(srw["weights"]).size > 1      # weighted percentiles
        lp = tm.fLP("y ~ x + l(y, 1)", c["inputs/lp_data"], horizons=6, shock="x",
                    conf=[90, 68])
    out = {
        "chol": tm.fIRF(ci, bands=boot, varnames=vn,
                        normalize={"variable": 2, "shock": 1, "size": 0.25}),
        "point": tm.fIRF(ci, varnames=vn, normalize={"variable": "c", "shock": 2, "size": -1}),
        "fixed": tm.fIRF(ivm, normalize={"variable": 1, "size": 0.25}),
        "sign": tm.fIRF(sr, normalize={"variable": 2, "shock": 1, "size": 1}),
        "signw": tm.fIRF(srw, normalize={"variable": 1, "shock": 1, "size": 0.5}),
        "lp": tm.fIRF(lp, normalize={"size": 0.25}),
    }
    for nm, d in out.items():
        _same_table(d, c[f"output/{nm}"], f"norm_{nm}")
    with pytest.raises(ValueError, match="cannot be normalised"):
        tm.fIRF(ci, varnames=vn, normalize={"variable": "b", "shock": 3, "size": 1})
    with pytest.raises(ValueError, match="normalised on another variable"):
        tm.fIRF(ivm, normalize={"variable": 2, "size": 1})
    with pytest.raises(ValueError, match="fLPIV"):
        tm.fIRF(lp, normalize={"variable": "y", "size": 1})
    with pytest.raises(ValueError, match="draws behind the bands"):
        tm.fIRF(out["lp"], normalize={"size": 1})


# ---------------------------------------------------------------------------
# datasets (generated from the R package by tools/make_py_data.R)
# ---------------------------------------------------------------------------
def _text(v, t):
    if t == "date":
        return v.strftime("%Y-%m-%d")
    if t == "datetime":
        return v.strftime("%Y-%m-%dT%H:%M:%S")
    if t == "double":
        return f"{v:.17g}"
    return str(v)


def test_datasets():
    import json
    from importlib import resources
    meta = json.loads(resources.files("tidyMacro").joinpath("data/datasets.json")
                      .read_text(encoding="utf-8"))
    lst = tm.list_datasets()
    assert list(lst["name"]) == list(meta) and len(lst) == 17
    for name, m in meta.items():
        df = tm.load_data(name)
        assert len(df) == m["nrow"], name
        assert df.attrs["doc"].startswith(m["title"])
        for c in m["columns"]:
            col, t, ck = df[c["name"]], c["type"], c["check"]
            assert int(col.isna().sum()) == ck["na"], (name, c["name"])
            ok = col.dropna()
            if t == "double":
                assert col.dtype == "float64"
                # summation order differs from R: tolerance relative to sum(|x|)
                np.testing.assert_allclose(ok.sum(), ck["sum"], rtol=0,
                                           atol=1e-12 * ok.abs().sum() + 1e-300)
            elif t == "integer":
                assert str(col.dtype) in ("int64", "Int64")
                assert int(ok.sum()) == int(ck["sum"])
            elif t in ("date", "datetime"):
                assert pd.api.types.is_datetime64_any_dtype(col)
            elif t == "string":
                assert ok.nunique() == ck["n_unique"]
            if len(ok):
                assert _text(ok.iloc[0], t) == ck["first"], (name, c["name"])
                assert _text(ok.iloc[-1], t) == ck["last"], (name, c["name"])
    with pytest.raises(ValueError, match="no dataset called"):
        tm.load_data("Gali")
    assert "Galí" in tm.data_help("Gali1999", print_it=False)


def test_datasets_in_models():
    """The same data give the same estimates as in R (TenreyroThwaites2016
    and BankingDeregulation feed the nllp / lppanel reference cases)."""
    tt = tm.load_data("TenreyroThwaites2016")
    ref = load_case("nllp")["inputs/tt"]
    assert len(ref) < len(tt)                          # R case uses a subset
    bd = tm.load_data("BankingDeregulation")[["id", "year", "lshare", "bank", "unionmem"]]
    r = load_case("lppanel")["inputs/d"]
    np.testing.assert_array_equal(bd["year"].to_numpy(), r["year"].to_numpy())
    np.testing.assert_array_equal(bd["lshare"].to_numpy(), r["lshare"].to_numpy())
    a = tm.fLPPanel("lshare ~ bank + l(lshare, 1) | id + year", bd, panel_id=["id", "year"],
                    shock="bank", horizons=4, n_threads=2)
    close(a.irfs, load_case("lppanel")["output/a/irfs"], "lppanel from load_data")


def test_fplotirf_normalize():
    """fPlotIRF(normalize=) passes through to fIRF; `shock` names the shock."""
    c = load_case("firf_norm")
    ci, vn = c["inputs/ci"], ["a", "b", "c"]
    z = np.zeros((3, 3, 9))
    boot = {"bootchol": c["inputs/bootchol"], "upper": z, "lower": z, "upper2": z, "lower2": z}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = tm.fPlotIRF(ci, bands=boot, varnames=vn, shock=1,
                        normalize={"variable": 2, "size": 0.25}, return_data=True)
    r = c["output/chol"].copy()
    r["model"] = ""
    _same_table(d, r, "fPlotIRF normalize")


def test_fplotirf_named_ribbon_fill():
    """ribbon_fill as {band: colour} (R: named vector), one colour per band."""
    p9 = pytest.importorskip("plotnine")
    irf = np.random.default_rng(1).standard_normal((2, 1, 6))
    d = {"IRF": irf[:, 0, :], "MSWlbound": (irf - 1)[:, 0, :], "MSWubound": (irf + 1)[:, 0, :],
         "Dmlbound": (irf - .5)[:, 0, :], "Dmubound": (irf + .5)[:, 0, :]}
    p = tm.fPlotIRF(d, ribbon_fill={"Anderson-Rubin": "#910048", "Delta method": "#407EC9"},
                    ribbon_alpha=[0.45, 0.45])
    p.draw()
    with pytest.raises(ValueError, match="has no colour for"):
        tm.fPlotIRF(d, ribbon_fill={"Anderson-Rubin": "#910048", "Other": "#407EC9"}).draw()


# ---------------------------------------------------------------------------
# heteroskedasticity with regime dates (fHeteroCV) and its tests
# ---------------------------------------------------------------------------
def test_hetero_cv():
    c = load_case("hetero_cv")
    y, reg, reg_na = c["inputs/y"], c["inputs/regime"], c["inputs/regime_na"]
    v = tm.fVAR(y, 1, 1)
    ll = tm.fHeteroCV(v, reg, hor=6, nvar=2, scale=0.5)
    for k in ("IRF", "b1", "B", "lambda", "Sigma0", "Sigma1"):
        close(ll[k], c[f"output/ll/{k}"], f"LL {k}")
    rs = tm.fHeteroCV(v, reg, hor=6, method="RS")
    for k in ("IRF", "b1"):
        close(rs[k], c[f"output/rs/{k}"], f"RS {k}")
    assert np.isnan(reg_na).sum() == 30
    ll3 = tm.fHeteroCV(v, reg_na, hor=4, nvar=3, shock=3)
    for k in ("IRF", "b1", "lambda"):
        close(ll3[k], c[f"output/ll3/{k}"], f"LL shock 3 {k}")
    reg_bool = [bool(x) for x in reg]
    close(tm.fHeteroCV(v, reg_bool, hor=6)["b1"], tm.fHeteroCV(v, reg, hor=6)["b1"], "bool")
    with pytest.raises(RuntimeError, match="one entry per residual row"):
        tm.fHeteroCV(v, reg[1:])
    with pytest.raises(RuntimeError, match="\"LL\" or \"RS\""):
        tm.fHeteroCV(v, reg, method="ML")


def test_hetero_cv_tests():
    c = load_case("hetero_cv")
    y, reg, reg_na = c["inputs/y"], c["inputs/regime"], c["inputs/regime_na"]
    v = tm.fVAR(y, 1, 1)
    for name, regime, kurt in (("test_est", reg, "estimate"), ("test_gauss", reg_na, "gaussian")):
        t = tm.fTestHeteroCV(v, regime, kurtosis=kurt)
        r = c[f"output/{name}/table"]
        for k in ("first", "size", "statistic", "df", "p_value"):
            close(t[k].to_numpy(dtype=float), r[k], f"{name} {k}")
        close(t.attrs["lambda"], c[f"output/{name}/lambda"], f"{name} lambda")
        close(list(t.attrs["kappa"].values()), c[f"output/{name}/kappa"], f"{name} kappa")
        close(t.attrs["tau"], c[f"output/{name}/tau"], f"{name} tau")
    assert list(t["hypothesis"]) == ["lambda1 = lambda2 = lambda3", "lambda1 = lambda2",
                                     "lambda2 = lambda3"]
    repr(t)                                   # attrs must not break printing / concat
    assert len(pd.concat([t, t])) == 6
    S = np.linalg.cholesky(v["sigma"])
    rk = tm.fTestHeteroRank(v["residuals"], S, 1, lags=[1, 3])
    r = c["output/rank"]
    for k in ("lags", "statistic", "df", "p_value"):
        close(rk[k].to_numpy(dtype=float), r[k], f"rank {k}")
    assert list(rk["test"]) == ["Q1", "Q2", "LM"] * 2
    with pytest.raises(RuntimeError, match="'r' must be between 0 and 2"):
        tm.fTestHeteroRank(v["residuals"], S, 3)
    with pytest.raises(ValueError, match="should be one of"):
        tm.fTestHeteroCV(v, reg, kurtosis="t")


def test_hetero_iv():
    c = load_case("hetero_iv")
    y, Z, Zc = c["inputs/y"], c["inputs/Z"], c["inputs/Zc"]
    r1, r2 = c["inputs/r1"], c["inputs/r2"]
    rows, sub = c["inputs/rows"], c["inputs/sub"]
    v = tm.fVAR(y, 2, 1)
    pt = tm.fHeteroIRF(v, Z, rows, r1, hor=8, nvar=1, scale=1, Zc=Zc, indsR2=r2)
    close(pt["IRF"], c["output/pt/IRF"], "IRF")
    close(pt["b1"], c["output/pt/b1"], "b1")
    w = slice(int(sub[0]) - 1, int(sub[1]))
    pt0 = tm.fHeteroIRF(v, Z[w], sub, r1[w], hor=5, nvar=2, scale=0.5)
    close(pt0["IRF"], c["output/pt0/IRF"], "IRF0")
    close(pt0["b1"], c["output/pt0/b1"], "b10")
    # bootstrap: same point estimate; bands from an independent RNG stream
    # agree with R's 2000-draw bands up to simulation noise
    g = tm.fBootstrapHetero(y, v, Z, r1, rows, nboot=2000, blocksize=10, hor=8, nvar=1,
                            scale=1, n_threads=2, Zc=Zc, indsR2=r2, seed=3)
    close(g["point"], c["output/boot/point"], "point")
    np.testing.assert_allclose(g["conf"], [90, 68])
    wdt = c["output/boot/upper"] - c["output/boot/lower"]
    m = wdt > 1e-10
    for k in ("upper", "lower", "upper2", "lower2"):
        d = np.abs(g[k] - c[f"output/boot/{k}"])[m] / wdt[m]
        assert d.max() < 0.25 and np.median(d) < 0.06, (k, d.max(), np.median(d))
    a = tm.fBootstrapHetero(y, v, Z, r1, rows, nboot=80, blocksize=10, hor=4, n_threads=1,
                            Zc=Zc, indsR2=r2, seed=9)
    b = tm.fBootstrapHetero(y, v, Z, r1, rows, nboot=80, blocksize=10, hor=4, n_threads=2,
                            Zc=Zc, indsR2=r2, seed=9)
    np.testing.assert_array_equal(a["upper"], b["upper"])
    f = tm.fIRF(g)
    assert len(f) == 3 * 9 * 2
    with pytest.raises(RuntimeError, match="supply both 'Zc' and 'indsR2'"):
        tm.fHeteroIRF(v, Z, rows, r1, hor=3, nvar=1, Zc=Zc)
    with pytest.raises(RuntimeError, match="'nvar' must be between 1 and 3"):
        tm.fBootstrapHetero(y, v, Z, r1, rows, nboot=10, nvar=4, seed=1)
    with pytest.raises(RuntimeError, match="same variance in treatment and control"):
        tm.fHeteroIRF(v, Z, rows, r1, hor=3, nvar=1, Zc=Z, indsR2=r1)


def test_boot_hetero_cv():
    c = load_case("hetero_cv")
    y, reg = c["inputs/y"], c["inputs/regime"]
    v = tm.fVAR(y, 1, 1)
    a = tm.fBootstrapHeteroCV(y, v, reg, nboot=150, hor=6, n_threads=1, seed=4)
    b = tm.fBootstrapHeteroCV(y, v, reg, nboot=150, hor=6, n_threads=2, seed=4)
    np.testing.assert_array_equal(a["upper"], b["upper"])
    np.testing.assert_array_equal(a["lambda"], b["lambda"])
    close(a["point"], tm.fHeteroCV(v, reg, hor=6)["IRF"], "point")
    assert a["lambda"].shape == (3, 150)
    tol = 1e-12
    assert np.all(a["lower"] <= a["lower2"] + tol) and np.all(a["upper2"] <= a["upper"] + tol)
    np.testing.assert_allclose(a["conf"], [90, 68])
    f = tm.fIRF(a)
    assert len(f) == 3 * 7 * 2          # one row per band level (90%, 68%)
