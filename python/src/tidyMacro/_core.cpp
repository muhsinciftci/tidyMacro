// nanobind bindings of the tidyMacro C++ core.
//
// Thin layer only: convert numpy <-> Armadillo, call the *_core functions
// that the R package also calls, and pack the result structs into dicts.
// Argument checks and estimation live in the core (../../src/*_core.cpp),
// so R and Python share messages and numbers.

#include "arma_numpy.hpp"
#include <nanobind/stl/string.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/vector.h>
#include <optional>

#include "fLagMakerMatrix_core.h"
#include "fVAR_core.h"
#include "fWoldIRF_core.h"
#include "fCholeskyIRF_core.h"
#include "fFEVDChol_core.h"
#include "fLP_core.h"
#include "fCompanionMatrix_core.h"
#include "fCheckStability_core.h"
#include "fGetBands_core.h"
#include "fBootstrapVAR_core.h"
#include "fBootstrapChol_core.h"
#include "fBQIRF_core.h"
#include "fMaxIRF_core.h"
#include "fUhligMaxShare_core.h"
#include "fUhligIRF_core.h"
#include "fBootstrapBQ_core.h"
#include "fBootstrapMax_core.h"
#include "fBootstrapUhlig_core.h"
#include "fOLS_core.h"
#include "fGetShock_core.h"
#include "fPolyConvolve_core.h"
#include "fSpectralFEVD_core.h"
#include "fGenerateVARData_core.h"
#include "fAICBIC_core.h"
#include "fVARX_core.h"
#include "fHistDec_core.h"
#include "fMBBVAR_core.h"
#include "fBootstrapIVMBB_core.h"
#include "fFEVDIV_core.h"
#include "fHDIV_core.h"
#include "fMSW_core.h"
#include "fRecoverBIV_core.h"
#include "fRecoverBIVMulti_core.h"
#include "fBootstrapIVInvertible_core.h"
#include "fBootstrapIVRecover_core.h"
#include "fGenerateQ_core.h"
#include "fCheckRestrictions_core.h"
#include "fVARPosterior_core.h"
#include "fCheckNarrative_core.h"
#include "fSignRestrictions_core.h"
#include "fSR_core.h"
#include "fLPIV_core.h"
#include "fNLLP_core.h"
#include "fLPPanel_core.h"
#include "fLPDID_core.h"
#include "fHDShock_core.h"
#include "fHeteroIRF_core.h"
#include "fHeteroCV_core.h"
#include "fTestHeteroCV_core.h"
#include "fTestHeteroRank_core.h"
#include <cstdint>
#include <string>

using namespace nb::literals;
using tmpy::MatIn;
using tmpy::CubeIn;
using tmpy::as_mat;
using tmpy::as_cube;
using tmpy::to_numpy;
using tmpy::to_numpy_vec;

namespace {

nb::dict var_to_dict(VARResult&& r) {
  nb::dict d;
  d["beta"]      = to_numpy(std::move(r.beta));
  d["residuals"] = to_numpy(std::move(r.residuals));
  d["sigma"]     = to_numpy(std::move(r.sigma));
  d["p"]         = r.p;
  d["c"]         = r.c;
  d["n_exog"]    = r.n_exog;
  return d;
}

// fVARResultFromList_cpp in R: the dict returned by fVAR().
VARResult var_from_dict(const nb::dict& d) {
  VARResult vr;
  vr.beta      = arma::mat(as_mat(nb::cast<MatIn>(d["beta"])));
  vr.residuals = arma::mat(as_mat(nb::cast<MatIn>(d["residuals"])));
  if (d.contains("sigma")) vr.sigma = arma::mat(as_mat(nb::cast<MatIn>(d["sigma"])));
  vr.p      = nb::cast<int>(d["p"]);
  vr.c      = nb::cast<int>(d["c"]);
  vr.n_exog = d.contains("n_exog") ? nb::cast<int>(d["n_exog"]) : 0;
  return vr;
}

// Raise the warnings the core collected (tm_warning) as Python warnings.
void flush_warnings() {
  auto& buf = tm_warning_buffer();
  if (buf.empty()) return;
  nb::object warn = nb::module_::import_("warnings").attr("warn");
  for (const auto& msg : buf) warn(msg, nb::module_::import_("builtins").attr("UserWarning"), 2);
  buf.clear();
}

nb::dict svar_boot_dict(SVARBootResult&& r) {
  nb::dict d;
  d["flat"]      = to_numpy(std::move(r.flat));
  d["bands"]     = to_numpy(std::move(r.bands));
  d["boot_beta"] = to_numpy(std::move(r.boot_beta));
  d["conf"]      = to_numpy(arma::mat(r.conf));
  return d;
}

// Optional numpy vector -> arma::vec (owned copy).
using VecIn = nb::ndarray<const double, nb::ndim<1>, nb::device::cpu>;
std::optional<arma::vec> opt_vec(const std::optional<VecIn>& v) {
  if (!v) return std::nullopt;
  arma::vec out(v->shape(0));
  for (size_t i = 0; i < v->shape(0); ++i) out(i) = (*v)(i);
  return out;
}

struct ExogArg {          // exog converted once, on the main thread
  arma::mat mat;
  const arma::mat* ptr = nullptr;
};
ExogArg exog_arg(const VARResult& vr, const std::optional<MatIn>& exog) {
  fCheckExogArg_cpp(vr.n_exog, exog.has_value());
  ExogArg e;
  if (exog) { e.mat = as_mat(*exog); e.ptr = &e.mat; }
  return e;
}

arma::ivec as_ivec(const std::vector<int>& v) {
  return arma::conv_to<arma::ivec>::from(v);
}

arma::vec vec_arg(const VecIn& v) {
  arma::vec out(v.shape(0));
  for (size_t i = 0; i < v.shape(0); ++i) out(i) = v(i);
  return out;
}

using UVecIn = std::vector<long long>;
arma::uvec as_uvec(const std::optional<UVecIn>& v) {
  if (!v) return arma::uvec();
  arma::uvec out(v->size());
  for (size_t i = 0; i < v->size(); ++i) {
    if ((*v)[i] < 0) tm_stop("Indices must be non-negative.");
    out(i) = static_cast<arma::uword>((*v)[i]);
  }
  return out;
}
arma::vec as_vec_opt(const std::optional<VecIn>& v) {
  return v ? vec_arg(*v) : arma::vec();
}

using IMatIn = nb::ndarray<const int, nb::ndim<2>, nb::f_contig, nb::device::cpu>;
arma::ivec ivec_arg(const std::vector<long long>& v) {
  arma::ivec out(v.size());
  for (size_t i = 0; i < v.size(); ++i) out(i) = static_cast<int>(v[i]);
  return out;
}

nb::dict iv_boot_dict(IVBootBandsResult&& r, bool store_draws) {
  nb::dict d;
  d["upper"] = to_numpy(std::move(r.bands.upper));
  d["lower"] = to_numpy(std::move(r.bands.lower));
  d["upper2"] = to_numpy(std::move(r.bands.upper2));
  d["lower2"] = to_numpy(std::move(r.bands.lower2));
  d["median"] = to_numpy(std::move(r.bands.median));
  if (store_draws) d["draws"] = to_numpy(std::move(r.draws));
  return d;
}

}  // namespace

NB_MODULE(_core, m) {
  m.doc() = "Compiled core of tidyMacro (shared with the R package tidyMacro).";

  // ---- utilities ---------------------------------------------------------
  m.def("fLagMakerMatrix",
        [](MatIn y, int p) { return to_numpy(fLagMakerMatrix_cpp(as_mat(y), p)); },
        "y"_a, "p"_a,
        "(T-p) x (N*p) lag matrix: all variables at lag 1, then lag 2, ...");

  m.def("qnorm", &tm_qnorm, "p"_a,
        "Standard normal quantile (AS241, the algorithm of R's qnorm).");

  // ---- VAR ---------------------------------------------------------------
  m.def("fVAR",
        [](MatIn y, int p, int c, std::optional<MatIn> exog) {
          const arma::mat Y = as_mat(y);
          arma::mat E;
          if (exog) E = as_mat(*exog);
          VARResult r;
          {
            nb::gil_scoped_release nogil;
            r = fVARChecked_cpp(Y, p, c, exog ? &E : nullptr);
          }
          return var_to_dict(std::move(r));
        },
        "y"_a, "p"_a, "c"_a = 1, "exog"_a = nb::none(),
        "OLS VAR(p). Returns beta, residuals, sigma, p, c, n_exog.");

  m.def("fWoldIRF_into_cpp",
        [](MatIn beta, int c, int p, int horizon) {
          if (horizon < 0) tm_stop("fWoldIRF: 'horizon' must be non-negative.");
          arma::cube out;
          fWoldIRF_into_cpp(as_mat(beta), c, p, horizon, out);
          return to_numpy(std::move(out));
        },
        "beta"_a, "c"_a, "p"_a, "horizon"_a,
        "Reduced-form (Wold) IRF cube, N x N x (horizon + 1).");

  m.def("fCholeskyIRF",
        [](CubeIn wold, MatIn S) {
          return to_numpy(fCholeskyIRF_cpp(as_cube(wold), as_mat(S)));
        },
        "wold"_a, "S"_a, "Structural IRF: slice h = wold[:, :, h] @ S.");

  m.def("fFEVDChol",
        [](CubeIn chol_irf, int shock) {
          FEVDCholResult r = fFEVDChol_cpp(as_cube(chol_irf));
          nb::dict d;
          if (shock == 0) d["fevd"] = to_numpy(std::move(r.fevd));
          else            d["fevd"] = to_numpy(fFEVDCholShock_cpp(r.fevd, shock));
          return d;
        },
        "chol_irf"_a, "shock"_a = 0,
        "FEVD shares. shock = 0: N x N x H cube; shock = j (1-based): N x H.");

  // ---- local projections -------------------------------------------------
  m.def("fLP_cpp",
        [](MatIn Y, MatIn X, int H, int shock_col, double conf_level,
           int nw_lags_base, bool store_full, bool cumulative, int n_threads,
           int nw_offset, bool verbose, std::optional<MatIn> Y_pre,
           bool nw_prewhite) {
          const arma::mat Ym = as_mat(Y), Xm = as_mat(X);
          fLPCheckArgs_cpp(Ym, Xm, H, conf_level, nw_lags_base);
          arma::mat Yp;
          if (Y_pre) {
            Yp = as_mat(*Y_pre);
            fLPCheckYpre_cpp(Yp);
          }
          LPResult r;
          {
            nb::gil_scoped_release nogil;
            r = fLP_internal(Ym, Xm, H, shock_col, conf_level, nw_lags_base,
                             store_full, cumulative, n_threads, nw_offset,
                             verbose, Yp, nw_prewhite);
          }
          fLPCheckRank_cpp(r);

          nb::dict d;
          d["irfs"]       = to_numpy(std::move(r.irfs));
          d["irfs_upper"] = to_numpy(std::move(r.irfs_upper));
          d["irfs_lower"] = to_numpy(std::move(r.irfs_lower));
          d["irfs_se"]    = to_numpy(std::move(r.irfs_se));
          d["nobs"]       = to_numpy(std::move(r.nobs));
          if (store_full) {
            nb::list betas, ses;
            for (auto& b : r.betas) betas.append(to_numpy(std::move(b)));
            for (auto& s : r.ses)   ses.append(to_numpy(std::move(s)));
            d["betas"] = betas;
            d["ses"]   = ses;
          }
          return d;
        },
        "Y"_a, "X"_a, "H"_a, "shock_col"_a, "conf_level"_a, "nw_lags_base"_a,
        "store_full"_a = false, "cumulative"_a = false, "n_threads"_a = 0,
        "nw_offset"_a = 1, "verbose"_a = false, "Y_pre"_a = nb::none(),
        "nw_prewhite"_a = false,
        "Local projection engine (tidyMacro:::fLP_cpp). shock_col is 0-based.");

  // ---- companion form, stability, bands ----------------------------------
  m.def("fCompanionMatrix",
        [](MatIn beta, int c, int p) {
          CompanionMatrixResult r = fCompanionMatrix_cpp(arma::mat(as_mat(beta)), c, p);
          nb::dict d;
          d["comp"] = to_numpy(std::move(r.comp));
          d["N"]    = r.N;
          return d;
        },
        "beta"_a, "c"_a, "p"_a, "Companion matrix of a VAR (Np x Np).");

  m.def("fCheckStability_cpp",
        [](MatIn beta, int c, int p) {
          StabilityResult r = fCheckStability_cpp(as_mat(beta), c, p);
          return nb::make_tuple(r.max_eig, r.stable);
        },
        "beta"_a, "c"_a, "p"_a, "(max |eigenvalue| of the companion matrix, stable).");

  m.def("fGetBands",
        [](CubeIn bootirf, double conf) {
          FGetBandsResult r = fGetBands_cpp(as_cube(bootirf), conf);
          nb::dict d;
          d["upper"]  = to_numpy(std::move(r.upper));
          d["lower"]  = to_numpy(std::move(r.lower));
          d["median"] = to_numpy(std::move(r.median));
          return d;
        },
        "bootirf"_a, "conf"_a = 90.0,
        "Percentile bands (R quantile type 7) over the third dimension.");

  // ---- bootstraps ----------------------------------------------------------
  m.def("fBootstrapVAR",
        [](MatIn y, nb::dict var_result, const std::string& bootscheme,
           std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          tm_set_seed(seed);
          const int T_iter = static_cast<int>(Y.n_rows) - vr.p;
          BootstrapPlan plan = fBootstrapPlan_cpp(bootscheme, T_iter,
                                                  vr.residuals.n_rows, 1);
          arma::mat ynext = fBootstrapVAR_cpp(Y, vr, plan, 0, nullptr);
          arma::vec rad = plan.wild ? arma::vec(plan.signs.col(0))
                                    : arma::vec(T_iter, arma::fill::zeros);
          nb::dict d;
          d["ynext"]      = to_numpy(std::move(ynext));
          d["rademacher"] = to_numpy(arma::mat(rad));
          return d;
        },
        "y"_a, "var_result"_a, "bootscheme"_a = "residual", "seed"_a,
        "One bootstrap pseudo-sample from a fitted VAR.");

  m.def("fBootstrapChol_cpp",
        [](MatIn y, nb::dict var_result, int nboot, int horizon, double conf,
           double conf2, const std::string& bootscheme, std::optional<MatIn> exog,
           int n_threads, bool verbose, std::uint64_t seed, int nboot1) {
          VARResult vr = var_from_dict(var_result);
          fCheckExogArg_cpp(vr.n_exog, exog.has_value());
          const arma::mat Y = as_mat(y);
          arma::mat E;
          if (exog) E = as_mat(*exog);
          const arma::mat* exog_ptr = exog ? &E : nullptr;
          tm_set_seed(seed);
          SVARBootResult r;
          {
            nb::gil_scoped_release nogil;
            if (nboot1 > 0)   // fBootstrapCholCorrected: pass 1, then pass 2
              vr = fBiasCorrectedVAR_cpp(Y, vr, nboot1, bootscheme, exog_ptr,
                                         n_threads, verbose);
            r = fBootstrapChol_cpp(Y, vr, nboot, horizon, conf, conf2, bootscheme,
                                   exog_ptr, n_threads, verbose);
          }
          flush_warnings();
          return svar_boot_dict(std::move(r));
        },
        "y"_a, "var_result"_a, "nboot"_a, "horizon"_a, "conf"_a = 90.0,
        "conf2"_a = 68.0, "bootscheme"_a = "residual", "exog"_a = nb::none(),
        "n_threads"_a = 0, "verbose"_a = false, "seed"_a, "nboot1"_a = 0,
        "Cholesky bootstrap (nboot1 > 0: bias-corrected two-pass version).");

  // ---- Blanchard-Quah, LR-max, Uhlig ---------------------------------------
  m.def("fBQIRF",
        [](CubeIn wold, MatIn K, std::optional<VecIn> scaling) {
          auto sc = opt_vec(scaling);
          return to_numpy(fBQIRFChecked_cpp(as_cube(wold), as_mat(K),
                                            sc ? &*sc : nullptr));
        },
        "wold"_a, "K"_a, "scaling"_a = nb::none(),
        "Blanchard-Quah IRF cube: slice h = wold[:, :, h] @ K, optional scaling.");

  m.def("fMaxIRF",
        [](CubeIn wold, MatIn S, int var_idx) {
          return to_numpy(fMaxIRF_cpp(as_cube(wold), as_mat(S), var_idx));
        },
        "wold"_a, "S"_a, "var_idx"_a, "LR-max structural IRF (N x H); var_idx 1-based.");

  m.def("fUhligMaxShare",
        [](CubeIn wold, MatIn S, int idx) {
          const arma::cube W = as_cube(wold);
          const arma::mat Sm = as_mat(S);
          fCheckSVARPointArgs_cpp(W, Sm, idx, "idx");
          return to_numpy(arma::mat(fUhligMaxShare_cpp(W, Sm, idx - 1)));
        },
        "wold"_a, "S"_a, "idx"_a, "Uhlig max-share rotation vector h2; idx 1-based.");

  m.def("fUhligIRF",
        [](CubeIn wold, MatIn S, int idx) {
          return to_numpy(fUhligIRF_cpp(as_cube(wold), as_mat(S), idx));
        },
        "wold"_a, "S"_a, "idx"_a, "Uhlig max-share structural IRF (N x H); idx 1-based.");

  m.def("fBootstrapBQ_cpp",
        [](MatIn y, nb::dict var_result, int nboot, int horizon, double conf,
           double conf2, const std::string& bootscheme, std::vector<int> cumulate,
           std::optional<VecIn> scaling, std::optional<MatIn> exog, int n_threads,
           bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          ExogArg ex = exog_arg(vr, exog);
          const arma::mat Y = as_mat(y);
          const int N = static_cast<int>(Y.n_cols);
          arma::uvec cum = fCumulateIdx_cpp(arma::conv_to<arma::ivec>::from(cumulate), N);
          auto sc = opt_vec(scaling);
          bool has_s; int s_idx; double s_size;
          fCheckScaling_cpp(sc ? &*sc : nullptr, N, has_s, s_idx, s_size);
          tm_set_seed(seed);
          SVARBootResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapBQ_cpp(Y, vr, nboot, horizon, conf, conf2, bootscheme, cum,
                                 has_s, s_idx, s_size, ex.ptr, n_threads, verbose);
          }
          flush_warnings();
          return svar_boot_dict(std::move(r));
        },
        "y"_a, "var_result"_a, "nboot"_a, "horizon"_a, "conf"_a = 90.0,
        "conf2"_a = 68.0, "bootscheme"_a = "residual",
        "cumulate"_a = std::vector<int>(), "scaling"_a = nb::none(),
        "exog"_a = nb::none(), "n_threads"_a = 0, "verbose"_a = false, "seed"_a,
        "Blanchard-Quah bootstrap (cumulate 1-based).");

  m.def("fBootstrapMax_cpp",
        [](MatIn y, nb::dict var_result, int nboot1, int nboot, int horizon,
           int var_idx, double conf, double conf2, std::vector<int> cumulate,
           std::optional<VecIn> scaling, std::optional<MatIn> exog, int n_threads,
           bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          ExogArg ex = exog_arg(vr, exog);
          const arma::mat Y = as_mat(y);
          const int N = static_cast<int>(Y.n_cols);
          auto sc = opt_vec(scaling);
          arma::uvec cum; bool has_s; int s_idx; double s_size;
          fMaxArgs_cpp(N, var_idx, arma::conv_to<arma::ivec>::from(cumulate),
                       sc ? &*sc : nullptr, cum, has_s, s_idx, s_size);
          tm_set_seed(seed);
          SVARBootResult r;
          {
            nb::gil_scoped_release nogil;
            r = (nboot1 > 0)
                ? fBootstrapMaxCorrected_cpp(Y, vr, nboot1, nboot, horizon, var_idx - 1,
                                             conf, conf2, cum, has_s, s_idx, s_size,
                                             ex.ptr, n_threads, verbose)
                : fBootstrapMax_cpp(Y, vr, nboot, horizon, var_idx - 1, conf, conf2,
                                    cum, has_s, s_idx, s_size, ex.ptr, n_threads,
                                    verbose);
          }
          flush_warnings();
          return svar_boot_dict(std::move(r));
        },
        "y"_a, "var_result"_a, "nboot1"_a, "nboot"_a, "horizon"_a, "var_idx"_a,
        "conf"_a = 90.0, "conf2"_a = 68.0, "cumulate"_a = std::vector<int>(),
        "scaling"_a = nb::none(), "exog"_a = nb::none(), "n_threads"_a = 0,
        "verbose"_a = false, "seed"_a,
        "LR-max bootstrap (nboot1 > 0: bias-corrected); var_idx, cumulate 1-based.");

  m.def("fBootstrapUhlig_cpp",
        [](MatIn y, nb::dict var_result, int nboot1, int nboot, int horizon, int idx,
           double conf, double conf2, std::vector<int> cumulate,
           std::optional<MatIn> exog, int n_threads, bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          ExogArg ex = exog_arg(vr, exog);
          const arma::mat Y = as_mat(y);
          const int N = static_cast<int>(Y.n_cols);
          arma::uvec cum = fUhligArgs_cpp(N, idx, arma::conv_to<arma::ivec>::from(cumulate));
          tm_set_seed(seed);
          SVARBootResult r;
          {
            nb::gil_scoped_release nogil;
            r = (nboot1 > 0)
                ? fBootstrapUhligCorrected_cpp(Y, vr, nboot1, nboot, horizon, idx - 1,
                                               conf, conf2, cum, ex.ptr, n_threads,
                                               verbose)
                : fBootstrapUhlig_cpp(Y, vr, nboot, horizon, idx - 1, conf, conf2, cum,
                                      ex.ptr, n_threads, verbose);
          }
          flush_warnings();
          return svar_boot_dict(std::move(r));
        },
        "y"_a, "var_result"_a, "nboot1"_a, "nboot"_a, "horizon"_a, "idx"_a,
        "conf"_a = 90.0, "conf2"_a = 68.0, "cumulate"_a = std::vector<int>(),
        "exog"_a = nb::none(), "n_threads"_a = 0, "verbose"_a = false, "seed"_a,
        "Uhlig max-share bootstrap (nboot1 > 0: bias-corrected); idx, cumulate 1-based.");

  // ---- OLS and VAR utilities -----------------------------------------------
  m.def("fOLS",
        [](MatIn y, MatIn X, int c, int lag) {
          const int robust = (lag > 0) ? 2 : 1;
          OLSResult r = fOLS_cpp(as_mat(y), as_mat(X), c, robust, lag, 0);
          nb::dict d;
          d["beta"] = to_numpy(std::move(r.beta));
          d["fitted"] = to_numpy(std::move(r.fitted));
          d["err"] = to_numpy(std::move(r.err));
          d["r2"] = r.r2;
          d["r2adj"] = r.r2adj;
          d["F"] = r.F;
          d["Frobust"] = r.Frobust;
          d["fitted_partial"] = to_numpy(std::move(r.fitted_partial));
          return d;
        },
        "y"_a, "X"_a, "c"_a = 1, "lag"_a = 0,
        "OLS with White (lag = 0) or Newey-West (lag > 0) robust F.");

  m.def("fGetShock",
        [](MatIn residuals, MatIn sigma_full, VecIn s, double shockSize,
           const std::string& normalize) {
          return to_numpy_vec(fGetShock_cpp(as_mat(residuals), as_mat(sigma_full),
                                            vec_arg(s), shockSize, normalize));
        },
        "residuals"_a, "sigma_full"_a, "s"_a, "shockSize"_a = 1.0,
        "normalize"_a = "unit", "Structural shock series (Stock-Watson 2018).");

  m.def("fPolyConvolve",
        [](CubeIn A, CubeIn B, int nlags) {
          return to_numpy(fPolyConvolve_cpp(as_cube(A), as_cube(B), nlags));
        },
        "A"_a, "B"_a, "nlags"_a, "Product of two matrix lag polynomials.");

  m.def("fSpectralFEVD",
        [](CubeIn D, MatIn irf_s, VecIn band, int J, bool fourier) {
          return to_numpy_vec(fSpectralFEVD_cpp(as_cube(D), as_mat(irf_s),
                                                vec_arg(band), J, fourier));
        },
        "D"_a, "irf_s"_a, "band"_a, "J"_a, "fourier"_a = true,
        "Share of variance at business-cycle frequencies due to one shock.");

  m.def("fGenerateVARData",
        [](MatIn y, int p, int c, MatIn beta, MatIn residuals) {
          return to_numpy(fGenerateVARData_cpp(as_mat(y), p, c, as_mat(beta),
                                               as_mat(residuals)));
        },
        "y"_a, "p"_a, "c"_a, "beta"_a, "residuals"_a, "Simulate a VAR forward.");

  m.def("fAICBIC",
        [](MatIn y, int pmax, int c, std::optional<MatIn> exog) {
          arma::mat E;
          if (exog) E = as_mat(*exog);
          AICBICResult r = fAICBIC_cpp(as_mat(y), pmax, c, exog ? &E : nullptr);
          nb::dict d;
          d["aic"] = r.aic;
          d["bic"] = r.bic;
          d["hq"] = r.hq;
          return d;
        },
        "y"_a, "pmax"_a, "c"_a, "exog"_a = nb::none(), "Lag order by AIC, BIC, HQ.");

  m.def("fVARX",
        [](MatIn y, MatIn ex, int p, int c) {
          VARXResult r = fVARX_cpp(as_mat(y), as_mat(ex), p, c);
          nb::dict d;
          d["beta"] = to_numpy(std::move(r.beta));
          d["residuals"] = to_numpy(std::move(r.residuals));
          return d;
        },
        "y"_a, "ex"_a, "p"_a, "c"_a, "VAR with exogenous variables and their lags.");

  m.def("fHistDec",
        [](MatIn y, nb::dict var_result, MatIn K, int series) {
          HistDecResult r = fHistDecChecked_cpp(as_mat(y), var_from_dict(var_result),
                                                as_mat(K), series);
          nb::dict d;
          d["histdec"] = to_numpy(std::move(r.histdec));
          d["ystar"] = to_numpy_vec(std::move(r.ystar));
          return d;
        },
        "y"_a, "fVAR"_a, "K"_a, "series"_a, "Historical decomposition of one series.");

  // ---- external instruments -------------------------------------------------
  m.def("fMBBVAR",
        [](MatIn eps, int lags, int BlockSize, std::optional<MatIn> M,
           std::uint64_t seed) {
          arma::mat Mm;
          if (M) Mm = as_mat(*M);
          MBBSamplerState st = fmbb_precompute_cpp(as_mat(eps), lags, BlockSize,
                                                   M ? &Mm : nullptr);
          tm_set_seed(seed);
          MBBVARResult r = fmbb_sample_cpp(st, fmbb_draw_cpp(st, 1).col(0));
          nb::dict d;
          d["eps_boot"] = to_numpy(std::move(r.eps_boot));
          d["M_boot"] = to_numpy(std::move(r.M_boot));
          return d;
        },
        "eps"_a, "lags"_a, "BlockSize"_a, "M"_a = nb::none(), "seed"_a,
        "One moving-block bootstrap draw of residuals (and instruments).");

  m.def("fBootstrapIVMBB",
        [](MatIn y, nb::dict var_result, MatIn Z, int nboot, int blocksize,
           std::vector<int> adjustZ, std::vector<int> adjustu, int policyvar,
           int horizon, double conf, double conf2, std::optional<MatIn> exog,
           int n_threads, bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          fCheckExogArg_cpp(vr.n_exog, exog.has_value());
          fCheckBootArgs_cpp(Y, vr, nboot, horizon, conf, conf2);
          fCheckIVMBBArgs_cpp(Y, blocksize, policyvar);
          arma::mat E;
          if (exog) E = as_mat(*exog);
          const arma::mat Zm = as_mat(Z);
          tm_set_seed(seed);
          BootstrapIVMBBResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapIVMBB_cpp(Y, vr, Zm, nboot, blocksize, as_ivec(adjustZ),
                                    as_ivec(adjustu), policyvar, horizon, conf, conf2,
                                    exog ? &E : nullptr, n_threads, verbose);
          }
          flush_warnings();
          nb::dict d;
          d["upper"] = to_numpy(std::move(r.upper));
          d["lower"] = to_numpy(std::move(r.lower));
          d["upper2"] = to_numpy(std::move(r.upper2));
          d["lower2"] = to_numpy(std::move(r.lower2));
          d["point"] = to_numpy(std::move(r.point));
          d["conf"] = to_numpy_vec(arma::vec({conf, conf2}));
          return d;
        },
        "y"_a, "var_result"_a, "Z"_a, "nboot"_a, "blocksize"_a, "adjustZ"_a,
        "adjustu"_a, "policyvar"_a, "horizon"_a, "conf"_a = 90.0, "conf2"_a = 68.0,
        "exog"_a = nb::none(), "n_threads"_a = 0, "verbose"_a = false, "seed"_a,
        "Proxy-SVAR IRFs with moving-block bootstrap bands.");

  m.def("fFEVDIV",
        [](VecIn s, MatIn S, CubeIn wold, int N, int hor, MatIn sigma, MatIn u,
           int T1, int p) {
          FEVDIVResult r = fFEVDIV_cpp(vec_arg(s), as_mat(S), as_cube(wold), N, hor,
                                       as_mat(sigma), as_mat(u), T1, p);
          nb::dict d;
          d["scaler"] = to_numpy_vec(std::move(r.scaler));
          d["ivirf_scaled"] = to_numpy(std::move(r.ivirf_scaled));
          d["oil_news_unit_var"] = to_numpy_vec(arma::vec(r.oil_news_unit_var.t()));
          d["check_uv"] = to_numpy(std::move(r.check_uv));
          d["denom"] = to_numpy(std::move(r.denom));
          d["fFEVDIV"] = to_numpy(std::move(r.fFEVDIV));
          return d;
        },
        "s"_a, "S"_a, "wold"_a, "N"_a, "hor"_a, "sigma"_a, "u"_a, "T1"_a, "p"_a,
        "FEVD of an IV-identified shock.");

  m.def("fHDIV",
        [](MatIn residuals, MatIn sigma, VecIn s, MatIn beta, int c, int p) {
          HDIVResult r = fHDIV_cpp(as_mat(residuals), as_mat(sigma), vec_arg(s),
                                   as_mat(beta), c, p);
          nb::dict d;
          d["HDshock"] = to_numpy(std::move(r.HDshock));
          return d;
        },
        "residuals"_a, "sigma"_a, "s"_a, "beta"_a, "c"_a, "p"_a,
        "Historical contribution of an IV-identified shock.");

  m.def("fBootstrapHDIV",
        [](MatIn y, nb::dict var_result, MatIn Z, VecIn s, int nboot, int blocksize,
           std::vector<int> adjustZ, std::vector<int> adjustu, int policyvar,
           double conf, int n_threads, bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          fCheckBootHDIVArgs_cpp(Y, vr, nboot, policyvar, conf);
          const arma::mat Zm = as_mat(Z);
          const arma::vec sv = vec_arg(s);
          tm_set_seed(seed);
          BootstrapHDIVResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapHDIV_cpp(Y, vr, Zm, sv, nboot, blocksize, as_ivec(adjustZ),
                                   as_ivec(adjustu), policyvar, conf, n_threads,
                                   verbose);
          }
          flush_warnings();
          nb::dict d;
          d["HDshock"] = to_numpy(std::move(r.HDshock));
          d["upper"] = to_numpy(std::move(r.upper));
          d["lower"] = to_numpy(std::move(r.lower));
          return d;
        },
        "y"_a, "var_result"_a, "Z"_a, "s"_a, "nboot"_a, "blocksize"_a, "adjustZ"_a,
        "adjustu"_a, "policyvar"_a = 1, "conf"_a = 90.0, "n_threads"_a = 0,
        "verbose"_a = false, "seed"_a, "MBB bands for the IV historical decomposition.");

  m.def("fMSW",
        [](nb::dict var_result, MatIn Z, MatIn finaldata, std::vector<int> adjustu,
           int hor, int nvar, double scale, double confidence, int NWlags) {
          const arma::mat Zm = as_mat(Z);
          fMSWCheckArgs_cpp(Zm, NWlags);
          VARResult vr = var_from_dict(var_result);
          MSWResult r = fMSWFromVAR_cpp(vr, Zm, as_mat(finaldata), as_ivec(adjustu),
                                        hor, nvar, scale, confidence, NWlags);
          nb::dict d;
          d["IRF"] = to_numpy(std::move(r.IRF));
          d["IRFstderr"] = to_numpy(std::move(r.IRFstderr));
          d["Dmlbound"] = to_numpy(std::move(r.Dmlbound));
          d["Dmubound"] = to_numpy(std::move(r.Dmubound));
          d["MSWlbound"] = to_numpy(std::move(r.MSWlbound));
          d["MSWubound"] = to_numpy(std::move(r.MSWubound));
          d["Waldstat"] = r.Waldstat;
          d["Fstat"] = r.Fstat;
          return d;
        },
        "var_result"_a, "Z"_a, "finaldata"_a, "adjustu"_a, "hor"_a = 48,
        "nvar"_a = 1, "scale"_a = 1.0, "confidence"_a = 0.9, "NWlags"_a = 0,
        "Montiel Olea-Stock-Watson weak-IV robust (Anderson-Rubin) and delta-method bands.");
  // ---- invertibility / recoverability, IV impact columns (slice 5) -------
  m.def("fRecoverBIV_cpp",
        [](MatIn resid_sub, MatIn Z_sub, MatIn sigma, int ntotcoeff) {
          IVColumnResult r = fIVColumn_cpp(as_mat(resid_sub), as_mat(Z_sub),
                                           as_mat(sigma), ntotcoeff);
          nb::dict d;
          d["b1"] = to_numpy_vec(std::move(r.b1));
          d["B"] = to_numpy(std::move(r.B));
          d["sigma_b"] = to_numpy(std::move(r.sigma_b));
          d["fs_beta"] = to_numpy_vec(std::move(r.fs_beta));
          d["fs_F"] = r.fs_F;
          d["fs_r2"] = r.fs_r2;
          d["shock_sd"] = r.shock_sd;
          d["n_iv"] = r.n_iv;
          return d;
        },
        "resid_sub"_a, "Z_sub"_a, "sigma"_a, "ntotcoeff"_a,
        "Proxy-SVAR impact column (Mertens-Ravn / Gertler-Karadi) and completed B.");

  m.def("fRecoverBIVMulti_cpp",
        [](MatIn resid_sub, MatIn Z_sub, int ntotcoeff) {
          IVColumnsResult r = fIVColumns_cpp(as_mat(resid_sub), as_mat(Z_sub), ntotcoeff);
          nb::dict d;
          d["B"] = to_numpy(std::move(r.B));
          d["sigma_b"] = to_numpy(std::move(r.sigma_b));
          d["fs_beta"] = to_numpy(std::move(r.fs_beta));
          d["fs_F"] = to_numpy_vec(std::move(r.fs_F));
          d["fs_r2"] = to_numpy_vec(std::move(r.fs_r2));
          d["relEig"] = to_numpy_vec(std::move(r.relEig));
          d["n_iv"] = r.n_iv;
          return d;
        },
        "resid_sub"_a, "Z_sub"_a, "ntotcoeff"_a,
        "k proxy-SVAR impact columns from k instruments (VARiriv_B.m algebra).");

  m.def("fBootstrapIVInvertible",
        [](MatIn y, VecIn instr, nb::dict var_result, int nboot, int p, int c, int hor,
           std::vector<int> cumu, double conf, double conf2, int n_threads, bool unit,
           double size, int unit_var, bool store_draws, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          const arma::vec z = vec_arg(instr);
          fCheckIVInvertibleArgs_cpp(Y, z, vr, nboot, hor, conf, conf2, unit, size,
                                     unit_var);
          tm_set_seed(seed);
          IVBootBandsResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapIVInvertibleBands_cpp(Y, z, vr, nboot, p, c, hor, as_ivec(cumu),
                                                conf, conf2, n_threads, unit, size,
                                                unit_var);
          }
          flush_warnings();
          return iv_boot_dict(std::move(r), store_draws);
        },
        "y"_a, "instr"_a, "var_result"_a, "nboot"_a, "p"_a, "c"_a, "hor"_a, "cumu"_a,
        "conf"_a = 90.0, "conf2"_a = 68.0, "n_threads"_a = 0, "unit"_a = false,
        "size"_a = 1.0, "unit_var"_a = 1, "store_draws"_a = false, "seed"_a,
        "Wild-bootstrap bands for the invertibility-robust IV IRF.");

  m.def("fBootstrapIVRecover",
        [](MatIn y, VecIn instr, nb::dict var_result, VecIn noise, VecIn delta, int nboot,
           int p, int c, int r_, int hor, std::vector<int> cumu, double conf, double conf2,
           int n_threads, bool unit, double size, int unit_var, bool store_draws,
           std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          const arma::vec z = vec_arg(instr), nz = vec_arg(noise), dl = vec_arg(delta);
          fCheckIVRecoverArgs_cpp(Y, z, vr, nz, dl, nboot, r_, hor, conf, conf2, unit,
                                  size, unit_var);
          tm_set_seed(seed);
          IVBootBandsResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapIVRecoverBands_cpp(Y, z, vr, nz, dl, nboot, p, c, r_, hor,
                                             as_ivec(cumu), conf, conf2, n_threads, unit,
                                             size, unit_var);
          }
          flush_warnings();
          return iv_boot_dict(std::move(r), store_draws);
        },
        "y"_a, "instr"_a, "var_result"_a, "noise"_a, "delta"_a, "nboot"_a, "p"_a, "c"_a,
        "r"_a, "hor"_a, "cumu"_a, "conf"_a = 90.0, "conf2"_a = 68.0, "n_threads"_a = 0,
        "unit"_a = false, "size"_a = 1.0, "unit_var"_a = 1, "store_draws"_a = false,
        "seed"_a, "Bootstrap bands for the recoverability-robust IV IRF.");
  // ---- sign / narrative / sign+IV restrictions (slice 6) -----------------
  m.def("fGenerateQ",
        [](int N, std::uint64_t seed) {
          tm_set_seed(seed);
          return to_numpy(fGenerateQ_cpp(N));
        },
        "N"_a, "seed"_a, "Haar-distributed N x N orthonormal matrix (QR of a Gaussian draw).");

  m.def("fCheckRestrictions",
        [](CubeIn irf, int shock, VecIn restr, std::vector<long long> hor_vec) {
          arma::rowvec rr = vec_arg(restr).t();
          arma::uvec hv(hor_vec.size());
          for (size_t i = 0; i < hor_vec.size(); ++i) {
            if (hor_vec[i] < 0) tm_stop("hor_vec must use 1-indexed horizons.");
            hv(i) = static_cast<arma::uword>(hor_vec[i]);
          }
          return fCheckRestrictionsChecked_cpp(as_cube(irf), shock, rr, hv);
        },
        "irf"_a, "shock"_a, "restr"_a, "hor_vec"_a,
        "1 / 0 / -1: restrictions hold / all fail / mixed for one shock.");

  m.def("fVARPosterior_cpp",
        [](MatIn y, int p, int c, int ndraws, int seed, std::optional<MatIn> exog) {
          arma::mat E;
          if (exog) E = as_mat(*exog);
          VARPosteriorDraws r = fVARPosteriorDraws_cpp(as_mat(y), p, c, ndraws, seed,
                                                       exog ? &E : nullptr);
          nb::dict d;
          d["beta_draws"] = to_numpy(std::move(r.beta_draws));
          d["sigma_draws"] = to_numpy(std::move(r.sigma_draws));
          return d;
        },
        "y"_a, "p"_a, "c"_a, "ndraws"_a, "seed"_a = 42, "exog"_a = nb::none(),
        "Normal-inverse-Wishart posterior draws of a VAR (flat prior).");

  m.def("fCheckNarrative_cpp",
        [](MatIn B, MatIn resid, std::optional<UVecIn> ns_shock,
           std::optional<UVecIn> ns_period, std::optional<VecIn> ns_sign,
           std::optional<UVecIn> nd_shock, std::optional<UVecIn> nd_period,
           std::optional<UVecIn> nd_var, int n_mc, int seed) {
          NarrativeCheckResult r = fCheckNarrativeOne_cpp(
              as_mat(B), as_mat(resid), as_uvec(ns_shock), as_uvec(ns_period),
              as_vec_opt(ns_sign), as_uvec(nd_shock), as_uvec(nd_period),
              as_uvec(nd_var), n_mc, seed);
          nb::dict d;
          d["pass"] = r.pass;
          d["weight"] = r.weight;
          return d;
        },
        "B"_a, "resid"_a, "narr_sign_shock"_a = nb::none(),
        "narr_sign_period"_a = nb::none(), "narr_sign_sign"_a = nb::none(),
        "narr_dom_shock"_a = nb::none(), "narr_dom_period"_a = nb::none(),
        "narr_dom_var"_a = nb::none(), "n_mc"_a = 0, "seed"_a = 42,
        "Narrative sign / dominance screen of one impact matrix.");

  m.def("fSignRestrictions_cpp",
        [](MatIn sigma, MatIn SIGN, int sr_hor, int sr_rot, std::optional<MatIn> Bfix,
           std::optional<MatIn> beta, int p, int c, int seed) {
          arma::mat Bf, be;
          if (Bfix) Bf = as_mat(*Bfix);
          if (beta) be = as_mat(*beta);
          SignRotationOneResult r = fSignRestrictionsOne_cpp(
              as_mat(sigma), as_mat(SIGN), sr_hor, sr_rot, Bfix ? &Bf : nullptr,
              beta ? &be : nullptr, p, c, seed);
          nb::dict d;
          d["B"] = to_numpy(std::move(r.B));
          d["n_tried"] = r.n_tried;
          d["found"] = r.found;
          return d;
        },
        "sigma"_a, "SIGN"_a, "sr_hor"_a = 1, "sr_rot"_a = 500, "Bfix"_a = nb::none(),
        "beta"_a = nb::none(), "p"_a = 1, "c"_a = 1, "seed"_a = 42,
        "One rotation search for an impact matrix satisfying sign restrictions.");

  m.def("fSignRestrictionsAll_cpp",
        [](MatIn sigma, MatIn SIGN, int sr_hor, int sr_rot, std::optional<MatIn> Bfix,
           std::optional<MatIn> beta, int p, int c, int seed) {
          arma::mat Bf, be;
          if (Bfix) Bf = as_mat(*Bfix);
          if (beta) be = as_mat(*beta);
          SignRotationAllResult r;
          {
            nb::gil_scoped_release nogil;
            r = fSignRestrictionsCollect_cpp(as_mat(sigma), as_mat(SIGN), sr_hor, sr_rot,
                                             Bfix ? &Bf : nullptr, beta ? &be : nullptr,
                                             p, c, seed);
          }
          nb::dict d;
          d["Ball"] = to_numpy(std::move(r.Ball));
          d["n_found"] = r.n_found;
          d["n_tried"] = r.n_tried;
          d["n_ruled_out"] = r.n_ruled_out;
          d["infeasible"] = r.infeasible;
          d["found"] = r.found;
          return d;
        },
        "sigma"_a, "SIGN"_a, "sr_hor"_a = 1, "sr_rot"_a = 500, "Bfix"_a = nb::none(),
        "beta"_a = nb::none(), "p"_a = 1, "c"_a = 1, "seed"_a = 42,
        "All accepted rotations among sr_rot draws (Bianchi-Sokol collector).");

  m.def("fSR_cpp",
        [](MatIn y, int p, int c, MatIn SIGN, int nsteps, int ndraws, int sr_hor,
           int sr_rot, int max_post_draws, double conf, int inference,
           std::optional<MatIn> Bfix, std::optional<UVecIn> ns_shock,
           std::optional<UVecIn> ns_period, std::optional<VecIn> ns_sign,
           std::optional<UVecIn> nd_shock, std::optional<UVecIn> nd_period,
           std::optional<UVecIn> nd_var, int narr_weight_mc, bool resid_from_draw,
           bool store_draws, std::optional<MatIn> exog, int n_threads, int seed,
           bool verbose, std::optional<VecIn> bands_conf,
           std::optional<nb::dict> fitted_var) {
          const arma::mat Y = as_mat(y), S = as_mat(SIGN);
          arma::mat Bf, E;
          if (Bfix) Bf = as_mat(*Bfix);
          if (exog) E = as_mat(*exog);
          arma::vec lv;
          if (bands_conf) lv = vec_arg(*bands_conf);
          VARResult fit;
          if (fitted_var) fit = var_from_dict(*fitted_var);
          const arma::uvec a1 = as_uvec(ns_shock), a2 = as_uvec(ns_period),
                           a4 = as_uvec(nd_shock), a5 = as_uvec(nd_period),
                           a6 = as_uvec(nd_var);
          const arma::vec a3 = as_vec_opt(ns_sign);
          SRResult r;
          {
            nb::gil_scoped_release nogil;
            r = fSR_core_cpp(Y, p, c, S, nsteps, ndraws, sr_hor, sr_rot, max_post_draws,
                             conf, inference, Bfix ? &Bf : nullptr, a1, a2, a3, a4, a5, a6,
                             narr_weight_mc, resid_from_draw, exog ? &E : nullptr,
                             n_threads, seed, verbose, bands_conf ? &lv : nullptr,
                             fitted_var ? &fit : nullptr, SRAllocator());
          }
          std::fflush(stdout);
          nb::dict d;
          d["IRmed"] = to_numpy(std::move(r.IRmed));
          d["IRinf"] = to_numpy(arma::cube(r.IRlo[0]));
          d["IRsup"] = to_numpy(arma::cube(r.IRhi[0]));
          d["VDmed"] = to_numpy(std::move(r.VDmed));
          d["VDinf"] = to_numpy(arma::cube(r.VDlo[0]));
          d["VDsup"] = to_numpy(arma::cube(r.VDhi[0]));
          d["Ball"] = to_numpy(std::move(r.Ball));
          d["beta_all"] = to_numpy(std::move(r.beta_all));
          d["Bmed"] = to_numpy(std::move(r.Bmed));
          d["Bfp"] = to_numpy(std::move(r.Bfp));
          d["IRfp"] = to_numpy(std::move(r.IRfp));
          d["VDfp"] = to_numpy(std::move(r.VDfp));
          d["fp_index"] = r.fp_index;
          d["weights"] = to_numpy_vec(std::move(r.weights));
          d["n_tried"] = to_numpy_vec(std::move(r.n_tried));
          d["accept_rate"] = r.accept_rate;
          d["ndraws_tried"] = r.ndraws_tried;
          d["n_param_draws"] = r.n_param_draws;
          d["n_ruled_out"] = r.n_ruled_out;
          d["n_failed"] = r.n_failed;
          d["n_errors"] = r.n_errors;
          d["first_error"] = r.first_error;
          nb::list bands;
          for (size_t l = 0; l < r.levels.n_elem; ++l) {
            nb::dict b;
            b["IRinf"] = to_numpy(std::move(r.IRlo[l]));
            b["IRsup"] = to_numpy(std::move(r.IRhi[l]));
            b["VDinf"] = to_numpy(std::move(r.VDlo[l]));
            b["VDsup"] = to_numpy(std::move(r.VDhi[l]));
            bands.append(b);
          }
          d["bands"] = bands;
          nb::dict v;
          v["beta"] = to_numpy(std::move(r.var.beta));
          v["residuals"] = to_numpy(std::move(r.var.residuals));
          v["sigma"] = to_numpy(std::move(r.var.sigma));
          v["p"] = p;
          v["c"] = c;
          v["n_exog"] = r.var.n_exog;
          d["var"] = v;
          if (store_draws) {
            arma::mat ir = r.n_failed == 0 ? std::move(r.IRall) : arma::mat(r.IRall.head_cols(r.n_ok));
            arma::mat vd = r.n_failed == 0 ? std::move(r.VDall) : arma::mat(r.VDall.head_cols(r.n_ok));
            d["IRall"] = to_numpy(std::move(ir));
            d["VDall"] = to_numpy(std::move(vd));
          }
          return d;
        },
        "y"_a, "p"_a, "c"_a, "SIGN"_a, "nsteps"_a = 40, "ndraws"_a = 500, "sr_hor"_a = 1,
        "sr_rot"_a = 500, "max_post_draws"_a = 1000, "conf"_a = 90.0, "inference"_a = 1,
        "Bfix"_a = nb::none(), "narr_sign_shock"_a = nb::none(),
        "narr_sign_period"_a = nb::none(), "narr_sign_sign"_a = nb::none(),
        "narr_dom_shock"_a = nb::none(), "narr_dom_period"_a = nb::none(),
        "narr_dom_var"_a = nb::none(), "narr_weight_mc"_a = 0, "resid_from_draw"_a = false,
        "store_draws"_a = true, "exog"_a = nb::none(), "n_threads"_a = 0, "seed"_a = 42,
        "verbose"_a = false, "bands_conf"_a = nb::none(), "fitted_var"_a = nb::none(),
        "Bayesian sign / narrative / sign+IV restriction engine (SR.m).");
  // ---- LP-IV, nonlinear LP, panel LP, LP-DiD, HD of a shock (slice 7) ----
  m.def("fLPIV_cpp",
        [](MatIn Y, VecIn D, MatIn Z, MatIn C, int H, double conf_level, int nw_lags_iv,
           bool cumulative, int n_threads, bool verbose, std::optional<MatIn> Y_pre,
           bool nw_prewhite) {
          const arma::mat Ym = as_mat(Y), Zm = as_mat(Z), Cm = as_mat(C);
          const arma::vec Dv = vec_arg(D);
          arma::mat P;
          if (Y_pre) P = as_mat(*Y_pre);
          LPIVResult r;
          {
            nb::gil_scoped_release nogil;
            r = fLPIVChecked_cpp(Ym, Dv, Zm, Cm, H, conf_level, nw_lags_iv, cumulative,
                                 n_threads, verbose, Y_pre ? &P : nullptr, nw_prewhite);
          }
          std::fflush(stdout);
          nb::dict d;
          d["irfs"] = to_numpy(std::move(r.irfs));
          d["irfs_upper"] = to_numpy(std::move(r.irfs_upper));
          d["irfs_lower"] = to_numpy(std::move(r.irfs_lower));
          d["irfs_se"] = to_numpy(std::move(r.irfs_se));
          d["Fstat_fs"] = to_numpy(std::move(r.Fstat_fs));
          d["rsqr_fs"] = to_numpy(std::move(r.rsqr_fs));
          d["nobs"] = to_numpy(std::move(r.nobs));
          return d;
        },
        "Y"_a, "D"_a, "Z"_a, "C"_a, "H"_a, "conf_level"_a, "nw_lags_iv"_a,
        "cumulative"_a = false, "n_threads"_a = 0, "verbose"_a = false,
        "Y_pre"_a = nb::none(), "nw_prewhite"_a = false, "LP-IV (2SLS per horizon) engine.");

  m.def("fNLLP_cpp",
        [](MatIn Y, MatIn X, int H, int shock_col, int specification, VecIn state,
           std::vector<int> common_cols, int nw_lags_base, bool store_full,
           bool cumulative, bool balanced, int n_threads, int nw_offset, bool verbose,
           std::optional<MatIn> Y_pre, bool nw_prewhite) {
          const arma::mat Ym = as_mat(Y), Xm = as_mat(X);
          const arma::vec st = vec_arg(state);
          arma::mat P;
          if (Y_pre) P = as_mat(*Y_pre);
          NLLPResult r;
          {
            nb::gil_scoped_release nogil;
            r = fNLLPChecked_cpp(Ym, Xm, H, shock_col, specification, st, common_cols,
                                 nw_lags_base, store_full, cumulative, balanced,
                                 n_threads, nw_offset, verbose, Y_pre ? &P : nullptr,
                                 nw_prewhite);
          }
          std::fflush(stdout);
          nb::dict d;
          d["irfs"] = to_numpy(std::move(r.irfs));
          d["irfs_se"] = to_numpy(std::move(r.irfs_se));
          d["irfs_cov"] = to_numpy(std::move(r.irfs_cov));
          d["diff"] = to_numpy(std::move(r.diff));
          d["diff_se"] = to_numpy(std::move(r.diff_se));
          d["nobs"] = to_numpy(std::move(r.nobs));
          if (store_full) {
            nb::list b, se;
            for (auto& x : r.betas) b.append(to_numpy(std::move(x)));
            for (auto& x : r.ses) se.append(to_numpy(std::move(x)));
            d["betas"] = b;
            d["ses"] = se;
          }
          return d;
        },
        "Y"_a, "X"_a, "H"_a, "shock_col"_a, "specification"_a, "state"_a,
        "common_cols"_a = std::vector<int>(), "nw_lags_base"_a = 0, "store_full"_a = false,
        "cumulative"_a = false, "balanced"_a = false, "n_threads"_a = 0,
        "nw_offset"_a = 1, "verbose"_a = false, "Y_pre"_a = nb::none(),
        "nw_prewhite"_a = false, "Nonlinear / state-dependent LP engine.");

  m.def("fLPPanel_cpp",
        [](MatIn y, MatIn s, MatIn X, MatIn W, IMatIn FE, std::vector<long long> i_index,
           std::vector<long long> t_index, int H, int p_max, int ssc_mode, bool cumulative,
           int cluster_mode, int n_threads, bool verbose) {
          const arma::mat ym = as_mat(y), sm = as_mat(s), Xm = as_mat(X), Wm = as_mat(W);
          arma::imat FEm(FE.shape(0), FE.shape(1));
          for (size_t j = 0; j < FE.shape(1); ++j)
            for (size_t i = 0; i < FE.shape(0); ++i) FEm(i, j) = FE(i, j);
          const arma::ivec ii = ivec_arg(i_index), ti = ivec_arg(t_index);
          LPPanelResult r;
          {
            nb::gil_scoped_release nogil;
            r = fLPPanelChecked_cpp(ym, sm, Xm, Wm, FEm, ii, ti, H, p_max, ssc_mode,
                                    cumulative, cluster_mode, n_threads, verbose);
          }
          flush_warnings();
          nb::dict d;
          d["estimate"] = to_numpy(std::move(r.estimate));
          d["SE"] = to_numpy(std::move(r.SE));
          d["df"] = to_numpy(std::move(r.df));
          d["status"] = to_numpy_vec(std::move(r.status));
          d["converged"] = to_numpy_vec(std::move(r.converged));
          d["nobs"] = to_numpy_vec(std::move(r.nobs));
          return d;
        },
        "y"_a, "s"_a, "X"_a, "W"_a, "FE"_a, "i_index"_a, "t_index"_a, "H"_a, "p_max"_a,
        "ssc_mode"_a = 0, "cumulative"_a = false, "cluster_mode"_a = 0, "n_threads"_a = 0,
        "verbose"_a = false, "Panel local projections engine (HDFE + cluster SE).");

  m.def("fLPDID_cpp",
        [](VecIn y, VecIn treat, MatIn X, std::vector<long long> i_index,
           std::vector<long long> t_index, std::vector<long long> cl_index, int pre_window,
           int post_window, bool nonabsorbing, int Lwin, int ccc, bool pmd, bool reweight,
           int n_threads, bool verbose) {
          const arma::vec yv = vec_arg(y), tv = vec_arg(treat);
          const arma::mat Xm = as_mat(X);
          const arma::ivec ii = ivec_arg(i_index), ti = ivec_arg(t_index),
                           ci = ivec_arg(cl_index);
          LPDIDResult r;
          {
            nb::gil_scoped_release nogil;
            r = fLPDID_core_cpp(yv, tv, Xm, ii, ti, ci, pre_window, post_window,
                                nonabsorbing, Lwin, ccc, pmd, reweight, n_threads, verbose);
          }
          nb::dict d;
          d["event_time"] = to_numpy_vec(std::move(r.event_time));
          d["estimate"] = to_numpy_vec(std::move(r.estimate));
          d["se"] = to_numpy_vec(std::move(r.se));
          d["nobs"] = to_numpy_vec(std::move(r.nobs));
          d["nclust"] = to_numpy_vec(std::move(r.nclust));
          d["ndrop"] = to_numpy_vec(std::move(r.ndrop));
          return d;
        },
        "y"_a, "treat"_a, "X"_a, "i_index"_a, "t_index"_a, "cl_index"_a, "pre_window"_a,
        "post_window"_a, "nonabsorbing"_a, "Lwin"_a, "ccc"_a, "pmd"_a, "reweight"_a,
        "n_threads"_a, "verbose"_a = false, "LP-DiD engine (Dube-Girardi-Jorda-Taylor).");

  m.def("fHDShock_cpp",
        [](MatIn y, MatIn beta, MatIn B, int p, int c, std::optional<MatIn> exog) {
          arma::mat E;
          if (exog) E = as_mat(*exog);
          HDShockResult r = fHDCompute_cpp(as_mat(y), as_mat(beta), as_mat(B), p, c, E);
          nb::dict d;
          d["shock"] = to_numpy(std::move(r.shock));
          d["init"] = to_numpy(std::move(r.init));
          d["const"] = to_numpy(std::move(r.cons));
          d["exo"] = to_numpy(std::move(r.exo));
          d["endo"] = to_numpy(std::move(r.endo));
          return d;
        },
        "y"_a, "beta"_a, "B"_a, "p"_a, "c"_a, "exog"_a = nb::none(),
        "Historical decomposition of y into structural shocks.");
  // ---- identification through heteroskedasticity, proxy (Kaenzig 2021) ---
  // Zc / indsR2: control group, both given or both None (treatment only).
  m.def("fHeteroIRF",
        [](nb::dict var_result, MatIn Z, std::vector<int> adjustu, std::vector<int> indsR1,
           int hor, int nvar, double scale, std::optional<MatIn> Zc,
           std::optional<std::vector<int>> indsR2) {
          VARResult vr = var_from_dict(var_result);
          fRequireNoExog_cpp(vr.n_exog, "fHeteroIRF");
          const arma::mat Zm = as_mat(Z);
          const arma::ivec adj = as_ivec(adjustu), r1 = as_ivec(indsR1);
          arma::mat Zcm;
          arma::ivec r2;
          if (Zc) Zcm = as_mat(*Zc);
          if (indsR2) r2 = as_ivec(*indsR2);
          fCheckHeteroIRFArgs_cpp(vr, static_cast<int>(vr.residuals.n_cols), Zm, adj, r1,
                                  Zcm, r2, nvar, "fHeteroIRF");
          const arma::mat eta = vr.residuals.rows(adj(0) - 1, adj(1) - 1);
          HeteroIRFResult r = fHeteroIRF_cpp(vr.beta, vr.c, eta, Zm, r1, Zcm, r2, vr.p, hor,
                                             nvar, scale);
          nb::dict d;
          d["IRF"] = to_numpy(std::move(r.IRF));
          d["b1"] = to_numpy_vec(std::move(r.b1));
          return d;
        },
        "var_result"_a, "Z"_a, "adjustu"_a, "indsR1"_a, "hor"_a, "nvar"_a, "scale"_a,
        "Zc"_a = nb::none(), "indsR2"_a = nb::none(),
        "Heteroskedasticity-based identification with a proxy (treatment / control).");

  m.def("fBootstrapHetero",
        [](MatIn y, nb::dict var_result, MatIn Z, std::vector<int> indsR1,
           std::vector<int> adjustu, int nboot, int blocksize, int hor, int nvar,
           double scale, double conf, double conf2, int n_threads, bool verbose,
           std::optional<MatIn> Zc, std::optional<std::vector<int>> indsR2,
           std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          fRequireNoExog_cpp(vr.n_exog, "fBootstrapHetero");
          fCheckDrawArgs_cpp(nboot, hor, conf, conf2);
          const arma::mat Zm = as_mat(Z);
          const arma::ivec adj = as_ivec(adjustu), r1 = as_ivec(indsR1);
          arma::mat Zcm;
          arma::ivec r2;
          if (Zc) Zcm = as_mat(*Zc);
          if (indsR2) r2 = as_ivec(*indsR2);
          fCheckHeteroIRFArgs_cpp(vr, static_cast<int>(Y.n_cols), Zm, adj, r1, Zcm, r2,
                                  nvar, "fBootstrapHetero");
          tm_set_seed(seed);
          BootHeteroResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapHetero_cpp(Y, vr, Zm, r1, Zcm, r2, adj, nboot, blocksize, hor,
                                     nvar, scale, conf, conf2, n_threads, verbose);
          }
          flush_warnings();
          nb::dict d;
          d["upper"] = to_numpy(std::move(r.upper));
          d["lower"] = to_numpy(std::move(r.lower));
          d["upper2"] = to_numpy(std::move(r.upper2));
          d["lower2"] = to_numpy(std::move(r.lower2));
          d["point"] = to_numpy(std::move(r.point));
          d["conf"] = to_numpy_vec(arma::vec({conf, conf2}));
          return d;
        },
        "y"_a, "var_result"_a, "Z"_a, "indsR1"_a, "adjustu"_a, "nboot"_a, "blocksize"_a,
        "hor"_a, "nvar"_a, "scale"_a, "conf"_a, "conf2"_a, "n_threads"_a, "verbose"_a,
        "Zc"_a = nb::none(), "indsR2"_a = nb::none(), "seed"_a,
        "Moving-block bootstrap bands for fHeteroIRF.");

  // ---- identification through heteroskedasticity, regime dates ----------
  // regime: one entry per residual row, 0 / 1 / -1 (unused; NaN in Python).
  m.def("fHeteroCV",
        [](nb::dict var_result, std::vector<int> regime, int hor, int nvar, double scale,
           std::string method, int shock) {
          HeteroCVResult r = fHeteroCV_cpp(var_from_dict(var_result), as_ivec(regime), hor,
                                           nvar, scale, method, shock);
          nb::dict d;
          d["IRF"] = to_numpy(std::move(r.IRF));
          d["b1"] = to_numpy_vec(std::move(r.b1));
          d["B"] = to_numpy(std::move(r.B));
          d["lambda"] = to_numpy_vec(std::move(r.lambda));
          d["Sigma0"] = to_numpy(std::move(r.Sigma0));
          d["Sigma1"] = to_numpy(std::move(r.Sigma1));
          d["n"] = std::vector<int>{r.n0, r.n1};
          d["method"] = method;
          return d;
        },
        "var_result"_a, "regime"_a, "hor"_a, "nvar"_a, "scale"_a, "method"_a, "shock"_a,
        "Heteroskedasticity-based identification with regime dates.");

  m.def("fBootstrapHeteroCV",
        [](MatIn y, nb::dict var_result, std::vector<int> regime, int nboot, int hor,
           int nvar, double scale, std::string method, int shock, double conf,
           double conf2, int n_threads, bool verbose, std::uint64_t seed) {
          VARResult vr = var_from_dict(var_result);
          const arma::mat Y = as_mat(y);
          const arma::ivec reg = as_ivec(regime);
          tm_set_seed(seed);
          BootHeteroCVResult r;
          {
            nb::gil_scoped_release nogil;
            r = fBootstrapHeteroCV_cpp(Y, vr, reg, nboot, hor, nvar, scale, method, shock,
                                       conf, conf2, n_threads, verbose);
          }
          flush_warnings();
          nb::dict d;
          d["upper"] = to_numpy(std::move(r.upper));
          d["lower"] = to_numpy(std::move(r.lower));
          d["upper2"] = to_numpy(std::move(r.upper2));
          d["lower2"] = to_numpy(std::move(r.lower2));
          d["point"] = to_numpy(std::move(r.point));
          d["lambda"] = to_numpy(std::move(r.lambda));
          d["conf"] = to_numpy_vec(std::move(r.conf));
          return d;
        },
        "y"_a, "var_result"_a, "regime"_a, "nboot"_a, "hor"_a, "nvar"_a, "scale"_a,
        "method"_a, "shock"_a, "conf"_a, "conf2"_a, "n_threads"_a, "verbose"_a, "seed"_a,
        "Within-regime residual bootstrap for fHeteroCV.");

  m.def("fTestHeteroCV_cpp",
        [](nb::dict var_result, std::vector<int> regime, bool estimate_kurtosis) {
          HeteroCVTestResult r = fTestHeteroCVStats_cpp(var_from_dict(var_result),
                                                        as_ivec(regime), estimate_kurtosis);
          nb::dict d;
          d["lambda"] = to_numpy_vec(std::move(r.lambda));
          d["first"] = std::vector<int>(r.first.begin(), r.first.end());
          d["size"] = std::vector<int>(r.size.begin(), r.size.end());
          d["stat"] = to_numpy_vec(std::move(r.stat));
          d["df"] = to_numpy_vec(std::move(r.df));
          d["kappa"] = std::vector<double>{r.kappa0, r.kappa1};
          d["tau"] = r.tau;
          d["n"] = std::vector<int>{r.n0, r.n1};
          return d;
        },
        "var_result"_a, "regime"_a, "estimate_kurtosis"_a,
        "LMNS (2021) statistics for equal relative variances.");

  m.def("fTestHeteroRank_cpp",
        [](MatIn u, MatIn B, int r, int lags) {
          HeteroRankTestResult t = fTestHeteroRankStats_cpp(as_mat(u), as_mat(B), r, lags);
          nb::dict d;
          d["Q1"] = t.Q1; d["Q2"] = t.Q2; d["LM"] = t.LM;
          d["df_Q1"] = t.df_Q1; d["df_Q2"] = t.df_Q2; d["df_LM"] = t.df_LM;
          return d;
        },
        "u"_a, "B"_a, "r"_a, "lags"_a,
        "Lanne-Saikkonen Q1/Q2 and LM statistics (svar_sv_tests.m).");
}
