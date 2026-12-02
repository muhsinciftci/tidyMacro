// -----------------------------------------------------------------------
// fLP.cpp — R wrapper of the classical Local Projections engine.
// The engine (fLP_internal) and its argument checks are in fLP_core.cpp,
// shared with the Python package.
// -----------------------------------------------------------------------

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fLP.h"
#include <RcppArmadillo.h>

// =======================================================================
// R-callable wrapper — exported to R via Rcpp
// =======================================================================

//' Classical Local Projections — C++ Engine
//'
//' Low-level engine called by \code{fLP()}. Prefer the high-level wrapper
//' which provides formula-based syntax and macro expansion.
//'
//' @param Y Numeric matrix (T_Y x n_y), T_Y >= T. LHS variable(s). Row t is
//'   the date of row t of \code{X}; rows past T hold the outcomes' leads,
//'   so \eqn{y_{t+h}} is read beyond the last regressor date when observed.
//'   \code{NA} marks an unobserved outcome: at each horizon, each outcome
//'   uses the dates whose \eqn{y_{t+h}} (and \eqn{y_{t-1}} when cumulative) is
//'   observed. Each column must be observed on one block of consecutive
//'   rows.
//' @param X Numeric matrix (T x k), finite. RHS variables — no constant, no
//'   automatic lags. Pass exactly what you want on the RHS.
//' @param H Integer. Maximum horizon (projections run for h = 0, 1, ..., H).
//' @param shock_col Integer (0-indexed). Which column of \code{X} is the shock.
//' @param conf_level Numeric. Confidence level for bands, e.g. 0.90.
//' @param nw_lags_base Integer. Base Newey-West bandwidth. At horizon h the
//'   effective bandwidth is \code{max(nw_lags_base + h + nw_offset, 0)}
//'   (Bartlett kernel).
//' @param store_full Logical. If \code{TRUE}, return full coefficient and
//'   standard-error matrices for every horizon.
//' @param cumulative Logical. If \code{TRUE}, regress
//'   \eqn{y_{t+h} - y_{t-1}} on the RHS (cumulative response). Default
//'   \code{FALSE}.
//' @param n_threads Integer. OpenMP threads for the horizon loop. 0 = all
//'   cores minus one. Default 0.
//' @param nw_offset Integer. Shift applied to the NW bandwidth rule
//'   (effective bandwidth = \code{nw_lags_base + h + nw_offset}, floored at
//'   0). Default \code{1L}, the Miranda-Agrippino & Ricco convention
//'   (bandwidth grows as h+1). Set to \code{0L} to reproduce the classic
//'   Jorda (2005) rule, bandwidth = h. \code{fLP}'s \code{h} is 0-indexed
//'   (h=0 is the impact horizon), which makes this the exact equivalent of
//'   Cesa-Bianchi's VAR Toolbox \code{LPmodel.m}
//'   (\code{OLSmodel(Y,X,0,hh-1)} with 1-indexed \code{hh}), e.g. for the
//'   Jorda-Taylor (2025) replication.
//' @param Y_pre Numeric matrix (1 x n_y) or \code{NULL}. Cumulative LP only:
//'   the outcome at the date immediately BEFORE row 1 of \code{X}, used as
//'   the long-difference base \eqn{y_{t-1}} for the first date. This
//'   matches the \code{endo_lag1} alignment of Cesa-Bianchi's
//'   \code{LPmodel.m}. With \code{NULL} (default) or \code{NA} the first
//'   date has no base and drops out of the cumulative samples. Ignored when
//'   \code{cumulative = FALSE}.
//' @param nw_prewhite Logical. Andrews-Monahan (1992) VAR(1) prewhitening
//'   of the score vector before the Newey-West sum, with the VAR(1) matrix
//'   shrunk when its spectral radius exceeds 0.97. Default \code{FALSE}.
//'
//' @return A named list with \code{irfs}, \code{irfs_upper}, \code{irfs_lower},
//'   \code{irfs_se} (raw, unscaled SE of the shock coefficient — lets
//'   callers build confidence bands at any level without re-running the
//'   engine), \code{nobs} ((H+1) x n_y observations per horizon and
//'   outcome), and optionally \code{betas} and \code{ses}.
//'
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List fLP_cpp(
    const arma::mat& Y,
    const arma::mat& X,
    int       H,
    int       shock_col,
    double    conf_level,
    int       nw_lags_base,
    bool      store_full   = false,
    bool      cumulative   = false,
    int       n_threads    = 0,
    int       nw_offset    = 1,
    bool      verbose      = false,
    Rcpp::Nullable<arma::mat> Y_pre = R_NilValue,
    bool      nw_prewhite  = false
) {
  fLPCheckArgs_cpp(Y, X, H, conf_level, nw_lags_base);

  arma::mat Y_pre_mat;
  if (Y_pre.isNotNull()) {
    Y_pre_mat = Rcpp::as<arma::mat>(Y_pre.get());
    fLPCheckYpre_cpp(Y_pre_mat);
  }

  LPResult res = fLP_internal(Y, X, H, shock_col, conf_level, nw_lags_base,
                              store_full, cumulative, n_threads, nw_offset,
                              verbose, Y_pre_mat, nw_prewhite);

  fLPCheckRank_cpp(res);

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("irfs")       = res.irfs,
    Rcpp::Named("irfs_upper") = res.irfs_upper,
    Rcpp::Named("irfs_lower") = res.irfs_lower,
    Rcpp::Named("irfs_se")    = res.irfs_se,
    Rcpp::Named("nobs")       = res.nobs
  );

  if (store_full) {
    Rcpp::List betas_list(res.betas.size());
    Rcpp::List ses_list(res.ses.size());
    for (size_t h = 0; h < res.betas.size(); ++h) {
      betas_list[h] = res.betas[h];
      ses_list[h]   = res.ses[h];
    }
    out["betas"] = betas_list;
    out["ses"]   = ses_list;
  }

  return out;
}
