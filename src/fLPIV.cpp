
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fLPIV.h"
#include <RcppArmadillo.h>
#include "omp_threads.h"
#include "se_newey_west.h"
#include "lp_sample.h"

// Non-exported routines live in fLPIV_core.cpp (shared core).

//' Local Projections with External Instrument — C++ Engine
//'
//' Low-level engine called by \code{fLPIV()}. Prefer the high-level wrapper.
//'
//' @param Y Numeric matrix (T_Y x n_y), T_Y >= T. Outcome variable(s). Row t
//'   is the date of row t of \code{D}; rows past T hold the outcomes'
//'   leads. \code{NA} marks an unobserved outcome: at each horizon, each
//'   outcome uses the dates whose \eqn{y_{t+h}} (and \eqn{y_{t-1}} when
//'   cumulative) is observed, in both stages. Each column must be observed
//'   on one block of consecutive rows.
//' @param D Numeric vector (T). Endogenous treatment.
//' @param Z Numeric matrix (T x n_z). External instrument set — build any
//'   lags externally (e.g. via \code{l(z, 0:k)} in the wrapper).
//' @param C Numeric matrix (T x n_c). Exogenous controls; NO intercept (the
//'   engine adds one internally). May be empty (0 columns).
//' @param H Integer. Maximum horizon (h = 0, 1, ..., H).
//' @param conf_level Numeric. Confidence level for bands, e.g. 0.90.
//' @param nw_lags_iv Integer. Newey-West Bartlett bandwidth for the IV score.
//'   \code{> 0}: fixed bandwidth (Stata's \code{vce(hac nw <k>)});
//'   \code{== 0}: horizon-varying bandwidth = h (just-identified LP rule).
//' @param cumulative Logical. \code{TRUE} regresses \eqn{y_{t+h} - y_{t-1}};
//'   \code{FALSE} regresses the level \eqn{y_{t+h}}.
//' @param n_threads Integer. OpenMP threads. \code{0} = all cores minus one.
//' @param verbose Logical. Print the thread count. Default \code{FALSE}.
//' @param Y_pre Numeric matrix (1 x n_y) or \code{NULL}. Cumulative LP only:
//'   the outcome at the date immediately BEFORE row 1 of \code{D}, used as the
//'   long-difference base for the first date. This matches the
//'   \code{endo_lag1} alignment of Cesa-Bianchi's \code{LPmodel.m}. With
//'   \code{NULL} (default) or \code{NA} the first date has no base and drops
//'   out of the cumulative samples.
//' @param nw_prewhite Logical. Andrews-Monahan (1992) VAR(1) prewhitening
//'   of the score vector before the Newey-West sum, with the VAR(1) matrix
//'   shrunk when its spectral radius exceeds 0.97. Default \code{FALSE}.
//'
//' @return A named list with \code{irfs}, \code{irfs_upper}, \code{irfs_lower},
//'   \code{irfs_se}, \code{Fstat_fs} and \code{rsqr_fs} (first-stage F and
//'   R^2, (H+1) x n_y because each outcome's sample has its own first stage)
//'   and \code{nobs} ((H+1) x n_y observations). \code{Fstat_fs} uses
//'   \eqn{T_h - k_c - n_z} residual degrees of freedom, which differs by
//'   construction from the value reported by \code{LPmodel.m}.
//'
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List fLPIV_cpp(
    const arma::mat& Y,
    const arma::vec& D,
    const arma::mat& Z,
    const arma::mat& C,
    int       H,
    double    conf_level,
    int       nw_lags_iv,
    bool      cumulative = false,
    int       n_threads  = 0,
    bool      verbose    = false,
    Rcpp::Nullable<arma::mat> Y_pre = R_NilValue,
    bool      nw_prewhite = false
) {
  arma::mat Y_pre_mat;
  if (Y_pre.isNotNull()) Y_pre_mat = Rcpp::as<arma::mat>(Y_pre.get());
  LPIVResult res = fLPIVChecked_cpp(Y, D, Z, C, H, conf_level, nw_lags_iv,
                                    cumulative, n_threads, verbose,
                                    Y_pre.isNotNull() ? &Y_pre_mat : nullptr,
                                    nw_prewhite);

  return Rcpp::List::create(
    Rcpp::Named("irfs")       = res.irfs,
    Rcpp::Named("irfs_upper") = res.irfs_upper,
    Rcpp::Named("irfs_lower") = res.irfs_lower,
    Rcpp::Named("irfs_se")    = res.irfs_se,
    Rcpp::Named("Fstat_fs")   = res.Fstat_fs,
    Rcpp::Named("rsqr_fs")    = res.rsqr_fs,
    Rcpp::Named("nobs")       = res.nobs
  );
}
