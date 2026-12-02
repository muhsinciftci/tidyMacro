// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fBootstrapUhlig.h"
#include "fBootstrapVAR.h"
#include "fUhligMaxShare.h"

// fBootstrapUhlig_cpp, fUhligArgs_cpp and fBootstrapUhligCorrected_cpp live in
// fBootstrapUhlig_core.cpp (shared core).

static arma::uvec uhlig_args(int N, int idx, Rcpp::IntegerVector cumulate) {
    return fUhligArgs_cpp(N, idx, Rcpp::as<arma::ivec>(cumulate));
}

//' Bootstrap Uhlig Maximum-Share Impulse Responses
//'
//' Computes residual-bootstrap confidence bands for the identification
//' used by \code{\link{fUhligIRF}}. The corrected variant first estimates
//' coefficient bias, shrinking the correction if needed for VAR stability,
//' and then bootstraps the bias-corrected VAR.
//'
//' @inheritParams fBootstrapMax
//' @param idx Index (1-based) of the variable whose forecast error variance
//'   contribution is maximised.
//' @return A list with \code{bootuhlig}, an N x (horizon+1) x nboot array;
//'   \code{upper}, \code{lower}, \code{upper2}, and \code{lower2}, each
//'   an N x (horizon+1) matrix; and \code{boot_beta}, an N x K x nboot
//'   coefficient array, where K is the number of regressors; and
//'   \code{conf}, the band levels \code{c(conf, conf2)}. The corrected
//'   variant stores \code{nboot2} draws.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapUhlig(y, var_result, nboot = 50, horizon = 12,
//'                         idx = 1, n_threads = 2)
//' dim(boot$upper)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapUhlig(const arma::mat& y, const Rcpp::List& var_result,
                            int nboot, int horizon, int idx,
                            double conf = 90.0, double conf2 = 68.0,
                            Rcpp::IntegerVector cumulate = Rcpp::IntegerVector::create(),
                            Rcpp::Nullable<arma::mat> exog = R_NilValue,
                            int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat* exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;
  const int N = static_cast<int>(y.n_cols);
  arma::uvec cumulate_cpp = uhlig_args(N, idx, cumulate);

  SVARBootResult r = fBootstrapUhlig_cpp(y, vr, nboot, horizon, idx - 1, conf,
                                         conf2, cumulate_cpp, exog_ptr, n_threads, verbose);
  return fSVARBootList_cpp(r, "bootuhlig", {N, horizon + 1});
}

//' @rdname fBootstrapUhlig
//' @inheritParams fBootstrapMax
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapUhligCorrected(const arma::mat& y, const Rcpp::List& var_result,
                                     int nboot1, int nboot2, int horizon, int idx,
                                     double conf = 90.0, double conf2 = 68.0,
                                     Rcpp::IntegerVector cumulate = Rcpp::IntegerVector::create(),
                                     Rcpp::Nullable<arma::mat> exog = R_NilValue,
                                     int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat* exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;
  const int N = static_cast<int>(y.n_cols);
  arma::uvec cumulate_cpp = uhlig_args(N, idx, cumulate);
  SVARBootResult r = fBootstrapUhligCorrected_cpp(y, vr, nboot1, nboot2, horizon,
                                                  idx - 1, conf, conf2, cumulate_cpp,
                                                  exog_ptr, n_threads, verbose);
  return fSVARBootList_cpp(r, "bootuhlig", {N, horizon + 1});
}
