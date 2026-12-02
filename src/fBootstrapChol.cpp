// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fBootstrapChol.h"
#include "fBootstrapVAR.h"
#include "fCholeskyIRF.h"

// fBootstrapChol_cpp lives in fBootstrapChol_core.cpp (shared core).

static Rcpp::List chol_boot_list(const SVARBootResult& r, int N, int horizon) {
  return fSVARBootList_cpp(r, "bootchol", {N, N, horizon + 1});
}

//' Bootstrap Cholesky Identified Impulse Response Functions
//'
//' @param y T x N matrix of original endogenous variables.
//' @param var_result List from \code{fVAR()}.
//' @param nboot Number of bootstrap replications.
//' @param horizon Maximum IRF horizon.
//' @param conf Outer confidence level in percent (e.g. 90).
//' @param conf2 Inner confidence level in percent (e.g. 68).
//' @param bootscheme \code{"residual"} or \code{"wild"}.
//' @param exog Optional T x M matrix of exogenous variables. Must be provided
//'   if the original VAR was estimated with exogenous variables; must be
//'   omitted otherwise.
//' @param verbose Logical. If \code{TRUE}, report the number of threads
//'   used. Default \code{FALSE}, so the function is silent.
//' @param n_threads Number of OpenMP threads. 0 = all cores minus one.
//'   Default 0.
//'
//' @return List with elements:
//'   \describe{
//'     \item{bootchol}{N x N x (horizon+1) x nboot array of bootstrapped Cholesky IRFs}
//'     \item{upper}{N x N x (horizon+1) outer upper confidence bands}
//'     \item{lower}{N x N x (horizon+1) outer lower confidence bands}
//'     \item{upper2}{N x N x (horizon+1) inner upper confidence bands}
//'     \item{lower2}{N x N x (horizon+1) inner lower confidence bands}
//'     \item{boot_beta}{N x (Np+c) x nboot array of bootstrapped coefficients}
//'     \item{conf}{Band levels in percent, \code{c(conf, conf2)}}
//'   }
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapChol(y, var_result, nboot = 50, horizon = 12,
//'                        n_threads = 2)
//' dim(boot$upper)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapChol(const arma::mat &y, const Rcpp::List &var_result,
                          int nboot, int horizon, double conf = 90.0,
                          double conf2 = 68.0,
                          const std::string &bootscheme = "residual",
                          Rcpp::Nullable<arma::mat> exog = R_NilValue,
                          int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);

  SVARBootResult r = fBootstrapChol_cpp(y, vr, nboot, horizon, conf, conf2,
                                        bootscheme,
                                        exog.isNotNull() ? &exog_mat : nullptr,
                                        n_threads, verbose);
  return chol_boot_list(r, y.n_cols, horizon);
}

//' Bootstrap Bias-Corrected Cholesky Identified Impulse Response Functions
//'
//' @param y T x N matrix of original endogenous variables.
//' @param var_result List from \code{fVAR()}.
//' @param nboot1 Number of first-pass replications for bias estimation.
//' @param nboot2 Number of second-pass replications for confidence bands.
//' @param horizon Maximum IRF horizon.
//' @param conf Outer confidence level in percent (e.g. 90).
//' @param conf2 Inner confidence level in percent (e.g. 68).
//' @param bootscheme \code{"residual"} or \code{"wild"}.
//' @param exog Optional T x M matrix of exogenous variables. Must be provided
//'   if the original VAR was estimated with exogenous variables; must be
//'   omitted otherwise.
//' @param n_threads Number of OpenMP threads. 0 = all cores minus one.
//'   Default 0.
//' @param verbose Logical. If \code{TRUE}, report the number of threads used
//'   and the bias-correction summary. Default \code{FALSE}.
//'
//' @return List with elements:
//'   \describe{
//'     \item{bootchol}{N x N x (horizon+1) x nboot2 array of bootstrapped Cholesky IRFs}
//'     \item{upper}{N x N x (horizon+1) outer upper confidence bands}
//'     \item{lower}{N x N x (horizon+1) outer lower confidence bands}
//'     \item{upper2}{N x N x (horizon+1) inner upper confidence bands}
//'     \item{lower2}{N x N x (horizon+1) inner lower confidence bands}
//'     \item{boot_beta}{N x (Np+c) x nboot2 array of bootstrapped coefficients}
//'     \item{conf}{Band levels in percent, \code{c(conf, conf2)}}
//'   }
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapCholCorrected(y, var_result, nboot1 = 50, nboot2 = 50,
//'                                 horizon = 12, n_threads = 2)
//' dim(boot$upper)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapCholCorrected(const arma::mat &y, const Rcpp::List &var_result,
                                    int nboot1, int nboot2, int horizon,
                                    double conf = 90.0, double conf2 = 68.0,
                                    const std::string &bootscheme = "residual",
                                    Rcpp::Nullable<arma::mat> exog = R_NilValue,
                                    int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat* exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;

  VARResult corrected = fBiasCorrectedVAR_cpp(y, vr, nboot1, bootscheme,
                                              exog_ptr, n_threads, verbose);
  SVARBootResult r = fBootstrapChol_cpp(y, corrected, nboot2, horizon, conf,
                                        conf2, bootscheme, exog_ptr, n_threads, verbose);
  return chol_boot_list(r, y.n_cols, horizon);
}
