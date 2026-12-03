// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fBootstrapMax.h"
#include "fBootstrapVAR.h"
#include "fBQIRF.h"

// lr_max_solve, fBootstrapMax_cpp, fMaxArgs_cpp and fBootstrapMaxCorrected_cpp
// live in fBootstrapMax_core.cpp (shared core).

// R-side argument conversion shared by fBootstrapMax and its corrected variant;
// the checks themselves are fMaxArgs_cpp (shared core).
static void max_args(int N, int var_idx, Rcpp::IntegerVector cumulate,
                     Rcpp::Nullable<arma::vec> scaling, arma::uvec& cumulate_cpp,
                     bool& has_scaling, int& scale_idx, double& scale_size) {
    arma::vec s;
    if (scaling.isNotNull()) s = Rcpp::as<arma::vec>(scaling);
    fMaxArgs_cpp(N, var_idx, Rcpp::as<arma::ivec>(cumulate),
                 scaling.isNotNull() ? &s : nullptr, cumulate_cpp,
                 has_scaling, scale_idx, scale_size);
}

//' Bootstrap Long-Run Maximum-Response Impulse Responses
//'
//' Computes residual-bootstrap confidence bands for the identification
//' used by \code{\link{fMaxIRF}}. The corrected variant first estimates
//' coefficient bias, shrinking the correction if needed for VAR stability,
//' and then bootstraps the bias-corrected VAR.
//'
//' @param y T x N matrix of endogenous variables.
//' @param var_result Fitted VAR returned by \code{\link{fVAR}}.
//' @param nboot Number of bootstrap replications.
//' @param horizon Maximum response horizon; horizon zero is included.
//' @param var_idx Index (1-based) of the variable whose last-horizon
//'   response is maximised.
//' @param conf Confidence level in percent (default 90).
//' @param conf2 Secondary confidence level in percent (default 68).
//' @param cumulate Integer vector of variable indices (1-based) whose
//'   responses should be cumulated. Defaults to no cumulation.
//' @param scaling Optional numeric vector \code{c(k, size)}: unit effect
//'   normalisation (Stock and Watson 2016, 2018). The responses are divided
//'   by the impact response of variable \code{k} and multiplied by
//'   \code{size}, so the shock moves variable \code{k} by \code{size} on
//'   impact (e.g. 0.25 for a 25 basis point rise in a rate measured in
//'   percent). This is done in every bootstrap draw with that draw's own
//'   impact response, so the bands include the sampling uncertainty of the
//'   normalisation; rescaling bands computed for a one standard deviation
//'   shock would leave it out. Draws with a zero impact response are
//'   dropped; a variable with a zero impact response by construction (e.g.
//'   TFP for a news shock) cannot be used. Before version 1.2.0 the impact
//'   response was set to \code{1 / size}. Default \code{NULL} (one standard
//'   deviation shock).
//' @param exog T x M matrix of exogenous variables, required when the
//'   original VAR included them; otherwise \code{NULL}.
//' @param verbose Logical. If \code{TRUE}, report the number of threads
//'   used. Default \code{FALSE}, so the function is silent.
//' @param n_threads Number of OpenMP threads. Zero uses all available
//'   cores minus one, with a minimum of one. Without OpenMP, uses one.
//' @return A list with \code{bootmax}, an N x (horizon+1) x nboot array;
//'   \code{upper}, \code{lower}, \code{upper2}, and \code{lower2}, each
//'   an N x (horizon+1) matrix; and \code{boot_beta}, an N x K x nboot
//'   coefficient array, where K is the number of regressors; and
//'   \code{conf}, the band levels \code{c(conf, conf2)}. The corrected
//'   variant stores \code{nboot2} draws.
//'
//' @references
//' Stock, J. H., & Watson, M. W. (2016). Dynamic factor models,
//' factor-augmented vector autoregressions, and structural vector
//' autoregressions in macroeconomics. In J. B. Taylor & H. Uhlig (Eds.),
//' \emph{Handbook of Macroeconomics} (Vol. 2A, pp. 415--525). Elsevier.
//'
//' Stock, J. H., & Watson, M. W. (2018). Identification and estimation of
//' dynamic causal effects in macroeconomics using external instruments.
//' \emph{Economic Journal}, 128(610), 917--948.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapMax(y, var_result, nboot = 50, horizon = 12,
//'                       var_idx = 1, n_threads = 2)
//' dim(boot$upper)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapMax(const arma::mat& y, const Rcpp::List& var_result,
                         int nboot, int horizon, int var_idx,
                         double conf = 90.0, double conf2 = 68.0,
                         Rcpp::IntegerVector cumulate = Rcpp::IntegerVector::create(),
                         Rcpp::Nullable<arma::vec> scaling = R_NilValue,
                         Rcpp::Nullable<arma::mat> exog    = R_NilValue,
                         int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat* exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;
  const int N = static_cast<int>(y.n_cols);
  arma::uvec cumulate_cpp; bool has_scaling; int scale_idx; double scale_size;
  max_args(N, var_idx, cumulate, scaling, cumulate_cpp, has_scaling,
           scale_idx, scale_size);

  SVARBootResult r = fBootstrapMax_cpp(y, vr, nboot, horizon, var_idx - 1,
                                       conf, conf2, cumulate_cpp, has_scaling,
                                       scale_idx, scale_size, exog_ptr, n_threads, verbose);
  return fSVARBootList_cpp(r, "bootmax", {N, horizon + 1});
}

//' @rdname fBootstrapMax
//' @param nboot1 Number of first-pass replications used to estimate bias.
//' @param nboot2 Number of second-pass replications used for the bands.
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapMaxCorrected(const arma::mat& y, const Rcpp::List& var_result,
                                   int nboot1, int nboot2, int horizon, int var_idx,
                                   double conf = 90.0, double conf2 = 68.0,
                                   Rcpp::IntegerVector cumulate = Rcpp::IntegerVector::create(),
                                   Rcpp::Nullable<arma::vec> scaling = R_NilValue,
                                   Rcpp::Nullable<arma::mat> exog    = R_NilValue,
                                   int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat* exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;
  const int N = static_cast<int>(y.n_cols);
  arma::uvec cumulate_cpp; bool has_scaling; int scale_idx; double scale_size;
  max_args(N, var_idx, cumulate, scaling, cumulate_cpp, has_scaling,
           scale_idx, scale_size);
  SVARBootResult r = fBootstrapMaxCorrected_cpp(y, vr, nboot1, nboot2, horizon,
                                                var_idx - 1, conf, conf2, cumulate_cpp,
                                                has_scaling, scale_idx, scale_size,
                                                exog_ptr, n_threads, verbose);
  return fSVARBootList_cpp(r, "bootmax", {N, horizon + 1});
}
