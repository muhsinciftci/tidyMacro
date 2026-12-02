#include "fVAR.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace arma;

// Estimation, argument checks and the no-exog / pointer overloads live in
// fVAR_core.cpp (shared with the Python package). This file keeps the R glue.

// Internal C++ function (called from other C++ code) — Nullable overload
VARResult fVAR_cpp(const arma::mat &y, int p, int c,
                   Rcpp::Nullable<arma::mat> exog) {
  if (exog.isNotNull()) {
    arma::mat exog_mat = Rcpp::as<arma::mat>(exog);
    return fVAR_cpp(y, p, c, &exog_mat);
  }
  return fVAR_cpp(y, p, c, static_cast<const arma::mat*>(nullptr));
}

VARResult fVARResultFromList_cpp(const Rcpp::List &var_result) {
  VARResult vr;
  vr.beta      = Rcpp::as<arma::mat>(var_result["beta"]);
  vr.residuals = Rcpp::as<arma::mat>(var_result["residuals"]);
  vr.sigma     = var_result.containsElementNamed("sigma")
                     ? Rcpp::as<arma::mat>(var_result["sigma"])
                     : arma::mat();
  vr.p         = Rcpp::as<int>(var_result["p"]);
  vr.c         = Rcpp::as<int>(var_result["c"]);
  vr.n_exog    = var_result.containsElementNamed("n_exog")
                     ? Rcpp::as<int>(var_result["n_exog"])
                     : 0;
  return vr;
}


//' Vector Autoregression (VAR) Model Estimation
//'
//' Estimates a Vector Autoregression model with optional exogenous variables
//' using ordinary least squares (OLS). Optimised for maximum speed and memory
//' efficiency via RcppArmadillo.
//'
//' @param y A numeric matrix of time series data with T rows (time periods)
//'   and N columns (endogenous variables).
//' @param p An integer specifying the number of lags to include in the VAR.
//' @param c An integer indicator for including a constant term (1 = include
//'   intercept, 0 = no intercept).
//' @param exog An optional T x M matrix of exogenous variables. If provided,
//'   these variables enter contemporaneously (not lagged). Default is NULL.
//'
//' @return A list with elements: beta — coefficient matrix of dimensions
//'   (Np + c + M) x N, where the first row is the intercept (if c = 1),
//'   followed by N*p lag-coefficient rows, then M exogenous-coefficient rows;
//'   residuals — (T-p) x N matrix of OLS residuals;
//'   sigma — N x N residual covariance matrix with degrees-of-freedom
//'   correction: denominator is (T - p) - c - N*p - n_exog, matching
//'   Bloom (2009) and Kaenzig (2021);
//'   p — lag order (echoed from input);
//'   c — intercept indicator (echoed from input);
//'   n_exog — number of exogenous variables (0 if none provided).
//'
//' @details
//' The model is \deqn{Y_t = c + A_1 Y_{t-1} + \cdots + A_p Y_{t-p} + B X_t + e_t}
//' where \eqn{X_t} are contemporaneous exogenous variables. Without exogenous
//' variables the model reduces to a standard VAR(p). Estimation uses
//' \code{arma::solve} for numerical stability.
//'
//' @examples
//' set.seed(123)
//' y      <- matrix(rnorm(400), ncol = 2)
//' result <- fVAR(y, p = 2, c = 1)
//' result$beta
//'
//' # With one exogenous regressor
//' exog   <- matrix(rnorm(200), ncol = 1)
//' result <- fVAR(y, p = 2, c = 1, exog = exog)
//' dim(result$residuals)
//'
//' @seealso \code{\link{fWoldIRF}}, \code{\link{fBootstrapChol}},
//'   \code{\link{fAICBIC}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fVAR(const arma::mat &y, int p, int c,
                Rcpp::Nullable<arma::mat> exog = R_NilValue) {
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
  const arma::mat *exog_ptr = exog.isNotNull() ? &exog_mat : nullptr;

  VARResult result = fVARChecked_cpp(y, p, c, exog_ptr);

  return Rcpp::List::create(Rcpp::Named("beta") = result.beta,
                            Rcpp::Named("residuals") = result.residuals,
                            Rcpp::Named("sigma") = result.sigma,
                            Rcpp::Named("p") = result.p,
                            Rcpp::Named("c") = result.c,
                            Rcpp::Named("n_exog") = result.n_exog);
}
