#include <RcppArmadillo.h>
#include "fOLS.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fOLS_cpp lives in fOLS_core.cpp (shared core).

//' Ordinary Least Squares Regression
//'
//' @param y Dependent variable matrix (T x 1)
//' @param X Independent variables matrix (T x N)
//' @param c Integer indicator for intercept (1 if included, 0 otherwise)
//' @param lag Number of lags for the robust F-statistic. Zero uses White's
//'   heteroskedasticity-robust covariance; a positive value uses Newey-West
//'   HAC covariance with that lag order.
//'
//' @return A list containing:
//'   \itemize{
//'     \item beta: Coefficient estimates
//'     \item fitted: Fitted values
//'     \item err: Residuals
//'     \item r2: R-squared
//'     \item r2adj: Adjusted R-squared
//'     \item F: F-statistic for overall significance
//'     \item Frobust: White or Newey-West robust F-statistic
//'     \item fitted_partial: Fitted values excluding intercept
//'   }
//'
//' @examples
//' set.seed(123)
//' X   <- matrix(rnorm(200), ncol = 2)
//' y   <- X %*% c(1, -0.5) + rnorm(100)
//' fit <- fOLS(y, X, c = 1)
//' names(fit)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fOLS(arma::mat y, arma::mat X, int c = 1, int lag = 0) {
  // lag=0: White robust F; lag>0: Newey-West HAC with that lag
  int robust = (lag > 0) ? 2 : 1;
  OLSResult result = fOLS_cpp(y, X, c, robust, lag, 0);

  return Rcpp::List::create(
    Rcpp::Named("beta")           = result.beta,
    Rcpp::Named("fitted")         = result.fitted,
    Rcpp::Named("err")            = result.err,
    Rcpp::Named("r2")             = result.r2,
    Rcpp::Named("r2adj")          = result.r2adj,
    Rcpp::Named("F")              = result.F,
    Rcpp::Named("Frobust")        = result.Frobust,
    Rcpp::Named("fitted_partial") = result.fitted_partial
  );
}
