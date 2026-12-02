#include <RcppArmadillo.h>
#include "fGetShock.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fGetShock_cpp lives in fGetShock_core.cpp (shared core).

//' Recover Structural Shock Series (Stock-Watson 2018)
//'
//' @param residuals A T x N matrix of VAR residuals.
//' @param sigma_full An N x N residual covariance matrix (full sample).
//' @param s An N x 1 structural impact vector.
//' @param shockSize Scalar normalisation applied in \code{"unit"} mode (default 1).
//'   Set to 10 to express shocks in "10\% impact" units, consistent with IRF
//'   scaling. Ignored when \code{normalize = "sd"}.
//' @param normalize Character string selecting the normalisation mode.
//'   \itemize{
//'     \item \code{"unit"} (default): divides by \eqn{s' \Sigma^{-1} s} and
//'       scales by \code{shockSize}. Use when \code{s} is unit-normalised
//'       (first element = 1).
//'     \item \code{"sd"}: returns \eqn{U \Sigma^{-1} s} directly. Use when
//'       \code{s} is already sd-normalised.
//'   }
//'
//' @return A T x 1 numeric vector of recovered structural shocks.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # Impact vector normalised so the shock moves variable 1 by one unit
//' S     <- t(chol(var_result$sigma))
//' s     <- S[, 1] / S[1, 1]
//' shock <- fGetShock(var_result$residuals, var_result$sigma, s)
//' head(shock)
//'
//' @export
// [[Rcpp::export]]
arma::vec fGetShock(const arma::mat& residuals, const arma::mat& sigma_full,
                    const arma::vec& s, double shockSize = 1.0,
                    std::string normalize = "unit") {
    return fGetShock_cpp(residuals, sigma_full, s, shockSize, normalize);
}
