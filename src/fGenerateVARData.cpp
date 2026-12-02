#include <RcppArmadillo.h>
#include "fGenerateVARData.h"
// [[Rcpp::depends(RcppArmadillo)]]

//' Generate VAR Data
//'
//' Recursively generates VAR data from initial values, coefficients, and
//' residuals. Optimised for maximum performance and memory efficiency.
//'
//' @param y T x N matrix of initial/historical endogenous variables.
//' @param p Integer lag order of the VAR model.
//' @param c Integer indicator for intercept (1 if included, 0 otherwise).
//' @param beta Coefficient matrix: (Np+c) x N if c = 1, or Np x N if c = 0.
//' @param residuals (T-p) x N matrix of residuals/shocks to add.
//'
//' @return T x N matrix of generated VAR data. The first p rows are copied
//'   from \code{y}; the remaining T-p rows are generated recursively.
//'
//' @details
//' The recursion follows:
//' \deqn{y_t = c + A_1 y_{t-1} + \cdots + A_p y_{t-p} + e_t}
//'
//' @examples
//' set.seed(123)
//' y_init    <- matrix(rnorm(200), ncol = 2)
//' beta      <- matrix(rnorm(10), 5, 2)
//' residuals <- matrix(rnorm(196), 98, 2)
//' y_new     <- fGenerateVARData(y_init, p = 2, c = 1, beta, residuals)
//' dim(y_new)
//'
//' @export
// [[Rcpp::export]]
arma::mat fGenerateVARData(const arma::mat& y,
                           int p,
                           int c,
                           const arma::mat& beta,
                           const arma::mat& residuals) {
    return fGenerateVARData_cpp(y, p, c, beta, residuals);
}
