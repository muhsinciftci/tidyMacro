// [[Rcpp::depends(RcppArmadillo)]]
#include "fUhligMaxShare.h"
#include <RcppArmadillo.h>

// fUhligMaxShare_cpp and fCheckSVARPointArgs_cpp live in fUhligMaxShare_core.cpp
// (shared core).

//' Uhlig Maximum-Share Shock Direction
//'
//' Finds the unit-length shock direction with a zero first coordinate that
//' maximises the selected variable's forecast error variance contribution,
//' summed over the supplied horizons. For H slices, horizon h receives
//' weight H-h, with h starting at zero. The sign of the direction is not
//' normalised; \code{\link{fUhligIRF}} applies the IRF sign convention.
//'
//' @inheritParams fMaxIRF
//' @inheritParams fUhligIRF
//' @return An N x 1 matrix containing the shock direction, with first
//'   element zero.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' wold       <- fWoldIRF(var_result, horizon = 12)
//'
//' q <- fUhligMaxShare(wold, t(chol(var_result$sigma)), idx = 1)
//' sum(q^2)   # a unit-length rotation vector
//'
//' @export
// [[Rcpp::export]]
arma::vec fUhligMaxShare(const arma::cube& wold, const arma::mat& S, int idx) {
    fCheckSVARPointArgs_cpp(wold, S, idx, "idx");
    return fUhligMaxShare_cpp(wold, S, idx - 1);  // 1-based -> 0-based
}
