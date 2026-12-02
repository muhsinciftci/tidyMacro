// [[Rcpp::depends(RcppArmadillo)]]
#include "fUhligMaxShare.h"
#include "fUhligIRF_core.h"
#include <RcppArmadillo.h>

// The computation (fUhligIRF_cpp) lives in fUhligIRF_core.cpp (shared core).

//' Uhlig Maximum-Share Impulse Responses
//'
//' Computes impulse responses using the direction returned by
//' \code{\link{fUhligMaxShare}}. The sign is chosen so the first variable's
//' last-horizon response is non-negative.
//'
//' @inheritParams fMaxIRF
//' @param idx Index (1-based) of the variable whose forecast error variance
//'   contribution is maximised.
//' @return An N x (horizon+1) matrix of structural impulse responses.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' wold       <- fWoldIRF(var_result, horizon = 12)
//'
//' # Shock explaining the largest forecast-error-variance share of variable 1
//' irf <- fUhligIRF(wold, t(chol(var_result$sigma)), idx = 1)
//' dim(irf)
//'
//' @seealso \code{\link{fBootstrapUhlig}}
//' @export
// [[Rcpp::export]]
arma::mat fUhligIRF(const arma::cube& wold, const arma::mat& S, int idx) {
    return fUhligIRF_cpp(wold, S, idx);
}
