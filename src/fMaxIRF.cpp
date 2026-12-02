// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "fMaxIRF_core.h"

// The computation (fMaxIRF_cpp) lives in fMaxIRF_core.cpp (shared core).

//' Long-Run Maximum-Response Impulse Responses
//'
//' Selects the shock direction that maximises the response of a selected
//' variable at the last supplied horizon, subject to a zero first shock
//' coordinate and unit norm. The sign is chosen so the selected variable's
//' last-horizon response is non-negative.
//'
//' @param wold N x N x (horizon+1) Wold impulse response array, including
//'   horizon zero in the first slice, as returned by \code{\link{fWoldIRF}}.
//' @param S N x N lower triangular Cholesky factor of the VAR residual
//'   covariance matrix. At least two variables are required.
//' @param var_idx Index (1-based) of the variable whose response is maximised.
//' @return An N x (horizon+1) matrix of structural impulse responses.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' wold       <- fWoldIRF(var_result, horizon = 12)
//'
//' # Shock with the largest long-run effect on variable 1
//' irf <- fMaxIRF(wold, t(chol(var_result$sigma)), var_idx = 1)
//' dim(irf)
//'
//' @seealso \code{\link{fBootstrapMax}}, \code{\link{fUhligIRF}}
//' @export
// [[Rcpp::export]]
arma::mat fMaxIRF(const arma::cube& wold, const arma::mat& S, int var_idx) {
    return fMaxIRF_cpp(wold, S, var_idx);
}
