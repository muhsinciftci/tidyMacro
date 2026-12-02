#include "fPolyConvolve.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// fPolyConvolve_cpp lives in fPolyConvolve_core.cpp (shared core).

//' Polynomial Convolution of Two Matrix Lag Polynomials
//'
//' Computes \eqn{C(L) = A(L) \cdot B(L)} truncated to \code{nlags} terms.
//' Both polynomials are stored as 3-D arrays where the third dimension indexes
//' lag order (slice 1 = lag 0, slice 2 = lag 1, etc.).
//'
//' @param A 3-D array of dimension \eqn{d_1 \times d_2 \times A_3}
//'   (e.g. Wold IRF coefficients from \code{fWoldIRF}).
//' @param B 3-D array of dimension \eqn{d_2 \times K \times B_3}
//'   (e.g. \eqn{\Psi(L)} coefficients).
//' @param nlags Integer. Number of output slices to return
//'   (must be \eqn{\leq A_3 + B_3 - 1}).
//'
//' @return A 3-D array of dimension \eqn{d_1 \times K \times} \code{nlags}.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' wold       <- fWoldIRF(var_result, horizon = 12)
//'
//' # Multiplying by the identity polynomial returns the Wold coefficients
//' I     <- array(diag(2), c(2, 2, 1))
//' out   <- fPolyConvolve(wold, I, nlags = 13)
//' all.equal(out, wold)
//'
//' @seealso \code{\link{fWoldIRF}}, \code{\link{fCholeskyIRF}}
//'
//' @export
// [[Rcpp::export]]
arma::cube fPolyConvolve(const arma::cube& A, const arma::cube& B, int nlags) {
    return fPolyConvolve_cpp(A, B, nlags);
}
