#include "fCholeskyIRF_core.h"

arma::cube fCholeskyIRF_cpp(const arma::cube &wold, const arma::mat &S) {

  int N = wold.n_rows;
  int horizon = wold.n_slices;

  // Pre-allocate output cube
  arma::cube chol(N, N, horizon);

  // Compute Cholesky IRF for each horizon
  for (int h = 0; h < horizon; h++) {
    chol.slice(h) = wold.slice(h) * S;
  }

  return chol;
}
