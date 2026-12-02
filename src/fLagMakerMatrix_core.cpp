#include "fLagMakerMatrix_core.h"

arma::mat fLagMakerMatrix_cpp(const arma::mat& y, int p) {

  int T = y.n_rows;
  int N = y.n_cols;

  // Create output matrix with (T-p) rows and (N*p) columns
  arma::mat x(T - p, N * p);

  // Block-copy each lag (all N variables at once)
  for (int i = 0; i < p; i++) {
    x.cols(i * N, (i + 1) * N - 1) = y.rows(p - i - 1, T - i - 2);
  }

  return x;
}
