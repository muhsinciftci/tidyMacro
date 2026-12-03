#include "fBQIRF_core.h"
#include <cmath>

// Pre-parsed scaling overload — no Rcpp::as, safe to call from OpenMP loops.
arma::cube fBQIRF_cpp(const arma::cube& wold, const arma::mat& K,
                      bool has_scaling, int idx_0based, double shock_size) {
  int N       = wold.n_rows;
  int horizon = wold.n_slices;

  arma::cube bqirf(N, N, horizon, arma::fill::none);
  for (int h = 0; h < horizon; h++) {
    bqirf.slice(h) = wold.slice(h) * K;
  }

  if (has_scaling) {
    // Unit effect normalisation (Stock and Watson 2016, eq. 32): column j is
    // divided by its own impact response H_jj, so shock j raises variable j
    // by one unit on impact; shock `idx_0based` is then set to `shock_size`.
    // A zero (or numerically zero) H_jj cannot be normalised: the cube is
    // filled with NaN so that bootstrap callers drop the draw and fBQIRF()
    // can stop (fBQIRFZeroImpact_cpp names the shock).
    if (fBQIRFZeroImpact_cpp(bqirf) >= 0) {
      bqirf.fill(arma::datum::nan);
      return bqirf;
    }
    arma::vec f(N);
    for (int j = 0; j < N; ++j)
      f(j) = (j == idx_0based ? shock_size : 1.0) / bqirf(j, j, 0);
    for (int h = 0; h < horizon; ++h)
      bqirf.slice(h).each_row() %= f.t();
  }

  return bqirf;
}

int fBQIRFZeroImpact_cpp(const arma::cube& bqirf) {
  const arma::uword N = bqirf.n_cols;
  for (arma::uword j = 0; j < N; ++j) {
    const double b0  = bqirf(j, j, 0);
    const double ref = arma::abs(bqirf.slice(0).col(j)).max();
    if (!std::isfinite(b0) || !(std::abs(b0) > 1e-12 * ref))
      return static_cast<int>(j);
  }
  return -1;
}

void fCheckScaling_cpp(const arma::vec* scaling, int N,
                       bool& has_scaling, int& idx_0based, double& shock_size) {
  has_scaling = (scaling != nullptr);
  idx_0based  = 0;
  shock_size  = 0.0;
  if (!has_scaling) return;
  const arma::vec& s = *scaling;
  if (s.n_elem != 2)
    tm_stop("'scaling' must contain a variable index and shock size.");
  if (!std::isfinite(s(0)) || s(0) != std::floor(s(0)) || s(0) < 1 || s(0) > N)
    tm_stop("The variable index in 'scaling' is out of range.");
  if (!std::isfinite(s(1)) || s(1) == 0.0)
    tm_stop("The shock size in 'scaling' must be finite and nonzero.");
  idx_0based = static_cast<int>(s(0)) - 1;
  shock_size = s(1);
}

arma::cube fBQIRFChecked_cpp(const arma::cube& wold, const arma::mat& K,
                             const arma::vec* scaling) {
  if (wold.n_rows != wold.n_cols || K.n_rows != wold.n_cols ||
      K.n_cols != wold.n_cols)
    tm_stop("'wold' must be N x N x H and 'K' N x N.");
  bool has_scaling; int idx; double size;
  fCheckScaling_cpp(scaling, static_cast<int>(wold.n_rows), has_scaling, idx, size);
  if (has_scaling) {
    const int j = fBQIRFZeroImpact_cpp(fBQIRF_cpp(wold, K, false, 0, 0.0));
    if (j >= 0)
      tm_stop("fBQIRF: the impact response of variable %d to shock %d is "
              "zero, so the shock cannot be normalised by 'scaling'.", j + 1, j + 1);
  }
  return fBQIRF_cpp(wold, K, has_scaling, idx, size);
}
