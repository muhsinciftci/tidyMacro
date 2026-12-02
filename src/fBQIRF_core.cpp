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
    // Impact response of the normalisation variable to its own shock. A zero
    // (or numerically zero) impact cannot be scaled: the cube is filled with
    // NaN so that bootstrap callers drop the draw and fBQIRF() can stop.
    const double b0  = bqirf(idx_0based, idx_0based, 0);
    const double ref = arma::abs(bqirf.slice(0)).max();
    if (!std::isfinite(b0) || !(std::abs(b0) > 1e-12 * ref)) {
      bqirf.fill(arma::datum::nan);
      return bqirf;
    }
    bqirf /= b0 / shock_size;
  }

  return bqirf;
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
  arma::cube out = fBQIRF_cpp(wold, K, has_scaling, idx, size);
  if (has_scaling && !out.is_finite())
    tm_stop("fBQIRF: the impact response of variable %d is zero, so it "
            "cannot be normalised by 'scaling'.", idx + 1);
  return out;
}
