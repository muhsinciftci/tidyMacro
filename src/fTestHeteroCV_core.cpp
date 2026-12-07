#define ARMA_DONT_USE_OPENMP

#include "fTestHeteroCV_core.h"
#include <cmath>

namespace {

// Kurtosis parameter of one regime (LMNS 2021 eq. 14, Schott 2001), averaged
// over the residual series. The variance uses divisor n - 1, which makes the
// estimator (nearly) unbiased under normality.
double cvtest_kurtosis(const arma::mat& U, const char* fun) {
  const double n = static_cast<double>(U.n_rows);
  double acc = 0.0;
  for (arma::uword k = 0; k < U.n_cols; ++k) {
    const arma::vec d = U.col(k) - arma::mean(U.col(k));
    const double s2 = arma::accu(arma::square(d)) / (n - 1.0);
    const double z  = (arma::accu(arma::square(arma::square(d))) - 6.0 * s2 * s2) / (n - 4.0);
    const double w  = n / (n - 1.0) * (s2 * s2 - z / n);
    if (!(w > 0.0) || !std::isfinite(z))
      tm_stop("%s: the kurtosis of residual series %d cannot be estimated; "
              "use kurtosis = \"gaussian\".", fun, static_cast<int>(k) + 1);
    acc += z / w;
  }
  return acc / (3.0 * static_cast<double>(U.n_cols)) - 1.0;
}

}  // namespace

HeteroCVTestResult fTestHeteroCVStats_cpp(const VARResult& var_result,
                                          const arma::ivec& regime,
                                          bool estimate_kurtosis) {
  const char* fun = "fTestHeteroCV";
  fRequireNoExog_cpp(var_result.n_exog, fun);
  const arma::mat& u = var_result.residuals;
  const int N = static_cast<int>(u.n_cols);
  const int T = static_cast<int>(u.n_rows);
  if (N < 2) tm_stop("%s: the VAR needs at least 2 variables.", fun);
  if (static_cast<int>(regime.n_elem) != T)
    tm_stop("%s: 'regime' must have one entry per residual row (%d).", fun, T);
  if (arma::any(regime < -1) || arma::any(regime > 1))
    tm_stop("%s: 'regime' must contain 0 (first regime), 1 (second regime) or NA.", fun);

  const arma::uvec idx0 = arma::find(regime == 0);
  const arma::uvec idx1 = arma::find(regime == 1);
  HeteroCVTestResult res;
  res.n0 = static_cast<int>(idx0.n_elem);
  res.n1 = static_cast<int>(idx1.n_elem);
  if (res.n0 <= N || res.n1 <= N)
    tm_stop("%s: each regime needs more than %d observations (has %d and %d).",
            fun, N, res.n0, res.n1);
  if (estimate_kurtosis && (res.n0 < 5 || res.n1 < 5))
    tm_stop("%s: estimating the kurtosis needs at least 5 observations per "
            "regime; use kurtosis = \"gaussian\".", fun);

  // lambda: eigenvalues of Sigma0^-1 Sigma1 = eigenvalues of P^-1 Sigma1 P^-T
  const arma::mat U0 = u.rows(idx0);
  const arma::mat U1 = u.rows(idx1);
  const arma::mat S0 = (U0.t() * U0) / static_cast<double>(res.n0);
  const arma::mat S1 = (U1.t() * U1) / static_cast<double>(res.n1);
  arma::mat P;
  if (!arma::chol(P, S0, "lower"))
    tm_stop("%s: the first-regime covariance is not positive definite.", fun);
  const arma::mat A = arma::solve(arma::trimatl(P), S1);
  arma::mat M = arma::solve(arma::trimatl(P), A.t());
  M = 0.5 * (M + M.t());
  arma::vec ev;
  if (!arma::eig_sym(ev, M))
    tm_stop("%s: the eigen-decomposition of the regime covariances failed.", fun);
  res.lambda = arma::flipud(ev);  // largest first
  if (!res.lambda.is_finite() || arma::any(res.lambda <= 0.0))
    tm_stop("%s: the relative variances (lambda) must be finite and positive.", fun);

  const double Td = static_cast<double>(res.n0 + res.n1);
  res.tau = static_cast<double>(res.n0) / Td;
  res.kappa0 = res.kappa1 = 0.0;
  if (estimate_kurtosis) {
    res.kappa0 = cvtest_kurtosis(U0, fun);
    res.kappa1 = cvtest_kurtosis(U1, fun);
  }
  const double denom = (1.0 + res.kappa0) / res.tau + (1.0 + res.kappa1) / (1.0 - res.tau);
  if (!(denom > 0.0))
    tm_stop("%s: the estimated kurtosis parameters give a non-positive scale; "
            "use kurtosis = \"gaussian\".", fun);
  const double c2 = 1.0 / denom;

  const int n_tests = N * (N - 1) / 2;  // blocks of size 2..N
  res.first.set_size(n_tests);
  res.size.set_size(n_tests);
  res.stat.set_size(n_tests);
  res.df.set_size(n_tests);
  const arma::vec loglam = arma::log(res.lambda);
  int i = 0;
  for (int r = N; r >= 2; --r) {
    for (int s = 0; s <= N - r; ++s, ++i) {
      const arma::uword a = static_cast<arma::uword>(s);
      const arma::uword b = static_cast<arma::uword>(s + r - 1);
      const double rd = static_cast<double>(r);
      res.first(i) = s + 1;
      res.size(i)  = r;
      res.stat(i)  = c2 * (-Td * arma::accu(loglam.subvec(a, b)) +
                           Td * rd * std::log(arma::mean(res.lambda.subvec(a, b))));
      res.df(i)    = 0.5 * (rd + 2.0) * (rd - 1.0);
    }
  }
  return res;
}
