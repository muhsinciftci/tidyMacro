#define ARMA_DONT_USE_OPENMP

#include "fTestHeteroRank_core.h"

namespace {

// vech of a square matrix: lower triangle, column by column (as MATLAB's
// x(logical(tril(ones(size(x))))) in vech.m)
inline void vech_into(const arma::mat& M, arma::rowvec& out) {
  arma::uword k = 0;
  for (arma::uword j = 0; j < M.n_cols; ++j)
    for (arma::uword i = j; i < M.n_rows; ++i) out(k++) = M(i, j);
}

}  // namespace

HeteroRankTestResult fTestHeteroRankStats_cpp(const arma::mat& u,
                                              const arma::mat& B,
                                              int r, int lags) {
  const char* fun = "fTestHeteroRank";
  const int T = static_cast<int>(u.n_rows);
  const int n = static_cast<int>(u.n_cols);
  if (B.n_rows != u.n_cols || B.n_cols != u.n_cols)
    tm_stop("%s: 'B' must be a %d x %d matrix (one row and column per "
            "residual series).", fun, n, n);
  if (r < 0 || r > n - 1)
    tm_stop("%s: 'r' must be between 0 and %d.", fun, n - 1);
  if (lags < 1) tm_stop("%s: 'lags' must be at least 1.", fun);
  if (!u.is_finite() || !B.is_finite())
    tm_stop("%s: 'residuals' and 'B' must be finite.", fun);

  const int m    = n - r;              // shocks tested for homoskedasticity
  const int n_nu = m * (m + 1) / 2;
  // LM: VAR(lags) with intercept on vech(e2 e2'), T - lags observations
  if (T - lags <= 1 + lags * n_nu)
    tm_stop("%s: too few observations (%d) for %d lag(s) of %d squared-shock "
            "series.", fun, T, lags, n_nu);

  arma::mat A;
  if (!arma::inv(A, B)) tm_stop("%s: 'B' is singular.", fun);
  const arma::mat A2 = A.rows(r, n - 1);
  const arma::mat e2 = u * A2.t();      // T x m

  arma::vec xi = arma::sum(arma::square(e2), 1);
  arma::mat eta(T, n_nu);
  arma::rowvec row(n_nu);
  for (int t = 0; t < T; ++t) {
    const arma::rowvec e = e2.row(t);
    vech_into(e.t() * e, row);
    eta.row(t) = row;
  }
  xi -= arma::mean(xi);
  const arma::mat nu = eta.each_row() - arma::mean(eta, 0);
  const double Td = static_cast<double>(T);

  HeteroRankTestResult res;

  // Q1
  const double gamma0 = arma::dot(xi, xi) / Td;
  double q1 = 0.0;
  for (int h = 1; h <= lags; ++h) {
    const double gh = arma::dot(xi.head(T - h), xi.tail(T - h)) / Td;
    q1 += (gh / gamma0) * (gh / gamma0);
  }
  res.Q1 = Td * q1;
  res.df_Q1 = lags;

  // Q2
  const arma::mat G0 = (nu.t() * nu) / Td;
  arma::mat iG0;
  if (!arma::inv(iG0, G0))
    tm_stop("%s: the covariance of the squared shocks is singular.", fun);
  double q2 = 0.0;
  for (int h = 1; h <= lags; ++h) {
    const arma::mat Gh = (nu.rows(0, T - h - 1).t() * nu.rows(h, T - 1)) / Td;
    q2 += Td * arma::trace(Gh.t() * iG0 * Gh * iG0);
  }
  res.Q2 = q2;
  res.df_Q2 = 0.25 * lags * m * m * (m + 1) * (m + 1);

  // LM: OLS VAR(lags) with intercept on eta (not demeaned), residual
  // covariance with divisor T - lags (VARmlike.m), statistic with T.
  const int Te = T - lags;
  arma::mat Z(Te, 1 + lags * n_nu);
  Z.col(0).ones();
  for (int j = 1; j <= lags; ++j)
    Z.cols(1 + (j - 1) * n_nu, j * n_nu) = eta.rows(lags - j, T - j - 1);
  const arma::mat Y = eta.rows(lags, T - 1);
  arma::mat coef;
  if (!arma::solve(coef, Z, Y, arma::solve_opts::no_approx))
    tm_stop("%s: the LM auxiliary regression is singular.", fun);
  const arma::mat U = Y - Z * coef;
  const arma::mat Sig_ur = (U.t() * U) / static_cast<double>(Te);
  res.LM = Td * n_nu - Td * arma::trace(Sig_ur * iG0);
  res.df_LM = res.df_Q2;
  return res;
}
