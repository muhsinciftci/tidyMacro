#include "fVAR_core.h"
#include "fLagMakerMatrix_core.h"
using namespace arma;

// Shared implementation: takes either an empty mat (no exog) or a T x M exog mat
// Kept static so the public _cpp overloads stay as the only external entry points.
static VARResult fVAR_cpp_impl(const arma::mat &y, int p, int c,
                               const arma::mat *exog_ptr) {
  int T = y.n_rows;

  arma::mat yfinal = y.rows(p, T - 1);
  arma::mat lags = fLagMakerMatrix_cpp(y, p);

  arma::mat X;
  if (c == 1) {
    X = arma::join_rows(arma::ones<arma::mat>(T - p, 1), lags);
  } else {
    X = lags;
  }

  int n_exog = 0;
  if (exog_ptr != nullptr) {
    const arma::mat &exog_mat = *exog_ptr;
    arma::mat exog_eff = exog_mat.rows(p, T - 1);
    X = arma::join_rows(X, exog_eff);
    n_exog = exog_mat.n_cols;
  }

  arma::mat XtX = X.t() * X;
  arma::mat Xty = X.t() * yfinal;

  // A rank-deficient design must not throw: this runs inside OpenMP workers.
  // Fall back to a pseudo-inverse and flag the draw instead.
  arma::mat beta;
  bool ok = arma::solve(beta, XtX, Xty, arma::solve_opts::fast);
  if (!ok) {
    arma::mat XtX_pinv;
    if (arma::pinv(XtX_pinv, XtX)) beta = XtX_pinv * Xty;
    else                           beta.zeros(X.n_cols, y.n_cols);
  }

  arma::mat residuals = yfinal - X * beta;
  int n_obs = residuals.n_rows;   // T_full - p (residual sample)
  int N     = y.n_cols;
  const int df = n_obs - c - N * p - n_exog;   // residual degrees of freedom
  arma::mat sigma = (df > 0)
      ? arma::mat(residuals.t() * residuals / df)
      : arma::mat(N, N, arma::fill::value(arma::datum::nan));
  if (df <= 0) ok = false;

  VARResult result;
  result.beta = beta;
  result.residuals = residuals;
  result.sigma = sigma;
  result.p = p;
  result.c = c;
  result.n_exog = n_exog;
  result.ok = ok;
  return result;
}

void fCheckVARArgs_cpp(const arma::mat &y, int p, int c,
                       const arma::mat *exog_ptr) {
  if (y.n_rows == 0 || y.n_cols == 0)
    tm_stop("fVAR: 'y' must be a non-empty T x N matrix.");
  if (p < 1)
    tm_stop("fVAR: 'p' must be at least 1, got %d.", p);
  if (c != 0 && c != 1)
    tm_stop("fVAR: 'c' must be 0 (no intercept) or 1 (intercept), got %d.", c);
  if (!y.is_finite())
    tm_stop("fVAR: 'y' contains NA, NaN or Inf values.");

  const int T = static_cast<int>(y.n_rows);
  const int N = static_cast<int>(y.n_cols);
  if (T <= p)
    tm_stop("fVAR: 'y' has %d rows, which is not more than p = %d.", T, p);

  int n_exog = 0;
  if (exog_ptr != nullptr) {
    if (static_cast<int>(exog_ptr->n_rows) != T)
      tm_stop("fVAR: 'exog' has %d rows but 'y' has %d; they must match.",
              static_cast<int>(exog_ptr->n_rows), T);
    if (!exog_ptr->is_finite())
      tm_stop("fVAR: 'exog' contains NA, NaN or Inf values.");
    n_exog = static_cast<int>(exog_ptr->n_cols);
  }

  const int n_obs = T - p;                 // rows of the regression
  const int k     = c + N * p + n_exog;    // columns of the design matrix
  if (n_obs <= k)
    tm_stop("fVAR: %d usable observations for %d regressors "
            "(c + N*p + n_exog); no residual degrees of freedom left. "
            "Reduce 'p' or use a longer sample.", n_obs, k);
}

// No-exog overload for C++ callers, including OpenMP worker threads.
VARResult fVAR_cpp(const arma::mat &y, int p, int c) {
  return fVAR_cpp_impl(y, p, c, nullptr);
}

// Pre-converted exog overload: avoids Rcpp::as in hot loops
VARResult fVAR_cpp(const arma::mat &y, int p, int c,
                   const arma::mat &exog) {
  return fVAR_cpp_impl(y, p, c, &exog);
}

VARResult fVAR_cpp(const arma::mat &y, int p, int c,
                   const arma::mat *exog_ptr) {
  return fVAR_cpp_impl(y, p, c, exog_ptr);
}

void fCheckExogArg_cpp(int n_exog, bool has_exog) {
  if (n_exog > 0 && !has_exog)
    tm_stop("Original VAR used exogenous variables. You must provide the 'exog' parameter.");
  if (n_exog == 0 && has_exog)
    tm_stop("Original VAR did not use exogenous variables. Do not provide the 'exog' parameter.");
}

void fRequireNoExog_cpp(int n_exog, const char *fun) {
  if (n_exog > 0)
    tm_stop("%s does not support VARs with exogenous variables.", fun);
}

VARResult fVARChecked_cpp(const arma::mat &y, int p, int c,
                          const arma::mat *exog_ptr) {
  fCheckVARArgs_cpp(y, p, c, exog_ptr);
  VARResult result = fVAR_cpp(y, p, c, exog_ptr);
  if (!result.ok)
    tm_stop("fVAR: the regressor matrix is rank deficient (collinear "
            "variables, or a constant series with c = 1).");
  return result;
}
