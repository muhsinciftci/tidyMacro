#define ARMA_DONT_USE_OPENMP

#include "fHeteroCV_core.h"
#include "fBootstrapVAR_core.h"  // fSimulateVAR_cpp, fKeepValidDraws_cpp, ...
#include "fGetBands_core.h"      // fRowPercentiles_cpp, fBandLevels_cpp
#include "fWoldIRF_core.h"       // fWoldIRF_into_cpp
#include "omp_threads.h"
#include <cmath>
#include <vector>

namespace {

enum class CVMethod { LL, RS };

CVMethod cv_method(const std::string& method, const char* fun) {
  if (method == "LL") return CVMethod::LL;
  if (method == "RS") return CVMethod::RS;
  tm_stop("%s: 'method' must be \"LL\" or \"RS\".", fun);
}

// Regime covariances and the decomposition Sigma0 = B B',
// Sigma1 = B diag(lambda) B'. Returns nullptr on success, a message otherwise;
// never throws, so bootstrap workers can call it.
const char* cv_identify(const arma::mat& u, const arma::uvec& idx0,
                        const arma::uvec& idx1, CVMethod method, int shock,
                        int nvar, double scale, arma::vec& b1, arma::mat& B,
                        arma::vec& lambda, arma::mat& S0, arma::mat& S1) {
  const arma::mat U0 = u.rows(idx0);
  const arma::mat U1 = u.rows(idx1);
  S0 = (U0.t() * U0) / static_cast<double>(idx0.n_elem);
  S1 = (U1.t() * U1) / static_cast<double>(idx1.n_elem);

  arma::mat P;
  if (!arma::chol(P, S0, "lower"))
    return "the base-regime covariance is not positive definite.";
  // M = P^-1 Sigma1 P^-T
  const arma::mat A = arma::solve(arma::trimatl(P), S1);
  arma::mat M = arma::solve(arma::trimatl(P), A.t());
  M = 0.5 * (M + M.t());
  arma::vec ev;
  arma::mat Q;
  if (!arma::eig_sym(ev, Q, M))
    return "the eigen-decomposition of the regime covariances failed.";
  lambda = arma::flipud(ev);          // largest first
  B = P * arma::fliplr(Q);
  const arma::uword k = static_cast<arma::uword>(nvar - 1);
  for (arma::uword j = 0; j < B.n_cols; ++j)
    if (B(k, j) < 0.0) B.col(j) *= -1.0;

  const arma::vec s = (method == CVMethod::LL)
                          ? arma::vec(B.col(shock - 1))
                          : arma::vec(S1.col(k) - S0.col(k));
  const double nf = s(k);
  if (!s.is_finite() || std::abs(nf) <= 1e-12 * arma::abs(s).max())
    return "the normalization element of the impact vector is numerically zero.";
  b1 = s * (scale / nf);
  return nullptr;
}

arma::mat cv_irf(const arma::mat& beta, int c, int p, int hor,
                 const arma::vec& b1, arma::cube& wold) {
  fWoldIRF_into_cpp(beta, c, p, hor, wold);
  arma::mat IRF(b1.n_elem, hor + 1, arma::fill::none);
  for (int h = 0; h <= hor; ++h) IRF.col(h) = wold.slice(h) * b1;
  return IRF;
}

// Input checks on the main thread; returns the method.
CVMethod cv_check(const VARResult& vr, const arma::ivec& regime, int hor,
                  int nvar, int shock, const std::string& method,
                  const char* fun) {
  fRequireNoExog_cpp(vr.n_exog, fun);
  const int N = static_cast<int>(vr.residuals.n_cols);
  const int T = static_cast<int>(vr.residuals.n_rows);
  const CVMethod m = cv_method(method, fun);
  if (static_cast<int>(regime.n_elem) != T)
    tm_stop("%s: 'regime' must have one entry per residual row (%d).", fun, T);
  if (arma::any(regime < -1) || arma::any(regime > 1))
    tm_stop("%s: 'regime' must contain 0 (base), 1 (high variance) or NA.", fun);
  if (nvar < 1 || nvar > N)
    tm_stop("%s: 'nvar' must be between 1 and %d.", fun, N);
  if (shock < 1 || shock > N)
    tm_stop("%s: 'shock' must be between 1 and %d.", fun, N);
  if (hor < 0) tm_stop("%s: 'hor' must be non-negative.", fun);
  const arma::uword n0 = arma::accu(regime == 0);
  const arma::uword n1 = arma::accu(regime == 1);
  if (static_cast<int>(n0) <= N)
    tm_stop("%s: the base regime needs more than %d observations (has %d).",
            fun, N, static_cast<int>(n0));
  if (n1 < 2)
    tm_stop("%s: the high-variance regime needs at least 2 observations.", fun);
  return m;
}

}  // namespace

HeteroCVResult fHeteroCV_cpp(const VARResult& var_result,
                             const arma::ivec& regime,
                             int hor, int nvar, double scale,
                             const std::string& method, int shock) {
  const CVMethod m = cv_check(var_result, regime, hor, nvar, shock, method,
                              "fHeteroCV");
  const arma::uvec idx0 = arma::find(regime == 0);
  const arma::uvec idx1 = arma::find(regime == 1);

  HeteroCVResult res;
  const char* err = cv_identify(var_result.residuals, idx0, idx1, m, shock,
                                nvar, scale, res.b1, res.B, res.lambda,
                                res.Sigma0, res.Sigma1);
  if (err != nullptr) tm_stop("fHeteroCV: %s", err);
  arma::cube wold;
  res.IRF = cv_irf(var_result.beta, var_result.c, var_result.p, hor, res.b1, wold);
  res.n0 = static_cast<int>(idx0.n_elem);
  res.n1 = static_cast<int>(idx1.n_elem);
  return res;
}

BootHeteroCVResult fBootstrapHeteroCV_cpp(const arma::mat& y,
                                          const VARResult& var_result,
                                          const arma::ivec& regime,
                                          int nboot, int hor, int nvar,
                                          double scale,
                                          const std::string& method, int shock,
                                          double conf, double conf2,
                                          int n_threads, bool verbose) {
  const char* fun = "fBootstrapHeteroCV";
  fCheckBootArgs_cpp(y, var_result, nboot, hor, conf, conf2);
  const CVMethod m = cv_check(var_result, regime, hor, nvar, shock, method, fun);

  const int p = var_result.p;
  const int c = var_result.c;
  const int N = static_cast<int>(y.n_cols);
  const int H = hor + 1;
  const arma::uword T = var_result.residuals.n_rows;
  const arma::uvec idx0 = arma::find(regime == 0);
  const arma::uvec idx1 = arma::find(regime == 1);

  // Point estimate on the original sample (centre of the bands)
  const arma::mat irf_pt =
      fHeteroCV_cpp(var_result, regime, hor, nvar, scale, method, shock).IRF;

  // Resampling plan, main thread: residual rows drawn with replacement
  // within their own pool (regime 0, regime 1, unused rows), dates fixed.
  std::vector<arma::uvec> pools;
  for (int r = -1; r <= 1; ++r) {
    arma::uvec g = arma::find(regime == r);
    if (g.n_elem > 0) pools.push_back(g);
  }
  arma::umat index(T, nboot, arma::fill::none);
  for (int b = 0; b < nboot; ++b) {
    for (const arma::uvec& g : pools) {
      const arma::uvec pick = tm_randi_uvec(g.n_elem, 0, static_cast<int>(g.n_elem) - 1);
      for (arma::uword i = 0; i < g.n_elem; ++i) index(g(i), b) = g(pick(i));
    }
  }

  const int n_thr = fResolveThreads_cpp(n_threads);
  if (verbose)
    tm_printf("Using %d thread(s) for heteroskedasticity (CV) bootstrap...\n", n_thr);

  arma::mat flat(N * H, nboot, arma::fill::none);
  BootHeteroCVResult res;
  res.lambda.set_size(N, nboot);
  res.lambda.fill(arma::datum::nan);
  std::vector<unsigned char> ok(nboot, 0);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
  for (int b = 0; b < nboot; ++b) {
    const arma::mat shocks = var_result.residuals.rows(index.col(b));
    const arma::mat yb = fSimulateVAR_cpp(y, var_result, shocks, nullptr);
    const VARResult var_b = fVAR_cpp(yb, p, c);
    if (!var_b.ok) continue;
    arma::vec b1, lam;
    arma::mat B, S0, S1;
    if (cv_identify(var_b.residuals, idx0, idx1, m, shock, nvar, scale, b1, B,
                    lam, S0, S1) != nullptr)
      continue;
    arma::cube wold;
    flat.col(b) = arma::vectorise(cv_irf(var_b.beta, c, p, hor, b1, wold));
    res.lambda.col(b) = lam;
    ok[b] = 1;
  }

  const arma::mat kept = fKeepValidDraws_cpp(flat, ok, fun);
  const arma::mat q = fRowPercentiles_cpp(kept, fBandLevels_cpp(conf, conf2), n_threads);
  const arma::mat shift = irf_pt - arma::reshape(q.col(4), N, H);

  res.upper  = arma::reshape(q.col(0), N, H) + shift;
  res.lower  = arma::reshape(q.col(1), N, H) + shift;
  res.upper2 = arma::reshape(q.col(2), N, H) + shift;
  res.lower2 = arma::reshape(q.col(3), N, H) + shift;
  res.point  = irf_pt;
  res.conf   = {conf, conf2};
  return res;
}
