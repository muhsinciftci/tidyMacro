#ifndef FTESTHETEROCV_CORE_H
#define FTESTHETEROCV_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"  // VARResult

// Test for identification through heteroskedasticity with two volatility
// regimes and known regime dates (Luetkepohl, Meitz, Netsunajev and Saikkonen
// 2021, Econometrics Journal 24, 1-22, eq. 14-15 and Proposition 1).
//
// regime: one entry per residual row: 0 = first/base regime (Sigma0 = B B'),
//         1 = second regime (Sigma1 = B diag(lambda) B'), -1 = not used.
// lambda: eigenvalues of Sigma0^-1 Sigma1, largest first, from
//         Sigma_m = sum_{t in m} u_t u_t' / n_m.
//
//   H0: lambda_{s+1} = ... = lambda_{s+r}, for every block of r >= 2
//   consecutive lambdas, from r = N down to r = 2:
//   Q_r = c^2 [ -T sum log l_k + T r log(mean l_k) ],
//   c^2 = ( (1 + kappa0) / tau + (1 + kappa1) / (1 - tau) )^-1,
//   tau = n0 / T, T = n0 + n1, asymptotically chi2((r + 2)(r - 1) / 2).
// kappa0/kappa1: kurtosis parameters of the two regimes (Schott 2001
// estimator, LMNS eq. 14, averaged over the residual series), or 0 (Gaussian).
// p-values are computed by the caller.

struct HeteroCVTestResult {
  arma::vec lambda;  // N, descending
  arma::ivec first;  // 1-based index of the first lambda in each block (s + 1)
  arma::ivec size;   // block size r
  arma::vec stat;    // Q_r
  arma::vec df;      // (r + 2)(r - 1) / 2
  double kappa0, kappa1, tau;
  int n0, n1;
};

HeteroCVTestResult fTestHeteroCVStats_cpp(const VARResult& var_result,
                                          const arma::ivec& regime,
                                          bool estimate_kurtosis);

#endif // FTESTHETEROCV_CORE_H
