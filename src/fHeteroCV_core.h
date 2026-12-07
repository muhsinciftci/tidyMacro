#ifndef FHETEROCV_CORE_H
#define FHETEROCV_CORE_H

#include "tm_platform.h"
#include <string>
#include "fVAR_core.h"  // VARResult

// Identification through heteroskedasticity with user-supplied regime dates
// (changes in volatility, no instrument). Two regimes of the reduced-form
// residuals u_t (rows of var_result.residuals):
//   regime 0 (base)          Sigma0 = B B'
//   regime 1 (high variance) Sigma1 = B diag(lambda) B'
// with Sigma_r = sum_{t in r} u_t u_t' / n_r (no demeaning, as in the ML
// estimator of svars::id.cv at fixed VAR coefficients).
//
//   method "LL": Rigobon (2003) / Lanne-Luetkepohl. B = P Q, where
//                Sigma0 = P P' (lower Cholesky) and P^-1 Sigma1 P^-T = Q L Q'.
//                Columns ordered by lambda, largest first; `shock` picks one.
//   method "RS": Rigobon-Sack column. Only one shock changes variance, so
//                Sigma1 - Sigma0 = (l1 - l0) s s' and s ~ (Sigma1 - Sigma0)[, nvar].
//
// regime: one entry per residual row: 0 = base, 1 = high variance,
//         -1 = not used for identification (still resampled in the bootstrap).
// The impact vector b1 of the selected shock is scaled so b1[nvar-1] = scale.

struct HeteroCVResult {
  arma::mat IRF;     // N x (hor+1) responses to the selected shock
  arma::vec b1;      // N impact vector, b1[nvar-1] = scale
  arma::mat B;       // N x N, Sigma0 = B B', columns by lambda (largest first),
                     // sign: B(nvar-1, j) >= 0
  arma::vec lambda;  // N relative variances, regime 1 / regime 0, descending
  arma::mat Sigma0;  // N x N base-regime covariance
  arma::mat Sigma1;  // N x N high-variance-regime covariance
  int n0;            // base-regime observations
  int n1;            // high-variance-regime observations
};

struct BootHeteroCVResult {
  arma::mat upper;    // N x (hor+1)
  arma::mat lower;
  arma::mat upper2;
  arma::mat lower2;
  arma::mat point;    // N x (hor+1) estimate on the original sample
  arma::mat lambda;   // N x nboot lambdas per draw (NaN for a failed draw)
  arma::vec conf;     // band levels in percent: conf, conf2
};

// Point estimate. Main thread (stops on bad input).
HeteroCVResult fHeteroCV_cpp(const VARResult& var_result,
                             const arma::ivec& regime,
                             int hor, int nvar, double scale,
                             const std::string& method, int shock);

// Residual bootstrap with the dates fixed: residuals are resampled with
// replacement within each regime (and within the unused rows), the VAR is
// simulated and re-estimated, and the shock is identified again. Bands are
// percentiles shifted by (point - median), as in fBootstrapHetero_cpp.
BootHeteroCVResult fBootstrapHeteroCV_cpp(const arma::mat& y,
                                          const VARResult& var_result,
                                          const arma::ivec& regime,
                                          int nboot, int hor, int nvar,
                                          double scale,
                                          const std::string& method, int shock,
                                          double conf, double conf2,
                                          int n_threads, bool verbose);

#endif // FHETEROCV_CORE_H
