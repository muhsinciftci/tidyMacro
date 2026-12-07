#ifndef FHETEROIRF_CORE_H
#define FHETEROIRF_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"  // VARResult

// Identification through heteroskedasticity with a high-frequency proxy in
// treatment (e.g. OPEC announcement) and control months: Rigobon-Sack IV of
// Kaenzig (2021), s04_figure4a.m.

// Point-estimate result
struct HeteroIRFResult {
    arma::mat IRF;  // N x (hor+1) impulse responses
    arma::vec b1;   // N structural impact vector (normalized)
};

// Bootstrap result
struct BootHeteroResult {
    arma::mat upper;     // N x (hor+1)
    arma::mat lower;     // N x (hor+1)
    arma::mat upper2;    // N x (hor+1)
    arma::mat lower2;    // N x (hor+1)
    arma::mat point;     // N x (hor+1) plug-in point estimate (center of Hall bands)
};

// Point estimate
// beta   : fVAR coefficient matrix, c its intercept indicator
// eta    : T1 x N residuals in proxy window
// Z      : T1 x 1 proxy in proxy window
// indsR1 : T1 integer 0/1 (1 = OPEC announcement month)
// Zc     : T1 x 1 control proxy, or empty (treatment months only)
// indsR2 : T1 integer 0/1 (1 = control month), or empty
// nvar   : 1-based normalization variable
// scale  : shock size
HeteroIRFResult fHeteroIRF_cpp(const arma::mat& beta, int c,
                                const arma::mat& eta,
                                const arma::mat& Z,
                                const arma::ivec& indsR1,
                                const arma::mat& Zc,
                                const arma::ivec& indsR2,
                                int p, int hor, int nvar, double scale);

// MBB bootstrap (draws on the main thread, replications on OpenMP workers)
BootHeteroResult fBootstrapHetero_cpp(const arma::mat& y,
                                      const VARResult& var_result,
                                      const arma::mat& Z,
                                      const arma::ivec& indsR1,
                                      const arma::mat& Zc,
                                      const arma::ivec& indsR2,
                                      const arma::ivec& adjustu,
                                      int nboot, int blocksize,
                                      int hor, int nvar, double scale,
                                      double conf, double conf2,
                                      int n_threads, bool verbose);

// Argument checks shared by the R and Python wrappers (main thread), after
// the no-exog (and bootstrap draw) checks: nvar in 1..n_var, adjustu a
// window within the residuals, and Z / indsR1 / Zc / indsR2 aligned to it.
// Zc and indsR2 are both given (control group) or both empty.
void fCheckHeteroIRFArgs_cpp(const VARResult& var_result, int n_var,
                             const arma::mat& Z, const arma::ivec& adjustu,
                             const arma::ivec& indsR1, const arma::mat& Zc,
                             const arma::ivec& indsR2, int nvar, const char* fun);

#endif // FHETEROIRF_CORE_H
