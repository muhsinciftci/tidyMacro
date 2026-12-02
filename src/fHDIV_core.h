#ifndef FHDIV_CORE_H
#define FHDIV_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"
// Struct for point-estimate companion-form HD
struct HDIVResult {
    arma::mat HDshock;  // T_eff x N matrix (contribution of IV shock to each variable)
};

// Struct for bootstrap HD confidence bands
struct BootstrapHDIVResult {
    arma::mat HDshock;  // T_eff x N point-estimate HD (recentering anchor)
    arma::mat upper;    // T_eff x N upper confidence bands
    arma::mat lower;    // T_eff x N lower confidence bands
};

// Internal C++ functions
HDIVResult fHDIV_cpp(const arma::mat& residuals,
                     const arma::mat& sigma,
                     const arma::vec& s,
                     const arma::mat& beta,
                     int c, int p);

BootstrapHDIVResult fBootstrapHDIV_cpp(const arma::mat& y,
                                        const VARResult& var_result,
                                        const arma::mat& Z,
                                        const arma::vec& s,
                                        int nboot, int blocksize,
                                        const arma::ivec& adjustZ,
                                        const arma::ivec& adjustu,
                                        int policyvar,
                                        double conf,
                                        int n_threads,
                                        bool verbose);


// Argument checks of fBootstrapHDIV() (main thread).
void fCheckBootHDIVArgs_cpp(const arma::mat& y, const VARResult& var_result,
                            int nboot, int policyvar, double conf);

#endif // FHDIV_CORE_H
