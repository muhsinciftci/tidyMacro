#ifndef FBOOTSTRAPUHLIG_CORE_H
#define FBOOTSTRAPUHLIG_CORE_H

#include "tm_platform.h"
#include "fBootstrapVAR_core.h"

// Uhlig max-share residual bootstrap. Each draw stores the N x (horizon+1)
// response to the identified shock, vectorised. idx and cumulate are 0-based.
SVARBootResult fBootstrapUhlig_cpp(const arma::mat& y, const VARResult& var_result,
                                   int nboot, int horizon, int idx,
                                   double conf, double conf2,
                                   const arma::uvec& cumulate,
                                   const arma::mat* exog_ptr, int n_threads, bool verbose);

// Argument checks (idx and cumulate 1-based; returns cumulate 0-based).
arma::uvec fUhligArgs_cpp(int N, int idx, const arma::ivec& cumulate);

// Kilian bias correction (nboot1) then fBootstrapUhlig_cpp (nboot2); idx 0-based.
SVARBootResult fBootstrapUhligCorrected_cpp(const arma::mat& y, const VARResult& var_result,
                                            int nboot1, int nboot2, int horizon, int idx,
                                            double conf, double conf2,
                                            const arma::uvec& cumulate,
                                            const arma::mat* exog_ptr, int n_threads,
                                            bool verbose);

#endif
