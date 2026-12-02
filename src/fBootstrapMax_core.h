#ifndef FBOOTSTRAPMAX_CORE_H
#define FBOOTSTRAPMAX_CORE_H

#include "tm_platform.h"
#include "fBootstrapVAR_core.h"

// LR-max residual bootstrap. Each draw stores the N x (horizon+1) response
// to the identified shock, vectorised. var_idx and cumulate are 0-based.
SVARBootResult fBootstrapMax_cpp(const arma::mat& y, const VARResult& var_result,
                                 int nboot, int horizon, int var_idx,
                                 double conf, double conf2,
                                 const arma::uvec& cumulate,
                                 bool has_scaling, int scale_idx, double scale_size,
                                 const arma::mat* exog_ptr, int n_threads, bool verbose);

// Argument checks (1-based var_idx and cumulate; scaling nullptr = none).
void fMaxArgs_cpp(int N, int var_idx, const arma::ivec& cumulate,
                  const arma::vec* scaling, arma::uvec& cumulate_cpp,
                  bool& has_scaling, int& scale_idx, double& scale_size);

// Kilian bias correction (nboot1 draws) followed by fBootstrapMax_cpp (nboot2).
// var_idx and cumulate are 0-based.
SVARBootResult fBootstrapMaxCorrected_cpp(const arma::mat& y, const VARResult& var_result,
                                          int nboot1, int nboot2, int horizon, int var_idx,
                                          double conf, double conf2,
                                          const arma::uvec& cumulate,
                                          bool has_scaling, int scale_idx, double scale_size,
                                          const arma::mat* exog_ptr, int n_threads,
                                          bool verbose);

#endif
