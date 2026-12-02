#ifndef FMAXIRF_CORE_H
#define FMAXIRF_CORE_H

#include "tm_platform.h"

// Closed-form LR-max structural IRF (N x H), var_idx 1-based, with checks.
arma::mat fMaxIRF_cpp(const arma::cube& wold, const arma::mat& S, int var_idx);

#endif // FMAXIRF_CORE_H
