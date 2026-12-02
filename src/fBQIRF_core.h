#ifndef FBQIRF_CORE_H
#define FBQIRF_CORE_H

#include "tm_platform.h"

// Pre-parsed scaling overload (thread-safe).
// has_scaling=false => no normalisation; otherwise divide entire cube by
// bqirf(idx_0based, idx_0based, 0) / shock_size. A zero impact response
// returns a NaN-filled cube.
arma::cube fBQIRF_cpp(const arma::cube& wold, const arma::mat& K,
                      bool has_scaling, int idx_0based, double shock_size);

// Validate `scaling = c(variable, size)` (nullptr = no scaling). Main thread.
void fCheckScaling_cpp(const arma::vec* scaling, int N,
                       bool& has_scaling, int& idx_0based, double& shock_size);

// fBQIRF() with its argument checks; shared by the R and Python front ends.
arma::cube fBQIRFChecked_cpp(const arma::cube& wold, const arma::mat& K,
                             const arma::vec* scaling);

#endif // FBQIRF_CORE_H
