#ifndef FBQIRF_CORE_H
#define FBQIRF_CORE_H

#include "tm_platform.h"

// Pre-parsed scaling overload (thread-safe).
// has_scaling=false => no normalisation; otherwise unit effect normalisation
// of every shock (column j divided by its impact response bqirf(j, j, 0)),
// with shock idx_0based scaled to shock_size instead of 1. A zero impact
// response returns a NaN-filled cube.
arma::cube fBQIRF_cpp(const arma::cube& wold, const arma::mat& K,
                      bool has_scaling, int idx_0based, double shock_size);

// First shock j (0-based) whose own impact response bqirf(j, j, 0) is zero
// or not finite, so that it cannot be normalised; -1 if there is none.
int fBQIRFZeroImpact_cpp(const arma::cube& bqirf);

// Validate `scaling = c(variable, size)` (nullptr = no scaling). Main thread.
void fCheckScaling_cpp(const arma::vec* scaling, int N,
                       bool& has_scaling, int& idx_0based, double& shock_size);

// fBQIRF() with its argument checks; shared by the R and Python front ends.
arma::cube fBQIRFChecked_cpp(const arma::cube& wold, const arma::mat& K,
                             const arma::vec* scaling);

#endif // FBQIRF_CORE_H
