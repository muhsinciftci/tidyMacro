#ifndef FBQIRF_H
#define FBQIRF_H

#include <RcppArmadillo.h>
#include "fBQIRF_core.h"  // fBQIRF_cpp, fCheckScaling_cpp, fBQIRFChecked_cpp

// Function declaration — default value defined in fBQIRF.cpp, not here
arma::cube fBQIRF(const arma::cube& wold, const arma::mat& K,
                  Rcpp::Nullable<arma::vec> scaling);

// Validate and parse `scaling = c(variable, size)` (main thread only).
void fParseScaling_cpp(Rcpp::Nullable<arma::vec> scaling, int N,
                       bool& has_scaling, int& idx_0based, double& shock_size);

#endif // FBQIRF_H
