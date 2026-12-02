#ifndef FVARX_H
#define FVARX_H

#include <RcppArmadillo.h>
#include "fVARX_core.h"  // VARXResult, fVARX_cpp (shared core)

// R wrapper function (for calling from R)
Rcpp::List fVARX(const arma::mat& y, const arma::mat& ex, int p, int c);

#endif // FVARX_H
