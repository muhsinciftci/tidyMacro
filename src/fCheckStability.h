#ifndef FCHECKSTABILITY_H
#define FCHECKSTABILITY_H

#include <RcppArmadillo.h>
#include "fVAR.h"  // Include to access VARResult struct
// [[Rcpp::depends(RcppArmadillo)]]
#include "fCheckStability_core.h"  // StabilityResult, fCheckStability_cpp

// R wrapper function (for calling from R) — prints, returns nothing
void fCheckStability(const Rcpp::List& var_model);

#endif // FCHECKSTABILITY_H
