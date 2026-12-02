#ifndef FVAR_H
#define FVAR_H

#include <RcppArmadillo.h>
#include "fVAR_core.h"   // VARResult, fVAR_cpp overloads, argument checks

// R-side helpers (need Rcpp; not part of the shared core).

// Internal C++ function (for use in other C++ code) — Nullable-exog overload
VARResult fVAR_cpp(const arma::mat& y, int p, int c,
                   Rcpp::Nullable<arma::mat> exog);

// VARResult from the list returned by fVAR() (n_exog defaults to 0).
VARResult fVARResultFromList_cpp(const Rcpp::List& var_result);

// R wrapper function (for calling from R)
Rcpp::List fVAR(const arma::mat& y, int p, int c,
                Rcpp::Nullable<arma::mat> exog);

#endif // FVAR_H
