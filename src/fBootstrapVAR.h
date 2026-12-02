#ifndef FBOOTSTRAPVAR_H
#define FBOOTSTRAPVAR_H

#include <RcppArmadillo.h>
#include <vector>
#include <R_ext/Print.h>
#include "fVAR.h"  // Include to access VARResult struct
#include "fWoldIRF.h"
#include "omp_threads.h"
#include "fBootstrapVAR_core.h"  // plans, simulation, checks, SVAR driver (shared core)

// R list {<draws_name>, upper, lower, upper2, lower2, boot_beta}; `dims`
// gives the dimensions of one draw (e.g. N, N, H or N, H).
Rcpp::List fSVARBootList_cpp(const SVARBootResult& r, const char* draws_name,
                             const std::vector<int>& dims);

// R wrapper function (for calling from R)
Rcpp::List fBootstrapVAR(const arma::mat& y,
                         const Rcpp::List& fVAR_result,
                         const std::string& bootscheme);

#endif
