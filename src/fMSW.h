#ifndef FMSW_H
#define FMSW_H

#include <RcppArmadillo.h>
#include "fMSW_core.h"  // MSWResult, fMSW_cpp, fMSWFromVAR_cpp (shared core)

// R wrapper
Rcpp::List fMSW(const Rcpp::List& var_result,
                const arma::mat& Z,
                const arma::mat& finaldata,
                const arma::ivec& adjustu,
                int hor,
                int nvar,
                double scale,
                double confidence,
                int NWlags);

#endif // FMSW_H
