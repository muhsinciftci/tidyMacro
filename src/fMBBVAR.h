#ifndef FMBB_VAR_H
#define FMBB_VAR_H

#include <RcppArmadillo.h>
#include "fMBBVAR_core.h"  // MBB sampler (shared core)

// R wrapper function (for calling from R)
Rcpp::List fMBBVAR(const arma::mat& eps,
                    int lags,
                    int BlockSize,
                    Rcpp::Nullable<arma::mat> M);

#endif // FMBB_VAR_H
