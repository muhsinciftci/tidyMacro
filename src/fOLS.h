#ifndef FOLS_H
#define FOLS_H

#include <RcppArmadillo.h>
#include "fOLS_core.h"  // OLSResult, fOLS_cpp (shared core)

// R wrapper function (for calling from R)
// lag=0: White robust F; lag>0: Newey-West HAC robust F with that lag
Rcpp::List fOLS(arma::mat y, arma::mat X, int c, int lag);

#endif // FOLS_H
