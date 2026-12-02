#ifndef FEVD_IV_H
#define FEVD_IV_H

#include <RcppArmadillo.h>
#include "fFEVDIV_core.h"  // FEVDIVResult, fFEVDIV_cpp (shared core)

// R wrapper function (for calling from R)
Rcpp::List fFEVDIV(arma::vec s, arma::mat S, arma::cube wold, int N, int hor,
                   arma::mat sigma, arma::mat u, int T1, int p);

#endif // FEVD_IV_H
