#ifndef FEVD_CHOL_H
#define FEVD_CHOL_H

#include <RcppArmadillo.h>

#include "fFEVDChol_core.h"  // FEVDCholResult, fFEVDChol_cpp

// R wrapper function (for calling from R)
// shock: 1-indexed. If 0 (default), returns full 3D cube; otherwise returns N x horizon matrix.
Rcpp::List fFEVDChol(const arma::cube& chol_irf, int shock);

#endif // FEVD_CHOL_H
