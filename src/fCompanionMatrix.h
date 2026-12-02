#ifndef FCOMPANIONMATRIX_H
#define FCOMPANIONMATRIX_H

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include "fCompanionMatrix_core.h"  // CompanionMatrixResult, fCompanionMatrix_cpp

// R wrapper function (for calling from R)
Rcpp::List fCompanionMatrix(arma::mat beta, int c, int p);

#endif
