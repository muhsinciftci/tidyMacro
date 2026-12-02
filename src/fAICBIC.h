#ifndef FAICBIC_H
#define FAICBIC_H

#include <RcppArmadillo.h>
#include "fAICBIC_core.h"  // AICBICResult, fAICBIC_cpp (shared core)

// R wrapper function (for calling from R)
Rcpp::List fAICBIC(const arma::mat& y, int pmax, int c, 
                   Rcpp::Nullable<arma::mat> exog);

#endif // FAICBIC_H
