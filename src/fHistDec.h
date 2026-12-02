#ifndef FHISTDEC_H
#define FHISTDEC_H

#include <RcppArmadillo.h>
#include "fVAR.h"
#include "fHistDec_core.h"  // HistDecResult, fHistDec_cpp (shared core)

// R wrapper
Rcpp::List fHistDec(const arma::mat& y,
                    const Rcpp::List& fVAR,
                    const arma::mat& K,
                    int series);

#endif // FHISTDEC_H
