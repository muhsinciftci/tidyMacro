#ifndef FLPIV_H
#define FLPIV_H

#include <RcppArmadillo.h>
#include "fLPIV_core.h"  // shared core

Rcpp::List fLPIV_cpp(
    const arma::mat& Y,
    const arma::vec& D,
    const arma::mat& Z,
    const arma::mat& C,
    int       H,
    double    conf_level,
    int       nw_lags_iv,
    bool      cumulative,
    int       n_threads,
    bool      verbose,
    Rcpp::Nullable<arma::mat> Y_pre,
    bool      nw_prewhite
);

#endif // FLPIV_H
