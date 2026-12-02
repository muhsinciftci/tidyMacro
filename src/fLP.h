#ifndef FLP_H
#define FLP_H

#include <RcppArmadillo.h>
#include <vector>
#include "fLP_core.h"   // LPResult, fLP_internal, fLPCheck*_cpp (shared core)

// R-callable wrapper
Rcpp::List fLP_cpp(
    const arma::mat& Y,
    const arma::mat& X,
    int       H,
    int       shock_col,
    double    conf_level,
    int       nw_lags_base,
    bool      store_full,
    bool      cumulative,
    int       n_threads,
    int       nw_offset,
    bool      verbose,
    Rcpp::Nullable<arma::mat> Y_pre,
    bool      nw_prewhite
);

#endif // FLP_H
