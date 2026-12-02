#ifndef FNLLP_H
#define FNLLP_H

#include <RcppArmadillo.h>
#include "fNLLP_core.h"  // shared core

Rcpp::List fNLLP_cpp(
    const arma::mat&    Y,
    const arma::mat&    X,
    int                 H,
    int                 shock_col,
    int                 specification,
    const arma::vec&    state,
    Rcpp::IntegerVector common_cols,
    int                 nw_lags_base,
    bool                store_full,
    bool                cumulative,
    bool                balanced,
    int                 n_threads,
    int                 nw_offset,
    bool                verbose,
    Rcpp::Nullable<arma::mat> Y_pre,
    bool                nw_prewhite
);

#endif // FNLLP_H
