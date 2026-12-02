#ifndef FLPPANEL_H
#define FLPPANEL_H

#include <RcppArmadillo.h>
#include "fLPPanel_core.h"  // shared core

Rcpp::List fLPPanel_cpp(
    const arma::mat& y,
    const arma::mat& s,
    const arma::mat& X,
    const arma::mat& W,
    const arma::imat& FE,
    const arma::ivec& i_index,
    const arma::ivec& t_index,
    int  H,
    int  p_max,
    int  ssc_mode,
    bool cumulative,
    int  cluster_mode,
    int  n_threads,
    bool verbose
);

#endif // FLPPANEL_H
