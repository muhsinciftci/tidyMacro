#ifndef FLPDID_H
#define FLPDID_H

#include <RcppArmadillo.h>
#include "fLPDID_core.h"  // shared core

Rcpp::List fLPDID_cpp(
    const arma::vec&  y,
    const arma::vec&  treat,
    const arma::mat&  X,
    const arma::ivec& i_index,
    const arma::ivec& t_index,
    const arma::ivec& cl_index,
    int  pre_window,
    int  post_window,
    bool nonabsorbing,
    int  Lwin,
    int  ccc,
    bool pmd,
    bool reweight,
    int  n_threads,
    bool verbose
);

#endif // FLPDID_H
