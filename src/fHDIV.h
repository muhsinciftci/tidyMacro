#ifndef FHDIV_H
#define FHDIV_H

#include <RcppArmadillo.h>
#include "fVAR.h"
#include "fHDIV_core.h"  // HD structs, fHDIV_cpp, fBootstrapHDIV_cpp (shared core)

// R wrapper functions
Rcpp::List fHDIV(const arma::mat& residuals,
                 const arma::mat& sigma,
                 const arma::vec& s,
                 const arma::mat& beta,
                 int c, int p);

Rcpp::List fBootstrapHDIV(const arma::mat& y,
                           const Rcpp::List& var_result,
                           const arma::mat& Z,
                           const arma::vec& s,
                           int nboot, int blocksize,
                           const arma::ivec& adjustZ,
                           const arma::ivec& adjustu,
                           int policyvar,
                           double conf,
                           int n_threads);

#endif // FHDIV_H
