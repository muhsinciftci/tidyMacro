#ifndef FHETERORF_H
#define FHETERORF_H

#include "fVAR.h"
#include <RcppArmadillo.h>
#include "fHeteroIRF_core.h"  // structs, fHeteroIRF_cpp, fBootstrapHetero_cpp (shared core)


// R wrapper: point estimate
Rcpp::List fHeteroIRF(const Rcpp::List& var_result,
                      const arma::mat& Z,
                      const arma::ivec& adjustu,
                      const arma::ivec& indsR1,
                      int hor, int nvar, double scale,
                      Rcpp::Nullable<arma::mat> Zc,
                      Rcpp::Nullable<Rcpp::IntegerVector> indsR2);

// R wrapper: bootstrap
Rcpp::List fBootstrapHetero(const arma::mat& y,
                             const Rcpp::List& var_result,
                             const arma::mat& Z,
                             const arma::ivec& indsR1,
                             const arma::ivec& adjustu,
                             int nboot, int blocksize,
                             int hor, int nvar, double scale,
                             double conf, double conf2, int n_threads,
                             bool verbose,
                             Rcpp::Nullable<arma::mat> Zc,
                             Rcpp::Nullable<Rcpp::IntegerVector> indsR2);

#endif // FHETERORF_H
