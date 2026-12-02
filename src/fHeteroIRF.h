#ifndef FHETERORF_H
#define FHETERORF_H

#include "fVAR.h"
#include <RcppArmadillo.h>

// Point-estimate result
struct HeteroIRFResult {
    arma::mat IRF;  // N x (hor+1) impulse responses
    arma::vec b1;   // N structural impact vector (normalized)
};

// Bootstrap result
struct BootHeteroResult {
    arma::mat upper;     // N x (hor+1)
    arma::mat lower;     // N x (hor+1)
    arma::mat upper2;    // N x (hor+1)
    arma::mat lower2;    // N x (hor+1)
    arma::mat point;     // N x (hor+1) plug-in point estimate (center of Hall bands)
};

// Internal C++ point estimate
// beta   : fVAR coefficient matrix, c its intercept indicator
// eta    : T1 x N residuals in proxy window
// Z      : T1 x 1 proxy in proxy window
// indsR1 : T1 integer 0/1 (1 = OPEC announcement month)
// Zc     : T1 x 1 control proxy, or empty (treatment months only)
// indsR2 : T1 integer 0/1 (1 = control month), or empty
// nvar   : 1-based normalization variable
// scale  : shock size
HeteroIRFResult fHeteroIRF_cpp(const arma::mat& beta, int c,
                                const arma::mat& eta,
                                const arma::mat& Z,
                                const arma::ivec& indsR1,
                                const arma::mat& Zc,
                                const arma::ivec& indsR2,
                                int p, int hor, int nvar, double scale);

// Internal C++ bootstrap
BootHeteroResult fBootstrapHetero_cpp(const arma::mat& y,
                                      const VARResult& var_result,
                                      const arma::mat& Z,
                                      const arma::ivec& indsR1,
                                      const arma::mat& Zc,
                                      const arma::ivec& indsR2,
                                      const arma::ivec& adjustu,
                                      int nboot, int blocksize,
                                      int hor, int nvar, double scale,
                                      double conf, double conf2,
                                      int n_threads, bool verbose);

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
