#include <RcppArmadillo.h>
#include "fVAR.h"
#include "fAICBIC.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fAICBIC_cpp lives in fAICBIC_core.cpp (shared core).

//' Determine Optimal Lag Order for VAR Model Using Information Criteria
//'
//' Fits VAR models for lag orders 1 through \code{pmax} and returns the lag
//' length that minimises each of three information criteria.
//'
//' @param y A T x N matrix of endogenous variables (T observations, N series).
//' @param pmax An integer specifying the maximum VAR lag order to consider.
//' @param c An integer (0 or 1) indicating whether to include a constant term
//'   (1 = include, 0 = exclude).
//' @param exog An optional T x M matrix of exogenous variables. Default is
//'   NULL.
//'
//' @return A list with three integer elements: aic — optimal lag length by
//'   Akaike IC; bic — optimal lag length by Bayesian IC; hq — optimal lag
//'   length by Hannan-Quinn IC.
//'
//' @details
//' For each candidate lag order p the residual covariance Sigma = (e'e)/T is
//' computed and the three criteria are evaluated as:
//'
//' AIC = log(det(Sigma)) + 2 * (p*N^2 + N + M) / T
//'
//' BIC = log(det(Sigma)) + log(T) * (p*N^2 + N + M) / T
//'
//' HQ  = log(det(Sigma)) + 2 * log(log(T)) * (p*N^2 + N + M) / T
//'
//' where M is the number of exogenous variables.
//'
//' @examples
//' set.seed(123)
//' y      <- matrix(rnorm(400), ncol = 2)
//' result <- fAICBIC(y, pmax = 4, c = 1)
//' result$aic
//' result$bic
//'
//' @seealso \code{\link{fVAR}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fAICBIC(const arma::mat& y, int pmax, int c,
                   Rcpp::Nullable<arma::mat> exog = R_NilValue) {
    // Call the C++ function
    arma::mat exog_mat;
    if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
    AICBICResult result = fAICBIC_cpp(y, pmax, c,
                                      exog.isNotNull() ? &exog_mat : nullptr);
    
    // Return results as a list for R
    return Rcpp::List::create(
        Rcpp::Named("aic") = result.aic,
        Rcpp::Named("bic") = result.bic,
        Rcpp::Named("hq")  = result.hq
    );
}
