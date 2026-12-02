#include <RcppArmadillo.h>
#include "fWoldIRF.h"
#include "fVAR.h"
#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]

// fWoldIRF_into_cpp / fWoldIRF_cpp live in fWoldIRF_core.cpp (shared core).

//' Compute Wold Impulse Response Functions for VAR Model
//'
//' @param fVAR A list containing VAR estimation results with elements:
//'   \itemize{
//'     \item beta: Coefficient matrix
//'     \item c: Integer indicator for intercept (1 if intercept, 0 otherwise)
//'     \item p: Integer lag order
//'     \item n_exog: Number of exogenous variables (optional)
//'   }
//' @param horizon Integer, the IRF horizon (number of periods ahead)
//'
//' @return A 3D array (cube) of Wold impulse response functions with dimensions
//'   N x N x (horizon+1), where irfwold[,,h] contains the response at horizon h
//'
//' @details
//' This function computes the Wold (reduced-form) impulse response functions
//' for a VAR(p) model with optional exogenous variables by calculating powers 
//' of the companion matrix. The Wold IRF shows the effect of a one-unit shock 
//' to each variable on all variables in the system over time, without imposing 
//' any identifying restrictions.
//'
//' Exogenous variables do not contribute to the dynamic propagation of shocks
//' and are therefore excluded from the companion matrix representation.
//'
//' The IRFs are computed as:
//' \deqn{\Phi_h = A^h[1:N, 1:N]}
//' where A is the companion matrix and h is the horizon.
//'
//' @examples
//' set.seed(123)
//' y   <- matrix(rnorm(400), ncol = 2)
//' VAR <- fVAR(y, p = 2, c = 1)
//' irf <- fWoldIRF(VAR, horizon = 10)
//' dim(irf)   # 2 x 2 x 11
//'
//' @export
// [[Rcpp::export]]
arma::cube fWoldIRF(const Rcpp::List& fVAR, int horizon) {
  // Extract elements from R list and construct VARResult struct
  VARResult var_result;
  var_result.beta = Rcpp::as<arma::mat>(fVAR["beta"]);
  var_result.residuals = Rcpp::as<arma::mat>(fVAR["residuals"]);
  var_result.sigma = Rcpp::as<arma::mat>(fVAR["sigma"]);
  var_result.p = Rcpp::as<int>(fVAR["p"]);
  var_result.c = Rcpp::as<int>(fVAR["c"]);
  var_result.n_exog = Rcpp::as<int>(fVAR["n_exog"]);
  
  // Call the C++ function with the struct
  WoldIRFResult result = fWoldIRF_cpp(var_result, horizon);
  
  // Return the IRF cube for R
  return result.irfwold;
}
