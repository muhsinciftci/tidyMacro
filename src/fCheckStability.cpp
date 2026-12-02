#include "fCheckStability.h"
#include "fVAR.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// fCheckStability_cpp lives in fCheckStability_core.cpp (shared core).

//' Check VAR Stability
//'
//' @param var_model A list containing VAR estimation results with elements:
//'   \itemize{
//'     \item beta: Coefficient matrix
//'     \item c: Integer indicator for intercept (1 if intercept, 0 otherwise)
//'     \item p: Integer lag order
//'   }
//'
//' @return Called for its side-effect of printing to the console.
//'   Returns \code{NULL} invisibly.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' fCheckStability(var_result)
//'
//' @export
// [[Rcpp::export]]
void fCheckStability(const Rcpp::List& var_model) {

  // Extract only the elements needed for the companion matrix
  VARResult var_result;
  var_result.beta = Rcpp::as<arma::mat>(var_model["beta"]);
  var_result.p    = Rcpp::as<int>(var_model["p"]);
  var_result.c    = Rcpp::as<int>(var_model["c"]);

  StabilityResult result = fCheckStability_cpp(var_result);

  Rcpp::Rcout << "Maximum eigenvalue (modulus): " << result.max_eig
              << std::endl;
  if (result.stable) {
    Rcpp::Rcout << "The VAR is stable (all |lambda_i| < 1)." << std::endl;
  } else {
    Rcpp::Rcout << "The VAR is unstable (at least one |lambda_i| >= 1)."
                << std::endl;
  }
}
