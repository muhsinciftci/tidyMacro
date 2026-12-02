#include "fCompanionMatrix.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// fCompanionMatrix_cpp lives in fCompanionMatrix_core.cpp (shared core).

//' Compute VAR Companion Matrix
//'
//' @param beta Coefficient matrix. Dimensions: (Np+c+M) x N,
//'   where N is the number of variables, p is the lag order,
//'   c is 1 if intercept included (0 otherwise), and M is the number of
//'   exogenous variables
//' @param c Integer indicator for intercept (1 if intercept included, 0 otherwise)
//' @param p Integer lag order of the VAR model
//'
//' @return A list containing:
//'   \itemize{
//'     \item comp: Companion matrix (Np x Np)
//'     \item N: Number of variables in the VAR system
//'   }
//'
//' @details
//' This function constructs the companion form matrix of a VAR(p) model.
//' The companion matrix representation allows the VAR(p) to be written as a
//' VAR(1) system, which is useful for various computations including impulse
//' response functions and forecasting.
//'
//' When exogenous variables are present, they are excluded from the companion
//' matrix as they do not have a dynamic feedback structure in the VAR system.
//'
//' The companion matrix has the structure:
//' \deqn{
//'   \begin{bmatrix}
//'   A_1 & A_2 & \cdots & A_{p-1} & A_p \\
//'   I_N & 0 & \cdots & 0 & 0 \\
//'   0 & I_N & \cdots & 0 & 0 \\
//'   \vdots & \vdots & \ddots & \vdots & \vdots \\
//'   0 & 0 & \cdots & I_N & 0
//'   \end{bmatrix}
//' }
//'
//' @examples
//' set.seed(123)
//' # VAR(2) with 3 variables, no intercept
//' beta <- matrix(rnorm(18), 6, 3)
//' comp <- fCompanionMatrix(beta, c = 0, p = 2)
//' dim(comp$comp)
//'
//' # VAR(2) with 3 variables, an intercept and 2 exogenous regressors
//' beta_int <- matrix(rnorm(27), 9, 3)
//' fCompanionMatrix(beta_int, c = 1, p = 2)$comp[1:3, 1:3]
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fCompanionMatrix(arma::mat beta, int c, int p) {
  // Call the C++ function
  CompanionMatrixResult result = fCompanionMatrix_cpp(beta, c, p);
  
  // Return results as a list for R
  return Rcpp::List::create(
    Rcpp::Named("comp") = result.comp, 
    Rcpp::Named("N") = result.N
  );
}
