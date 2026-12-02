#include "fCompanionMatrix_core.h"

// Internal C++ function (called from other C++ code)
CompanionMatrixResult fCompanionMatrix_cpp(arma::mat beta, int c, int p) {

  // N is the number of variables (columns of beta)
  int N = beta.n_cols;

  // Remove intercept row if c == 1
  arma::mat beta_temp;
  if (c == 1) {
    beta_temp = beta.rows(1, beta.n_rows - 1);
  } else {
    beta_temp = beta;
  }

  // Extract only the VAR coefficient rows (exclude exogenous variable
  // coefficients) VAR coefficients are in rows 0 to (N*p - 1), exogenous are in
  // rows (N*p) to end
  int var_coeff_rows = N * p;
  arma::mat beta_coeffs = beta_temp.rows(0, var_coeff_rows - 1);

  // Initialize companion matrix
  int comp_size = N * p;
  arma::mat comp = arma::zeros<arma::mat>(comp_size, comp_size);

  // Fill first N rows with transposed coefficients
  comp.rows(0, N - 1) = beta_coeffs.t();

  // Fill identity block for lagged variables (if p > 1)
  if (p > 1) {
    comp.submat(N, 0, comp_size - 1, N * (p - 1) - 1) =
        arma::eye<arma::mat>(N * (p - 1), N * (p - 1));
  }

  // Return results as struct
  CompanionMatrixResult result;
  result.comp = comp;
  result.N = N;
  return result;
}
