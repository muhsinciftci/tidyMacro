#include "fLagMakerMatrix.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace arma;

//' Create Lagged Matrix
//'
//' Creates a matrix of lagged values from a time series matrix. For each
//' variable and each lag from 1 to p, this function creates a column containing
//' the lagged values, removing the first p rows to align the lags properly.
//'
//' @param y A numeric matrix of time series data with T
//'   rows (time periods) and N columns (variables)
//' @param p An integer specifying the number of lags to create
//'
//' @return A numeric matrix with (T-p) rows and (N*p) columns. The columns are
//'   organized as: all N variables at lag 1, then all N variables at lag 2, etc.
//'   Column names are generated as "var_name_lag_k" where applicable.
//'
//' @details The function creates a lagged matrix where each column represents a
//'   lagged version of the original variables. The lags are organized by lag
//'   order first, then by variable. For example, with 2 variables and 2 lags,
//'   the column order would be: var1_lag1, var2_lag1, var1_lag2, var2_lag2.
//'
//' @examples
//' y <- cbind(var1 = 1:10, var2 = 11:20)
//' x <- fLagMakerMatrix(y, 2)
//' head(x)
//'
//' # A data frame must be converted first
//' df <- data.frame(var1 = 1:10, var2 = 11:20)
//' head(fLagMakerMatrix(as.matrix(df), 2))
//'
//' @export
// [[Rcpp::export]]
arma::mat fLagMakerMatrix(arma::mat y, int p) {
  return fLagMakerMatrix_cpp(y, p);
}
