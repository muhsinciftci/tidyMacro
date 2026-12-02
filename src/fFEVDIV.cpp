#include <RcppArmadillo.h>
#include "fFEVDIV.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fFEVDIV_cpp lives in fFEVDIV_core.cpp (shared core).

//' Forecast Error Variance Decomposition for IV-Identified Shocks
//'
//' Computes the forecast error variance decomposition (FEVD) for instrumental
//' variable identified structural shocks. The function scales shocks to unit
//' variance and calculates the contribution of a specific shock to the forecast
//' error variance of each variable over time.
//'
//' @param s N x 1 vector of structural impact coefficients
//' @param S N x N lower triangular Cholesky factor of the residual covariance matrix
//' @param wold N x N x (hor+1) cube of Wold impulse response functions
//' @param N Integer number of variables in the VAR system
//' @param hor Integer maximum forecast horizon
//' @param sigma N x N residual covariance matrix
//' @param u (T-p) x N matrix of VAR residuals
//' @param T1 Integer effective sample size (T-p)
//' @param p Integer lag order of the VAR model
//'
//' @return A list containing:
//'   - scaler: N x 1 vector of scaling factors for unit variance normalization
//'   - ivirf_scaled: N x (hor+1) matrix of unit variance impulse responses
//'   - oil_news_unit_var: 1 x T1 vector of unit variance shock series
//'   - check_uv: Scalar variance check (should be close to 1)
//'   - denom: N x (hor+1) matrix of total forecast error variances
//'   - fFEVDIV: N x (hor+1) matrix of FEVD shares (between 0 and 1)
//'
//' @details
//' The FEVD measures the proportion of the h-step ahead forecast error variance
//' of each variable that is attributable to the identified structural shock.
//'
//' The function performs the following steps:
//' 1. Normalizes the structural shock to have unit variance
//' 2. Computes unit variance impulse responses
//' 3. Recovers the unit variance shock series
//' 4. Computes total forecast error variance at each horizon
//' 5. Computes variance due to identified shock
//' 6. Calculates FEVD as the ratio
//'
//' The FEVD values are proportions between 0 and 1, where higher values indicate
//' that the identified shock explains a larger share of the forecast error variance.
//'
//' @examples
//' set.seed(123)
//' y    <- matrix(rnorm(600), ncol = 3)
//' VAR  <- fVAR(y, p = 2, c = 1)
//' wold <- fWoldIRF(VAR, horizon = 20)
//'
//' # An impact vector from an external instrument, normalised on variable 1
//' s     <- c(1, 0.5, 0.3)
//' sigma <- VAR$sigma
//' result <- fFEVDIV(s, t(chol(sigma)), wold, N = 3, hor = 20,
//'                   sigma = sigma, u = VAR$residuals,
//'                   T1 = nrow(VAR$residuals), p = 2)
//' result$fFEVDIV[1, 1:5]
//'
//' @seealso \code{\link{fWoldIRF}} for computing Wold impulse responses,
//'   \code{\link{fVAR}} for VAR estimation
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fFEVDIV(arma::vec s, arma::mat S, arma::cube wold, int N, int hor,
                   arma::mat sigma, arma::mat u, int T1, int p) {
    // Call the C++ function
    FEVDIVResult result = fFEVDIV_cpp(s, S, wold, N, hor, sigma, u, T1, p);
    
    // Return results as a list for R
    return Rcpp::List::create(
        Rcpp::Named("scaler") = result.scaler,
        Rcpp::Named("ivirf_scaled") = result.ivirf_scaled,
        Rcpp::Named("oil_news_unit_var") = result.oil_news_unit_var,
        Rcpp::Named("check_uv") = result.check_uv,
        Rcpp::Named("denom") = result.denom,
        Rcpp::Named("fFEVDIV") = result.fFEVDIV
    );
}
