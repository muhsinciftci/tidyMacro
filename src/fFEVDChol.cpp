#include <RcppArmadillo.h>
#include "fFEVDChol.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fFEVDChol_cpp / fFEVDCholShock_cpp live in fFEVDChol_core.cpp (shared core).

//' Forecast Error Variance Decomposition for Cholesky-Identified VARs
//'
//' Computes the forecast error variance decomposition (FEVD) showing the
//' proportion of forecast error variance of each variable attributable to
//' each structural shock identified via Cholesky decomposition.
//'
//' @param chol_irf N x N x (horizon+1) cube of Cholesky impulse response functions
//'   from \code{fCholeskyIRF}. Each slice chol_irf[,,h] contains the responses at
//'   horizon h. The horizon is automatically inferred from the cube dimensions.
//' @param shock Integer (1-indexed). If provided, returns only the N x horizon
//'   matrix for that specific shock (matching MATLAB \code{variance_decomp(irf, shock)}).
//'   If 0 (default), returns the full N x N x horizon cube for all shocks.
//'
//' @return A list containing:
//'   \item{fevd}{If \code{shock = 0}: N x N x horizon cube where \code{fevd[i,j,h]}
//'     is the share of forecast error variance of variable i at horizon h explained
//'     by shock j. If \code{shock > 0}: N x horizon matrix for the specified shock.}
//'
//' @details
//' The forecast error variance decomposition measures the proportion of the
//' h-step ahead forecast error variance of variable i that is attributable to
//' each structural shock j. For Cholesky-identified VARs:
//'
//' \deqn{FEVD(i,j,h) = \frac{\sum_{s=0}^{h} [\Psi_s P]_{ij}^2}{\sum_{k=1}^{N} \sum_{s=0}^{h} [\Psi_s P]_{ik}^2}}
//'
//' @examples
//' set.seed(123)
//' y        <- matrix(rnorm(400), ncol = 2)
//' VAR      <- fVAR(y, p = 2, c = 1)
//' wold     <- fWoldIRF(VAR, horizon = 20)
//' chol_irf <- fCholeskyIRF(wold, t(chol(VAR$sigma)))
//'
//' # All shocks (a 3-D array), then one shock (an N x horizon matrix)
//' vardec   <- fFEVDChol(chol_irf)$fevd
//' vardec_1 <- fFEVDChol(chol_irf, shock = 1)$fevd
//' colSums(vardec[1, , ])   # shares of variable 1 sum to one at every horizon
//'
//' @seealso \code{\link{fCholeskyIRF}}, \code{\link{fWoldIRF}},
//'   \code{\link{fPlotVarDec}}, \code{\link{fFEVDIV}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fFEVDChol(const arma::cube& chol_irf, int shock = 0) {
    
    FEVDCholResult result = fFEVDChol_cpp(chol_irf);
    
    if (shock == 0) {
        // Return full 3D cube (all shocks)
        return Rcpp::List::create(
            Rcpp::Named("fevd") = result.fevd
        );
    } else {
        return Rcpp::List::create(
            Rcpp::Named("fevd") = fFEVDCholShock_cpp(result.fevd, shock)
        );
    }
}
