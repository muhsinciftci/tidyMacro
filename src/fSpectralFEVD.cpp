#include "fSpectralFEVD.h"
#include <RcppArmadillo.h>
#include <cmath>
// [[Rcpp::depends(RcppArmadillo)]]

// fSpectralFEVD_cpp lives in fSpectralFEVD_core.cpp (shared core).

//' Spectral Forecast Error Variance Decomposition
//'
//' Computes the fraction of spectral variance attributable to a single
//' structural shock within a given frequency band.
//'
//' @param D Cholesky IRF cube of dimension \eqn{N \times N \times H}
//'   (output of \code{fCholeskyIRF}).
//' @param irf_s Matrix of dimension \eqn{N \times H}: IRF of each variable to
//'   the structural shock of interest (unit-variance normalisation).
//' @param band Numeric vector of length 2: \code{c(low_period, high_period)}
//'   in the same time units as the data (e.g. months).
//'   Example: \code{c(18, 96)} for the business-cycle band.
//' @param J Integer. Number of points on the frequency grid.
//' @param fourier Logical. If \code{TRUE} (default), uses Fourier frequencies
//'   \eqn{(\pi/J,\, 2\pi/J,\, \ldots,\, \pi)} and sums over those falling
//'   inside \code{band}. If \code{FALSE}, places \code{J} points uniformly
//'   across the band via linspace and averages over all of them.
//'
//' @return Numeric vector of length \eqn{N}: share of spectral variance
//'   explained by the shock in the specified band.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//' wold       <- fWoldIRF(var_result, horizon = 40)
//' D          <- fCholeskyIRF(wold, t(chol(var_result$sigma)))
//'
//' # Share of business-cycle variance (6 to 32 periods) due to shock 1
//' fSpectralFEVD(D, D[, 1, ], band = c(6, 32), J = 256)
//'
//' @seealso \code{\link{fCholeskyIRF}}, \code{\link{fPolyConvolve}}
//'
//' @export
// [[Rcpp::export]]
arma::vec fSpectralFEVD(const arma::cube& D, const arma::mat& irf_s,
                         const arma::vec& band, int J, bool fourier = true) {
    return fSpectralFEVD_cpp(D, irf_s, band, J, fourier);
}
