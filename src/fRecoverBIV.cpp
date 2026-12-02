// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fRecoverBIV.h"
#include <RcppArmadillo.h>

// fCompleteB_cpp and fIVColumn_cpp live in fRecoverBIV_core.cpp (shared core).

//' Proxy-SVAR Impact Column from an External Instrument
//'
//' Recovers the structural impact column of the instrumented variable by the
//' Mertens-Ravn / Gertler-Karadi two-stage procedure, and completes it to a
//' full invertible impact matrix.
//'
//' @param resid_sub T x N matrix of reduced-form VAR residuals restricted to
//'   the rows overlapping the instrument. The instrumented variable must be
//'   the first column.
//' @param Z_sub T x k matrix of instruments, row-aligned with \code{resid_sub}.
//' @param sigma N x N full-sample reduced-form residual covariance matrix.
//' @param ntotcoeff Integer number of coefficients per VAR equation
//'   (\code{N * p + c + n_exog}), used in the degrees-of-freedom correction of
//'   the instrument-subsample covariance.
//'
//' @return A list with \code{b1} (identified impact column), \code{B}
//'   (completed N x N impact matrix with \code{B \%*\% t(B) = sigma} and
//'   first column proportional to \code{b1}), \code{sigma_b} (instrument-subsample covariance),
//'   \code{fs_beta}, \code{fs_F} and \code{fs_r2} (first-stage coefficients,
//'   F statistic on the excluded instruments, and R-squared), \code{shock_sd}
//'   (the implied shock standard deviation) and \code{n_iv}. As in
//'   \code{recover_B.m}, \code{fs_F} and \code{fs_r2} use all \code{n_iv}
//'   rows, including rows where the instrument is exactly zero;
//'   \code{\link{fRecoverBIVMulti_cpp}} follows \code{VARiriv_B.m} and drops
//'   such rows from its diagnostics, so the two can differ for a censored
//'   instrument. Both use every row in the estimation itself.
//'
//' @details
//' Columns 2 to N of \code{B} are a Cholesky-QR completion with no economic
//' content; they exist so that \code{B} is invertible, which the historical
//' decomposition and the narrative-restriction check require. Because the
//' instrument typically spans a shorter sample than the VAR, the completion
//' renormalises \code{b1} in the Cholesky basis so that \code{B \%*\% t(B)}
//' equals the full-sample \code{sigma} exactly and FEVD shares still sum to one.
//'
//' @references
//' Mertens, K., & Ravn, M. O. (2013). The dynamic effects of personal and
//' corporate income tax changes in the United States. \emph{American Economic
//' Review}, 103(4), 1212--1247.
//'
//' Gertler, M., & Karadi, P. (2015). Monetary policy surprises, credit costs,
//' and economic activity. \emph{AEJ: Macroeconomics}, 7(1), 44--76.
//'
//' @seealso \code{\link{fSR_cpp}}, \code{\link{fVAR}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fRecoverBIV_cpp(const arma::mat& resid_sub,
                           const arma::mat& Z_sub,
                           const arma::mat& sigma,
                           int ntotcoeff) {

    IVColumnResult r = fIVColumn_cpp(resid_sub, Z_sub, sigma, ntotcoeff);

    return Rcpp::List::create(Rcpp::Named("b1")       = r.b1,
                              Rcpp::Named("B")        = r.B,
                              Rcpp::Named("sigma_b")  = r.sigma_b,
                              Rcpp::Named("fs_beta")  = r.fs_beta,
                              Rcpp::Named("fs_F")     = r.fs_F,
                              Rcpp::Named("fs_r2")    = r.fs_r2,
                              Rcpp::Named("shock_sd") = r.shock_sd,
                              Rcpp::Named("n_iv")     = r.n_iv);
}
