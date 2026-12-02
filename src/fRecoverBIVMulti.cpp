// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fRecoverBIVMulti.h"
#include <RcppArmadillo.h>

// fIVColumns_cpp lives in fRecoverBIVMulti_core.cpp (shared core).


//' Proxy-SVAR Impact Columns from k Jointly-Identified External Instruments
//'
//' Recovers the structural impact columns of k >= 1 instrumented shocks by
//' the block generalisation of the Mertens-Ravn procedure used in
//' \code{VARiriv_B.m} (Cesa-Bianchi & Sokol 2022 replication code): first-
//' and second-stage regressions on the joint instrument set, followed by the
//' block partition of the instrument-subsample covariance into
//' \code{S11}/\code{S21}/\code{S22} blocks that pins down \code{b11} and
//' \code{b21}. With \code{k = 1} this collapses to the same regressions as
//' \code{\link{fRecoverBIV_cpp}}, but without that function's extra
//' Gertler-Karadi sign/scale normalisation, so the two need not agree
//' numerically at \code{k = 1}.
//'
//' @param resid_sub T x N matrix of reduced-form VAR residuals restricted to
//'   the rows overlapping the instruments. The instrumented variables must be
//'   the first k columns, in the same order as \code{Z_sub}.
//' @param Z_sub T x k matrix of instruments, row-aligned with \code{resid_sub}.
//' @param ntotcoeff Integer number of coefficients per VAR equation
//'   (\code{N * p + c + n_exog}), used in the degrees-of-freedom correction of
//'   the instrument-subsample covariance.
//'
//' @return A list with \code{B} (N x k identified impact columns, ready to
//'   pass as \code{Bfix} to \code{\link{fSR_cpp}}), \code{sigma_b}
//'   (instrument-subsample covariance), \code{fs_beta}, \code{fs_F} and
//'   \code{fs_r2} (first-stage coefficients, F statistics and R-squared, one
//'   per instrumented equation), \code{relEig} (eigenvalues of the
//'   reliability matrix, descending) and \code{n_iv}. As in
//'   \code{VARiriv_B.m}, the F statistics and R-squared are computed on the
//'   rows where at least one instrument is non-zero, while the estimation uses
//'   every row; \code{\link{fRecoverBIV_cpp}} keeps zero rows in its
//'   diagnostics, so the two can differ for a censored instrument.
//'
//' @references
//' Mertens, K., & Ravn, M. O. (2013). The dynamic effects of personal and
//' corporate income tax changes in the United States. \emph{American Economic
//' Review}, 103(4), 1212--1247.
//'
//' Cesa-Bianchi, A., & Sokol, A. (2022). Financial shocks, credit spreads,
//' and the international credit channel. \emph{Journal of International
//' Economics}, 135, 103543.
//'
//' @seealso \code{\link{fSR_cpp}}, \code{\link{fRecoverBIV_cpp}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fRecoverBIVMulti_cpp(const arma::mat& resid_sub,
                                const arma::mat& Z_sub,
                                int ntotcoeff) {

    IVColumnsResult r = fIVColumns_cpp(resid_sub, Z_sub, ntotcoeff);

    return Rcpp::List::create(Rcpp::Named("B")       = r.B,
                              Rcpp::Named("sigma_b") = r.sigma_b,
                              Rcpp::Named("fs_beta") = r.fs_beta,
                              Rcpp::Named("fs_F")    = r.fs_F,
                              Rcpp::Named("fs_r2")   = r.fs_r2,
                              Rcpp::Named("relEig")  = r.relEig,
                              Rcpp::Named("n_iv")    = r.n_iv);
}
