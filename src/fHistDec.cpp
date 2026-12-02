#include <RcppArmadillo.h>
#include "fHistDec.h"
#include "fVAR.h"
#include "fWoldIRF.h"
// [[Rcpp::depends(RcppArmadillo)]]

// fHistDec_cpp and fHistDecChecked_cpp live in fHistDec_core.cpp (shared core).

//' Historical Decomposition of a VAR Variable
//'
//' Decomposes a chosen variable's realisation into contributions from each
//' structural shock, identified via an impact matrix K. Supports both
//' Cholesky (lower-triangular K) and Blanchard-Quah (general K)
//' identification. Mirrors the MATLAB
//' \code{hist_decmp(y, beta, residuals, c, p, K, series)}.
//'
//' @param y TxN numeric matrix of original (undemeaned) data.
//' @param fVAR List returned by \code{fVAR()}, containing at minimum
//'   \code{beta}, \code{residuals}, \code{sigma}, \code{p}, \code{c},
//'   and \code{n_exog}.
//' @param K NxN structural impact matrix. For Cholesky identification pass
//'   \code{t(chol(sigma))}; for BQ identification pass the matrix
//'   returned by \code{solve(C1, D1)}.
//' @param series Integer (1-indexed) selecting which variable to decompose.
//'
//' @return A list with two elements:
//'   \item{histdec}{(T-p) x N numeric matrix. Column \code{j} is the
//'     cumulative contribution of structural shock \code{j} to the chosen
//'     variable at each point in time.}
//'   \item{ystar}{(T-p) numeric vector of the demeaned realisation of the
//'     chosen variable (benchmark series for the plot).}
//'
//' @details
//' The structural shocks are recovered as
//' \deqn{\varepsilon_t = K^{-1} u_t}
//' where \eqn{u_t} are the reduced-form residuals. The structural MA
//' representation is built by multiplying each Wold matrix by K:
//' \deqn{\Theta_h = \Psi_h K}
//' The contribution of shock \eqn{j} to variable \eqn{i} at time \eqn{t} is
//' then the inner product of \eqn{\Theta_{0:t}[i,j]} with the time-reversed
//' structural shocks \eqn{\varepsilon_{t:-1:0,j}}:
//' \deqn{HD(t,j) = \sum_{h=0}^{t} \Theta_h[i,j]\, \varepsilon_{t-h,j}}
//'
//' @examples
//' set.seed(123)
//' y      <- matrix(rnorm(400), ncol = 2)
//' VAR    <- fVAR(y, p = 2, c = 1)
//' K_chol <- t(chol(VAR$sigma))
//' hd     <- fHistDec(y, VAR, K_chol, series = 1)
//' dim(hd)
//'
//' @seealso \code{\link{fVAR}}, \code{\link{fCholeskyIRF}},
//'   \code{\link{fWoldIRF}}, \code{\link{fPlotHistDec}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fHistDec(const arma::mat& y,
                    const Rcpp::List& fVAR,
                    const arma::mat& K,
                    int series) {

    // Reconstruct VARResult struct from R list
    VARResult var_result;
    var_result.beta       = Rcpp::as<arma::mat>(fVAR["beta"]);
    var_result.residuals  = Rcpp::as<arma::mat>(fVAR["residuals"]);
    var_result.sigma = Rcpp::as<arma::mat>(fVAR["sigma"]);
    var_result.p          = Rcpp::as<int>(fVAR["p"]);
    var_result.c          = Rcpp::as<int>(fVAR["c"]);
    var_result.n_exog     = Rcpp::as<int>(fVAR["n_exog"]);

    HistDecResult result = fHistDecChecked_cpp(y, var_result, K, series);

    return Rcpp::List::create(
        Rcpp::Named("histdec") = result.histdec,
        Rcpp::Named("ystar")   = result.ystar
    );
}
