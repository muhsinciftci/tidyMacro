// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

// Prevent Armadillo from spawning its own OpenMP threads inside our parallel region
#define ARMA_DONT_USE_OPENMP

#include "fHDIV.h"
#include "fGetShock.h"
#include "fCompanionMatrix.h"
#include "fOLS.h"
#include "fVAR.h"
#include "fBootstrapVAR.h"
#include "fBootstrapIVMBB.h"
#include "fGetBands.h"
#include "fMBBVAR.h"
#include <RcppArmadillo.h>

// hd_recursion_iv, fHDIV_cpp, fBootstrapHDIV_cpp and fCheckBootHDIVArgs_cpp live
// in fHDIV_core.cpp (shared core).

// =========================================================================
// R wrappers
// =========================================================================

//' Companion-Form Historical Decomposition for IV-Identified Shock
//'
//' Computes the companion-form historical decomposition attributing each
//' observation of all VAR variables to the IV-identified structural shock,
//' following Stock and Watson (2018).
//'
//' @param residuals (T-p) x N matrix of VAR residuals from \code{fVAR}.
//' @param sigma N x N residual covariance matrix (e.g. \code{var_result$sigma}).
//' @param s N x 1 unit-normalised structural impact vector (first element = 1).
//' @param beta (Np+c) x N VAR coefficient matrix from \code{fVAR}.
//' @param c Integer intercept indicator (1 = include, 0 = exclude).
//' @param p Integer VAR lag order.
//'
//' @return A list with element:
//'   \item{HDshock}{(T-p) x N matrix. Column \code{j} is the contribution
//'     of the IV shock to variable \code{j} at each point in time.}
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' S  <- t(chol(var_result$sigma))
//' s  <- S[, 1] / S[1, 1]
//' hd <- fHDIV(var_result$residuals, var_result$sigma, s,
//'             var_result$beta, c = 1, p = 2)
//' dim(hd$HDshock)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fHDIV(const arma::mat& residuals,
                 const arma::mat& sigma,
                 const arma::vec& s,
                 const arma::mat& beta,
                 int c, int p) {

    HDIVResult result = fHDIV_cpp(residuals, sigma, s, beta, c, p);
    return Rcpp::List::create(Rcpp::Named("HDshock") = result.HDshock);
}


//' Bootstrap Confidence Bands for the IV Historical Decomposition
//'
//' Computes MBB bootstrap uncertainty bands for the companion-form historical
//' decomposition of an IV-identified structural shock. In each replication
//' the VAR is re-estimated, the IV identification is re-run, and the
//' companion-form HD recursion is applied to the bootstrap draw. Bands are
//' recentered around the point estimate following Kaenzig (2021).
//'
//' @param y T x N matrix of original endogenous variables.
//' @param var_result List from \code{fVAR}.
//' @param Z Instrument matrix aligned to the proxy sample.
//' @param s N x 1 unit-normalised point-estimate structural impact vector.
//' @param nboot Number of bootstrap replications.
//' @param blocksize MBB block size.
//' @param adjustZ Integer vector \code{c(start, end)} selecting the proxy-sample
//'   rows of \code{Z} (1-based).
//' @param adjustu Integer vector \code{c(start, end)} selecting the proxy-sample
//'   rows of the residuals (1-based).
//' @param policyvar Integer (1-based) index of the IV policy variable. Default 1.
//' @param conf Confidence level in percent (e.g. 90 for 90\% CI). Default 90.
//' @param n_threads OpenMP threads. 0 = all cores minus one. Default 0.
//' @param verbose Logical. If \code{TRUE}, report the number of threads used.
//'   Default \code{FALSE}, so the function is silent.
//'
//' @return A list with elements:
//'   \item{HDshock}{(T-p) x N point-estimate HD matrix.}
//'   \item{upper}{(T-p) x N upper confidence bands.}
//'   \item{lower}{(T-p) x N lower confidence bands.}
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # An instrument correlated with the first reduced-form residual
//' u    <- var_result$residuals
//' Z    <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
//' rows <- c(1, nrow(u))
//' s    <- c(1, sum(Z * u[, 2]) / sum(Z * u[, 1]))
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapHDIV(y, var_result, Z, s = s, nboot = 50, blocksize = 10,
//'                        adjustZ = rows, adjustu = rows, policyvar = 1,
//'                        n_threads = 2)
//' names(boot)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapHDIV(const arma::mat& y,
                           const Rcpp::List& var_result,
                           const arma::mat& Z,
                           const arma::vec& s,
                           int nboot, int blocksize,
                           const arma::ivec& adjustZ,
                           const arma::ivec& adjustu,
                           int policyvar = 1,
                           double conf = 90.0,
                           int n_threads = 0,
                           bool verbose = false) {

    VARResult var_struct = fVARResultFromList_cpp(var_result);
    fCheckBootHDIVArgs_cpp(y, var_struct, nboot, policyvar, conf);

    BootstrapHDIVResult result = fBootstrapHDIV_cpp(
        y, var_struct, Z, s, nboot, blocksize, adjustZ, adjustu,
        policyvar, conf, n_threads, verbose);

    return Rcpp::List::create(
        Rcpp::Named("HDshock") = result.HDshock,
        Rcpp::Named("upper")   = result.upper,
        Rcpp::Named("lower")   = result.lower);
}
