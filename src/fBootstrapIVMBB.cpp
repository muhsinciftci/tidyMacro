// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fBootstrapIVMBB.h"
#include "fBootstrapVAR.h"
#include "fGetBands.h"
#include "fMBBVAR.h"
#include "fOLS.h"

// fProxyImpact_cpp, fMBBPadResiduals_cpp, fIVMBBDraw_cpp, fBootstrapIVMBB_cpp and
// fCheckIVMBBArgs_cpp live in fBootstrapIVMBB_core.cpp (shared core).

//' Bootstrap IV Impulse Response Functions using Moving Block Bootstrap
//'
//' Computes bootstrap confidence bands for instrumental variable identified
//' impulse response functions using the moving block bootstrap to preserve
//' temporal dependence in residuals and instruments.
//'
//' @param y T x N matrix of endogenous variables
//' @param var_result List output from fVAR containing beta, residuals, p, c
//' @param Z Matrix of instrumental variables with K columns; rows
//'   \code{adjustZ} are used. Zeros are treated as months without an
//'   instrument observation.
//' @param nboot Integer number of bootstrap replications
//' @param blocksize Integer block size for moving block bootstrap
//' @param adjustZ Integer vector of length 2: start and end row indices
//'   (1-based, inclusive) for instrument alignment.
//' @param adjustu Integer vector of length 2: start and end row indices
//'   (1-based, inclusive) for residual alignment.
//' @param policyvar Integer index (1-based) of the policy variable.
//' @param horizon Integer maximum impulse response horizon.
//' @param conf Confidence level in percent (default 90).
//' @param conf2 Secondary confidence level in percent (default 68).
//' @param exog Optional matrix of exogenous variables (T x M). Default NULL.
//' @param n_threads Integer number of threads for parallel computation.
//'   Default is 0 (uses all available cores minus one, with a minimum of one).
//'   Set to 1 for single-threaded execution. If OpenMP is not available,
//'   automatically falls back to single-threaded execution.
//' @param verbose Logical. If \code{TRUE}, report the number of threads used.
//'   Default \code{FALSE}, so the function is silent.
//'
//' @return A list containing:
//'   \itemize{
//'     \item upper: N x (horizon+1) matrix of upper confidence bands
//'     \item lower: N x (horizon+1) matrix of lower confidence bands
//'     \item upper2: N x (horizon+1) matrix of secondary upper bands
//'     \item lower2: N x (horizon+1) matrix of secondary lower bands
//'
//'     All four bands are bootstrap percentiles recentred on the point
//'     estimate, percentile minus bootstrap median plus \code{point}, so
//'     \code{point} always lies inside them.
//'     \item point: N x (horizon+1) matrix of impulse responses on the
//'       original sample, computed as the Wold coefficients times the
//'       proxy-SVAR impact vector, exactly as in \code{fHeteroIRF()} and
//'       \code{fMSW()}. The bootstrap supplies the bands only, never the
//'       point estimate.
//'     \item conf: band levels in percent, \code{c(conf, conf2)}
//'   }
//'
//' @details
//' This function implements the moving block bootstrap for IV-identified
//' SVARs, following the replication code of Kaenzig (2021). The first stage
//' regresses the policy variable residual on the instrument(s) and a
//' constant, and the second stage regresses the other residuals on the
//' fitted values and a constant. The normalization sets the policy variable
//' shock to have unit impact on itself.
//'
//' Blocks are drawn from all VAR residuals jointly with the instrument, which
//' is set to zero outside the rows selected by \code{adjustu}; the
//' identification step uses those rows only. Non-zero instrument values are
//' centred so that they keep their sample mean. A resample with fewer than 15
//' non-zero instrument values in the identification window is drawn again.
//'
//' The function uses OpenMP for parallel computation when available,
//' speeding up bootstrap iterations. Each bootstrap replication and percentile
//' computation is independent and can be parallelized. If OpenMP is not
//' available, the function automatically falls back to single-threaded execution.
//'
//' @examples
//' set.seed(123)
//' y <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # An instrument correlated with the first reduced-form residual
//' u <- var_result$residuals
//' Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
//' rows <- c(1, nrow(u))
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' result <- fBootstrapIVMBB(y, var_result, Z, nboot = 50, blocksize = 10,
//'                           adjustZ = rows, adjustu = rows,
//'                           policyvar = 1, horizon = 12, conf = 68,
//'                           n_threads = 2)
//' fPlotIRF(result, varnames = c("y1", "y2"))
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapIVMBB(const arma::mat &y, const Rcpp::List &var_result,
                            const arma::mat &Z, int nboot, int blocksize,
                            const arma::ivec &adjustZ,
                            const arma::ivec &adjustu, int policyvar,
                            int horizon, double conf = 90.0, double conf2 = 68.0,
                            Rcpp::Nullable<arma::mat> exog = R_NilValue,
                            int n_threads = 0, bool verbose = false) {
  VARResult vr = fVARResultFromList_cpp(var_result);
  fCheckExogArg_cpp(vr.n_exog, exog.isNotNull());
  fCheckBootArgs_cpp(y, vr, nboot, horizon, conf, conf2);
  fCheckIVMBBArgs_cpp(y, blocksize, policyvar);
  arma::mat exog_mat;
  if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);

  BootstrapIVMBBResult result =
      fBootstrapIVMBB_cpp(y, vr, Z, nboot, blocksize, adjustZ, adjustu,
                          policyvar, horizon, conf, conf2,
                          exog.isNotNull() ? &exog_mat : nullptr, n_threads,
                          verbose);

  return Rcpp::List::create(Rcpp::Named("upper")  = result.upper,
                            Rcpp::Named("lower")  = result.lower,
                            Rcpp::Named("upper2") = result.upper2,
                            Rcpp::Named("lower2") = result.lower2,
                            Rcpp::Named("point")  = result.point,
                            Rcpp::Named("conf")   = Rcpp::NumericVector::create(conf, conf2));
}
