#include <RcppArmadillo.h>
#include "fMBBVAR.h"
// [[Rcpp::depends(RcppArmadillo)]]

// The MBB sampler (fmbb_precompute_cpp, fmbb_draw_cpp, fmbb_sample_cpp) lives in
// fMBBVAR_core.cpp (shared core).

//' Moving Block Bootstrap for VAR Residuals and Instruments
//' 
//' Computes a moving-block bootstrap sample for the reduced form errors
//' of a VAR(p) model. Optionally bootstraps a matrix of instruments M.
//' 
//' @param eps (T-p) x N matrix of VAR residuals
//' @param lags Integer lag order p of the VAR model
//' @param BlockSize Integer block size for moving block bootstrap. 
//'   If 0 or negative, automatically computed as round(5.03 * T^0.25)
//' @param M Optional (T-p) x K matrix of instruments to bootstrap (default = NULL)
//' 
//' @return A list containing:
//'   \itemize{
//'     \item eps_boot: (T-p) x N matrix of bootstrapped residuals (centered)
//'     \item M_boot: (T-p) x K matrix of bootstrapped instruments (centered), 
//'                   or empty matrix if M not provided
//'   }
//' 
//' @details
//' The moving block bootstrap preserves the temporal dependence structure
//' in the residuals. The default block size follows the recommendation from
//' "Proxy SVARs: Asymptotic Theory, Bootstrap Inference, and the Effects 
//' of Income Tax Changes in the United States".
//' 
//' Both residuals and instruments are centered to preserve their sample properties.
//' For instruments, only non-zero values are centered (to handle sparse
//' instruments), and the centering keeps the sample mean of the non-zero
//' values, as in Kaenzig (2021).
//' 
//' @examples
//' set.seed(123)
//' eps    <- matrix(rnorm(200), 100, 2)
//' result <- fMBBVAR(eps, lags = 2, BlockSize = 0)
//' dim(result$eps_boot)
//'
//' # Bootstrap the residuals and an instrument jointly
//' M      <- matrix(rnorm(100), 100, 1)
//' result <- fMBBVAR(eps, lags = 2, BlockSize = 0, M)
//' dim(result$M_boot)
//' 
//' @export
// [[Rcpp::export]]
Rcpp::List fMBBVAR(const arma::mat& eps, 
                    int lags, 
                    int BlockSize, 
                    Rcpp::Nullable<arma::mat> M = R_NilValue) {
  arma::mat M_mat;
  if (M.isNotNull()) M_mat = Rcpp::as<arma::mat>(M);
  MBBSamplerState state = fmbb_precompute_cpp(eps, lags, BlockSize,
                                              M.isNotNull() ? &M_mat : nullptr);
  MBBVARResult result = fmbb_sample_cpp(state, fmbb_draw_cpp(state, 1).col(0));

  return Rcpp::List::create(
    Rcpp::Named("eps_boot") = result.eps_boot,
    Rcpp::Named("M_boot") = result.M_boot
  );
}
