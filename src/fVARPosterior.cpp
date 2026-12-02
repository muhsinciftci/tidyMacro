// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fVARPosterior.h"
#include "fVAR.h"
#include "fLagMakerMatrix.h"
#include <RcppArmadillo.h>

// Non-exported routines live in fVARPosterior_core.cpp (shared core).

//' Draw from the Normal-Inverse-Wishart Posterior of a VAR
//'
//' Samples reduced-form VAR parameters from their exact posterior under a
//' flat (diffuse) prior, the sampler underlying Bayesian sign-restriction
//' inference.
//'
//' @param y A T x N numeric matrix of endogenous variables.
//' @param p Integer lag order.
//' @param c Integer intercept indicator (1 = include, 0 = exclude).
//' @param ndraws Integer number of posterior draws.
//' @param seed Integer base seed. Draw \code{d} uses \code{seed + d}, so the
//'   output does not depend on how the work is scheduled.
//' @param exog Optional T x M matrix of exogenous regressors (default NULL).
//'
//' @return A list with elements \code{beta_draws}, a (Np + c + M) x N x ndraws
//'   cube of coefficient draws, and \code{sigma_draws}, an N x N x ndraws cube
//'   of covariance draws.
//'
//' @details
//' The posterior is
//' \deqn{\Sigma \mid y \sim IW(T_{eff}\hat{\Sigma},\ T_{eff}), \qquad
//'       vec(B) \mid \Sigma, y \sim N(vec(\hat{B}),\ \Sigma \otimes (X'X)^{-1})}
//' with \eqn{T_{eff} = T - p}. The Kronecker covariance is never formed: the
//' coefficient draw is built from the Cholesky factors of \eqn{(X'X)^{-1}} and
//' of the drawn \eqn{\Sigma}.
//'
//' @references
//' Uhlig, H. (2005). What are the effects of monetary policy on output?
//' \emph{Journal of Monetary Economics}, 52(2), 381--419.
//'
//' @seealso \code{\link{fSR_cpp}}, \code{\link{fVAR}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fVARPosterior_cpp(const arma::mat& y, int p, int c, int ndraws,
                             int seed = 42,
                             Rcpp::Nullable<arma::mat> exog = R_NilValue) {
    arma::mat exog_mat;
    if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
    VARPosteriorDraws res = fVARPosteriorDraws_cpp(
        y, p, c, ndraws, seed, exog.isNotNull() ? &exog_mat : nullptr);

    return Rcpp::List::create(Rcpp::Named("beta_draws")  = res.beta_draws,
                              Rcpp::Named("sigma_draws") = res.sigma_draws);
}
