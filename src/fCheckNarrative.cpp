// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fCheckNarrative.h"
#include <RcppArmadillo.h>
#include <algorithm>
#include <vector>

// fNarrativePrep_cpp, fNarrativeCheck_cpp, fNarrativeWeight_cpp and
// fCheckNarrativeOne_cpp live in fCheckNarrative_core.cpp (shared core).

namespace {
// Nullable -> empty-vector helpers used by the R-facing wrapper.
arma::uvec as_uvec_or_empty(Rcpp::Nullable<arma::uvec> x) {
    return x.isNotNull() ? Rcpp::as<arma::uvec>(x) : arma::uvec();
}
arma::vec as_vec_or_empty(Rcpp::Nullable<arma::vec> x) {
    return x.isNotNull() ? Rcpp::as<arma::vec>(x) : arma::vec();
}

} // namespace

//' Check Narrative Sign Restrictions for One Draw
//'
//' Evaluates Antolin-Diaz and Rubio-Ramirez (2018) narrative restrictions for a
//' candidate structural impact matrix, and optionally returns their importance
//' weight for the narrative restrictions.
//'
//' @param B N x N structural impact matrix.
//' @param resid T x N matrix of reduced-form VAR residuals. Row 1 is the first
//'   post-lag observation.
//' @param narr_sign_shock Integer vector (1-indexed) of restricted shocks,
//'   type 1. Default \code{integer(0)}.
//' @param narr_sign_period Integer vector (1-indexed rows of \code{resid}) of
//'   restricted dates, type 1. Default \code{integer(0)}.
//' @param narr_sign_sign Numeric vector of \code{+1} / \code{-1} required signs,
//'   type 1. Default \code{numeric(0)}.
//' @param narr_dom_shock Integer vector (1-indexed) of dominant shocks, type 2.
//'   Default \code{integer(0)}.
//' @param narr_dom_period Integer vector (1-indexed rows of \code{resid}) of
//'   restricted dates, type 2. Default \code{integer(0)}.
//' @param narr_dom_var Integer vector (1-indexed) of variables whose unexpected
//'   movement the shock must dominate, type 2. Default \code{integer(0)}.
//' @param n_mc Integer number of Monte Carlo replications used to estimate the
//'   importance weight. \code{0} (default) skips the estimate and returns a
//'   weight of 1.
//' @param seed Integer seed for the Monte Carlo replications (default 42).
//'
//' @return A list with \code{pass} (logical: all restrictions hold) and
//'   \code{weight} (the ADRR importance weight, or 1 when \code{n_mc = 0}).
//'
//' @details
//' Type 1 requires \code{sign * e[t, j] > 0} for the structural shocks
//' \eqn{e_t = B^{-1} u_t}. Type 2 requires shock \code{j} to contribute more to
//' the unexpected movement in variable \code{i} at date \code{t} than all other
//' shocks combined. The importance weight is the reciprocal of the probability
//' that the restrictions hold when shocks are drawn from their unconditional
//' \eqn{N(0, I)} distribution; the VAR Toolbox omits it. The weight corrects
//' for the narrative restrictions only. Weighted draws target Algorithm 1 of
//' Antolin-Diaz and Rubio-Ramirez (2018) only when each parameter draw is paired
//' with a single rotation (\code{sr_rot = 1} in \code{\link{fSR_cpp}}), the
//' residuals come from the same parameter draw, and up to Monte Carlo error in
//' the estimated weight.
//'
//' @references
//' Antolin-Diaz, J., & Rubio-Ramirez, J. F. (2018). Narrative sign restrictions
//' for SVARs. \emph{American Economic Review}, 108(10), 2802--2829.
//'
//' @seealso \code{\link{fSR_cpp}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fCheckNarrative_cpp(const arma::mat& B,
                               const arma::mat& resid,
                               Rcpp::Nullable<arma::uvec> narr_sign_shock = R_NilValue,
                               Rcpp::Nullable<arma::uvec> narr_sign_period = R_NilValue,
                               Rcpp::Nullable<arma::vec>  narr_sign_sign = R_NilValue,
                               Rcpp::Nullable<arma::uvec> narr_dom_shock = R_NilValue,
                               Rcpp::Nullable<arma::uvec> narr_dom_period = R_NilValue,
                               Rcpp::Nullable<arma::uvec> narr_dom_var = R_NilValue,
                               int n_mc = 0,
                               int seed = 42) {

    NarrativeCheckResult res = fCheckNarrativeOne_cpp(
        B, resid,
        as_uvec_or_empty(narr_sign_shock), as_uvec_or_empty(narr_sign_period),
        as_vec_or_empty(narr_sign_sign),
        as_uvec_or_empty(narr_dom_shock), as_uvec_or_empty(narr_dom_period),
        as_uvec_or_empty(narr_dom_var), n_mc, seed);

    return Rcpp::List::create(Rcpp::Named("pass")   = res.pass,
                              Rcpp::Named("weight") = res.weight);
}
