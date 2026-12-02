// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fSignRestrictions.h"
#include "fGenerateQ.h"
#include "fWoldIRF.h"
#include "fVAR.h"
#include <RcppArmadillo.h>
#include <algorithm>
#include <stdexcept>

// Non-exported routines live in fSignRestrictions_core.cpp (shared core).

//' Find a Rotation Satisfying Sign Restrictions
//'
//' Draws random orthonormal rotations of the reduced-form covariance matrix
//' until the implied structural impact matrix satisfies a sign-restriction
//' pattern, optionally holding pre-identified columns fixed.
//'
//' @param sigma N x N reduced-form residual covariance matrix.
//' @param SIGN N x ds sign-restriction matrix: \code{+1} the response must be
//'   non-negative, \code{-1} non-positive, \code{0} unrestricted. \code{ds} is
//'   the number of shocks to be matched and must equal \code{N} minus the
//'   number of columns supplied in \code{Bfix}.
//' @param sr_hor Integer. Restrictions are imposed at horizons
//'   \code{0, ..., sr_hor - 1}. \code{sr_hor = 1} (default) restricts the
//'   impact matrix only, in which case \code{beta} is not used.
//' @param sr_rot Integer maximum number of rotations to attempt (default 500).
//' @param Bfix Optional N x q matrix of impact columns identified by another
//'   scheme and held fixed (default NULL). Used for \code{sign+iv}.
//' @param beta Optional VAR coefficient matrix, required when
//'   \code{sr_hor > 1} to build the Wold multipliers (default NULL).
//' @param p Integer lag order, required when \code{sr_hor > 1} (default 1).
//' @param c Integer intercept indicator, required when \code{sr_hor > 1}
//'   (default 1).
//' @param seed Integer seed for the rotation draws (default 42).
//'
//' @return A list with \code{B} (N x N impact matrix, or a 0 x 0 matrix when no
//'   admissible rotation was found), \code{n_tried} (rotations attempted) and
//'   \code{found} (logical).
//'
//' @details
//' Shocks are matched to columns greedily: shock \code{ii} takes the first
//' unmatched column whose responses satisfy \code{SIGN[, ii]}, with the sign of
//' that column flipped if the restrictions hold in reverse. This reproduces the
//' matching rule of \code{SignRestrictions.m} in the VAR Toolbox.
//'
//' @references
//' Rubio-Ramirez, J. F., Waggoner, D. F., & Zha, T. (2010). Structural vector
//' autoregressions. \emph{Review of Economic Studies}, 77(2), 665--696.
//'
//' @seealso \code{\link{fSR_cpp}}, \code{\link{fGenerateQ}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fSignRestrictions_cpp(const arma::mat& sigma,
                                 const arma::mat& SIGN,
                                 int sr_hor = 1,
                                 int sr_rot = 500,
                                 Rcpp::Nullable<arma::mat> Bfix = R_NilValue,
                                 Rcpp::Nullable<arma::mat> beta = R_NilValue,
                                 int p = 1,
                                 int c = 1,
                                 int seed = 42) {
    arma::mat Bfix_mat, beta_mat;
    if (Bfix.isNotNull()) Bfix_mat = Rcpp::as<arma::mat>(Bfix);
    if (beta.isNotNull()) beta_mat = Rcpp::as<arma::mat>(beta);
    const auto res = fSignRestrictionsOne_cpp(
        sigma, SIGN, sr_hor, sr_rot, Bfix.isNotNull() ? &Bfix_mat : nullptr,
        beta.isNotNull() ? &beta_mat : nullptr, p, c, seed);

    return Rcpp::List::create(Rcpp::Named("B")       = res.B,
                              Rcpp::Named("n_tried") = res.n_tried,
                              Rcpp::Named("found")   = res.found);
}

//' Collect All Rotations Satisfying Sign Restrictions
//'
//' Runs a fixed number of Haar rotations and retains every impact matrix that
//' satisfies the requested sign restrictions. This is the storage convention
//' used by Cesa-Bianchi and Sokol's \code{signRestrictions.m}; most callers
//' should use \code{\link{fSignRestrictions_cpp}}, which stops at the first
//' admissible rotation.
//'
//' @inheritParams fSignRestrictions_cpp
//'
//' @return A list with \code{Ball}, an N x N x \code{n_found} array of
//'   admissible impact matrices, \code{n_found}, \code{n_tried}, and
//'   \code{found}.
//'
//' @seealso \code{\link{fSignRestrictions_cpp}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fSignRestrictionsAll_cpp(const arma::mat& sigma,
                                    const arma::mat& SIGN,
                                    int sr_hor = 1,
                                    int sr_rot = 500,
                                    Rcpp::Nullable<arma::mat> Bfix = R_NilValue,
                                    Rcpp::Nullable<arma::mat> beta = R_NilValue,
                                    int p = 1,
                                    int c = 1,
                                    int seed = 42) {
    arma::mat Bfix_mat, beta_mat;
    if (Bfix.isNotNull()) Bfix_mat = Rcpp::as<arma::mat>(Bfix);
    if (beta.isNotNull()) beta_mat = Rcpp::as<arma::mat>(beta);
    const auto res = fSignRestrictionsCollect_cpp(
        sigma, SIGN, sr_hor, sr_rot, Bfix.isNotNull() ? &Bfix_mat : nullptr,
        beta.isNotNull() ? &beta_mat : nullptr, p, c, seed);

    return Rcpp::List::create(
        Rcpp::Named("Ball")    = res.Ball,
        Rcpp::Named("n_found") = res.n_found,
        Rcpp::Named("n_tried") = res.n_tried,
        Rcpp::Named("n_ruled_out") = res.n_ruled_out,
        Rcpp::Named("infeasible") = res.infeasible,
        Rcpp::Named("found")   = res.found);
}
