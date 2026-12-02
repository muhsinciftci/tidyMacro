// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include "fHDShock.h"
#include "fVARPosterior.h"
#include <RcppArmadillo.h>

// Non-exported routines live in fHDShock_core.cpp (shared core).

//' Historical Decomposition for a Sign-Restricted SVAR
//'
//' Decomposes each observed series into the cumulated contribution of every
//' structural shock plus the initial condition, the intercept and any exogenous
//' regressors, given a structural impact matrix.
//'
//' @param y A T x N numeric matrix of endogenous variables.
//' @param beta A (Np + c + M) x N coefficient matrix, as returned by
//'   \code{fVAR} or drawn by \code{fVARPosterior_cpp}.
//' @param B An N x N structural impact matrix, for instance \code{Bfp} from
//'   \code{fSR_cpp}. It must be invertible.
//' @param p Integer lag order.
//' @param c Integer intercept indicator (1 = include, 0 = exclude).
//' @param exog Optional T x M matrix of exogenous regressors (default NULL).
//'
//' @return A list with \code{shock}, a T x N x N array indexed
//'   \code{[time, variable, shock]}; \code{init}, \code{const} and \code{endo},
//'   each T x N; and \code{exo}, a T x N x M array. The first \code{p} rows are
//'   \code{NA} because they are absorbed as initial conditions. The components
//'   sum to \code{y} over the estimation sample.
//'
//' @details
//' Contributions are accumulated through the companion-form recursion
//' \eqn{s_t = F s_{t-1} + \tilde{B} e_t} with \eqn{e_t = B^{-1} u_t}, run once
//' per structural shock. This is the decomposition of \code{compute_HD.m} in
//' the VAR Toolbox; the trend block is omitted because \code{fVAR} supports an
//' intercept only.
//'
//' @seealso \code{\link{fSR_cpp}}, \code{\link{fHistDec}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fHDShock_cpp(const arma::mat& y,
                        const arma::mat& beta,
                        const arma::mat& B,
                        int p, int c,
                        Rcpp::Nullable<arma::mat> exog = R_NilValue) {

    arma::mat exog_mat;
    if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);

    HDShockResult r = fHDCompute_cpp(y, beta, B, p, c, exog_mat);

    return Rcpp::List::create(Rcpp::Named("shock") = r.shock,
                              Rcpp::Named("init")  = r.init,
                              Rcpp::Named("const") = r.cons,
                              Rcpp::Named("exo")   = r.exo,
                              Rcpp::Named("endo")  = r.endo);
}
