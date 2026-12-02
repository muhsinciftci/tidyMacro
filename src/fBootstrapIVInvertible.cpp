#include "fBootstrapIVInvertible.h"
#include "fVAR.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

// fBootstrapIVInvertible_cpp, its argument checks and the band step live in
// fBootstrapIVInvertible_core.cpp (shared core).

//' Bootstrap IRFs for the Invertible Case (Wild Bootstrap)
//'
//' Implements the wild bootstrap with Rademacher signs for standard SVAR-IV.
//' The same Rademacher vector is applied to both the VAR residuals and the
//' raw instrument; at each draw the structural impact vector is re-estimated
//' by IV regression.
//'
//' @param y T x N matrix of endogenous variables.
//' @param instr Length-T raw instrument vector (before cleaning).
//' @param var_result List from \code{fVAR}.
//' @param nboot Number of bootstrap replications.
//' @param p VAR lag order.
//' @param c Integer (0/1): include intercept.
//' @param hor Impulse-response horizon.
//' @param cumu 1-indexed integer vector of variable positions to cumulate.
//' @param conf Primary confidence level (e.g. 90). Default 90.
//' @param conf2 Secondary confidence level (e.g. 68). Default 68.
//' @param n_threads OpenMP threads. 0 (default) uses all cores minus one.
//' @param unit Logical. \code{FALSE} (default) reports responses to a
//'   one-standard-deviation shock. \code{TRUE} applies a unit effect
//'   normalisation in every draw: the impact response of variable
//'   \code{unit_var} equals \code{size}, using that draw's own impact
//'   response. Draws with a zero impact response are dropped.
//' @param size Impact response of \code{unit_var} when \code{unit = TRUE}
//'   (e.g. 0.25 for 25 basis points on a rate in percent). Default 1.
//' @param unit_var Index (1-based) of the normalisation variable. Default 1.
//' @param store_draws Logical. If \code{TRUE}, also return the bootstrap
//'   draws as \code{draws}, an N x (hor+1) x B array. Default \code{FALSE}.
//'
//' @return List with N x (hor+1) matrices: upper, lower (at \code{conf}),
//'   upper2, lower2 (at \code{conf2}), median; and \code{draws} when
//'   \code{store_draws = TRUE}.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 1, c = 1)
//'
//' # A length-T instrument (the first observation is lost to the lag)
//' u     <- var_result$residuals
//' instr <- c(0, u[, 1] + rnorm(nrow(u), sd = 0.5))
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapIVInvertible(y, instr, var_result, nboot = 50, p = 1,
//'                                c = 1, hor = 12, cumu = integer(),
//'                                n_threads = 2)
//' dim(boot$median)
//'
//' @seealso \code{\link{fBootstrapIVRecover}}, \code{\link{fGetBands}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapIVInvertible(
    const arma::mat& y,
    const arma::vec& instr,
    const Rcpp::List& var_result,
    int nboot, int p, int c, int hor,
    const arma::ivec& cumu,
    double conf = 90.0, double conf2 = 68.0,
    int n_threads = 0,
    bool unit = false, double size = 1.0, int unit_var = 1,
    bool store_draws = false)
{
    VARResult vr = fVARResultFromList_cpp(var_result);
    IVBootBandsResult res = fBootstrapIVInvertibleBands_cpp(
        y, instr, vr, nboot, p, c, hor, cumu, conf, conf2, n_threads,
        unit, size, unit_var);

    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("upper")   = res.bands.upper,
        Rcpp::Named("lower")   = res.bands.lower,
        Rcpp::Named("upper2")  = res.bands.upper2,
        Rcpp::Named("lower2")  = res.bands.lower2,
        Rcpp::Named("median")  = res.bands.median
    );
    if (store_draws) out["draws"] = res.draws;
    return out;
}
