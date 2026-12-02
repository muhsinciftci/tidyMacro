#include "fBootstrapIVRecover.h"
#include "fVAR.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

// fBootstrapIVRecover_cpp, its argument checks and the band step live in
// fBootstrapIVRecover_core.cpp (shared core).

//' Bootstrap IRFs for the Recoverable Non-Invertible Case
//'
//' Implements the iid joint-resampling bootstrap for generalized SVAR-IV when
//' the shock is non-invertible but recoverable (Forni, Gambetti & Ricco 2022).
//' At each draw the VAR residuals and the instrument noise are resampled jointly,
//' the instrument is regenerated from the DGP
//' \eqn{z(t) = \delta(F)e(t) + v(t)}, and \eqn{\Psi(L)} is re-estimated.
//'
//' @param y T x N matrix of endogenous variables.
//' @param instr Length-T raw instrument vector (before cleaning).
//' @param var_result List from \code{fVAR}.
//' @param noise Length-(T-p-r) noise residuals \eqn{v_t} from the
//'   invertibility regression.
//' @param delta Length-\eqn{N(r+1)+1} coefficient vector (intercept + current
//'   and r future VAR residual coefficients) from the invertibility regression.
//' @param nboot Number of bootstrap replications.
//' @param p VAR lag order.
//' @param c Integer (0/1): include intercept.
//' @param r Number of future residuals used in the invertibility test.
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
//' # Instrument built from current and one-period-ahead residuals (r = 1),
//' # with the first-stage coefficients delta and noise v_t
//' r     <- 1
//' u     <- var_result$residuals
//' n_eff <- nrow(u) - r
//' delta <- c(0, 1, 0.2, 0.45, 0.1)
//' noise <- rnorm(n_eff, sd = 0.5)
//' u_f   <- cbind(u[seq_len(n_eff), ], u[2:(n_eff + 1), ])
//' instr <- numeric(nrow(y))
//' instr[2:(nrow(y) - r)] <- cbind(1, u_f) %*% delta + noise
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapIVRecover(y, instr, var_result, noise, delta, nboot = 50,
//'                             p = 1, c = 1, r = r, hor = 12,
//'                             cumu = integer(), n_threads = 2)
//' dim(boot$median)
//'
//' @seealso \code{\link{fBootstrapIVInvertible}}, \code{\link{fGetBands}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapIVRecover(
    const arma::mat& y,
    const arma::vec& instr,
    const Rcpp::List& var_result,
    const arma::vec& noise,
    const arma::vec& delta,
    int nboot, int p, int c, int r, int hor,
    const arma::ivec& cumu,
    double conf = 90.0, double conf2 = 68.0,
    int n_threads = 0,
    bool unit = false, double size = 1.0, int unit_var = 1,
    bool store_draws = false)
{
    VARResult vr = fVARResultFromList_cpp(var_result);
    IVBootBandsResult res = fBootstrapIVRecoverBands_cpp(
        y, instr, vr, noise, delta, nboot, p, c, r, hor, cumu, conf, conf2,
        n_threads, unit, size, unit_var);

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
