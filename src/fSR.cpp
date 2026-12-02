// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

// CRITICAL: Define this BEFORE including RcppArmadillo to prevent conflicts
#define ARMA_DONT_USE_OPENMP

// R glue of fSR_cpp(). The draw loop, bands and Fry-Pagan selection live in
// fSR_core.cpp (shared core); this file converts R arguments and builds the
// list, handing the core R-owned storage for the two largest arrays.

#include "fSR_core.h"
#include "fVAR.h"
#include <RcppArmadillo.h>

//' Bayesian Sign and Narrative Restrictions for SVARs
//'
//' Identifies a structural VAR by sign restrictions, optionally combined with
//' Antolin-Diaz and Rubio-Ramirez narrative restrictions and with an external
//' instrument that pins down the first impact column. Inference is Bayesian:
//' reduced-form parameters are drawn from their flat-prior Normal-inverse-Wishart
//' posterior and each draw is paired with a Haar-uniform rotation.
//'
//' @param y A T x N numeric matrix of endogenous variables.
//' @param p Integer lag order.
//' @param c Integer intercept indicator (1 = include, 0 = exclude).
//' @param SIGN An N x ds sign-restriction matrix: \code{+1} the response must be
//'   non-negative, \code{-1} non-positive, \code{0} unrestricted. \code{ds} must
//'   equal N minus the number of columns of \code{Bfix}.
//' @param nsteps Integer number of horizons to report, counting impact as the
//'   first (default 40).
//' @param ndraws Integer number of accepted draws to collect (default 500).
//' @param sr_hor Integer. Sign restrictions are imposed at horizons
//'   \code{0, ..., sr_hor - 1} (default 1, impact only).
//' @param sr_rot Integer maximum rotations attempted per parameter draw
//'   (default 500).
//' @param max_post_draws Integer maximum parameter draws attempted per accepted
//'   draw before that slot is abandoned (default 1000).
//' @param conf Numeric coverage of the reported credible bands, in percent
//'   (default 90).
//' @param inference Integer. \code{1} (default) draws reduced-form parameters
//'   from the posterior, so bands reflect both parameter and identification
//'   uncertainty; \code{0} holds them at OLS, leaving only the set of admissible
//'   rotations.
//' @param Bfix Optional N x q matrix of impact columns identified elsewhere and
//'   held fixed, which selects the \code{sign+iv} scheme (default NULL).
//' @param narr_sign_shock,narr_sign_period,narr_sign_sign Type-1 narrative
//'   restrictions: the structural shock \code{shock} at residual-sample row
//'   \code{period} must have the given \code{sign}. All 1-indexed; default NULL.
//' @param narr_dom_shock,narr_dom_period,narr_dom_var Type-2 narrative
//'   restrictions: at row \code{period}, shock \code{shock} must contribute more
//'   to the unexpected movement in variable \code{var} than all other shocks
//'   combined. All 1-indexed; default NULL.
//' @param narr_weight_mc Integer. When positive, each accepted draw is weighted
//'   by the ADRR importance weight, estimated with this many Monte Carlo
//'   replications, and bands become weighted percentiles. \code{0} (default)
//'   reproduces the plain rejection sampling of the VAR Toolbox. The weights
//'   correct for the narrative restrictions only; they target Algorithm 1 of
//'   Antolin-Diaz and Rubio-Ramirez (2018) only with \code{sr_rot = 1}, with
//'   \code{resid_from_draw = TRUE} when \code{inference = 1}, and up to Monte
//'   Carlo error in the weights.
//' @param resid_from_draw Logical. \code{FALSE} (default) evaluates narrative
//'   restrictions on the OLS residuals, as the VAR Toolbox does; \code{TRUE}
//'   recomputes residuals from each parameter draw.
//' @param store_draws Logical. \code{TRUE} (default) returns the full IRF and
//'   FEVD distributions across accepted draws; \code{FALSE} returns only medians
//'   and bands, which avoids copying two
//'   \code{(N * N * nsteps) x ndraws} matrices back into R.
//' @param exog Optional T x M matrix of exogenous regressors (default NULL).
//' @param n_threads Integer. \code{0} (default) uses all cores minus one.
//' @param seed Integer base seed. Accepted draw \code{d} uses a stream derived
//'   from \code{seed} and \code{d}, so results are independent of the thread
//'   count.
//' @param verbose Logical; print thread count and acceptance diagnostics
//'   (default FALSE).
//'
//' @param bands_conf Optional vector of confidence levels, with the first equal
//'   to conf. All bands are computed in the same C++ summary pass.
//' @param fitted_var Optional precomputed fVAR result on exactly y, p, c and
//'   exog, supplied by the R wrapper to reuse its IV first-stage VAR fit.
//'
//' @return A list with medians and credible bands for the IRFs (\code{IRmed},
//'   \code{IRinf}, \code{IRsup}) and the FEVD (\code{VDmed}, \code{VDinf},
//'   \code{VDsup}), each an N x N x nsteps cube indexed
//'   \code{[variable, shock, horizon]}; the accepted impact matrices
//'   \code{Ball} and coefficient draws \code{beta_all}; the median impact matrix
//'   \code{Bmed} and the Fry-Pagan draw \code{Bfp} with its \code{IRfp},
//'   \code{VDfp} and index \code{fp_index}; the importance \code{weights};
//'   \code{accept_rate}, \code{ndraws_tried}, \code{n_tried},
//'   \code{n_param_draws}, \code{n_ruled_out} and \code{n_failed}; and, when
//'   \code{store_draws = TRUE}, the draw distributions \code{IRall} and
//'   \code{VDall}, each an \code{N x N x nsteps x ndraws} array.
//'
//' @details
//' Each accepted draw is produced independently: parameters are drawn from the
//' posterior, a Haar rotation is sought that satisfies \code{SIGN}, and the
//' candidate is then screened against the narrative restrictions. A slot that
//' exhausts \code{max_post_draws} parameter draws is reported in
//' \code{n_failed} rather than silently dropped.
//'
//' When at most three columns are free, a linear-infeasibility certificate can
//' prove that no rotation satisfies the impact signs of a shock. A parameter
//' draw so certified is skipped without spending \code{sr_rot} rotations and
//' is counted in \code{n_ruled_out}. The certificate depends on the covariance,
//' so with \code{inference = 1} each draw is checked separately; with
//' \code{inference = 0} every draw shares the OLS covariance and a certified
//' specification stops with an error before any draw is made.
//'
//' FEVD shares are returned on the \code{[0, 1]} scale, not in percent.
//'
//' The instrument-identified columns come from a first stage estimated once at
//' the OLS point estimate while the rest of the system is redrawn, so the
//' reported bands omit the instrument's own sampling uncertainty, as in the
//' VAR Toolbox. The fixed columns are then completed against each draw's
//' Cholesky factor \eqn{L}: the first is rescaled by \eqn{1/\|L^{-1}b_1\|},
//' keeping its direction but not its length, as in the toolbox; with several
//' instruments the later columns are Gram-Schmidt orthogonalised in the
//' \eqn{L^{-1}} metric, which can change their direction as well as their
//' length whenever the draw covariance differs from the instrument-sample
//' covariance.
//'
//' @references
//' Uhlig, H. (2005). What are the effects of monetary policy on output?
//' \emph{Journal of Monetary Economics}, 52(2), 381--419.
//'
//' Rubio-Ramirez, J. F., Waggoner, D. F., & Zha, T. (2010). Structural vector
//' autoregressions. \emph{Review of Economic Studies}, 77(2), 665--696.
//'
//' Antolin-Diaz, J., & Rubio-Ramirez, J. F. (2018). Narrative sign restrictions
//' for SVARs. \emph{American Economic Review}, 108(10), 2802--2829.
//'
//' @seealso \code{\link{fSignRestrictions_cpp}}, \code{\link{fCheckNarrative_cpp}},
//'   \code{\link{fRecoverBIV_cpp}}, \code{\link{fVARPosterior_cpp}}
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fSR_cpp(const arma::mat& y, int p, int c, const arma::mat& SIGN,
                   int nsteps = 40,
                   int ndraws = 500,
                   int sr_hor = 1,
                   int sr_rot = 500,
                   int max_post_draws = 1000,
                   double conf = 90.0,
                   int inference = 1,
                   Rcpp::Nullable<arma::mat> Bfix = R_NilValue,
                   Rcpp::Nullable<arma::uvec> narr_sign_shock = R_NilValue,
                   Rcpp::Nullable<arma::uvec> narr_sign_period = R_NilValue,
                   Rcpp::Nullable<arma::vec>  narr_sign_sign = R_NilValue,
                   Rcpp::Nullable<arma::uvec> narr_dom_shock = R_NilValue,
                   Rcpp::Nullable<arma::uvec> narr_dom_period = R_NilValue,
                   Rcpp::Nullable<arma::uvec> narr_dom_var = R_NilValue,
                   int narr_weight_mc = 0,
                   bool resid_from_draw = false,
                   bool store_draws = true,
                   Rcpp::Nullable<arma::mat> exog = R_NilValue,
                   int n_threads = 0,
                   int seed = 42,
                   bool verbose = false,
                   Rcpp::Nullable<arma::vec> bands_conf = R_NilValue,
                   Rcpp::Nullable<Rcpp::List> fitted_var = R_NilValue) {

    auto uvec_or_empty = [](Rcpp::Nullable<arma::uvec> v) {
        return v.isNotNull() ? Rcpp::as<arma::uvec>(v) : arma::uvec();
    };
    auto vec_or_empty = [](Rcpp::Nullable<arma::vec> v) {
        return v.isNotNull() ? Rcpp::as<arma::vec>(v) : arma::vec();
    };
    arma::mat Bfix_mat, exog_mat;
    arma::vec levels;
    if (Bfix.isNotNull()) Bfix_mat = Rcpp::as<arma::mat>(Bfix);
    if (exog.isNotNull()) exog_mat = Rcpp::as<arma::mat>(exog);
    if (bands_conf.isNotNull()) levels = Rcpp::as<arma::vec>(bands_conf);
    VARResult fit;
    if (fitted_var.isNotNull()) {
        const Rcpp::List fl(fitted_var.get());
        fit.beta = Rcpp::as<arma::mat>(fl["beta"]);
        fit.residuals = Rcpp::as<arma::mat>(fl["residuals"]);
        fit.sigma = Rcpp::as<arma::mat>(fl["sigma"]);
    }

    Rcpp::NumericMatrix IR_storage, VD_storage;
    SRAllocator alloc = [&](int slice_sz, int nd, double*& ir, double*& vd) {
        IR_storage = Rcpp::NumericMatrix(Rcpp::no_init(slice_sz, nd));
        VD_storage = Rcpp::NumericMatrix(Rcpp::no_init(slice_sz, nd));
        ir = IR_storage.begin();
        vd = VD_storage.begin();
    };

    SRResult r = fSR_core_cpp(
        y, p, c, SIGN, nsteps, ndraws, sr_hor, sr_rot, max_post_draws, conf,
        inference, Bfix.isNotNull() ? &Bfix_mat : nullptr,
        uvec_or_empty(narr_sign_shock), uvec_or_empty(narr_sign_period),
        vec_or_empty(narr_sign_sign), uvec_or_empty(narr_dom_shock),
        uvec_or_empty(narr_dom_period), uvec_or_empty(narr_dom_var),
        narr_weight_mc, resid_from_draw, exog.isNotNull() ? &exog_mat : nullptr,
        n_threads, seed, verbose, bands_conf.isNotNull() ? &levels : nullptr,
        fitted_var.isNotNull() ? &fit : nullptr, alloc);

    const arma::uword N = static_cast<arma::uword>(r.N);
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("IRmed") = r.IRmed, Rcpp::Named("IRinf") = r.IRlo[0],
        Rcpp::Named("IRsup") = r.IRhi[0], Rcpp::Named("VDmed") = r.VDmed,
        Rcpp::Named("VDinf") = r.VDlo[0], Rcpp::Named("VDsup") = r.VDhi[0],
        Rcpp::Named("Ball") = r.Ball, Rcpp::Named("beta_all") = r.beta_all,
        Rcpp::Named("Bmed") = r.Bmed, Rcpp::Named("Bfp") = r.Bfp,
        Rcpp::Named("IRfp") = r.IRfp, Rcpp::Named("VDfp") = r.VDfp,
        Rcpp::Named("fp_index") = r.fp_index,
        Rcpp::Named("weights") = r.weights);
    // Added one by one: older Rcpp versions cap List::create at 20 elements.
    out["n_tried"]       = r.n_tried;
    out["accept_rate"]   = r.accept_rate;
    out["ndraws_tried"]  = r.ndraws_tried;
    out["n_param_draws"] = r.n_param_draws;
    out["n_ruled_out"]   = r.n_ruled_out;
    out["n_failed"]      = r.n_failed;
    out["n_errors"]      = r.n_errors;
    out["first_error"]   = r.first_error;

    Rcpp::List bands(r.levels.n_elem);
    for (arma::uword l = 0; l < r.levels.n_elem; ++l) {
        bands[l] = Rcpp::List::create(Rcpp::Named("IRinf") = r.IRlo[l],
            Rcpp::Named("IRsup") = r.IRhi[l], Rcpp::Named("VDinf") = r.VDlo[l],
            Rcpp::Named("VDsup") = r.VDhi[l]);
    }
    out["bands"] = bands;
    out["var"] = Rcpp::List::create(Rcpp::Named("beta") = r.var.beta,
        Rcpp::Named("residuals") = r.var.residuals, Rcpp::Named("sigma") = r.var.sigma,
        Rcpp::Named("p") = p, Rcpp::Named("c") = c, Rcpp::Named("n_exog") = r.var.n_exog);
    if (store_draws) {
        // Shape the R-owned buffers as N x N x nsteps x ndraws in place, so
        // neither C++ nor the R wrapper copies the two largest arrays.
        const int n_ok = r.n_ok;
        const Rcpp::IntegerVector dims = Rcpp::IntegerVector::create(
            static_cast<int>(N), static_cast<int>(N), nsteps, n_ok);
        if (r.n_failed == 0) {
            IR_storage.attr("dim") = dims;
            VD_storage.attr("dim") = dims;
            out["IRall"] = IR_storage;
            out["VDall"] = VD_storage;
        } else {
            const std::size_t kept = static_cast<std::size_t>(r.slice_sz) * n_ok;
            Rcpp::NumericVector ir(r.IRall.memptr(), r.IRall.memptr() + kept);
            Rcpp::NumericVector vdv(r.VDall.memptr(), r.VDall.memptr() + kept);
            ir.attr("dim")  = dims;
            vdv.attr("dim") = dims;
            out["IRall"] = ir;
            out["VDall"] = vdv;
        }
    }
    return out;
}
