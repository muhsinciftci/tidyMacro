// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fBootstrapVAR.h"
#include "fVAR.h"
#include "omp_threads.h"
#include "fGetBands.h"
#include "fRemoveBias.h"
#include "fLagMakerMatrix.h"
#include "fOLS.h"
#include <cstdio>
#include <string>

// fCleanInstrument_cpp, fBootstrapPlan_cpp, fSimulateVAR_cpp, fBootstrapVAR_cpp, fBootstrapMeanBeta_cpp,
// fBiasCorrectedVAR_cpp, fCheck*Args_cpp, fKeepValid*_cpp and fSVARBootBands_cpp
// live in fBootstrapVAR_core.cpp (shared core).


Rcpp::List fSVARBootList_cpp(const SVARBootResult& r, const char* draws_name,
                             const std::vector<int>& dims) {
    Rcpp::IntegerVector band_dim(dims.begin(), dims.end());
    Rcpp::IntegerVector draw_dim(dims.begin(), dims.end());
    draw_dim.push_back(static_cast<int>(r.flat.n_cols));

    Rcpp::NumericVector draws(r.flat.begin(), r.flat.end());
    draws.attr("dim") = draw_dim;

    auto band = [&](int j) {
        Rcpp::NumericVector v(r.bands.colptr(j), r.bands.colptr(j) + r.bands.n_rows);
        v.attr("dim") = band_dim;
        return v;
    };

    return Rcpp::List::create(
        Rcpp::Named(draws_name)  = draws,
        Rcpp::Named("upper")     = band(0),
        Rcpp::Named("lower")     = band(1),
        Rcpp::Named("upper2")    = band(2),
        Rcpp::Named("lower2")    = band(3),
        Rcpp::Named("boot_beta") = r.boot_beta,
        Rcpp::Named("conf")      = Rcpp::NumericVector(r.conf.begin(), r.conf.end()));
}

//' Bootstrap VAR Model
//'
//' Generates a bootstrap pseudo-sample from a fitted VAR model using either
//' residual (iid) resampling or a wild (Rademacher) bootstrap scheme.
//'
//' @param y T x N matrix of original endogenous variables.
//' @param fVAR_result List from \code{fVAR} containing beta, residuals, p,
//'   and c.
//' @param bootscheme String indicating the bootstrap method: "residual" for
//'   iid resampling of residuals, or "wild" for a Rademacher wild bootstrap.
//'
//' @return A list with two elements: ynext — T x N bootstrapped data matrix
//'   (first p rows copied from \code{y}); rademacher — T_eff-length vector of
//'   Rademacher signs used in the wild scheme (all zeros for residual scheme).
//'
//' @details
//' The recursion is \deqn{y_t = c + A_1 y_{t-1} + \cdots + A_p y_{t-p} + e_t^*}
//' where \eqn{e_t^*} is either a randomly resampled residual (residual scheme)
//' or the t-th residual multiplied by a Rademacher sign (wild scheme).
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # One artificial sample drawn from the estimated VAR
//' y_star <- fBootstrapVAR(y, var_result, bootscheme = "wild")
//' dim(y_star$ynext)
//'
//' @seealso \code{\link{fBootstrapChol}}, \code{\link{fVAR}}
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapVAR(const arma::mat&    y,
                         const Rcpp::List&   fVAR_result,
                         const std::string&  bootscheme = "residual") {

    VARResult var_result = fVARResultFromList_cpp(fVAR_result);
    const int T_iter = static_cast<int>(y.n_rows) - var_result.p;
    BootstrapPlan plan = fBootstrapPlan_cpp(bootscheme, T_iter,
                                            var_result.residuals.n_rows, 1);

    arma::mat ynext = fBootstrapVAR_cpp(y, var_result, plan, 0, nullptr);
    arma::vec rademacher = plan.wild ? arma::vec(plan.signs.col(0))
                                     : arma::vec(T_iter, arma::fill::zeros);

    return Rcpp::List::create(
        Rcpp::Named("ynext")      = ynext,
        Rcpp::Named("rademacher") = rademacher
    );
}
