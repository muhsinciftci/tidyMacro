#include "fGetBands.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::plugins(openmp)]]

// Percentile helpers and fGetBands_cpp / fGetBands2_cpp live in
// fGetBands_core.cpp (shared core).

//' Compute Confidence Bands from Bootstrap IRF Cube
//'
//' Computes upper, lower, and median bands from a 3-D bootstrap IRF array
//' along the third (bootstrap) dimension. Percentiles follow R's
//' \code{quantile(type = 7)}.
//'
//' @param bootirf N x (hor+1) x nboot cube of bootstrapped IRFs.
//' @param conf Confidence level (e.g. 68 for 68\% band). Upper and lower
//'   quantiles are \eqn{(50 + conf/2)}\% and \eqn{(50 - conf/2)}\%.
//'   Default 90.
//'
//' @return List with three N x (hor+1) matrices: upper, lower, median.
//'
//' @examples
//' set.seed(123)
//' # 200 bootstrap draws of a 2-variable IRF over horizons 0 to 12
//' bootirf <- array(rnorm(2 * 13 * 200), c(2, 13, 200))
//' bands   <- fGetBands(bootirf, conf = 68)
//' bands$median[, 1:3]
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fGetBands(const arma::cube& bootirf, double conf = 90.0) {
    FGetBandsResult r = fGetBands_cpp(bootirf, conf);
    return Rcpp::List::create(
        Rcpp::Named("upper")  = r.upper,
        Rcpp::Named("lower")  = r.lower,
        Rcpp::Named("median") = r.median
    );
}
