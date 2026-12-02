// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fLPPanel.h"
#include "panel_shift.h"
#include <RcppArmadillo.h>
#include "omp_threads.h"
#include "se_cluster.h"

// Non-exported routines live in fLPPanel_core.cpp (shared core).

//' Panel Local Projections — Internal C++ engine
//'
//' Internal panel local-projection engine. Users should call
//' \code{fLPPanel()} instead.
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fLPPanel_cpp(
    const arma::mat& y,
    const arma::mat& s,
    const arma::mat& X,
    const arma::mat& W,
    const arma::imat& FE,
    const arma::ivec& i_index,
    const arma::ivec& t_index,
    int  H,
    int  p_max,
    int  ssc_mode     = 0,
    bool cumulative   = false,
    int  cluster_mode = 0,
    int  n_threads    = 0,
    bool verbose      = false
) {
  LPPanelResult r = fLPPanelChecked_cpp(y, s, X, W, FE, i_index, t_index, H, p_max,
                                        ssc_mode, cumulative, cluster_mode,
                                        n_threads, verbose);

  return Rcpp::List::create(
    Rcpp::Named("estimate")  = r.estimate,
    Rcpp::Named("SE")        = r.SE,
    Rcpp::Named("df")        = r.df,
    Rcpp::Named("status")    = r.status,
    Rcpp::Named("converged") = r.converged,
    Rcpp::Named("nobs")      = r.nobs
  );
}
