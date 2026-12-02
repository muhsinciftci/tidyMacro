// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fLPDID.h"
#include "panel_shift.h"
#include <RcppArmadillo.h>
#include "omp_threads.h"
#include "se_cluster.h"

// Non-exported routines live in fLPDID_core.cpp (shared core).

// [[Rcpp::export]]
Rcpp::List fLPDID_cpp(
    const arma::vec&  y,
    const arma::vec&  treat,
    const arma::mat&  X,
    const arma::ivec& i_index,
    const arma::ivec& t_index,
    const arma::ivec& cl_index,
    int  pre_window,
    int  post_window,
    bool nonabsorbing,
    int  Lwin,
    int  ccc,
    bool pmd,
    bool reweight,
    int  n_threads,
    bool verbose = false
) {
  LPDIDResult r = fLPDID_core_cpp(y, treat, X, i_index, t_index, cl_index,
                                  pre_window, post_window, nonabsorbing, Lwin,
                                  ccc, pmd, reweight, n_threads, verbose);

  return Rcpp::List::create(
    Rcpp::Named("event_time") = r.event_time,
    Rcpp::Named("estimate")   = r.estimate,
    Rcpp::Named("se")         = r.se,
    Rcpp::Named("nobs")       = r.nobs,
    Rcpp::Named("nclust")     = r.nclust,
    Rcpp::Named("ndrop")      = r.ndrop
  );
}
