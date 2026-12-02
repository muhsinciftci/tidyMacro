
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fNLLP.h"
#include <RcppArmadillo.h>
#include "omp_threads.h"
#include "se_newey_west.h"
#include "lp_sample.h"

// Non-exported routines live in fNLLP_core.cpp (shared core).

// [[Rcpp::export]]
Rcpp::List fNLLP_cpp(
    const arma::mat&    Y,
    const arma::mat&    X,
    int                 H,
    int                 shock_col,
    int                 specification,
    const arma::vec&    state,
    Rcpp::IntegerVector common_cols  = Rcpp::IntegerVector::create(),
    int                 nw_lags_base = 0,
    bool                store_full   = false,
    bool                cumulative   = false,
    bool                balanced     = false,
    int                 n_threads    = 0,
    int                 nw_offset    = 1,
    bool                verbose      = false,
    Rcpp::Nullable<arma::mat> Y_pre  = R_NilValue,
    bool                nw_prewhite  = false
) {
  std::vector<int> common(common_cols.begin(), common_cols.end());
  arma::mat Y_pre_mat;
  if (Y_pre.isNotNull()) Y_pre_mat = Rcpp::as<arma::mat>(Y_pre.get());
  NLLPResult res = fNLLPChecked_cpp(Y, X, H, shock_col, specification, state,
                                    common, nw_lags_base, store_full, cumulative,
                                    balanced, n_threads, nw_offset, verbose,
                                    Y_pre.isNotNull() ? &Y_pre_mat : nullptr,
                                    nw_prewhite);

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("irfs")     = res.irfs,
    Rcpp::Named("irfs_se")  = res.irfs_se,
    Rcpp::Named("irfs_cov") = res.irfs_cov,
    Rcpp::Named("diff")     = res.diff,
    Rcpp::Named("diff_se")  = res.diff_se,
    Rcpp::Named("nobs")     = res.nobs
  );

  if (store_full) {
    Rcpp::List betas_list(res.betas.size());
    Rcpp::List ses_list(res.ses.size());
    for (size_t h = 0; h < res.betas.size(); ++h) {
      betas_list[h] = res.betas[h];
      ses_list[h]   = res.ses[h];
    }
    out["betas"] = betas_list;
    out["ses"]   = ses_list;
  }

  return out;
}
