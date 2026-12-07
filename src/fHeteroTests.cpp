// [[Rcpp::depends(RcppArmadillo)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fTestHeteroCV_core.h"
#include "fTestHeteroRank_core.h"
#include "fVAR.h"  // fVARResultFromList_cpp

// Statistics live in fTestHeteroCV_core.cpp and fTestHeteroRank_core.cpp;
// p-values and the tibbles are built in R/fHeteroTests.R.

//' Identification test for two volatility regimes — internal C++ engine
//'
//' Users should call \code{fTestHeteroCV()} instead.
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List fTestHeteroCV_cpp(const Rcpp::List& var_result,
                             const Rcpp::IntegerVector& regime,
                             bool estimate_kurtosis = true) {
  const VARResult vr = fVARResultFromList_cpp(var_result);
  arma::ivec reg(regime.size());
  for (R_xlen_t i = 0; i < regime.size(); ++i)
    reg(i) = Rcpp::IntegerVector::is_na(regime[i]) ? -1 : regime[i];
  const HeteroCVTestResult res = fTestHeteroCVStats_cpp(vr, reg, estimate_kurtosis);
  return Rcpp::List::create(
      Rcpp::Named("lambda") = Rcpp::NumericVector(res.lambda.begin(), res.lambda.end()),
      Rcpp::Named("first")  = Rcpp::IntegerVector(res.first.begin(), res.first.end()),
      Rcpp::Named("size")   = Rcpp::IntegerVector(res.size.begin(), res.size.end()),
      Rcpp::Named("stat")   = Rcpp::NumericVector(res.stat.begin(), res.stat.end()),
      Rcpp::Named("df")     = Rcpp::NumericVector(res.df.begin(), res.df.end()),
      Rcpp::Named("kappa")  = Rcpp::NumericVector::create(res.kappa0, res.kappa1),
      Rcpp::Named("tau")    = res.tau,
      Rcpp::Named("n")      = Rcpp::IntegerVector::create(res.n0, res.n1));
}

//' Tests for the number of heteroskedastic shocks — internal C++ engine
//'
//' Users should call \code{fTestHeteroRank()} instead.
//'
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector fTestHeteroRank_cpp(const arma::mat& u, const arma::mat& B,
                                        int r, int lags) {
  const HeteroRankTestResult res = fTestHeteroRankStats_cpp(u, B, r, lags);
  return Rcpp::NumericVector::create(
      Rcpp::_["Q1"] = res.Q1, Rcpp::_["Q2"] = res.Q2, Rcpp::_["LM"] = res.LM,
      Rcpp::_["df_Q1"] = res.df_Q1, Rcpp::_["df_Q2"] = res.df_Q2,
      Rcpp::_["df_LM"] = res.df_LM);
}
