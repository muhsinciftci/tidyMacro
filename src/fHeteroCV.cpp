// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fHeteroCV_core.h"
#include "fVAR.h"  // fVARResultFromList_cpp

// fHeteroCV_cpp and fBootstrapHeteroCV_cpp live in fHeteroCV_core.cpp.

// 0/1/NA (integer, logical or numeric) -> 0/1/-1
static arma::ivec cv_regime_from_R(const Rcpp::IntegerVector& regime) {
  arma::ivec r(regime.size());
  for (R_xlen_t i = 0; i < regime.size(); ++i)
    r(i) = Rcpp::IntegerVector::is_na(regime[i]) ? -1 : regime[i];
  return r;
}

//' Heteroskedasticity-Based VAR Identification with Regime Dates
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fHeteroCV(const Rcpp::List& var_result,
                     const Rcpp::IntegerVector& regime,
                     int hor = 48,
                     int nvar = 1,
                     double scale = 1.0,
                     const std::string& method = "LL",
                     int shock = 1) {
  const VARResult vr = fVARResultFromList_cpp(var_result);
  const HeteroCVResult res = fHeteroCV_cpp(vr, cv_regime_from_R(regime), hor,
                                           nvar, scale, method, shock);
  return Rcpp::List::create(
      Rcpp::Named("IRF")    = res.IRF,
      Rcpp::Named("b1")     = res.b1,
      Rcpp::Named("B")      = res.B,
      Rcpp::Named("lambda") = res.lambda,
      Rcpp::Named("Sigma0") = res.Sigma0,
      Rcpp::Named("Sigma1") = res.Sigma1,
      Rcpp::Named("n")      = Rcpp::IntegerVector::create(
                                  Rcpp::_["regime0"] = res.n0,
                                  Rcpp::_["regime1"] = res.n1),
      Rcpp::Named("method") = method);
}

//' Bootstrap for Heteroskedasticity-Based VAR Identification with Regime Dates
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapHeteroCV(const arma::mat& y,
                              const Rcpp::List& var_result,
                              const Rcpp::IntegerVector& regime,
                              int nboot = 1000,
                              int hor = 48,
                              int nvar = 1,
                              double scale = 1.0,
                              const std::string& method = "LL",
                              int shock = 1,
                              double conf = 90.0,
                              double conf2 = 68.0,
                              int n_threads = 0,
                              bool verbose = false) {
  const VARResult vr = fVARResultFromList_cpp(var_result);
  const BootHeteroCVResult res = fBootstrapHeteroCV_cpp(
      y, vr, cv_regime_from_R(regime), nboot, hor, nvar, scale, method, shock,
      conf, conf2, n_threads, verbose);
  return Rcpp::List::create(
      Rcpp::Named("upper")  = res.upper,
      Rcpp::Named("lower")  = res.lower,
      Rcpp::Named("upper2") = res.upper2,
      Rcpp::Named("lower2") = res.lower2,
      Rcpp::Named("point")  = res.point,
      Rcpp::Named("lambda") = res.lambda,
      Rcpp::Named("conf")   = Rcpp::NumericVector::create(res.conf(0), res.conf(1)));
}
