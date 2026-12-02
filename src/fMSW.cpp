// [[Rcpp::depends(RcppArmadillo)]]

#include "fMSW.h"
#include "fVAR.h"
#include <RcppArmadillo.h>

// The MSW computation (helpers, fMSW_cpp, fMSWCheckArgs_cpp, fMSWFromVAR_cpp)
// lives in fMSW_core.cpp (shared core).

// =========================================================================
// R wrapper
// =========================================================================

//' Weak-IV Robust Impulse Response Inference (Montiel-Olea, Stock, Watson 2021)
//'
//' Computes both plug-in (delta method) and Anderson-Rubin weak-IV robust
//' confidence sets for IV-identified structural IRFs following
//' Montiel-Olea, Stock and Watson (2021).
//'
//' @param var_result List from \code{fVAR}.
//' @param Z One-column instrument matrix (proxy sample, no missing values).
//' @param finaldata T x N matrix of original endogenous variables (full sample).
//' @param adjustu Integer vector \code{c(start, end)} (1-based) selecting the
//'   proxy-sample rows of the VAR residuals.
//' @param hor Forecast horizon. Default 48.
//' @param nvar 1-based index of the normalization variable. Default 1.
//' @param scale Scale of the structural shock. Default 1.
//' @param confidence Confidence level (0-1). Default 0.9.
//' @param NWlags Number of Newey-West lags for HAC correction: 0 = White
//'   heteroskedasticity-consistent only (no autocorrelation), k > 0 = Newey-West
//'   with k lags. Must be >= 0. Default 0.
//'
//' @return A list with elements:
//'   \item{IRF}{n x (hor+1) plug-in IRF point estimates.}
//'   \item{IRFstderr}{n x (hor+1) delta-method standard errors.}
//'   \item{Dmlbound}{n x (hor+1) delta-method lower confidence bounds.}
//'   \item{Dmubound}{n x (hor+1) delta-method upper confidence bounds.}
//'   \item{MSWlbound}{n x (hor+1) Anderson-Rubin lower bounds.}
//'   \item{MSWubound}{n x (hor+1) Anderson-Rubin upper bounds.}
//'   \item{Waldstat}{Wald statistic for instrument relevance (HAC-robust F-stat).}
//'   \item{Fstat}{Same as Waldstat (reported for compatibility).}
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' u    <- var_result$residuals
//' Z    <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
//' rows <- c(1, nrow(u))
//'
//' msw <- fMSW(var_result, Z, y, rows, hor = 12, nvar = 1, NWlags = 2)
//' msw$Fstat
//' dim(msw$MSWlbound)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fMSW(const Rcpp::List& var_result,
                const arma::mat& Z,
                const arma::mat& finaldata,
                const arma::ivec& adjustu,
                int hor        = 48,
                int nvar       = 1,
                double scale   = 1.0,
                double confidence = 0.9,
                int NWlags     = 0) {
    fMSWCheckArgs_cpp(Z, NWlags);

    // Extract VAR components
    VARResult vr = fVARResultFromList_cpp(var_result);
    MSWResult res = fMSWFromVAR_cpp(vr, Z, finaldata, adjustu, hor, nvar, scale,
                                    confidence, NWlags);

    return Rcpp::List::create(
        Rcpp::Named("IRF")       = res.IRF,
        Rcpp::Named("IRFstderr") = res.IRFstderr,
        Rcpp::Named("Dmlbound")  = res.Dmlbound,
        Rcpp::Named("Dmubound")  = res.Dmubound,
        Rcpp::Named("MSWlbound") = res.MSWlbound,
        Rcpp::Named("MSWubound") = res.MSWubound,
        Rcpp::Named("Waldstat")  = res.Waldstat,
        Rcpp::Named("Fstat")     = res.Fstat
    );
}
