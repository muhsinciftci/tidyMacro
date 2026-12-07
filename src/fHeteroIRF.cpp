// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include <RcppArmadillo.h>
#include "fHeteroIRF.h"
#include "fVAR.h"            // fVARResultFromList_cpp
#include "fBootstrapVAR.h"   // fCheckDrawArgs_cpp

// fHeteroIRF_cpp, fBootstrapHetero_cpp and fCheckHeteroIRFArgs_cpp live in
// fHeteroIRF_core.cpp (shared core).

// =========================================================================
// R wrappers
// =========================================================================

// Optional control group from R (NULL -> empty)
static void hetero_control_from_R(const Rcpp::Nullable<arma::mat>& Zc,
                                  const Rcpp::Nullable<Rcpp::IntegerVector>& indsR2,
                                  arma::mat& Zc_mat, arma::ivec& r2) {
    if (Zc.isNotNull()) Zc_mat = Rcpp::as<arma::mat>(Zc.get());
    if (indsR2.isNotNull()) r2 = Rcpp::as<arma::ivec>(indsR2.get());
}

//' Heteroskedasticity-Based VAR Identification (Treatment and Control Months)
//'
//' Identifies a structural shock from the change in the variance of a
//' high-frequency proxy between treatment months (e.g. OPEC announcements)
//' and control months (placebo windows without announcements), following
//' Rigobon and Sack (2004), Nakamura and Steinsson (2018) and Kaenzig (2021).
//' The impact vector is
//' \eqn{[Cov_1(u, z) - Cov_0(u, z_c)] / [Var_1(z) - Var_0(z_c)]}, the 2SLS
//' estimator of Kaenzig's \code{s04_figure4a.m}. Without a control group
//' (\code{Zc = NULL}) it is the proxy-IV estimate on the treatment months only.
//'
//' @param var_result List returned by \code{fVAR()}.
//' @param Z          Proxy matrix (T1 x 1), aligned to the identification window
//'   defined by \code{adjustu}.
//' @param adjustu    Integer vector \code{c(start, end)} (1-based) giving the
//'   rows of \code{var_result$residuals} corresponding to the proxy window.
//' @param indsR1     Integer 0/1 vector of length \code{adjustu[2]-adjustu[1]+1};
//'   1 = treatment month (e.g. OPEC announcement), 0 otherwise.
//' @param hor        IRF horizon.
//' @param nvar       1-based normalization variable index.
//' @param scale      Shock size for normalization (default 10).
//' @param Zc         Optional control proxy (T1 x 1), aligned like \code{Z}:
//'   the same high-frequency series measured in control windows. Default
//'   \code{NULL} (treatment months only).
//' @param indsR2     Optional integer 0/1 vector of length T1; 1 = control
//'   month. Supplied together with \code{Zc}.
//'
//' @return A list with \code{IRF} (N x hor+1) and \code{b1} (N-vector).
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' # A proxy and a 0/1 indicator for the high-variance (treatment) periods
//' u      <- var_result$residuals
//' Z      <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
//' rows   <- c(1, nrow(u))
//' indsR1 <- as.integer(abs(Z[, 1]) > stats::median(abs(Z[, 1])))
//'
//' irf <- fHeteroIRF(var_result, Z, rows, indsR1, hor = 12, nvar = 1,
//'                   scale = 1)
//' dim(irf$IRF)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fHeteroIRF(const Rcpp::List& var_result,
                      const arma::mat& Z,
                      const arma::ivec& adjustu,
                      const arma::ivec& indsR1,
                      int hor,
                      int nvar,
                      double scale = 10.0,
                      Rcpp::Nullable<arma::mat> Zc = R_NilValue,
                      Rcpp::Nullable<Rcpp::IntegerVector> indsR2 = R_NilValue) {

    VARResult vr  = fVARResultFromList_cpp(var_result);
    fRequireNoExog_cpp(vr.n_exog, "fHeteroIRF");
    arma::mat Zc_mat;
    arma::ivec r2;
    hetero_control_from_R(Zc, indsR2, Zc_mat, r2);
    fCheckHeteroIRFArgs_cpp(vr, static_cast<int>(vr.residuals.n_cols), Z, adjustu,
                            indsR1, Zc_mat, r2, nvar, "fHeteroIRF");
    arma::mat eta = vr.residuals.rows(adjustu(0) - 1, adjustu(1) - 1);

    HeteroIRFResult res = fHeteroIRF_cpp(vr.beta, vr.c, eta, Z, indsR1, Zc_mat,
                                         r2, vr.p, hor, nvar, scale);

    return Rcpp::List::create(
        Rcpp::Named("IRF") = res.IRF,
        Rcpp::Named("b1")  = res.b1
    );
}

//' MBB Bootstrap for Heteroskedasticity-Based VAR Identification
//'
//' Moving-block bootstrap confidence bands for structural IRFs identified as
//' in \code{\link{fHeteroIRF}}, following Kaenzig (2021,
//' \code{s04_figure4a.m}). Blocks run over all residuals; the proxies (zero
//' outside the window) and the treatment and control indicators are resampled
//' with the same blocks. A resample with fewer than 15 non-zero treatment
//' proxy values in the window is redrawn.
//'
//' @param y          T x N data matrix.
//' @param var_result List returned by \code{fVAR()}.
//' @param Z          Proxy matrix (T1 x 1), aligned to \code{adjustu}.
//' @param indsR1     Integer 0/1 vector of length T1 (1 = treatment month).
//' @param adjustu    Integer vector \code{c(start, end)} (1-based).
//' @param nboot      Bootstrap replications.
//' @param blocksize  MBB block size (0 = automatic \code{5.03*T^0.25}).
//' @param hor        IRF horizon.
//' @param nvar       1-based normalization variable.
//' @param scale      Shock size.
//' @param conf        Primary confidence level (e.g. 90).
//' @param conf2       Secondary confidence level (e.g. 68).
//' @param n_threads  OpenMP threads (0 = all cores minus one).
//' @param verbose    Logical. If \code{TRUE}, report the number of threads
//'   used. Default \code{FALSE}, so the function is silent.
//' @param Zc         Optional control proxy (T1 x 1), aligned to
//'   \code{adjustu}. Default \code{NULL} (treatment months only).
//' @param indsR2     Optional integer 0/1 vector of length T1 (1 = control
//'   month), supplied together with \code{Zc}.
//'
//' @return A list with \code{upper}, \code{lower}, \code{upper2},
//'   \code{lower2}, \code{point} (each N x hor+1) and \code{conf}, the band
//'   levels \code{c(conf, conf2)}. \code{point} is the plug-in estimate on
//'   the original sample; the bootstrap supplies the bands only.
//'
//' @examples
//' set.seed(123)
//' y          <- matrix(rnorm(400), ncol = 2)
//' var_result <- fVAR(y, p = 2, c = 1)
//'
//' u      <- var_result$residuals
//' Z      <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
//' rows   <- c(1, nrow(u))
//' indsR1 <- as.integer(abs(Z[, 1]) > stats::median(abs(Z[, 1])))
//'
//' # Few draws here to keep the example quick; use 1000 or more in practice.
//' boot <- fBootstrapHetero(y, var_result, Z, indsR1, rows, nboot = 50,
//'                          blocksize = 10, hor = 12, nvar = 1, scale = 1,
//'                          n_threads = 2)
//' dim(boot$upper)
//'
//' @export
// [[Rcpp::export]]
Rcpp::List fBootstrapHetero(const arma::mat& y,
                             const Rcpp::List& var_result,
                             const arma::mat& Z,
                             const arma::ivec& indsR1,
                             const arma::ivec& adjustu,
                             int nboot      = 1000,
                             int blocksize  = 0,
                             int hor        = 48,
                             int nvar       = 1,
                             double scale   = 10.0,
                             double conf     = 90.0,
                             double conf2    = 68.0,
                             int n_threads  = 0,
                             bool verbose   = false,
                             Rcpp::Nullable<arma::mat> Zc = R_NilValue,
                             Rcpp::Nullable<Rcpp::IntegerVector> indsR2 = R_NilValue) {

    VARResult vr = fVARResultFromList_cpp(var_result);
    fRequireNoExog_cpp(vr.n_exog, "fBootstrapHetero");
    fCheckDrawArgs_cpp(nboot, hor, conf, conf2);
    arma::mat Zc_mat;
    arma::ivec r2;
    hetero_control_from_R(Zc, indsR2, Zc_mat, r2);
    fCheckHeteroIRFArgs_cpp(vr, static_cast<int>(y.n_cols), Z, adjustu, indsR1,
                            Zc_mat, r2, nvar, "fBootstrapHetero");

    BootHeteroResult res = fBootstrapHetero_cpp(y, vr, Z, indsR1, Zc_mat, r2,
                                                 adjustu, nboot, blocksize, hor,
                                                 nvar, scale, conf, conf2,
                                                 n_threads, verbose);

    return Rcpp::List::create(
        Rcpp::Named("upper")  = res.upper,
        Rcpp::Named("lower")  = res.lower,
        Rcpp::Named("upper2") = res.upper2,
        Rcpp::Named("lower2") = res.lower2,
        Rcpp::Named("point")  = res.point,
        Rcpp::Named("conf")   = Rcpp::NumericVector::create(conf, conf2)
    );
}
