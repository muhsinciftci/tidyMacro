// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#define ARMA_DONT_USE_OPENMP

#include "fHeteroIRF.h"
#include "fVAR.h"
#include "fBootstrapVAR.h"
#include "fBootstrapIVMBB.h"
#include "fGetBands.h"
#include "fMBBVAR.h"
#include "fWoldIRF.h"
#include <RcppArmadillo.h>

// =========================================================================
// Internal helper: heteroskedasticity-based impact vector
// Kaenzig (2021), s04_figure4a.m: Rigobon-Sack IV on treatment (OPEC
// announcement) and control (placebo) months, following Nakamura and
// Steinsson (2018). With n1 treatment and n0 control months,
//   XrIV = [ z1 / sqrt(n1);  zc0 / sqrt(n0)]     (centred within each group)
//   ZrIV = [ z1 / sqrt(n1); -zc0 / sqrt(n0)]
//   yiIV = [ U1 / sqrt(n1);  U0 / sqrt(n0)]
//   b1   = 2SLS of yiIV on XrIV with instrument ZrIV
// Both stacked regressors have mean zero, so the first-stage constant is
// zero and 2SLS reduces to b1 = ZrIV' yiIV / ZrIV' XrIV, i.e.
//   b1 = [Cov_1(U, z) - Cov_0(U, zc)] / [Var_1(z) - Var_0(zc)].
// Without a control group b1 = Cov_1(U, z) / Var_1(z).
// Then b1 is normalised so b1[nvar-1] = scale. Returns an error message
// (nullptr on success) instead of throwing, so the bootstrap can call it on
// OpenMP workers.
// =========================================================================
static void hetero_group(const arma::mat& eta, const arma::vec& z,
                         const arma::uvec& idx,
                         arma::vec& cov_uz, double& var_z) {
    arma::vec zg = z.elem(idx);
    arma::mat Ug = eta.rows(idx);
    zg -= arma::mean(zg);
    Ug.each_row() -= arma::mean(Ug, 0);
    const double n = static_cast<double>(idx.n_elem);
    cov_uz = (Ug.t() * zg) / n;
    var_z  = arma::dot(zg, zg) / n;
}

static const char* hetero_iv_b1(const arma::mat& eta,     // T1 x N
                                const arma::vec& z,       // T1 treatment proxy
                                const arma::uvec& idx1,   // treatment rows
                                const arma::vec& zc,      // T1 control proxy
                                const arma::uvec& idx0,   // control rows
                                bool control,
                                int nvar, double scale, arma::vec& b1) {
    if (idx1.n_elem < 2)
        return "fHeteroIRF: fewer than two treatment observations (indsR1).";
    arma::vec num;
    double den;
    hetero_group(eta, z, idx1, num, den);
    const double var1 = den;

    if (control) {
        if (idx0.n_elem < 2)
            return "fHeteroIRF: fewer than two control observations (indsR2).";
        arma::vec num0;
        double den0;
        hetero_group(eta, zc, idx0, num0, den0);
        num -= num0;
        den -= den0;
        if (std::abs(den) <= 1e-12 * (var1 + den0))
            return "fHeteroIRF: the proxy has the same variance in treatment "
                   "and control months; the shock is not identified.";
    } else if (den < 1e-14) {
        return "fHeteroIRF: proxy has zero variance in treatment months.";
    }

    b1 = num / den;
    const double nf = b1(nvar - 1);
    if (!b1.is_finite() || std::abs(nf) < 1e-14)
        return "fHeteroIRF: normalization element is numerically zero.";
    b1 *= (scale / nf);
    return nullptr;
}

// IRF.col(h) = Wold_h * b1
static arma::mat hetero_irf(const arma::mat& beta, int c, int p, int hor,
                            const arma::vec& b1) {
    arma::cube wold;
    fWoldIRF_into_cpp(beta, c, p, hor, wold);
    arma::mat IRF(b1.n_elem, hor + 1, arma::fill::none);
    for (int h = 0; h <= hor; ++h) IRF.col(h) = wold.slice(h) * b1;
    return IRF;
}

static arma::uvec hetero_rows(const arma::ivec& ind) {
    return arma::find(ind != 0);
}

// Shape checks shared by the R wrappers. Zc and indsR2 are both given
// (control group) or both empty (treatment only).
static void hetero_check_inputs(const arma::mat& Z, const arma::ivec& indsR1,
                                const arma::mat& Zc, const arma::ivec& indsR2,
                                int T1, const char* fun) {
    if (static_cast<int>(Z.n_rows) != T1 || Z.n_cols != 1)
        Rcpp::stop("%s: 'Z' must be a %d x 1 matrix aligned to 'adjustu'.", fun, T1);
    if (static_cast<int>(indsR1.n_elem) != T1)
        Rcpp::stop("%s: 'indsR1' must have length %d.", fun, T1);
    const bool has_zc = Zc.n_elem > 0, has_r2 = indsR2.n_elem > 0;
    if (has_zc != has_r2)
        Rcpp::stop("%s: supply both 'Zc' and 'indsR2' (control group) or neither.", fun);
    if (has_zc) {
        if (static_cast<int>(Zc.n_rows) != T1 || Zc.n_cols != 1)
            Rcpp::stop("%s: 'Zc' must be a %d x 1 matrix aligned to 'adjustu'.", fun, T1);
        if (static_cast<int>(indsR2.n_elem) != T1)
            Rcpp::stop("%s: 'indsR2' must have length %d.", fun, T1);
    }
    if (!Z.is_finite() || (has_zc && !Zc.is_finite()))
        Rcpp::stop("%s: proxies must be finite; set months without a "
                   "surprise to 0.", fun);
}

// =========================================================================
// fHeteroIRF_cpp: point estimate
// =========================================================================
HeteroIRFResult fHeteroIRF_cpp(const arma::mat& beta, int c,
                                const arma::mat& eta,
                                const arma::mat& Z,
                                const arma::ivec& indsR1,
                                const arma::mat& Zc,
                                const arma::ivec& indsR2,
                                int p, int hor, int nvar, double scale) {
    const bool control = Zc.n_elem > 0;
    const arma::vec zc = control ? arma::vec(Zc.col(0)) : arma::vec();
    const arma::uvec idx0 = control ? hetero_rows(indsR2) : arma::uvec();

    HeteroIRFResult res;
    const char* err = hetero_iv_b1(eta, Z.col(0), hetero_rows(indsR1), zc, idx0,
                                   control, nvar, scale, res.b1);
    if (err != nullptr) Rcpp::stop(err);
    res.IRF = hetero_irf(beta, c, p, hor, res.b1);
    return res;
}

// =========================================================================
// fBootstrapHetero_cpp: MBB bootstrap, as in Kaenzig (2021) s04_figure4a.m
// Blocks run over all residuals. The proxies (zero outside the window) and
// the treatment / control indicators are resampled with the same blocks;
// proxies are centred on their non-zero values, indicators are not changed.
// A resample with fewer than 15 non-zero treatment-proxy values in the
// window is redrawn. Bands are recentred on the point estimate.
// =========================================================================
BootHeteroResult fBootstrapHetero_cpp(const arma::mat& y,
                                      const VARResult& var_result,
                                      const arma::mat& Z,
                                      const arma::ivec& indsR1,
                                      const arma::mat& Zc,
                                      const arma::ivec& indsR2,
                                      const arma::ivec& adjustu,
                                      int nboot, int blocksize,
                                      int hor, int nvar, double scale,
                                      double conf, double conf2,
                                      int n_threads, bool verbose) {
    const arma::mat& residuals = var_result.residuals;
    const int p = var_result.p;
    const int c = var_result.c;
    const int N = (int)y.n_cols;
    const int H = hor + 1;
    const bool control = Zc.n_elem > 0;

    const int u_start = adjustu(0) - 1;
    const int u_end   = adjustu(1) - 1;

    // Point estimate (centre of the bands)
    const arma::mat Epsstar = residuals.rows(u_start, u_end);
    const arma::mat irf_pt = fHeteroIRF_cpp(var_result.beta, c, Epsstar, Z,
                                            indsR1, Zc, indsR2, p, hor, nvar,
                                            scale).IRF;

    // Window series padded with zeros to the full residual sample:
    // [Z, indsR1] or [Z, indsR1, Zc, indsR2]
    const int K = control ? 4 : 2;
    arma::mat Mlong(residuals.n_rows, K, arma::fill::zeros);
    Mlong.col(0).rows(u_start, u_end) = Z.col(0);
    Mlong.col(1).rows(u_start, u_end) = arma::conv_to<arma::vec>::from(indsR1 != 0);
    if (control) {
        Mlong.col(2).rows(u_start, u_end) = Zc.col(0);
        Mlong.col(3).rows(u_start, u_end) = arma::conv_to<arma::vec>::from(indsR2 != 0);
    }
    // Indicator columns are 0/1: their non-zero mean is 1 in every block
    // window, so the MBB centering leaves them unchanged.
    const MBBSamplerState mbb = fmbb_precompute_cpp(residuals, p, blocksize, &Mlong);
    const arma::imat index    = fIVMBBDraw_cpp(mbb, nboot, u_start, u_end, 1,
                                               "fBootstrapHetero");

    const int n_thr = fResolveThreads_cpp(n_threads);
    if (verbose)
        Rprintf("Using %d thread(s) for heteroskedasticity bootstrap...\n", n_thr);

    // Draw b's N x H responses are column b of the flat (N*H) x nboot matrix
    arma::mat flat(N * H, nboot, arma::fill::none);
    std::vector<unsigned char> ok(nboot, 0);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
    for (int b = 0; b < nboot; ++b) {
        MBBVARResult draw = fmbb_sample_cpp(mbb, index.col(b));
        const arma::mat Mb = draw.M_boot.rows(u_start, u_end);

        arma::mat yb = fSimulateVAR_cpp(y, var_result, draw.eps_boot, nullptr);
        VARResult var_b = fVAR_cpp(yb, p, c);
        if (!var_b.ok) continue;

        const arma::uvec idx1 = arma::find(Mb.col(1) != 0.0);
        const arma::uvec idx0 = control ? arma::uvec(arma::find(Mb.col(3) != 0.0))
                                        : arma::uvec();
        const arma::vec zc = control ? arma::vec(Mb.col(2)) : arma::vec();

        arma::vec b1;
        if (hetero_iv_b1(var_b.residuals.rows(u_start, u_end), Mb.col(0), idx1,
                         zc, idx0, control, nvar, scale, b1) != nullptr) continue;
        flat.col(b) = arma::vectorise(hetero_irf(var_b.beta, c, p, hor, b1));
        ok[b] = 1;
    }

    const arma::mat kept = fKeepValidDraws_cpp(flat, ok, "fBootstrapHetero");
    arma::mat q = fRowPercentiles_cpp(kept, fBandLevels_cpp(conf, conf2), n_threads);
    const arma::mat shift = irf_pt - arma::reshape(q.col(4), N, H);

    // Percentiles recentred on the point estimate: q(pct) - median + point
    BootHeteroResult res;
    res.upper     = arma::reshape(q.col(0), N, H) + shift;
    res.lower     = arma::reshape(q.col(1), N, H) + shift;
    res.upper2    = arma::reshape(q.col(2), N, H) + shift;
    res.lower2    = arma::reshape(q.col(3), N, H) + shift;
    res.point     = irf_pt;
    return res;
}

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

// Identification window (1-based adjustu) -> number of rows
static int hetero_window(const arma::ivec& adjustu, int n_resid, const char* fun) {
    if (adjustu.n_elem != 2 || adjustu(0) < 1 || adjustu(1) > n_resid ||
        adjustu(0) > adjustu(1))
        Rcpp::stop("%s: 'adjustu' must be c(start, end) within 1..%d.", fun, n_resid);
    return adjustu(1) - adjustu(0) + 1;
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
    if (nvar < 1 || nvar > static_cast<int>(vr.residuals.n_cols))
        Rcpp::stop("'nvar' must be between 1 and %d.",
                   static_cast<int>(vr.residuals.n_cols));
    const int T1 = hetero_window(adjustu, vr.residuals.n_rows, "fHeteroIRF");
    arma::mat Zc_mat;
    arma::ivec r2;
    hetero_control_from_R(Zc, indsR2, Zc_mat, r2);
    hetero_check_inputs(Z, indsR1, Zc_mat, r2, T1, "fHeteroIRF");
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
    if (nvar < 1 || nvar > static_cast<int>(y.n_cols))
        Rcpp::stop("'nvar' must be between 1 and %d.",
                   static_cast<int>(y.n_cols));
    const int T1 = hetero_window(adjustu, vr.residuals.n_rows, "fBootstrapHetero");
    arma::mat Zc_mat;
    arma::ivec r2;
    hetero_control_from_R(Zc, indsR2, Zc_mat, r2);
    hetero_check_inputs(Z, indsR1, Zc_mat, r2, T1, "fBootstrapHetero");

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
