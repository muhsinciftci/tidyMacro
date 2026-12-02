#define ARMA_DONT_USE_OPENMP

#include "fBootstrapMax_core.h"
#include "fBQIRF_core.h"
#include <cmath>

// Closed-form LR_max solution (replaces MATLAB fminsearch on LR_max.m).
// Maximises wold.slice(H-1).row(var_idx) * S * h2  (last-horizon response only,
// matching MATLAB irfs(var,:,end)) subject to h2(0) = 0, ||h2|| = 1.
// Optimal: h2 = [0; M_sub / ||M_sub||] where
// M_sub = (wold.slice(H-1).row(var_idx) * S).cols(1, N-1).
static arma::vec lr_max_solve(const arma::cube& wold, const arma::mat& S,
                               int var_idx) {
    const int H = static_cast<int>(wold.n_slices);
    const int N = static_cast<int>(wold.n_rows);

    arma::rowvec M_full = wold.slice(H - 1).row(var_idx) * S;
    arma::rowvec M_sub = M_full.cols(1, N - 1);
    double M_norm = arma::norm(M_sub);

    arma::vec h2(N, arma::fill::zeros);
    if (M_norm > 1e-14) {
        h2.rows(1, N - 1) = M_sub.t() / M_norm;
    }
    return h2;
}

SVARBootResult fBootstrapMax_cpp(const arma::mat& y, const VARResult& var_result,
                                 int nboot, int horizon, int var_idx,
                                 double conf, double conf2,
                                 const arma::uvec& cumulate,
                                 bool has_scaling, int scale_idx, double scale_size,
                                 const arma::mat* exog_ptr, int n_threads, bool verbose) {
    fCheckBootArgs_cpp(y, var_result, nboot, horizon, conf, conf2);
    const int N = static_cast<int>(y.n_cols);
    const int H = horizon + 1;

    SVARBootResult r = fBootstrapSVAR_cpp(
        y, var_result, nboot, horizon, "residual", exog_ptr, n_threads,
        N * H, "LR-Max",
        [&](const VARResult& var_b, const arma::cube& wold_b, arma::vec& out) {
            bool chol_ok = true;
            const arma::mat S = fLowerChol_cpp(var_b.sigma, &chol_ok);
            if (!chol_ok) return false;
            arma::vec impact = S * lr_max_solve(wold_b, S, var_idx);

            // Orient the shock so the selected variable's maximised response
            // is non-negative.
            if (arma::dot(wold_b.slice(H - 1).row(var_idx), impact) < 0.0)
                impact = -impact;

            arma::mat irf(N, H, arma::fill::none);
            for (int h = 0; h < H; ++h) irf.col(h) = wold_b.slice(h) * impact;

            // Same convention as fBQIRF: the impact response of variable
            // `scale_idx` becomes `scale_size`. A draw whose impact response
            // is (numerically) zero cannot be normalised and is dropped
            // instead of entering the bands on a different scale.
            if (has_scaling) {
                const double b0 = irf(scale_idx, 0);
                if (!std::isfinite(b0) ||
                    !(std::abs(b0) > 1e-12 * arma::abs(irf.col(0)).max()))
                    return false;
                irf /= b0 / scale_size;
            }
            for (arma::uword ci = 0; ci < cumulate.n_elem; ++ci)
                irf.row(cumulate(ci)) = arma::cumsum(irf.row(cumulate(ci)));
            out = arma::vectorise(irf);
            return true;
        }, verbose);
    fSVARBootBands_cpp(r, conf, conf2, n_threads, "fBootstrapMax");
    return r;
}

// Argument handling shared by fBootstrapMax and its corrected variant
// (var_idx 1-based in, cumulate 1-based in -> 0-based out). Main thread.
void fMaxArgs_cpp(int N, int var_idx, const arma::ivec& cumulate,
                  const arma::vec* scaling, arma::uvec& cumulate_cpp,
                  bool& has_scaling, int& scale_idx, double& scale_size) {
    if (N < 2)
        tm_stop("LR-Max identification requires at least two variables.");
    if (var_idx < 1 || var_idx > N)
        tm_stop("'var_idx' is out of range.");
    cumulate_cpp = fCumulateIdx_cpp(cumulate, N);
    fCheckScaling_cpp(scaling, N, has_scaling, scale_idx, scale_size);
}

SVARBootResult fBootstrapMaxCorrected_cpp(const arma::mat& y, const VARResult& var_result,
                                          int nboot1, int nboot2, int horizon, int var_idx,
                                          double conf, double conf2,
                                          const arma::uvec& cumulate,
                                          bool has_scaling, int scale_idx, double scale_size,
                                          const arma::mat* exog_ptr, int n_threads,
                                          bool verbose) {
    fCheckBootArgs_cpp(y, var_result, nboot2, horizon, conf, conf2);
    VARResult corrected = fBiasCorrectedVAR_cpp(y, var_result, nboot1, "residual",
                                                exog_ptr, n_threads, verbose);
    return fBootstrapMax_cpp(y, corrected, nboot2, horizon, var_idx, conf, conf2,
                             cumulate, has_scaling, scale_idx, scale_size,
                             exog_ptr, n_threads, verbose);
}
