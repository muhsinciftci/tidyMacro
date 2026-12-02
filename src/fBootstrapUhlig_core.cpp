#define ARMA_DONT_USE_OPENMP

#include "fBootstrapUhlig_core.h"
#include "fUhligMaxShare_core.h"

SVARBootResult fBootstrapUhlig_cpp(const arma::mat& y, const VARResult& var_result,
                                   int nboot, int horizon, int idx,
                                   double conf, double conf2,
                                   const arma::uvec& cumulate,
                                   const arma::mat* exog_ptr, int n_threads, bool verbose) {
    fCheckBootArgs_cpp(y, var_result, nboot, horizon, conf, conf2);
    const int N = static_cast<int>(y.n_cols);
    const int H = horizon + 1;

    SVARBootResult r = fBootstrapSVAR_cpp(
        y, var_result, nboot, horizon, "residual", exog_ptr, n_threads,
        N * H, "Uhlig max-share",
        [&](const VARResult& var_b, const arma::cube& wold_b, arma::vec& out) {
            bool chol_ok = true;
            const arma::mat S = fLowerChol_cpp(var_b.sigma, &chol_ok);
            if (!chol_ok) return false;
            arma::vec impact = S * fUhligMaxShare_cpp(wold_b, S, idx);

            // Sign: last-horizon response of variable 1 is non-negative
            if (arma::dot(wold_b.slice(H - 1).row(0), impact) < 0.0)
                impact = -impact;

            arma::mat irf(N, H, arma::fill::none);
            for (int h = 0; h < H; ++h) irf.col(h) = wold_b.slice(h) * impact;
            for (arma::uword ci = 0; ci < cumulate.n_elem; ++ci)
                irf.row(cumulate(ci)) = arma::cumsum(irf.row(cumulate(ci)));
            out = arma::vectorise(irf);
            return true;
        }, verbose);
    fSVARBootBands_cpp(r, conf, conf2, n_threads, "fBootstrapUhlig");
    return r;
}

// Argument checks shared by fBootstrapUhlig and its corrected variant
// (idx and cumulate 1-based; returns cumulate 0-based). Main thread.
arma::uvec fUhligArgs_cpp(int N, int idx, const arma::ivec& cumulate) {
    if (N < 2)
        tm_stop("Uhlig max-share identification requires at least two variables.");
    if (idx < 1 || idx > N)
        tm_stop("'idx' is out of range.");
    return fCumulateIdx_cpp(cumulate, N);
}

SVARBootResult fBootstrapUhligCorrected_cpp(const arma::mat& y, const VARResult& var_result,
                                            int nboot1, int nboot2, int horizon, int idx,
                                            double conf, double conf2,
                                            const arma::uvec& cumulate,
                                            const arma::mat* exog_ptr, int n_threads,
                                            bool verbose) {
    fCheckBootArgs_cpp(y, var_result, nboot2, horizon, conf, conf2);
    VARResult corrected = fBiasCorrectedVAR_cpp(y, var_result, nboot1, "residual",
                                                exog_ptr, n_threads, verbose);
    return fBootstrapUhlig_cpp(y, corrected, nboot2, horizon, idx, conf, conf2,
                               cumulate, exog_ptr, n_threads, verbose);
}
