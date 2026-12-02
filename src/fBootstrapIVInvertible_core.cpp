#include "fBootstrapIVInvertible_core.h"
#include "fGetBands_core.h"
#include "fOLS_core.h"
#include "fVAR_core.h"
#include "fGenerateVARData_core.h"
#include "fLagMakerMatrix_core.h"
#include "fWoldIRF_core.h"
#include "fBootstrapVAR_core.h"
#include "omp_threads.h"
#include <cmath>

arma::cube fBootstrapIVInvertible_cpp(
    const arma::mat& y,
    const arma::vec& instr,
    const VARResult& var_result,
    int nboot, int p, int c, int hor,
    const arma::ivec& cumu, int n_threads,
    std::vector<unsigned char>& ok,
    bool unit, double size, int unit_idx)
{
    const arma::mat& beta = var_result.beta;
    const arma::mat& eps  = var_result.residuals;

    const int N = static_cast<int>(y.n_cols);
    const int T = static_cast<int>(y.n_rows);
    const int m = static_cast<int>(eps.n_rows);
    const int H = hor + 1;

    arma::cube bootirf(N, H, nboot, arma::fill::zeros);
    ok.assign(nboot, 0);   // per-draw success, recorded without the R API

    // Pre-generate all Rademacher signs sequentially (main thread: tm_rand* is not thread-safe)
    arma::mat all_rad(m, nboot);
    for (int b = 0; b < nboot; ++b) {
        arma::vec u = tm_randu_vec(m);
        for (int i = 0; i < m; ++i) all_rad(i, b) = (u(i) > 0.5) ? 1.0 : -1.0;
    }

    const int n_thr = fResolveThreads_cpp(n_threads);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
    for (int b = 0; b < nboot; ++b) {

        // 1. Wild bootstrap: apply pre-generated Rademacher signs to VAR residuals
        const arma::vec rad = all_rad.col(b);

        arma::mat eps_wild(m, N, arma::fill::none);
        for (int i = 0; i < m; ++i) eps_wild.row(i) = eps.row(i) * rad(i);
        arma::mat y_new = fGenerateVARData_cpp(y, p, c, beta, eps_wild);

        // 2. Apply same Rademacher signs to instrument (indices p..T-1)
        arma::vec z_new = instr;
        for (int i = p; i < T; ++i) z_new(i) = instr(i) * rad(i - p);

        // 3. Clean instrument
        arma::vec z_b = fCleanInstrument_cpp(z_new, p, y_new);

        // 4. Estimate VAR and Wold IRF. A resample can be rank deficient or
        //    produce a singular covariance; drop the draw instead of throwing,
        //    which would abort the R session from inside the parallel region.
        VARResult vr_b = fVAR_cpp(y_new, p, c);
        if (!vr_b.ok) continue;
        arma::mat Sigma_inv;
        if (!arma::inv_sympd(Sigma_inv, vr_b.sigma)) continue;
        WoldIRFResult wr_b = fWoldIRF_cpp(vr_b, hor);
        const arma::mat& eps_b   = vr_b.residuals;
        const arma::cube& wold_b = wr_b.irfwold;

        // 5. Re-estimate structural impact vector via IV (lightweight OLS: beta only)
        arma::mat z_b_mat(z_b.n_elem, 1);
        z_b_mat.col(0) = z_b;
        arma::mat s0 = fOLS_cpp(arma::mat(eps_b), z_b_mat, 0, 0, 0, 1).beta; // 1 x N
        const double s0_1 = s0(0, 0);
        if (!std::isfinite(s0_1) || std::fabs(s0_1) < 1e-12) continue;
        arma::vec s_b = s0.t() / s0_1;
        const double scaler_b = std::sqrt(arma::dot(s_b, Sigma_inv * s_b));
        if (!std::isfinite(scaler_b) || scaler_b < 1e-12) continue;

        // 6. Compute IRF, cumulate, sign-normalise. With `unit`, the
        //    one-standard-deviation scaling is replaced by a unit effect
        //    normalisation on this draw's own impact response:
        //    irf(unit_idx, 0) = size. The sign is then fixed by `size`.
        arma::mat irf_b(N, H, arma::fill::none);
        if (unit) {
            for (int h = 0; h < H; ++h) irf_b.col(h) = wold_b.slice(h) * s_b;
            const double b0 = irf_b(unit_idx, 0);
            if (!std::isfinite(b0) ||
                !(std::fabs(b0) > 1e-12 * arma::abs(irf_b.col(0)).max()))
                continue;
            irf_b *= size / b0;
        } else {
            for (int h = 0; h < H; ++h)
                irf_b.col(h) = wold_b.slice(h) * s_b / scaler_b;
        }

        for (int i = 0; i < static_cast<int>(cumu.n_elem); ++i) {
            int v = cumu(i) - 1;
            for (int h = 1; h < H; ++h) irf_b(v, h) += irf_b(v, h - 1);
        }

        double sgn = (unit || irf_b(0, 0) >= 0.0) ? 1.0 : -1.0;
        bootirf.slice(b) = irf_b * sgn;
        ok[b] = 1;
    }

    return bootirf;
}

void fCheckIVInvertibleArgs_cpp(const arma::mat& y, const arma::vec& instr,
                                const VARResult& vr, int nboot, int hor,
                                double conf, double conf2, bool unit,
                                double size, int unit_var)
{
    fRequireNoExog_cpp(vr.n_exog, "fBootstrapIVInvertible");
    fCheckDrawArgs_cpp(nboot, hor, conf, conf2);
    if (static_cast<int>(instr.n_elem) != static_cast<int>(y.n_rows))
        tm_stop("'instr' must have one value per row of 'y' (%d vs %d).",
                static_cast<int>(instr.n_elem), static_cast<int>(y.n_rows));
    const int N_var = static_cast<int>(y.n_cols);
    if (unit) {
        if (unit_var < 1 || unit_var > N_var)
            tm_stop("'unit_var' must be a variable index between 1 and %d.",
                    N_var);
        if (!std::isfinite(size) || size == 0.0)
            tm_stop("'size' must be finite and nonzero.");
    }
}

IVBootBandsResult fBootstrapIVInvertibleBands_cpp(
    const arma::mat& y, const arma::vec& instr, const VARResult& vr,
    int nboot, int p, int c, int hor, const arma::ivec& cumu,
    double conf, double conf2, int n_threads,
    bool unit, double size, int unit_var)
{
    fCheckIVInvertibleArgs_cpp(y, instr, vr, nboot, hor, conf, conf2, unit,
                               size, unit_var);
    std::vector<unsigned char> ok;
    arma::cube bootirf = fBootstrapIVInvertible_cpp(
        y, instr, vr, nboot, p, c, hor, cumu, n_threads, ok,
        unit, size, unit_var - 1);
    IVBootBandsResult out;
    out.draws = fKeepValidSlices_cpp(bootirf, ok, "fBootstrapIVInvertible");
    // Sort once, extract both confidence bands in a single pass
    out.bands = fGetBands2_cpp(out.draws, conf, conf2);
    return out;
}
