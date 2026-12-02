#include "fBootstrapIVRecover_core.h"
#include "fGetBands_core.h"
#include "fOLS_core.h"
#include "fVAR_core.h"
#include "fGenerateVARData_core.h"
#include "fLagMakerMatrix_core.h"
#include "fWoldIRF_core.h"
#include "fPolyConvolve_core.h"
#include "fBootstrapVAR_core.h"
#include "omp_threads.h"
#include <cmath>

arma::cube fBootstrapIVRecover_cpp(
    const arma::mat& y,
    const arma::vec& instr,
    const VARResult& var_result,
    const arma::vec& noise,
    const arma::vec& delta,
    int nboot, int p, int c, int r, int hor,
    const arma::ivec& cumu, int n_threads,
    std::vector<unsigned char>& ok,
    bool unit, double size, int unit_idx)
{
    const arma::mat& beta = var_result.beta;
    const arma::mat& eps  = var_result.residuals;

    const int N       = static_cast<int>(y.n_cols);
    const int T       = static_cast<int>(y.n_rows);
    const int m       = static_cast<int>(eps.n_rows);
    const int t_shock = m - r;
    const int H       = hor + 1;

    arma::cube bootirf(N, H, nboot, arma::fill::zeros);
    ok.assign(nboot, 0);   // per-draw success, recorded without the R API

    // Pre-generate all bootstrap indices sequentially (main thread: tm_rand* is not thread-safe)
    arma::imat all_idx(t_shock, nboot);
    for (int b = 0; b < nboot; ++b)
        all_idx.col(b) = tm_randi_ivec(t_shock, 0, t_shock - 1);

    const int n_thr = fResolveThreads_cpp(n_threads);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
    for (int b = 0; b < nboot; ++b) {

        // 1. iid joint resample of VAR residuals and noise
        const arma::ivec idx = all_idx.col(b);

        arma::mat eps_boot(t_shock, N, arma::fill::none);
        arma::vec v_boot(t_shock, arma::fill::none);
        for (int i = 0; i < t_shock; ++i) {
            eps_boot.row(i) = eps.row(idx(i));
            v_boot(i)       = noise(idx(i));
        }
        // Append final r rows of original eps (fixed final conditions)
        arma::mat eps_new = arma::join_vert(eps_boot, eps.rows(m - r, m - 1));

        // 2. Generate new y
        arma::mat y_new = fGenerateVARData_cpp(y, p, c, beta, eps_new);

        // 3. Regenerate instrument from DGP: z(t) = delta(F)*e(t) + v(t)
        arma::mat eps_f(t_shock, N * (r + 1), arma::fill::none);
        for (int j = 0; j <= r; ++j)
            eps_f.cols(j * N, (j + 1) * N - 1) =
                eps_new.rows(j, j + t_shock - 1);
        arma::mat X_boot = arma::join_horiz(arma::ones(t_shock, 1), eps_f);

        arma::vec z_new = instr;
        z_new.rows(p, T - r - 1) = X_boot * delta + v_boot;

        // 4. Clean instrument
        arma::vec z_b = fCleanInstrument_cpp(z_new, p, y_new);
        const int m_b = static_cast<int>(z_b.n_elem);

        // 5. Estimate VAR and Wold IRF. Drop a rank-deficient or singular
        //    resample instead of throwing from inside the parallel region.
        VARResult vr_b = fVAR_cpp(y_new, p, c);
        if (!vr_b.ok) continue;
        arma::mat Sigma_inv;
        if (!arma::inv_sympd(Sigma_inv, vr_b.sigma)) continue;
        WoldIRFResult wr_b = fWoldIRF_cpp(vr_b, hor);
        const arma::mat& eps_b = vr_b.residuals;

        // 6. Re-estimate psi(L): regress eps on [1, z_b, lags(z_b)]
        arma::mat z_b_mat(z_b.n_elem, 1);
        z_b_mat.col(0) = z_b;
        arma::mat lag_zb = fLagMakerMatrix_cpp(z_b_mat, r);
        arma::mat Z_b = arma::join_horiz(
            arma::join_horiz(arma::ones(m_b - r, 1), z_b.rows(r, m_b - 1)),
            lag_zb);

        // Lightweight OLS: beta only (mode=1 skips r2/varbhat/F-stat)
        arma::mat psi_b = fOLS_cpp(
            arma::mat(eps_b.rows(r, m_b - 1)), Z_b, 0, 0, 0, 1).beta;

        arma::cube psiL_b(N, 1, r + 1, arma::fill::zeros);
        double a2_b = 0.0;
        for (int i = 0; i <= r; ++i) {
            arma::vec psi_temp = psi_b.row(1 + i).t();
            psiL_b.slice(i).col(0) = psi_temp;
            a2_b += arma::dot(psi_temp, Sigma_inv * psi_temp);
        }

        if (!std::isfinite(a2_b) || a2_b < 1e-24) continue;

        // 7. Compute IRF, cumulate, sign-normalise. With `unit`, the
        //    one-standard-deviation scaling (1 / sqrt(a2)) is replaced by a
        //    unit effect normalisation on this draw's own impact response.
        arma::cube irf_raw = fPolyConvolve_cpp(wr_b.irfwold, psiL_b, H);
        if (!unit) irf_raw /= std::sqrt(a2_b);

        arma::mat irf_mb(N, H, arma::fill::none);
        for (int h = 0; h < H; ++h) irf_mb.col(h) = irf_raw.slice(h).col(0);

        if (unit) {
            const double b0 = irf_mb(unit_idx, 0);
            if (!std::isfinite(b0) ||
                !(std::fabs(b0) > 1e-12 * arma::abs(irf_mb.col(0)).max()))
                continue;
            irf_mb *= size / b0;
        }

        for (int i = 0; i < static_cast<int>(cumu.n_elem); ++i) {
            int v = cumu(i) - 1;
            for (int h = 1; h < H; ++h) irf_mb(v, h) += irf_mb(v, h - 1);
        }

        double sgn = (unit || irf_mb(0, 0) >= 0.0) ? 1.0 : -1.0;
        bootirf.slice(b) = irf_mb * sgn;
        ok[b] = 1;
    }

    return bootirf;
}

void fCheckIVRecoverArgs_cpp(const arma::mat& y, const arma::vec& instr,
                             const VARResult& vr, const arma::vec& noise,
                             const arma::vec& delta, int nboot, int r, int hor,
                             double conf, double conf2, bool unit, double size,
                             int unit_var)
{
    fRequireNoExog_cpp(vr.n_exog, "fBootstrapIVRecover");
    fCheckDrawArgs_cpp(nboot, hor, conf, conf2);
    if (static_cast<int>(instr.n_elem) != static_cast<int>(y.n_rows))
        tm_stop("'instr' must have one value per row of 'y' (%d vs %d).",
                static_cast<int>(instr.n_elem), static_cast<int>(y.n_rows));
    const int m_full = static_cast<int>(vr.residuals.n_rows);
    if (r < 1 || r >= m_full)
        tm_stop("'r' must be between 1 and %d (the number of future VAR "
                "residuals used in the invertibility regression).",
                m_full - 1);
    if (static_cast<int>(noise.n_elem) != m_full - r)
        tm_stop("'noise' must have T-p-r = %d values, got %d.",
                m_full - r, static_cast<int>(noise.n_elem));
    // delta multiplies [1, e_t, ..., e_{t+r}]: 1 + N*(r+1) coefficients, as
    // returned by fTestInvertibility(). Any other length used to abort the
    // R session inside the parallel region (tidyMacro <= 1.1.2).
    const int n_delta = 1 + static_cast<int>(y.n_cols) * (r + 1);
    if (static_cast<int>(delta.n_elem) != n_delta)
        tm_stop("'delta' must have 1 + N*(r+1) = %d values (the coefficients "
                "returned by fTestInvertibility()), got %d.",
                n_delta, static_cast<int>(delta.n_elem));

    const int N_var = static_cast<int>(y.n_cols);
    if (unit) {
        if (unit_var < 1 || unit_var > N_var)
            tm_stop("'unit_var' must be a variable index between 1 and %d.",
                    N_var);
        if (!std::isfinite(size) || size == 0.0)
            tm_stop("'size' must be finite and nonzero.");
    }
}

IVBootBandsResult fBootstrapIVRecoverBands_cpp(
    const arma::mat& y, const arma::vec& instr, const VARResult& vr,
    const arma::vec& noise, const arma::vec& delta,
    int nboot, int p, int c, int r, int hor, const arma::ivec& cumu,
    double conf, double conf2, int n_threads,
    bool unit, double size, int unit_var)
{
    fCheckIVRecoverArgs_cpp(y, instr, vr, noise, delta, nboot, r, hor, conf,
                            conf2, unit, size, unit_var);
    std::vector<unsigned char> ok;
    arma::cube bootirf = fBootstrapIVRecover_cpp(
        y, instr, vr, noise, delta, nboot, p, c, r, hor, cumu, n_threads, ok,
        unit, size, unit_var - 1);
    IVBootBandsResult out;
    out.draws = fKeepValidSlices_cpp(bootirf, ok, "fBootstrapIVRecover");
    // Sort once, extract both confidence bands in a single pass
    out.bands = fGetBands2_cpp(out.draws, conf, conf2);
    return out;
}
