// Prevent Armadillo from spawning its own OpenMP threads inside our parallel region
#define ARMA_DONT_USE_OPENMP

#include "fHDIV_core.h"
#include "fGetShock_core.h"
#include "fCompanionMatrix_core.h"
#include "fBootstrapVAR_core.h"
#include "fBootstrapIVMBB_core.h"
#include "fGetBands_core.h"
#include "fMBBVAR_core.h"
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// =========================================================================
// Internal helper: companion-form HD recursion
//
// Given unit-normalised structural impact vector s and VAR parameters,
// recovers the structural shock via Stock-Watson (2018) and propagates it
// through the companion form to obtain the T_eff x N HD matrix.
//
// HD_big[:, t] = F * HD_big[:, t-1]  +  (s * V[t-1]) padded with zeros
// HDshock      = HD_big[0:N-1, 1:T_eff].t()   →  T_eff x N
// =========================================================================
static arma::mat hd_recursion_iv(const arma::mat& residuals,
                                  const arma::mat& sigma,
                                  const arma::vec& s,
                                  const arma::mat& beta,
                                  int c, int p) {

    const int N       = static_cast<int>(residuals.n_cols);
    const int T_eff   = static_cast<int>(residuals.n_rows);
    const int nvarXeq = N * p;

    // Structural shock series (unit normalisation, shockSize = 1)
    arma::vec V = fGetShock_cpp(residuals, sigma, s, 1.0, "unit");

    // Companion matrix F  (nvarXeq x nvarXeq)
    CompanionMatrixResult comp = fCompanionMatrix_cpp(beta, c, p);
    const arma::mat& F = comp.comp;

    // Companion-form recursion
    arma::mat HD_big(nvarXeq, T_eff + 1, arma::fill::zeros);

    for (int i = 1; i <= T_eff; ++i) {
        HD_big.col(i)         = F * HD_big.col(i - 1);
        HD_big.col(i).head(N) += s * V(i - 1);
    }

    // Return T_eff x N  (drop the t=0 initialisation column, keep top N rows)
    return HD_big.head_rows(N).cols(1, T_eff).t();
}


// =========================================================================
// fHDIV_cpp  —  point-estimate companion-form HD for IV-identified shock
// =========================================================================
HDIVResult fHDIV_cpp(const arma::mat& residuals,
                     const arma::mat& sigma,
                     const arma::vec& s,
                     const arma::mat& beta,
                     int c, int p) {
    HDIVResult result;
    result.HDshock = hd_recursion_iv(residuals, sigma, s, beta, c, p);
    return result;
}


// =========================================================================
// fBootstrapHDIV_cpp  —  MBB bootstrap uncertainty bands for the IV HD
//
// For each bootstrap draw:
//   1. Resample residuals and instrument via MBB
//   2. Generate and re-estimate bootstrap VAR
//   3. Re-identify the IV shock (first-stage OLS, second-stage projection)
//   4. Run companion-form HD recursion
//
// Quantiles are recentered around the point estimate following:
//   Kaenzig (2021) / Gertler-Karadi MATLAB convention:
//   upper = q(1-a/2) - median(boot) + HDshock_point
// =========================================================================
BootstrapHDIVResult fBootstrapHDIV_cpp(const arma::mat& y,
                                        const VARResult& var_result,
                                        const arma::mat& Z,
                                        const arma::vec& s,
                                        int nboot, int blocksize,
                                        const arma::ivec& adjustZ,
                                        const arma::ivec& adjustu,
                                        int policyvar,
                                        double conf,
                                        int n_threads,
                                        bool verbose) {

    const int N      = static_cast<int>(y.n_cols);
    const int T_eff  = static_cast<int>(var_result.residuals.n_rows);
    const int p      = var_result.p;
    const int c      = var_result.c;
    const int pv_idx = policyvar - 1;   // 0-based

    // Convert 1-based R indices to 0-based C++ indices
    const int Z_start = adjustZ(0) - 1;
    const int Z_end   = adjustZ(1) - 1;
    const int u_start = adjustu(0) - 1;
    const int u_end   = adjustu(1) - 1;

    const arma::mat Zstar   = Z.rows(Z_start, Z_end);
    const arma::mat Epsstar = var_result.residuals.rows(u_start, u_end);

    // Point-estimate HD (used for recentering)
    arma::mat HDshock_pt = hd_recursion_iv(var_result.residuals,
                                            var_result.sigma,
                                            s, var_result.beta, c, p);

    // Blocks and centering are fixed; block indices are drawn on the main thread
    const MBBSamplerState mbb = fmbb_precompute_cpp(Epsstar, p, blocksize, &Zstar);
    const arma::imat index    = fmbb_draw_cpp(mbb, nboot);

    const int n_thr = fResolveThreads_cpp(n_threads);
    if (verbose)
        tm_printf("Using %d thread(s) for bootstrap HD computation...\n", n_thr);

    // Draw b's T_eff x N HD is column b of the flat (T_eff*N) x nboot matrix
    arma::mat flat(T_eff * N, nboot, arma::fill::none);
    std::vector<unsigned char> ok(nboot, 0);   // per-draw success, no host API

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
    for (int b = 0; b < nboot; ++b) {
        MBBVARResult draw = fmbb_sample_cpp(mbb, index.col(b));

        // Resampled residuals inside the proxy window, original ones outside
        arma::mat res_boot = fMBBPadResiduals_cpp(var_result.residuals,
                                                  draw.eps_boot, u_start);
        arma::mat yb = fSimulateVAR_cpp(y, var_result, res_boot, nullptr);
        VARResult var_b = fVAR_cpp(yb, p, c);
        if (!var_b.ok) continue;               // rank-deficient resample

        arma::vec s_b;
        if (!fProxyImpact_cpp(var_b.residuals.rows(u_start, u_end),
                              draw.M_boot, pv_idx, s_b)) continue;

        flat.col(b) = arma::vectorise(hd_recursion_iv(var_b.residuals, var_b.sigma,
                                                      s_b, var_b.beta, c, p));
        ok[b] = 1;
    }

    const arma::mat kept = fKeepValidDraws_cpp(flat, ok, "fBootstrapHDIV");

    // Percentiles recentred on the point estimate (Kaenzig / Gertler-Karadi):
    // band = q(pct) - median(boot) + HDshock_point
    arma::mat q = fRowPercentiles_cpp(
        kept, {50.0 + conf * 0.5, 50.0 - conf * 0.5, 50.0}, n_threads);
    arma::mat shift = arma::reshape(q.col(2), T_eff, N);

    BootstrapHDIVResult result;
    result.HDshock = HDshock_pt;
    result.upper   = arma::reshape(q.col(0), T_eff, N) - shift + HDshock_pt;
    result.lower   = arma::reshape(q.col(1), T_eff, N) - shift + HDshock_pt;
    return result;
}


void fCheckBootHDIVArgs_cpp(const arma::mat& y, const VARResult& var_result,
                            int nboot, int policyvar, double conf) {
    fRequireNoExog_cpp(var_result.n_exog, "fBootstrapHDIV");
    fCheckDrawArgs_cpp(nboot, 0, conf, conf);
    if (policyvar < 1 || policyvar > static_cast<int>(y.n_cols))
        tm_stop("'policyvar' must be between 1 and %d.",
                static_cast<int>(y.n_cols));
}
