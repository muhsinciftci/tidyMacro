#define ARMA_DONT_USE_OPENMP

#include "fBootstrapIVMBB_core.h"
#include "fBootstrapVAR_core.h"
#include "fGetBands_core.h"
#include "fOLS_core.h"
#include "fWoldIRF_core.h"
#include <algorithm>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

bool fProxyImpact_cpp(const arma::mat& u, const arma::mat& Z, int pv,
                      arma::vec& s) {
  const int N = static_cast<int>(u.n_cols);

  // First stage: policy residual on the instrument and a constant. The
  // demeaned instrument gives the same slopes, and its fitted values are
  // demeaned, so the second stage needs no constant either.
  arma::vec u_p = u.col(pv);
  arma::mat u_q = u;
  u_q.shed_col(pv);
  const arma::mat Zc = Z.each_row() - arma::mean(Z, 0);
  OLSResult ols1 = fOLS_cpp(u_p, Zc, 0, 0, 0, 0);
  const arma::mat& uhat = ols1.fitted_partial;

  // Second stage: non-policy residuals on the fitted policy residual
  arma::mat sq_sp;
  if (!arma::solve(sq_sp, uhat.t() * uhat, uhat.t() * u_q,
                   arma::solve_opts::fast))
    return false;
  if (!sq_sp.is_finite()) return false;

  s.set_size(N);
  int counter = 0;
  for (int i = 0; i < N; ++i)
    s(i) = (i == pv) ? 1.0 : sq_sp(counter++);
  return true;
}

arma::mat fMBBPadResiduals_cpp(const arma::mat& residuals, const arma::mat& eps_boot,
                               int u_start) {
  arma::mat res_boot = residuals;
  res_boot.rows(u_start, u_start + eps_boot.n_rows - 1) = eps_boot;
  return res_boot;
}

// runProxyVAR.m redraws a resample whose identification window holds fewer
// than this many non-zero proxy values
static const int kMinProxyObs = 15;

// Block indices for nboot accepted draws (nBlock x nboot). A draw is redrawn
// when every one of the first `ncheck` instrument columns has fewer than
// kMinProxyObs non-zero values in rows u_start..u_end. Draws with
// tm_randi_ivec (R's RNG in the R build): main thread only.
arma::imat fIVMBBDraw_cpp(const MBBSamplerState& mbb, int nboot,
                          int u_start, int u_end, int ncheck,
                          const char* label) {
  arma::imat index(mbb.nBlock, nboot, arma::fill::none);
  const long long max_tries = std::max(1000LL, 100LL * nboot);
  long long tries = 0;
  int b = 0;
  while (b < nboot) {
    if (++tries > max_tries)
      tm_stop("%s: too few resamples keep %d non-zero "
                 "instrument values in the identification window.",
                 label, kMinProxyObs);
    arma::ivec idx = fmbb_draw_cpp(mbb, 1).col(0);
    const arma::mat Mb = fmbb_sample_cpp(mbb, idx).M_boot.rows(u_start, u_end);
    bool enough = false;
    for (int col = 0; col < ncheck; ++col)
      if (arma::accu(Mb.col(col) != 0.0) >= kMinProxyObs) enough = true;
    if (enough) index.col(b++) = idx;
  }
  return index;
}

BootstrapIVMBBResult
fBootstrapIVMBB_cpp(const arma::mat &y, const VARResult &var_result,
                     const arma::mat &Z, int nboot, int blocksize,
                     const arma::ivec &adjustZ, const arma::ivec &adjustu,
                     int policyvar, int horizon, double conf, double conf2,
                     const arma::mat* exog_ptr, int n_threads, bool verbose) {

  const arma::mat &residuals = var_result.residuals;
  const int p  = var_result.p;
  const int c  = var_result.c;
  const int N  = y.n_cols;
  const int H  = horizon + 1;
  const int pv = policyvar - 1;

  // Balance IV and residuals to overlap (1-based R indices to 0-based)
  const int Z_start = adjustZ(0) - 1;
  const int Z_end   = adjustZ(1) - 1;
  const int u_start = adjustu(0) - 1;
  const int u_end   = adjustu(1) - 1;
  if (Z_end - Z_start != u_end - u_start)
    tm_stop("fBootstrapIVMBB: 'adjustZ' and 'adjustu' must select the same "
               "number of rows.");
  const arma::mat Zstar   = Z.rows(Z_start, Z_end);
  const arma::mat Epsstar = residuals.rows(u_start, u_end);

  // Point estimate on the original sample, before any resampling.
  arma::vec s_point;
  if (!fProxyImpact_cpp(Epsstar, Zstar, pv, s_point))
    tm_stop("fBootstrapIVMBB: the proxy-SVAR second stage is singular on "
               "the original sample; the instrument carries no usable "
               "variation for this policy variable.");
  const WoldIRFResult wold_pt = fWoldIRF_cpp(var_result, horizon);
  arma::mat point(N, H, arma::fill::none);
  for (int h = 0; h < H; ++h) point.col(h) = wold_pt.irfwold.slice(h) * s_point;

  // Kaenzig (2021): blocks run over all residuals, with the instrument set to
  // zero outside the identification window. Blocks and centering are fixed;
  // block indices are drawn on the main thread.
  arma::mat Zlong(residuals.n_rows, Zstar.n_cols, arma::fill::zeros);
  Zlong.rows(u_start, u_end) = Zstar;
  const MBBSamplerState mbb = fmbb_precompute_cpp(residuals, p, blocksize, &Zlong);
  const arma::imat index    = fIVMBBDraw_cpp(mbb, nboot, u_start, u_end,
                                             static_cast<int>(Zstar.n_cols),
                                             "fBootstrapIVMBB");

  const int n_thr = fResolveThreads_cpp(n_threads);
  if (verbose)
    tm_printf("Using %d thread(s) for parallel bootstrap computation...\n", n_thr);

  // Draw b's N x H responses are column b of the flat (N*H) x nboot matrix
  arma::mat flat(N * H, nboot, arma::fill::none);
  std::vector<unsigned char> ok(nboot, 0);   // per-draw success, no host API

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_thr)
#endif
  for (int b = 0; b < nboot; ++b) {
    MBBVARResult draw = fmbb_sample_cpp(mbb, index.col(b));

    arma::mat yb = fSimulateVAR_cpp(y, var_result, draw.eps_boot, exog_ptr);
    VARResult var_b = fVAR_cpp(yb, p, c, exog_ptr);
    if (!var_b.ok) continue;                 // rank-deficient resample

    arma::vec s;
    if (!fProxyImpact_cpp(var_b.residuals.rows(u_start, u_end),
                          draw.M_boot.rows(u_start, u_end), pv, s)) continue;

    WoldIRFResult wold_b = fWoldIRF_cpp(var_b, horizon);
    for (int h = 0; h < H; ++h)
      flat.col(b).rows(h * N, h * N + N - 1) = wold_b.irfwold.slice(h) * s;
    ok[b] = 1;
  }

  const arma::mat kept = fKeepValidDraws_cpp(flat, ok, "fBootstrapIVMBB");
  arma::mat q = fRowPercentiles_cpp(kept, fBandLevels_cpp(conf, conf2), n_threads);

  // Percentiles recentred on the point estimate (Kaenzig 2021):
  // band = q(pct) - median(boot) + point
  const arma::mat shift = point - arma::reshape(q.col(4), N, H);

  BootstrapIVMBBResult result;
  result.upper  = arma::reshape(q.col(0), N, H) + shift;
  result.lower  = arma::reshape(q.col(1), N, H) + shift;
  result.upper2 = arma::reshape(q.col(2), N, H) + shift;
  result.lower2 = arma::reshape(q.col(3), N, H) + shift;
  result.point  = point;
  return result;
}


void fCheckIVMBBArgs_cpp(const arma::mat& y, int blocksize, int policyvar) {
  if (blocksize < 0)
    tm_stop("'blocksize' must be non-negative (0 selects it automatically).");
  if (policyvar < 1 || policyvar > static_cast<int>(y.n_cols))
    tm_stop("'policyvar' must be between 1 and %d.",
            static_cast<int>(y.n_cols));
}
