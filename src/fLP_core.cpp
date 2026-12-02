// -----------------------------------------------------------------------
// fLP_core.cpp — Classical Local Projections (C++ engine, shared core)
//
// Compiled into the R package and the Python extension. No Rcpp / R API:
// see tm_platform.h. The R wrapper fLP_cpp() is in fLP.cpp.
//
//   Standard (cumulative = false):
//     y_{t+h} = a_h + B^h * X_t + u_{t+h}
//
//   Cumulative (cumulative = true):
//     y_{t+h} - y_{t-1} = a_h + B^h * X_t + u_{t+h}
//
//   IRF at horizon h = row of B^h on the shock variable.
//
//   Newey-West HAC — full sandwich:
//     V_h = (X'X)^{-1} * G * (X'X)^{-1}
//     G   = w_0*Gamma_0 + sum_{a=1..nwL} w_a*(Gamma_a + Gamma_a')
//     Gamma_a = sum_{t=a..T_h-1} g_t g_{t-a}',    g_t = X_reg_t * u_t
//     w_a = (nwL + 1 - a) / (nwL + 1)             (Bartlett kernel)
//
//   Horizon loop is parallelized with OpenMP (each horizon is independent).
//
// Author: Dr. Muhsin Ciftci
// -----------------------------------------------------------------------

// CRITICAL: Define this BEFORE including Armadillo to prevent conflicts
#define ARMA_DONT_USE_OPENMP

#include "fLP_core.h"
#include "omp_threads.h"
#include "se_newey_west.h"
#include "lp_sample.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>

using namespace arma;


// =======================================================================
// Internal C++ implementation — called from R wrapper and (optionally)
// from other C++ translation units (e.g., bootstrap routines).
// =======================================================================

LPResult fLP_internal(
    const arma::mat& Y,
    const arma::mat& X,
    int              H,
    int              shock_col,
    double           conf_level,
    int              nw_lags_base,
    bool             store_full,
    bool             cumulative,
    int              n_threads,
    int              nw_offset,
    bool             verbose,
    const arma::mat& Y_pre,
    bool             nw_prewhite
) {
  // ---------- dimensions -----------------------------------------------
  const int T  = static_cast<int>(X.n_rows);     // regressor dates
  const int ny = static_cast<int>(Y.n_cols);
  const int k  = static_cast<int>(X.n_cols);
  const int kr = k + 1;                          // +1 for constant (prepended)
  const int sc = shock_col + 1;                  // column index in X_reg (0 = const)

  if (static_cast<int>(Y.n_rows) < T) {
    tm_stop("fLP: Y must have at least as many rows as X.");
  }
  if (cumulative && Y_pre.n_rows > 0 &&
      (Y_pre.n_rows != 1 || static_cast<int>(Y_pre.n_cols) != ny)) {
    tm_stop("fLP: Y_pre must be a 1 x ncol(Y) matrix, or empty.");
  }
  if (shock_col < 0 || shock_col >= k) {
    tm_stop("fLP: shock_col must index a column of X.");
  }

  // ---------- horizon samples (see lp_sample.h) -------------------------
  // Sample of horizon h, outcome j: rows t of X with y_{t+h} (and y_{t-1}
  // for a cumulative LP) observed. The cumulative base of row 0 is Y_pre,
  // the outcome one period earlier, which reproduces LPmodel.m's endo_lag1
  // alignment; without it row 0 drops out of every cumulative sample.
  const LPSamples smp = lp_horizon_samples_cpp(Y, Y_pre, T, H, cumulative, "fLP");
  for (int h = 0; h <= H; h++) {
    for (int j = 0; j < ny; j++) {
      if (smp.nobs(h, j) <= kr)
        tm_stop("fLP: not enough observations for outcome column %d at "
                   "horizon %d (%d rows for %d regressors including the "
                   "intercept).", j + 1, h, smp.nobs(h, j), kr);
    }
  }

  // Critical value for two-sided interval
  const double z_crit = tm_qnorm(0.5 * (1.0 + conf_level));

  // ---------- output storage -------------------------------------------
  LPResult out;
  out.irfs       = arma::mat(H + 1, ny, arma::fill::zeros);
  out.irfs_upper = arma::mat(H + 1, ny, arma::fill::zeros);
  out.irfs_lower = arma::mat(H + 1, ny, arma::fill::zeros);
  out.irfs_se    = arma::mat(H + 1, ny, arma::fill::zeros);
  out.nobs       = smp.nobs;
  if (store_full) {
    out.betas.resize(H + 1);
    out.ses.resize(H + 1);
  }

  // ---------- lagged outcome for the cumulative base (horizon-invariant) --
  // Ylag.row(t) holds the outcome one period before Y.row(t). Row 0 comes
  // from Y_pre when supplied; otherwise it is NaN and row 0 is outside every
  // cumulative sample.
  arma::mat Ylag;
  if (cumulative) {
    Ylag.set_size(T, ny);
    if (Y_pre.n_rows == 1) Ylag.row(0) = Y_pre.row(0);
    else                   Ylag.row(0).fill(arma::datum::nan);
    if (T > 1) Ylag.rows(1, T - 1) = Y.rows(0, T - 2);
  }

  // Per-horizon rank flag. Each thread writes only its own element, so no
  // synchronisation is needed; tm_stop() must not be called from inside
  // an OpenMP region, so the diagnostic is raised by the caller afterwards.
  std::vector<char> rank_ok(H + 1, 1);

  // ---------- threading setup ------------------------------------------
  // Package rule: n_threads <= 0 → all cores minus one.
  int actual_threads = 1;
#ifdef _OPENMP
  actual_threads = fResolveThreads_cpp(n_threads);
  if (verbose) {
    tm_printf("fLP: using %d thread(s) for parallel horizon loop...\n",
                actual_threads);
  }
#else
  (void) n_threads;
  if (verbose) {
    tm_printf("fLP: OpenMP not available. Running single-threaded.\n");
  }
#endif

  // ---------- horizon loop (parallel over h) ---------------------------
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(actual_threads)
#endif
  for (int h = 0; h <= H; h++) {

    arma::mat Beta_h, Se_h;
    if (store_full) {
      Beta_h.set_size(kr, ny);
      Se_h.set_size(kr, ny);
    }

    // Outcomes with the same sample share the design and its QR; with fully
    // observed outcomes there is a single group.
    for (const LPGroup& grp : lp_groups_cpp(smp, h)) {

      // ---- align data: y_{t+h} (or y_{t+h} - y_{t-1}) vs X_t -----------
      // Estimable rows are t = lo, ..., hi.
      const int lo = grp.lo, hi = grp.hi;
      arma::mat Yh = lp_block_cpp(Y, lo + h, hi + h, grp.cols);
      if (cumulative) Yh -= lp_block_cpp(Ylag, lo, hi, grp.cols);
      const int Th = static_cast<int>(Yh.n_rows);
      const int ng = static_cast<int>(grp.cols.n_elem);

      // ---- design matrix with explicit intercept ------------------------
      // X's horizon block is written straight into Xreg's storage. Slicing it
      // into a separate Xh first would copy the same Th x k block twice, and
      // since the QR path below consumes only Xreg, Xh has no other use.
      arma::mat Xreg(Th, kr);
      Xreg.col(0).ones();
      if (k > 0) Xreg.cols(1, kr - 1) = X.rows(lo, hi);

      // ---- OLS via QR — all equations of the group simultaneously -------
      // Mirrors OLSmodel.m ("Compute (X'X)^{-1} via QR for numerical
      // stability", OLSmodel.m:69-70). X'X is never formed: its condition
      // number is the square of the design's. With [1, X_h] = Q R,
      //   beta      = R^{-1} Q' Y                    (triangular solve)
      //   (X'X)^{-1} = R^{-1} R^{-T}                 (R'R = X'X exactly)
      // so one triangular inverse yields both, and the HAC sandwich below is
      // unchanged. Rank deficiency shows up as a vanishing diagonal entry of
      // R, which is a sharper detector than a failed Cholesky on X'X.
      arma::mat Qx, Rx, invXpX, Beta;
      bool ok = arma::qr_econ(Qx, Rx, Xreg);
      if (ok) {
        const arma::vec rdiag = arma::abs(Rx.diag());
        const double    rmax  = rdiag.max();
        ok = (rmax > 0.0) &&
             (rdiag.min() > rmax * std::max(Th, kr) * arma::datum::eps);
      }
      if (ok) {
        const arma::mat Rinv = arma::inv(arma::trimatu(Rx));
        invXpX = Rinv * Rinv.t();
        Beta   = Rinv * (Qx.t() * Yh);                 // kr x ng
      } else {
        // [1, X_h] is numerically rank deficient at this horizon. Fall back to
        // the pseudo-inverse so the loop completes, but flag it: the resulting
        // coefficient is a min-norm solution and its HAC standard error has no
        // usual interpretation, so the caller stops instead of reporting it.
        rank_ok[h] = 0;
        invXpX = arma::pinv(Xreg.t() * Xreg);
        Beta   = invXpX * (Xreg.t() * Yh);
      }

      // ---- NW bandwidth: nwLags = nw_lags_base + h + nw_offset ---------
      //  nw_offset = +1 (default): Miranda-Agrippino & Ricco rule.
      //  nw_offset =  0: classic Jorda (2005) rule. fLP's h is 0-indexed
      //  (h=0 is the impact horizon), which matches Cesa-Bianchi's VAR
      //  Toolbox LPmodel.m OLSmodel(Y,X,0,hh-1) with 1-indexed hh.
      const int nwL = std::min(std::max(nw_lags_base + h + nw_offset, 0), Th - 1);

      // Row `sc` of invXpX; needed for both the full-sandwich and the
      // shock-only (fast) branches. Computing it once per group avoids
      // redoing the extraction inside the equation loop.
      const arma::rowvec invXpX_sc = invXpX.row(sc);

      // The fast path needs only the projection of X_reg onto row `sc` of
      // (X'X)^{-1}:  a_t = u_t * (X_reg_t . invXpX_sc). The bracketed factor
      // does not depend on the equation, so it is built once per group and
      // the equation loop reduces to an elementwise product — no Th x kr score
      // matrices are ever materialised.
      const bool full_meat = store_full || nw_prewhite;
      arma::vec proj_sc;   // Th x 1 — fast path only
      if (!full_meat) proj_sc = Xreg * invXpX_sc.t();

      // ---- loop over the group's equations (LHS variables) --------------
      for (int g = 0; g < ng; g++) {

        const int eq = static_cast<int>(grp.cols(g));
        arma::vec u = Yh.col(g) - Xreg * Beta.col(g);

        // ------------------------------------------------------------------
        // Full Newey-West HAC sandwich (matches Cesa-Bianchi's VAR Toolbox
        // OLSmodel.m). No residual demeaning (numerical no-op under OLS with
        // an intercept column since X'u = 0).
        //
        //   g_t     = X_reg_t * u_t                          (kr x 1 score)
        //   Gamma_a = sum_{t=a}^{Th-1} g_t * g_{t-a}'          (kr x kr)
        //   G       = w_0*Gamma_0 + sum_{a=1}^{nwL} w_a*(Gamma_a + Gamma_a')
        //   w_a     = (nwL + 1 - a) / (nwL + 1)                (Bartlett)
        //   V_h     = (X'X)^{-1} * G * (X'X)^{-1}
        // ------------------------------------------------------------------
        double var_sc;
        if (full_meat) {
          // Full sandwich: needed for every diagonal element of V, and for
          // prewhitening, which acts on the whole score vector.
          arma::mat XU = Xreg;      // Th x kr, row t = g_t' = X_reg_t' u_t
          XU.each_col() %= u;
          const arma::mat V = invXpX * se_newey_west_cpp(XU, nwL, nw_prewhite) * invXpX;
          var_sc = V(sc, sc);
          if (store_full)
            for (int j = 0; j < kr; j++)
              Se_h(j, eq) = std::sqrt(std::max(0.0, V(j, j)));
        } else {
          // Fast path: we only need V(sc, sc) = invXpX(sc, :) * G * invXpX(:, sc).
          // Rewrite as sum_a w_a * (invXpX_sc * Gamma_a * invXpX_sc') using
          // a_t = u_t * (X_reg_t . invXpX_sc) so invXpX_sc * Gamma_a * invXpX_sc'
          // = sum_{t=a}^{Th-1} a(t) * a(t - a).
          const arma::vec a_vec = u % proj_sc;             // Th x 1
          var_sc = se_newey_west_lrv_cpp(a_vec.memptr(), Th, nwL);
        }

        const double irf_h = Beta(sc, g);
        const double se_sh = std::sqrt(std::max(0.0, var_sc));

        out.irfs(h, eq)       = irf_h;
        out.irfs_se(h, eq)    = se_sh;
        out.irfs_upper(h, eq) = irf_h + z_crit * se_sh;
        out.irfs_lower(h, eq) = irf_h - z_crit * se_sh;

        if (store_full) Beta_h.col(eq) = Beta.col(g);

      } // end equation loop
    } // end group loop

    if (store_full) {
      out.betas[h] = Beta_h;
      out.ses[h]   = Se_h;
    }

  } // end horizon loop

  // Raise the rank diagnostic outside the parallel region (see rank_ok).
  for (int h = 0; h <= H; h++) {
    if (!rank_ok[h]) {
      out.rank_deficient = true;
      out.rank_fail_h    = h;
      break;
    }
  }

  return out;
}


// =======================================================================
// Boundary checks shared by the R and Python front ends
// =======================================================================

void fLPCheckArgs_cpp(const arma::mat& Y, const arma::mat& X, int H,
                      double conf_level, int nw_lags_base) {
  if (Y.n_rows < X.n_rows) {
    tm_stop("fLP_cpp: Y must have at least as many rows as X.");
  }
  if (Y.n_cols == 0) {
    tm_stop("fLP_cpp: Y must have at least one column.");
  }
  if (X.n_cols == 0) {
    tm_stop("fLP_cpp: X must have at least one column.");
  }
  if (H < 0) {
    tm_stop("fLP_cpp: H must be non-negative.");
  }
  if (conf_level <= 0.0 || conf_level >= 1.0) {
    tm_stop("fLP_cpp: conf_level must be in (0, 1).");
  }
  if (nw_lags_base < 0) {
    tm_stop("fLP_cpp: nw_lags_base must be non-negative.");
  }
  // Boundary safety for direct callers. NA in Y marks an unobserved
  // outcome and is handled by the horizon samples; +Inf / -Inf are errors.
  if (!X.is_finite())
    tm_stop("fLP_cpp: X must be finite (no NA/NaN/Inf).");
  if (Y.has_inf())
    tm_stop("fLP_cpp: Y must not contain Inf (NA marks a missing outcome).");
}

void fLPCheckYpre_cpp(const arma::mat& Y_pre) {
  if (Y_pre.has_inf())
    tm_stop("fLP_cpp: Y_pre must not contain Inf.");
}

void fLPCheckRank_cpp(const LPResult& res) {
  if (res.rank_deficient) {
    tm_stop(
      "fLP_cpp: the regressor matrix [1, X] is rank deficient at horizon %d. "
      "The shock coefficient is not identified and its HAC standard error "
      "has no interpretation. Drop collinear columns from X (check for "
      "duplicated lags, a constant column, or a dummy set that sums to 1).",
      res.rank_fail_h);
  }
}
