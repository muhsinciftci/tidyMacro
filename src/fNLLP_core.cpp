// -----------------------------------------------------------------------
// fNLLP.cpp — Nonlinear and state-dependent Local Projections (C++ engine)
//
//   sign  : y_{t+h} = a_h + b+_h max(s_t,0) + b-_h min(s_t,0) + g_h' x_t + u
//   cubic : y_{t+h} = a_h + b1_h s_t + b3_h s_t^3 + g_h' x_t + u
//   state : y_{t+h} = M_t (aH_h + bH_h s_t + gH_h' x_t)
//                   + (1-M_t)(aL_h + bL_h s_t + gL_h' x_t) + d_h' c_t + u
//
//   x_t are the RHS terms of the formula, c_t the terms declared common
//   (state design only). Cumulative LHS: y_{t+h} - y_{t-1}.
//
//   Newey-West HAC — full sandwich, same estimator and bandwidth as fLP:
//     V_h = (X'X)^{-1} G (X'X)^{-1}
//     G   = Gamma_0 + sum_{a=1..nwL} w_a (Gamma_a + Gamma_a'),
//     w_a = (nwL + 1 - a) / (nwL + 1)
//
//   Horizon loop is parallelized with OpenMP (each horizon is independent).
//
// Author: Dr. Muhsin Ciftci
// -----------------------------------------------------------------------

#define ARMA_DONT_USE_OPENMP

#include "fNLLP_core.h"
#include "omp_threads.h"
#include "se_newey_west.h"
#include "lp_sample.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>

using namespace arma;

// =======================================================================
// Design matrix
// =======================================================================

arma::mat fNLLPDesign_cpp(
    const arma::mat&  X,
    int               shock_col,
    int               specification,
    const arma::vec&  state,
    const arma::uvec& common_cols,
    int&              c1,
    int&              c2
) {
  const int T = static_cast<int>(X.n_rows);
  const int k = static_cast<int>(X.n_cols);
  const arma::vec s = X.col(shock_col);

  // ---- sign / cubic: [1, X] with the shock column replaced by two -------
  if (specification == 0 || specification == 1) {
    arma::mat D(T, k + 2);
    D.col(0).ones();
    int j = 1;
    for (int c = 0; c < k; ++c) {
      if (c == shock_col) {
        if (specification == 0) {
          D.col(j)     = arma::clamp(s, 0.0, arma::datum::inf);
          D.col(j + 1) = arma::clamp(s, -arma::datum::inf, 0.0);
        } else {
          D.col(j)     = s;
          D.col(j + 1) = arma::pow(s, 3);
        }
        c1 = j;
        c2 = j + 1;
        j += 2;
      } else {
        D.col(j++) = X.col(c);
      }
    }
    return D;
  }

  // ---- state: [M, M*X_nc, (1-M), (1-M)*X_nc, X_c] ------------------------
  std::vector<char> is_common(k, 0);
  for (arma::uword i = 0; i < common_cols.n_elem; ++i) is_common[common_cols(i)] = 1;

  std::vector<int> nc;
  nc.reserve(k);
  for (int c = 0; c < k; ++c) if (!is_common[c]) nc.push_back(c);

  const int knc = static_cast<int>(nc.size());
  const int kc  = k - knc;
  const int kb  = 1 + knc;                       // columns per regime block

  const arma::vec lo = 1.0 - state;
  arma::mat D(T, 2 * kb + kc);
  D.col(0)  = state;
  D.col(kb) = lo;
  for (int i = 0; i < knc; ++i) {
    D.col(1 + i)      = state % X.col(nc[i]);
    D.col(kb + 1 + i) = lo % X.col(nc[i]);
    if (nc[i] == shock_col) {
      c1 = 1 + i;
      c2 = kb + 1 + i;
    }
  }
  int j = 2 * kb;
  for (int c = 0; c < k; ++c) if (is_common[c]) D.col(j++) = X.col(c);

  return D;
}

// =======================================================================
// Helpers
// =======================================================================

namespace {

// (X'X)^{-1} from X'X by Cholesky of the column-equilibrated matrix
// A = S X'X S, S = diag(1/sqrt(diag(X'X))). Equilibration makes the test
// scale-free (a trend next to a shock does not trigger it). Returns false
// when A is not numerically positive definite or rcond(A) < 1e-8, i.e.
// when normal equations could lose more than ~8 digits; the caller then
// uses the QR path, which also detects rank deficiency.
bool inv_xpx_chol(const arma::mat& XtX, arma::mat& out) {
  const arma::vec d = XtX.diag();
  if (!d.is_finite() || d.min() <= 0.0) return false;
  const arma::vec s  = 1.0 / arma::sqrt(d);
  const arma::mat SS = s * s.t();
  const arma::mat A  = XtX % SS;
  arma::mat L;
  if (!arma::chol(L, A, "lower")) return false;
  if (arma::rcond(A) < 1e-8) return false;
  const arma::mat Linv = arma::inv(arma::trimatl(L));
  out = (Linv.t() * Linv) % SS;
  return true;
}

// Least-squares solver for one design X, reused for every Y regressed on X.
//   Cholesky : beta = (X'X)^{-1} X'Y, (X'X)^{-1} from inv_xpx_chol.
//   QR       : when the Cholesky test fails. On the column-normalised design
//              Xs = X C^{-1}, C = diag(||x_j||), Xs = Q R:
//                beta      = C^{-1} R^{-1} Q'Y
//                (X'X)^{-1} = C^{-1} R^{-1} R^{-T} C^{-1}.
//              Normalising makes the rank test independent of the units of
//              the regressors; rank is judged from the singular values of the
//              kd x kd factor R. X'X is never formed on this path.
struct LSSolver {
  bool      qr = false;
  bool      ok = false;   // false: X is numerically rank deficient
  arma::mat inv;          // (X'X)^{-1}
  arma::mat Q, Rinv;      // QR path only
  arma::vec c;            // QR path only: column norms of X

  arma::mat beta(const arma::mat& X, const arma::mat& Y) const {
    if (!qr) return inv * (X.t() * Y);
    arma::mat b = Rinv * (Q.t() * Y);
    b.each_col() /= c;
    return b;
  }
};

LSSolver make_solver(const arma::mat& X, const arma::mat& XtX) {
  LSSolver S;
  if (inv_xpx_chol(XtX, S.inv)) {
    S.ok = true;
    return S;
  }
  S.qr = true;
  S.c  = arma::sqrt(arma::sum(arma::square(X), 0)).t();
  if (!S.c.is_finite() || S.c.min() <= 0.0) return S;     // zero column
  arma::mat Xs = X;
  Xs.each_row() /= S.c.t();
  arma::mat R;
  if (!arma::qr_econ(S.Q, R, Xs)) return S;
  const arma::vec sv = arma::svd(R);
  if (sv.min() <= sv.max() * std::max(X.n_rows, X.n_cols) * arma::datum::eps)
    return S;
  S.Rinv = arma::inv(arma::trimatu(R));
  S.inv  = (S.Rinv * S.Rinv.t()) / (S.c * S.c.t());
  S.ok   = true;
  return S;
}

} // namespace

// =======================================================================
// Internal C++ implementation
// =======================================================================

NLLPResult fNLLP_internal(
    const arma::mat&  Y,
    const arma::mat&  X,
    int               H,
    int               shock_col,
    int               specification,
    const arma::vec&  state,
    const arma::uvec& common_cols,
    int               nw_lags_base,
    bool              store_full,
    bool              cumulative,
    bool              balanced,
    int               n_threads,
    int               nw_offset,
    bool              verbose,
    const arma::mat&  Y_pre,
    bool              nw_prewhite
) {
  // ---------- dimensions -----------------------------------------------
  const int T  = static_cast<int>(X.n_rows);
  const int TY = static_cast<int>(Y.n_rows);
  const int ny = static_cast<int>(Y.n_cols);

  if (specification < 0 || specification > 2)
    tm_stop("fNLLP: specification must be 0 (sign), 1 (cubic) or 2 (state).");
  if (shock_col < 0 || shock_col >= static_cast<int>(X.n_cols))
    tm_stop("fNLLP: shock_col must index a column of X.");
  if (balanced) {
    if (TY < T + H)
      tm_stop("fNLLP: balanced = TRUE needs nrow(Y) >= nrow(X) + H.");
  } else if (TY < T) {
    tm_stop("fNLLP: Y must have at least as many rows as X.");
  }
  if (specification == 2) {
    if (static_cast<int>(state.n_elem) != T)
      tm_stop("fNLLP: state must have nrow(X) elements.");
    for (arma::uword i = 0; i < common_cols.n_elem; ++i) {
      if (static_cast<int>(common_cols(i)) >= static_cast<int>(X.n_cols))
        tm_stop("fNLLP: common_cols must index columns of X.");
      if (static_cast<int>(common_cols(i)) == shock_col)
        tm_stop("fNLLP: the shock cannot be a common column.");
    }
  }

  // ---------- design (built once, sliced per horizon) -------------------
  int c1 = -1, c2 = -1;
  const arma::mat D  = fNLLPDesign_cpp(X, shock_col, specification, state,
                                       common_cols, c1, c2);
  const int       kd = static_cast<int>(D.n_cols);

  // ---------- cumulative long-difference base ---------------------------
  if (cumulative && Y_pre.n_rows > 0 &&
      (Y_pre.n_rows != 1 || static_cast<int>(Y_pre.n_cols) != ny)) {
    tm_stop("fNLLP: Y_pre must be a 1 x ncol(Y) matrix, or empty.");
  }
  const bool has_pre = cumulative && (Y_pre.n_rows == 1);

  // ---------- samples ----------------------------------------------------
  // balanced  : rows t0..T-1 of X at every horizon and for every outcome
  //             (t0 = 1 when a cumulative LP has no base for row 0).
  // shrinking : per horizon and outcome, the rows whose y_{t+h} (and
  //             y_{t-1} when cumulative) is observed (lp_sample.h).
  LPSamples smp;
  if (balanced) {
    const int t0 = (cumulative && !has_pre) ? 1 : 0;
    if (T - t0 <= kd)
      tm_stop("fNLLP: not enough observations for the largest horizon.");
    smp.lo.set_size(H + 1, ny);   smp.lo.fill(t0);
    smp.hi.set_size(H + 1, ny);   smp.hi.fill(T - 1);
    smp.nobs.set_size(H + 1, ny); smp.nobs.fill(T - t0);
  } else {
    smp = lp_horizon_samples_cpp(Y, Y_pre, T, H, cumulative, "fNLLP");
    for (int h = 0; h <= H; h++) {
      for (int j = 0; j < ny; j++) {
        if (smp.nobs(h, j) <= kd)
          tm_stop("fNLLP: not enough observations for outcome column %d "
                     "at horizon %d (%d rows for %d design columns).",
                     j + 1, h, smp.nobs(h, j), kd);
      }
    }
  }

  arma::mat Ylag;
  if (cumulative) {
    Ylag.set_size(T, ny);
    if (has_pre) Ylag.row(0) = Y_pre.row(0);
    else         Ylag.row(0).fill(arma::datum::nan);
    if (T > 1) Ylag.rows(1, T - 1) = Y.rows(0, T - 2);
  }

  // ---------- X'X and solvers, before the parallel loop ----------------
  // How the samples vary decides how much is shared across horizons:
  //   constant : one sample for every horizon and outcome (balanced, or
  //              outcomes observed H rows past the regressors). The design
  //              rows, the solver (Cholesky or QR) and the projection columns
  //              are built once here and shared by every horizon.
  //   fixed_lo : one sample per horizon for all outcomes, starting at the
  //              same row; it ends at hi_h, which falls with h. X'X starts
  //              from the smallest sample (h = H) and adds one row outer
  //              product per row gained, so no horizon re-forms X'X from
  //              scratch. Each horizon builds its solver inside the loop.
  //   otherwise: X'X of each outcome group is formed inside the loop.
  bool same_cols = true, fixed_lo = true, constant = true;
  for (int h = 0; h <= H; h++) {
    for (int j = 1; j < ny; j++)
      if (smp.lo(h, j) != smp.lo(h, 0) || smp.hi(h, j) != smp.hi(h, 0))
        same_cols = false;
    if (smp.lo(h, 0) != smp.lo(0, 0)) fixed_lo = false;
    if (smp.hi(h, 0) != smp.hi(0, 0)) constant = false;
  }
  fixed_lo = fixed_lo && same_cols;
  constant = constant && fixed_lo;

  const arma::uvec tgt = {static_cast<arma::uword>(c1), static_cast<arma::uword>(c2)};
  std::vector<arma::mat> XtX;                    // fixed_lo: X'X per horizon
  arma::mat Xb;                                  // constant: design rows
  LSSolver  Sb;                                  // constant: solver
  arma::mat Pb;                                  // constant: projection columns
  if (constant) {
    Xb = D.rows(smp.lo(0, 0), smp.hi(0, 0));
    Sb = make_solver(Xb, Xb.t() * Xb);
    if (Sb.ok) Pb = store_full ? arma::mat(Xb * Sb.inv) : arma::mat(Xb * Sb.inv.cols(tgt));
  } else if (fixed_lo) {
    XtX.resize(H + 1);
    const arma::mat Dh = D.rows(smp.lo(H, 0), smp.hi(H, 0));
    XtX[H] = Dh.t() * Dh;
    for (int h = H - 1; h >= 0; --h) {
      XtX[h] = XtX[h + 1];
      for (int r = smp.hi(h + 1, 0) + 1; r <= smp.hi(h, 0); ++r) {
        const arma::rowvec x = D.row(r);
        XtX[h] += x.t() * x;
      }
    }
  }

  // ---------- output storage -------------------------------------------
  NLLPResult out;
  out.irfs.zeros(H + 1, ny, 2);
  out.irfs_se.zeros(H + 1, ny, 2);
  out.irfs_cov.zeros(H + 1, ny);
  out.diff.zeros(H + 1, ny);
  out.diff_se.zeros(H + 1, ny);
  out.nobs = smp.nobs;
  if (store_full) {
    out.betas.resize(H + 1);
    out.ses.resize(H + 1);
  }

  std::vector<char> rank_ok(H + 1, 1);

  // ---------- threading setup ------------------------------------------
  int actual_threads = 1;
#ifdef _OPENMP
  actual_threads = fResolveThreads_cpp(n_threads);
  actual_threads = std::min(actual_threads, H + 1);
  if (verbose) {
    tm_printf("fNLLP: using %d thread(s) for parallel horizon loop...\n",
            actual_threads);
  }
#else
  (void) n_threads;
  if (verbose) {
    tm_printf("fNLLP: OpenMP not available. Running single-threaded.\n");
  }
#endif

  // ---------- horizon loop (parallel over h) ---------------------------
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(actual_threads)
#endif
  for (int h = 0; h <= H; h++) {

    arma::mat Beta_h, Se_h;
    if (store_full) {
      Beta_h.set_size(kd, ny);
      Se_h.set_size(kd, ny);
    }

    // Outcomes with the same sample share the design and its solver.
    for (const LPGroup& grp : lp_groups_cpp(smp, h)) {

      // ---- align data: regressors at t, outcome at t + h ---------------
      const int lo = grp.lo, hi = grp.hi;
      arma::mat Yh = lp_block_cpp(Y, lo + h, hi + h, grp.cols);
      if (cumulative) Yh -= lp_block_cpp(Ylag, lo, hi, grp.cols);
      const int Th = static_cast<int>(Yh.n_rows);

      // ---- design, solver and projection: shared when constant ----------
      arma::mat Xloc, Ploc;
      LSSolver  Sloc;
      const arma::mat* Xp = &Xb;
      const LSSolver*  S  = &Sb;
      const arma::mat* Pp = &Pb;
      if (!constant) {
        Xloc = D.rows(lo, hi);
        Sloc = make_solver(Xloc, fixed_lo ? XtX[h] : arma::mat(Xloc.t() * Xloc));
        Xp = &Xloc;
        S  = &Sloc;
      }
      if (!S->ok) {                  // not identified: the wrapper stops anyway
        rank_ok[h] = 0;
        continue;
      }
      if (!constant) {
        Ploc = store_full ? arma::mat(Xloc * Sloc.inv) : arma::mat(Xloc * Sloc.inv.cols(tgt));
        Pp = &Ploc;
      }
      const arma::mat& Xreg = *Xp;
      const arma::mat& P    = *Pp;

      // ---- OLS for all equations of the group ---------------------------
      const arma::mat Beta = S->beta(Xreg, Yh);              // kd x ng
      const arma::mat U    = Yh - Xreg * Beta;               // Th x ng

      const int nwL = std::min(std::max(nw_lags_base + h + nw_offset, 0), Th - 1);

      // ---- Newey-West HAC in projected form ------------------------------
      // With P = X (X'X)^{-1}, V(j,j') = sum_a w_a sum_t a_j(t) a_j'(t-a)
      // where a_j(t) = u_t P(t,j). Only the columns that are reported are
      // formed: c1 and c2 on the fast path, every column for store_full.
      // P = X (X'X)^{-1}: all kd columns for store_full, else only c1, c2.
      const arma::uword j1 = store_full ? static_cast<arma::uword>(c1) : 0;
      const arma::uword j2 = store_full ? static_cast<arma::uword>(c2) : 1;
      arma::vec a1(Th), a2(Th), aj(Th);

      for (arma::uword m = 0; m < grp.cols.n_elem; m++) {
        const int eq = static_cast<int>(grp.cols(m));
        const arma::vec u = U.col(m);
        double v11, v22, v12;

        if (nw_prewhite) {
          // Prewhitening acts on the whole score vector g_t = x_t u_t, so the
          // full sandwich (X'X)^{-1} G (X'X)^{-1} is formed.
          arma::mat g = Xreg;
          g.each_col() %= u;
          const arma::mat V = S->inv * se_newey_west_cpp(g, nwL, true) * S->inv;
          v11 = V(c1, c1);
          v22 = V(c2, c2);
          v12 = V(c1, c2);
          if (store_full)
            for (int j = 0; j < kd; j++)
              Se_h(j, eq) = std::sqrt(std::max(0.0, V(j, j)));
        } else {
          a1 = u % P.col(j1);
          a2 = u % P.col(j2);
          se_newey_west_lrv2_cpp(a1.memptr(), a2.memptr(), Th, nwL, v11, v22, v12);

          if (store_full) {
            for (int j = 0; j < kd; j++) {
              double vj;
              if (j == c1)      vj = v11;
              else if (j == c2) vj = v22;
              else {
                aj = u % P.col(j);
                vj = se_newey_west_lrv_cpp(aj.memptr(), Th, nwL);
              }
              Se_h(j, eq) = std::sqrt(std::max(0.0, vj));
            }
          }
        }

        out.irfs(h, eq, 0)    = Beta(c1, m);
        out.irfs(h, eq, 1)    = Beta(c2, m);
        out.irfs_se(h, eq, 0) = std::sqrt(std::max(0.0, v11));
        out.irfs_se(h, eq, 1) = std::sqrt(std::max(0.0, v22));
        out.irfs_cov(h, eq)   = v12;
        if (specification == 1) {
          out.diff(h, eq)    = arma::datum::nan;
          out.diff_se(h, eq) = arma::datum::nan;
        } else {
          out.diff(h, eq)    = Beta(c1, m) - Beta(c2, m);
          out.diff_se(h, eq) = std::sqrt(std::max(0.0, v11 + v22 - 2.0 * v12));
        }
        if (store_full) Beta_h.col(eq) = Beta.col(m);
      }

    } // end group loop

    if (store_full) {
      out.betas[h] = Beta_h;
      out.ses[h]   = Se_h;
    }

  } // end horizon loop

  for (int h = 0; h <= H; h++) {
    if (!rank_ok[h]) {
      out.rank_deficient = true;
      out.rank_fail_h    = h;
      break;
    }
  }

  return out;
}

// fNLLP_cpp(): checks (R messages), engine and rank stop; common_cols
// 0-based. Y_pre: nullptr = not supplied.
NLLPResult fNLLPChecked_cpp(
    const arma::mat& Y, const arma::mat& X, int H, int shock_col, int specification,
    const arma::vec& state, const std::vector<int>& common_cols, int nw_lags_base,
    bool store_full, bool cumulative, bool balanced, int n_threads, int nw_offset,
    bool verbose, const arma::mat* Y_pre, bool nw_prewhite) {

  if (Y.n_cols == 0) tm_stop("fNLLP_cpp: Y must have at least one column.");
  if (X.n_cols == 0) tm_stop("fNLLP_cpp: X must have at least one column.");
  if (H < 0)         tm_stop("fNLLP_cpp: H must be non-negative.");
  if (nw_lags_base < 0)
    tm_stop("fNLLP_cpp: nw_lags_base must be non-negative.");
  // NA in Y marks an unobserved outcome on the shrinking path (horizon
  // samples, lp_sample.h); the balanced path reads fixed rows and needs a
  // fully observed outcome. Inf is an error everywhere.
  if (!X.is_finite())
    tm_stop("fNLLP_cpp: X must be finite (no NA/NaN/Inf).");
  if (balanced ? !Y.is_finite() : Y.has_inf())
    tm_stop(balanced
               ? "fNLLP_cpp: with balanced = TRUE, Y must be finite (no NA/NaN/Inf)."
               : "fNLLP_cpp: Y must not contain Inf (NA marks a missing outcome).");
  if (specification == 2 && !state.is_finite())
    tm_stop("fNLLP_cpp: state must be finite (no NA/NaN/Inf).");

  arma::uvec common(common_cols.size());
  for (int i = 0; i < static_cast<int>(common_cols.size()); ++i) {
    if (common_cols[i] < 0)   // NA_INTEGER is INT_MIN
      tm_stop("fNLLP_cpp: common_cols must be non-negative (0-indexed).");
    common(i) = static_cast<arma::uword>(common_cols[i]);
  }

  arma::mat Y_pre_mat;
  if (Y_pre) {
    Y_pre_mat = *Y_pre;
    if (balanced ? !Y_pre_mat.is_finite() : Y_pre_mat.has_inf())
      tm_stop("fNLLP_cpp: Y_pre must not contain Inf (or NA with balanced = TRUE).");
  }

  NLLPResult res = fNLLP_internal(Y, X, H, shock_col, specification, state,
                                  common, nw_lags_base, store_full, cumulative,
                                  balanced, n_threads, nw_offset, verbose,
                                  Y_pre_mat, nw_prewhite);

  if (res.rank_deficient) {
    tm_stop(
      "fNLLP_cpp: the regression design is rank deficient at horizon %d. "
      "The shock coefficients are not identified. Drop collinear columns "
      "(in the state design the intercept is already split into the state "
      "and one minus the state, so do not add a constant-like column).",
      res.rank_fail_h);
  }

  return res;
}
