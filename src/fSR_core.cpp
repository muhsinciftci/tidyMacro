#define ARMA_DONT_USE_OPENMP

// Bayesian sign- and narrative-restriction inference for SVARs.
// Port of SR.m from Cesa-Bianchi's VAR Toolbox 4.0, restructured so that the
// accepted draws are produced in parallel.
//
// The toolbox runs one sequential while-loop that keeps drawing until `ndraws`
// rotations have been accepted.  Here each accepted draw is a slot with its own
// deterministic RNG stream, so slots are independent, the loop parallelises
// cleanly, and the output does not depend on the number of threads.

#include "fSR_core.h"
#include "fWoldIRF_core.h"
#include "fSignRestrictions_core.h"
#include "rng_tidymacro.h"
#include "omp_threads.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>
#include <vector>
#include <limits>

namespace {

// Linear-interpolated percentile, matching the convention already used by the
// bootstrap routines in this package.  `v` is reordered in place.
double nth_pct(std::vector<double>& v, double pct) {
    const int n = static_cast<int>(v.size());
    if (n == 1) return v[0];
    const double raw = (pct / 100.0) * (n - 1);
    const int    lo  = static_cast<int>(raw);
    const double frac = raw - lo;
    std::nth_element(v.begin(), v.begin() + lo, v.end());
    const double lo_val = v[lo];
    if (frac < 1e-12 || lo + 1 >= n) return lo_val;
    return lo_val * (1.0 - frac) +
           *std::min_element(v.begin() + lo + 1, v.end()) * frac;
}

// Weighted percentile used when ADRR importance weights are switched on.
// The i-th smallest draw sits at the midpoint of its weight cell,
// c_i = W_{i-1} + w_i / 2, and positions are rescaled so that the smallest
// draw is the 0th and the largest the 100th percentile; values in between are
// interpolated linearly. With equal weights this is exactly the type-7 rule of
// nth_pct, so weighted and unweighted bands agree when the weights do.
// `idx` must order `v` ascending.
double nth_pct_w(const std::vector<double>& v, const std::vector<double>& w,
                 const std::vector<int>& idx, double pct) {
    const int n = static_cast<int>(v.size());
    if (n == 1) return v[idx[0]];
    double total = 0.0;
    for (int i = 0; i < n; ++i) total += w[idx[i]];
    const double c_first = 0.5 * w[idx[0]];
    const double c_last  = total - 0.5 * w[idx[n - 1]];
    if (!(c_last > c_first)) return v[idx[n / 2]];   // degenerate weights

    const double target = c_first + (pct / 100.0) * (c_last - c_first);
    double cum = 0.0, c_prev = c_first;
    for (int i = 0; i < n; ++i) {
        const double c = cum + 0.5 * w[idx[i]];
        if (c >= target) {
            if (i == 0 || !(c > c_prev)) return v[idx[i]];
            const double frac = (target - c_prev) / (c - c_prev);
            const double prev = v[idx[i - 1]];
            return prev + frac * (v[idx[i]] - prev);
        }
        c_prev = c;
        cum   += w[idx[i]];
    }
    return v[idx[n - 1]];
}

// Structural IRFs and the implied FEVD for one impact matrix.
// irf(i, j, h) = (Psi_h B)(i, j); vd(i, j, h) is the share of the h-step
// forecast error variance of variable i explained by shock j.
void ir_and_vd(const arma::cube& wold, const arma::mat& B, int nsteps,
               arma::cube& irf, arma::cube& vd, arma::mat& cum_sq,
               bool want_vd) {

    const arma::uword N = B.n_rows;
    if (irf.n_slices != static_cast<arma::uword>(nsteps)) irf.set_size(N, N, nsteps);

    for (int h = 0; h < nsteps; ++h) irf.slice(h) = wold.slice(h) * B;

    if (!want_vd) return;
    if (vd.n_slices != static_cast<arma::uword>(nsteps)) vd.set_size(N, N, nsteps);
    cum_sq.zeros(N, N);

    for (int h = 0; h < nsteps; ++h) {
        cum_sq += arma::square(irf.slice(h));
        for (arma::uword i = 0; i < N; ++i) {
            double tot = 0.0;
            for (arma::uword j = 0; j < N; ++j) tot += cum_sq(i, j);
            if (tot > 1e-15) {
                for (arma::uword j = 0; j < N; ++j) vd(i, j, h) = cum_sq(i, j) / tot;
            } else {
                for (arma::uword j = 0; j < N; ++j) vd(i, j, h) = 1.0 / static_cast<double>(N);
            }
        }
    }
}

} // namespace


SRResult fSR_core_cpp(const arma::mat& y, int p, int c, const arma::mat& SIGN,
                      int nsteps, int ndraws, int sr_hor, int sr_rot,
                      int max_post_draws, double conf, int inference,
                      const arma::mat* Bfix,
                      const arma::uvec& narr_sign_shock,
                      const arma::uvec& narr_sign_period,
                      const arma::vec&  narr_sign_sign,
                      const arma::uvec& narr_dom_shock,
                      const arma::uvec& narr_dom_period,
                      const arma::uvec& narr_dom_var,
                      int narr_weight_mc, bool resid_from_draw,
                      const arma::mat* exog, int n_threads, int seed, bool verbose,
                      const arma::vec* bands_conf, const VARResult* fitted_var,
                      const SRAllocator& alloc) {


    // ---- 0. validation ------------------------------------------------
    if (nsteps < 1)          tm_stop("nsteps must be at least 1.");
    if (ndraws < 1)          tm_stop("ndraws must be at least 1.");
    if (sr_hor < 1)          tm_stop("sr_hor must be at least 1.");
    if (sr_rot < 1)          tm_stop("sr_rot must be at least 1.");
    if (max_post_draws < 1)  tm_stop("max_post_draws must be at least 1.");
    if (conf <= 0.0 || conf >= 100.0) tm_stop("conf must lie strictly between 0 and 100.");
    if (inference != 0 && inference != 1) tm_stop("inference must be 0 or 1.");
    if (p < 1 || (c != 0 && c != 1) || y.n_cols < 1 ||
        y.n_rows <= static_cast<arma::uword>(p))
        tm_stop("Invalid VAR dimensions, lag order or intercept.");
    if (!std::isfinite(conf)) tm_stop("conf must be finite.");
    if (!SIGN.is_finite() || arma::any(arma::vectorise((SIGN != -1.0) % (SIGN != 0.0) % (SIGN != 1.0))))
        tm_stop("SIGN must contain only -1, 0 or 1.");
    arma::vec levels = bands_conf ? *bands_conf : arma::vec{conf};
    if (levels.is_empty() || !levels.is_finite() || arma::any(levels <= 0.0) ||
        arma::any(levels >= 100.0)) tm_stop("Invalid band coverage levels.");
    if (levels(0) != conf) tm_stop("The first bands_conf level must equal conf.");
    if (!y.is_finite())      tm_stop("y contains non-finite values.");

    const arma::uword N = y.n_cols;
    if (SIGN.n_rows != N) tm_stop("SIGN must have one row per variable.");

    arma::mat exog_mat;
    if (exog) exog_mat = *exog;

    arma::mat Bfix_mat;
    if (Bfix) Bfix_mat = *Bfix;
    const int n_fixed = static_cast<int>(Bfix_mat.n_cols);
    if (n_fixed > 0 && Bfix_mat.n_rows != N) {
        tm_stop("Bfix must have one row per variable.");
    }
    if (static_cast<int>(SIGN.n_cols) + n_fixed != static_cast<int>(N)) {
        tm_stop("SIGN must have N - ncol(Bfix) = %d columns, but has %d.",
                   static_cast<int>(N) - n_fixed, static_cast<int>(SIGN.n_cols));
    }

    // ---- 1. OLS VAR and posterior factorisation -----------------------
    if ((exog != nullptr) && (exog_mat.n_rows != y.n_rows || !exog_mat.is_finite()))
        tm_stop("exog must be finite and have nrow(y) rows.");
    if (y.n_rows - p <= N * p + c + exog_mat.n_cols)
        tm_stop("Too few observations for the VAR coefficients.");
    VARResult var_ols;
    if (fitted_var) {
        var_ols.beta = fitted_var->beta;
        var_ols.residuals = fitted_var->residuals;
        var_ols.sigma = fitted_var->sigma;
        var_ols.p = p; var_ols.c = c; var_ols.n_exog = exog_mat.n_cols;
        if (var_ols.beta.n_rows != N*p+c+exog_mat.n_cols || var_ols.beta.n_cols != N ||
            var_ols.residuals.n_rows != y.n_rows-p || var_ols.residuals.n_cols != N ||
            var_ols.sigma.n_rows != N || var_ols.sigma.n_cols != N ||
            !var_ols.beta.is_finite() || !var_ols.residuals.is_finite() || !var_ols.sigma.is_finite())
            tm_stop("fitted_var has incompatible dimensions or non-finite values.");
    } else {
        var_ols = (exog != nullptr) ? fVAR_cpp(y, p, c, exog_mat)
                                  : fVAR_cpp(y, p, c, static_cast<const arma::mat*>(nullptr));
    }
    arma::mat Y, X;
    fVARDesign_cpp(y, p, c, exog_mat, Y, X);

    const int nobs      = static_cast<int>(X.n_rows);
    const int k         = static_cast<int>(X.n_cols);
    const int H_wold    = std::max(nsteps, sr_hor);

    NIWPosterior post;
    if (inference == 1) {
        post = fNIWPosteriorPrep_cpp(var_ols.beta, var_ols.sigma, X.t() * X, nobs);
    }

    // ---- 2. narrative restrictions ------------------------------------
    NarrativeRestrictions narr = fNarrativePrep_cpp(
        narr_sign_shock, narr_sign_period, narr_sign_sign,
        narr_dom_shock, narr_dom_period, narr_dom_var,
        N, static_cast<arma::uword>(nobs));
    const bool use_weights = narr.active && narr_weight_mc > 0;

    // Wold multipliers are draw-invariant when the coefficients are held at OLS.
    arma::cube wold_fixed;
    if (inference == 0) {
        wold_fixed = fWoldIRF_cpp(var_ols, H_wold - 1).irfwold;

        // Every draw then shares the OLS covariance, so one infeasibility
        // certificate rules out the whole run; stop before spending
        // ndraws * max_post_draws * sr_rot rotations on it.
        tidymacro::RNG rng0(static_cast<std::uint64_t>(seed));
        SignRotScratch probe;
        arma::mat B0;
        int n0 = 0;
        try {
            fSignRotationPrep_cpp(var_ols.sigma, Bfix_mat, rng0, probe);
            fSignRotation_cpp(SIGN, wold_fixed, sr_hor, 1, n_fixed, rng0, probe, B0, n0);
        } catch (const std::exception& e) {
            tm_stop(e.what());
        }
        if (probe.infeasible)
            tm_stop("The impact sign restrictions cannot hold at the OLS estimate: "
                       "no direction in the free columns satisfies them (linear-"
                       "infeasibility certificate). With inference = 0 every draw "
                       "shares this covariance, so more rotations cannot help.");
    }

    // ---- 4. storage ---------------------------------------------------
    const double size_needed = static_cast<double>(N) * N * nsteps;
    if (size_needed > std::numeric_limits<int>::max())
        tm_stop("Requested horizon exceeds the matrix dimension limit.");
    const int slice_sz = static_cast<int>(size_needed);
    // The host may own these buffers (R: two NumericMatrix objects): workers
    // write through Armadillo views, and returning stored draws does not
    // create a second copy of the two largest arrays. Without an allocator
    // the result owns them.
    SRResult out;
    out.slice_sz = slice_sz;
    double* ir_mem = nullptr;
    double* vd_mem = nullptr;
    if (alloc) alloc(slice_sz, ndraws, ir_mem, vd_mem);
    if (ir_mem && vd_mem) {
        out.IRall = arma::mat(ir_mem, slice_sz, ndraws, false, true);
        out.VDall = arma::mat(vd_mem, slice_sz, ndraws, false, true);
    } else {
        out.IRall.set_size(slice_sz, ndraws);
        out.VDall.set_size(slice_sz, ndraws);
    }
    arma::mat& IRall = out.IRall;
    arma::mat& VDall = out.VDall;
    arma::cube Ball(N, N, ndraws, arma::fill::zeros);
    arma::cube beta_all(k, N, ndraws, arma::fill::zeros);
    arma::vec  weights(ndraws, arma::fill::ones);
    arma::ivec n_tried_v(ndraws, arma::fill::zeros);
    std::vector<char> slot_ok(ndraws, 0);
    std::vector<std::string> slot_error(ndraws);

    int actual_threads = 1;
#ifdef _OPENMP
    actual_threads = fResolveThreads_cpp(n_threads);
    actual_threads = std::max(1, std::min(actual_threads, ndraws));
    if (verbose) tm_printf("Using %d thread(s) for sign-restriction draws...\n",
                             actual_threads);
#else
    if (verbose) tm_printf("OpenMP not available. Running single-threaded.\n");
#endif

    double total_rot = 0.0, total_param = 0.0, total_ruled = 0.0;

    // ---- 5. draw loop -------------------------------------------------
#ifdef _OPENMP
#pragma omp parallel num_threads(actual_threads) \
    reduction(+ : total_rot, total_param, total_ruled)
#endif
    {
        NIWScratch     niw_scr;
        SignRotScratch rot_scr;
        NarrativeScratch narr_scr;
        arma::mat G, sigma_d, beta_d, B, resid_draw, cum_sq, E_mc;
        arma::cube wold_local, irf, vd;

#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
        for (int d = 0; d < ndraws; ++d) {
        // Each slot owns its stream; scratch is reused by the worker.
        tidymacro::RNG rng(static_cast<std::uint64_t>(seed) * 1000003ULL +
                           static_cast<std::uint64_t>(d) * 7919ULL + 1ULL);
        beta_d = var_ols.beta;
        sigma_d = var_ols.sigma;
        bool accepted = false;
        try {
        for (int t = 0; t < max_post_draws && !accepted; ++t) {

            const arma::cube* woldp;
            if (inference == 1) {
                fNIWPosteriorDraw_cpp(post, rng, niw_scr, G, sigma_d, beta_d);
                fWoldIRF_into_cpp(beta_d, c, p, sr_hor - 1, wold_local);
                woldp = &wold_local;
            } else {
                woldp = &wold_fixed;
            }

            fSignRotationPrep_cpp(sigma_d, Bfix_mat, rng, rot_scr);

            int n_rot = 0;
            const bool found = fSignRotation_cpp(SIGN, *woldp, sr_hor, sr_rot,
                                                 n_fixed, rng, rot_scr, B, n_rot);
            total_param += 1.0;
            total_rot += static_cast<double>(n_rot);
            n_tried_v(d) += n_rot;
            if (rot_scr.infeasible) total_ruled += 1.0;
            if (!found) continue;

            // The narrative screen follows `resid_from_draw`: the toolbox
            // screens on OLS residuals even when the coefficients have been
            // redrawn.
            if (narr.active && resid_from_draw && inference == 1) {
                resid_draw = Y - X * beta_d;
            }
            const arma::mat& resid_narr =
                (resid_from_draw && inference == 1) ? resid_draw : var_ols.residuals;

            if (narr.active && !fNarrativeCheck_cpp(B, resid_narr, narr, narr_scr)) continue;

            // Only accepted draws need the full reporting horizon.
            if (inference == 1 && nsteps > sr_hor) {
                fWoldIRF_into_cpp(beta_d, c, p, nsteps - 1, wold_local);
            }
            // ---- accepted ---------------------------------------------
            ir_and_vd(*woldp, B, nsteps, irf, vd, cum_sq, true);
            IRall.col(d)      = arma::vectorise(irf);
            VDall.col(d)      = arma::vectorise(vd);
            Ball.slice(d)     = B;
            beta_all.slice(d) = beta_d;
            if (use_weights) {
                weights(d) = fNarrativeWeight_cpp(B, narr, narr_weight_mc, rng, E_mc);
            }
            slot_ok[d] = 1;
            accepted   = true;
        }
        } catch (const std::exception& e) {
            slot_error[d] = e.what();
            slot_ok[d] = 0;
        } catch (...) {
            slot_error[d] = "Unknown numerical error";
            // Numerically degenerate slot: leave it unaccepted and report it
            // through n_failed.  Throwing out of an OpenMP region is not safe.
            slot_ok[d] = 0;
        }
    }

    } // worker scratch

    // ---- 6. drop failed slots -----------------------------------------
    std::vector<arma::uword> keep_v;
    keep_v.reserve(ndraws);
    for (int d = 0; d < ndraws; ++d) if (slot_ok[d]) keep_v.push_back(static_cast<arma::uword>(d));

    const int n_ok = static_cast<int>(keep_v.size());
    int n_errors = 0;
    std::string first_error;
    for (const auto& error : slot_error) if (!error.empty()) {
        if (first_error.empty()) first_error = error;
        ++n_errors;
    }
    if (n_ok == 0 && n_errors > 0)
        tm_stop("No accepted draw; %d slots failed numerically. First error: %s",
                   n_errors, first_error.c_str());
    if (n_ok == 0 && total_ruled > 0.0) {
        tm_stop("No draw satisfied the restrictions. %.0f of %.0f parameter draws "
                   "were certified infeasible at impact: for those covariances no "
                   "direction in the free columns satisfies the sign pattern, and "
                   "raising sr_rot cannot help them.",
                   total_ruled, total_param);
    }
    if (n_ok == 0) {
        tm_stop("No draw satisfied the restrictions. Loosen them, or raise "
                   "sr_rot / max_post_draws.");
    }
    const int n_failed = ndraws - n_ok;

    if (n_failed > 0) {
        const arma::uvec keep(keep_v);
        // Pack successful columns in place; their order is unchanged.
        for (int i = 0; i < n_ok; ++i) {
            if (keep_v[i] != static_cast<arma::uword>(i)) {
                std::copy_n(IRall.colptr(keep_v[i]), slice_sz, IRall.colptr(i));
                std::copy_n(VDall.colptr(keep_v[i]), slice_sz, VDall.colptr(i));
            }
        }

        arma::cube Ball_k(N, N, n_ok, arma::fill::none);
        arma::cube beta_k(k, N, n_ok, arma::fill::none);
        arma::vec  w_k(n_ok);
        arma::ivec t_k(n_ok);
        for (int i = 0; i < n_ok; ++i) {
            Ball_k.slice(i) = Ball.slice(keep_v[i]);
            beta_k.slice(i) = beta_all.slice(keep_v[i]);
            w_k(i)          = weights(keep_v[i]);
            t_k(i)          = n_tried_v(keep_v[i]);
        }
        Ball      = std::move(Ball_k);
        beta_all  = std::move(beta_k);
        weights   = std::move(w_k);
        n_tried_v = std::move(t_k);
    }

    // ---- 7. medians, bands, Fry-Pagan ---------------------------------
    arma::cube IRmed(N, N, nsteps), VDmed(N, N, nsteps);
    std::vector<arma::cube> IRlo(levels.n_elem), IRhi(levels.n_elem),
                            VDlo(levels.n_elem), VDhi(levels.n_elem);
    for (arma::uword l = 0; l < levels.n_elem; ++l) {
        IRlo[l].set_size(N, N, nsteps); IRhi[l].set_size(N, N, nsteps);
        VDlo[l].set_size(N, N, nsteps); VDhi[l].set_size(N, N, nsteps);
    }
    std::vector<double> wv(weights.begin(), weights.end());
#ifdef _OPENMP
#pragma omp parallel num_threads(actual_threads)
#endif
    {
        std::vector<double> values(n_ok);
        std::vector<int> idx(n_ok);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i = 0; i < slice_sz; ++i) {
            for (int which = 0; which < 2; ++which) {
                const arma::mat& draws = which == 0 ? IRall : VDall;
                for (int d = 0; d < n_ok; ++d) values[d] = draws(i, d);
                if (use_weights) {
                    for (int d = 0; d < n_ok; ++d) idx[d] = d;
                    std::sort(idx.begin(), idx.end(),
                              [&](int a, int b) { return values[a] < values[b]; });
                }
                auto percentile = [&](double pct) {
                    return use_weights ? nth_pct_w(values, wv, idx, pct)
                                       : nth_pct(values, pct);
                };
                (which == 0 ? IRmed : VDmed).at(i) = percentile(50.0);
                for (arma::uword l = 0; l < levels.n_elem; ++l) {
                    const double lo = (100.0 - levels(l)) / 2.0;
                    (which == 0 ? IRlo[l] : VDlo[l]).at(i) = percentile(lo);
                    (which == 0 ? IRhi[l] : VDhi[l]).at(i) = percentile(100.0 - lo);
                }
            }
        }
    }

    // Element-wise median of the accepted impact matrices (arma has no
    // cube-wise median reduction).
    arma::mat Bmed(N, N, arma::fill::none);
    {
        std::vector<double> col(Ball.n_slices);
        for (arma::uword j = 0; j < N; ++j) {
            for (arma::uword i = 0; i < N; ++i) {
                for (arma::uword d = 0; d < Ball.n_slices; ++d) col[d] = Ball(i, j, d);
                Bmed(i, j) = nth_pct(col, 50.0);
            }
        }
    }
    double best = arma::datum::inf;
    int    sel  = 0;
    for (int d = 0; d < static_cast<int>(Ball.n_slices); ++d) {
        const double dist = arma::accu(arma::square(Ball.slice(d) - Bmed));
        if (dist < best) { best = dist; sel = d; }
    }

    arma::cube IRfp(N, N, nsteps), VDfp(N, N, nsteps);
    std::copy(IRall.colptr(sel), IRall.colptr(sel) + slice_sz, IRfp.memptr());
    std::copy(VDall.colptr(sel), VDall.colptr(sel) + slice_sz, VDfp.memptr());

    const double accept_rate = (total_rot > 0.0)
                                 ? static_cast<double>(n_ok) / total_rot : 0.0;
    if (verbose) {
        tm_printf("Accepted %d of %d slots; %.0f rotations tried (acceptance %.3f%%).\n",
                    n_ok, ndraws, total_rot, 100.0 * accept_rate);
    }

    out.IRmed = std::move(IRmed);
    out.VDmed = std::move(VDmed);
    out.IRlo = std::move(IRlo);
    out.IRhi = std::move(IRhi);
    out.VDlo = std::move(VDlo);
    out.VDhi = std::move(VDhi);
    out.Bfp = Ball.slice(sel);
    out.Ball = std::move(Ball);
    out.beta_all = std::move(beta_all);
    out.Bmed = std::move(Bmed);
    out.IRfp = std::move(IRfp);
    out.VDfp = std::move(VDfp);
    out.fp_index = sel + 1;
    out.weights = std::move(weights);
    out.n_tried = std::move(n_tried_v);
    out.accept_rate = accept_rate;
    out.ndraws_tried = total_rot;
    out.n_param_draws = total_param;
    out.n_ruled_out = total_ruled;
    out.n_ok = n_ok;
    out.n_failed = n_failed;
    out.n_errors = n_errors;
    out.first_error = first_error;
    out.levels = levels;
    out.var = std::move(var_ols);
    out.N = static_cast<int>(N);
    out.nsteps = nsteps;
    return out;
}
