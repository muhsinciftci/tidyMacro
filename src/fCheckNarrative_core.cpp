#define ARMA_DONT_USE_OPENMP

#include "fCheckNarrative_core.h"
#include <algorithm>
#include <vector>

namespace {

// Position of `p` in the ascending unique-period list.
arma::uword slot_of(const arma::uvec& periods, arma::uword p) {
    const arma::uword* first = periods.memptr();
    const arma::uword* last  = first + periods.n_elem;
    return static_cast<arma::uword>(std::lower_bound(first, last, p) - first);
}

// One restriction set evaluated against a matrix of dated structural shocks
// (column s = shocks at the s-th unique period).
inline bool restrictions_hold(const arma::mat& B,
                              const NarrativeRestrictions& R,
                              const arma::mat& E) {

    for (arma::uword k = 0; k < R.ns_shock.n_elem; ++k) {
        if (R.ns_sign(k) * E(R.ns_shock(k), R.ns_slot(k)) <= 0.0) return false;
    }

    const arma::uword N = B.n_rows;
    for (arma::uword k = 0; k < R.nd_shock.n_elem; ++k) {
        const arma::uword i = R.nd_var(k);
        const arma::uword j = R.nd_shock(k);
        const double*     e = E.colptr(R.nd_slot(k));

        double own = 0.0, others = 0.0;
        for (arma::uword s = 0; s < N; ++s) {
            const double contrib = std::fabs(B(i, s) * e[s]);
            if (s == j) own = contrib; else others += contrib;
        }
        if (own <= others) return false;
    }
    return true;
}

} // namespace

NarrativeRestrictions fNarrativePrep_cpp(const arma::uvec& ns_shock,
                                         const arma::uvec& ns_period,
                                         const arma::vec&  ns_sign,
                                         const arma::uvec& nd_shock,
                                         const arma::uvec& nd_period,
                                         const arma::uvec& nd_var,
                                         arma::uword N,
                                         arma::uword nobs) {

    if (ns_shock.n_elem != ns_period.n_elem || ns_shock.n_elem != ns_sign.n_elem) {
        tm_stop("narr_sign: shock, period and sign must have the same length.");
    }
    if (nd_shock.n_elem != nd_period.n_elem || nd_shock.n_elem != nd_var.n_elem) {
        tm_stop("narr_dom: shock, period and var must have the same length.");
    }

    NarrativeRestrictions R;
    R.active = (ns_shock.n_elem + nd_shock.n_elem) > 0u;
    if (!R.active) return R;

    auto to0 = [&](const arma::uvec& v, const char* what, arma::uword hi) {
        arma::uvec out(v.n_elem);
        for (arma::uword k = 0; k < v.n_elem; ++k) {
            if (v(k) < 1u || v(k) > hi) {
                tm_stop("%s index %u is out of range (allowed: 1..%u).",
                           what, static_cast<unsigned>(v(k)), static_cast<unsigned>(hi));
            }
            out(k) = v(k) - 1u;
        }
        return out;
    };

    R.ns_shock  = to0(ns_shock,  "narr_sign shock",  N);
    R.ns_period = to0(ns_period, "narr_sign period", nobs);
    R.ns_sign   = ns_sign;
    R.nd_shock  = to0(nd_shock,  "narr_dom shock",   N);
    R.nd_period = to0(nd_period, "narr_dom period",  nobs);
    R.nd_var    = to0(nd_var,    "narr_dom var",     N);

    for (arma::uword k = 0; k < R.ns_sign.n_elem; ++k) {
        if (R.ns_sign(k) != 1.0 && R.ns_sign(k) != -1.0) tm_stop("narr_sign sign entries must be +1 or -1.");
    }

    arma::uvec all = arma::join_cols(R.ns_period, R.nd_period);
    R.periods = arma::unique(all);          // arma::unique returns ascending

    R.ns_slot.set_size(R.ns_period.n_elem);
    for (arma::uword k = 0; k < R.ns_period.n_elem; ++k)
        R.ns_slot(k) = slot_of(R.periods, R.ns_period(k));
    R.nd_slot.set_size(R.nd_period.n_elem);
    for (arma::uword k = 0; k < R.nd_period.n_elem; ++k)
        R.nd_slot(k) = slot_of(R.periods, R.nd_period(k));

    return R;
}

bool fNarrativeCheck_cpp(const arma::mat&             B,
                         const arma::mat&             resid,
                         const NarrativeRestrictions& R,
                         NarrativeScratch&            scr) {

    if (!R.active) return true;

    const arma::uword N  = B.n_rows;
    const arma::uword ns = R.periods.n_elem;

    // Solve only for the dated residuals, never form the full inverse of B.
    scr.dated.set_size(N, ns);
    for (arma::uword s = 0; s < ns; ++s)
        scr.dated.col(s) = resid.row(R.periods(s)).t();
    if (!arma::solve(scr.E, B, scr.dated,
                     arma::solve_opts::fast + arma::solve_opts::no_approx) ||
        !scr.E.is_finite()) return false;

    return restrictions_hold(B, R, scr.E);
}

double fNarrativeWeight_cpp(const arma::mat&             B,
                            const NarrativeRestrictions& R,
                            int                          n_mc,
                            tidymacro::RNG&              rng,
                            arma::mat&                   E_scratch) {

    if (!R.active || n_mc <= 0) return 1.0;

    const arma::uword N  = B.n_rows;
    const arma::uword ns = R.periods.n_elem;
    if (E_scratch.n_rows != N || E_scratch.n_cols != ns) E_scratch.set_size(N, ns);

    int hits = 0;
    for (int m = 0; m < n_mc; ++m) {
        double* e = E_scratch.memptr();
        const arma::uword n_elem = N * ns;
        for (arma::uword i = 0; i < n_elem; ++i) e[i] = rng.norm();
        if (restrictions_hold(B, R, E_scratch)) ++hits;
    }

    // Floor the probability at one Monte Carlo cell so the weight stays finite.
    const double prob = std::max(static_cast<double>(hits), 1.0) /
                        static_cast<double>(n_mc);
    return 1.0 / prob;
}

NarrativeCheckResult fCheckNarrativeOne_cpp(const arma::mat& B,
                                            const arma::mat& resid,
                                            const arma::uvec& ns_shock,
                                            const arma::uvec& ns_period,
                                            const arma::vec&  ns_sign,
                                            const arma::uvec& nd_shock,
                                            const arma::uvec& nd_period,
                                            const arma::uvec& nd_var,
                                            int n_mc, int seed) {

    if (B.n_rows == 0 || B.n_rows != B.n_cols || resid.n_cols != B.n_rows ||
        !B.is_finite() || !resid.is_finite())
        tm_stop("B must be square and finite; residuals must be finite with matching columns.");
    if (n_mc < 0) tm_stop("n_mc must be non-negative.");
    NarrativeRestrictions R = fNarrativePrep_cpp(
        ns_shock, ns_period, ns_sign, nd_shock, nd_period, nd_var,
        B.n_rows, resid.n_rows);

    NarrativeScratch scr;
    NarrativeCheckResult out;
    out.pass = fNarrativeCheck_cpp(B, resid, R, scr);

    out.weight = 1.0;
    if (n_mc > 0) {
        tidymacro::RNG rng(static_cast<std::uint64_t>(seed));
        arma::mat E;
        out.weight = fNarrativeWeight_cpp(B, R, n_mc, rng, E);
    }
    return out;
}
