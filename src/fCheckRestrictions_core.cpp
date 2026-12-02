#include "fCheckRestrictions_core.h"

int fCheckRestrictions_cpp(const arma::cube&   irf,
                           int                 shock_idx,
                           const arma::rowvec& restr,
                           const arma::uvec&   hor_vec) {

    const arma::uword N = irf.n_rows;

    if (irf.n_cols != N) {
        tm_stop("irf must be an N x N x H cube.");
    }
    if (shock_idx < 0 || static_cast<arma::uword>(shock_idx) >= N) {
        tm_stop("shock index is out of range.");
    }
    if (restr.n_elem != N) {
        tm_stop("restr must have length N.");
    }
    if (hor_vec.n_elem == 0u) {
        return 1;
    }

    arma::uword n_restricted = 0u;
    for (arma::uword i = 0; i < N; ++i) {
        n_restricted += (restr(i) != 0.0);
    }
    if (n_restricted == 0u) {
        return 1;
    }

    bool all_horizons_pass = true;
    bool all_horizons_fail = true;

    for (arma::uword r = 0; r < hor_vec.n_elem; ++r) {
        const arma::uword h = hor_vec(r);
        if (h >= irf.n_slices) {
            tm_stop("hor_vec contains a horizon outside the IRF cube.");
        }

        const double* col = irf.slice(h).colptr(static_cast<arma::uword>(shock_idx));
        arma::uword matches = 0u;

        for (arma::uword i = 0; i < N; ++i) {
            const double sign_restr = restr(i);
            if (sign_restr == 0.0) {
                continue;
            }

            const double val = col[i];
            matches += (sign_restr > 0.0) ? (val > 0.0) : (val < 0.0);
        }

        all_horizons_pass = all_horizons_pass && (matches == n_restricted);
        all_horizons_fail = all_horizons_fail && (matches == 0u);

        if (!all_horizons_pass && !all_horizons_fail) {
            return -1;
        }
    }

    if (all_horizons_pass) {
        return 1;
    }
    if (all_horizons_fail) {
        return 0;
    }
    return -1;
}

int fCheckRestrictionsChecked_cpp(const arma::cube&   irf,
                                  int                 shock,
                                  const arma::rowvec& restr,
                                  const arma::uvec&   hor_vec) {
    if (shock < 1 || static_cast<arma::uword>(shock) > irf.n_cols) {
        tm_stop("shock must be between 1 and N.");
    }
    if (arma::any(hor_vec == 0u)) {
        tm_stop("hor_vec must use 1-indexed horizons.");
    }

    return fCheckRestrictions_cpp(irf, shock - 1, restr, hor_vec - 1u);
}
