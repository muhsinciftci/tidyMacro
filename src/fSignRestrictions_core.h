#ifndef FSIGNRESTRICTIONS_CORE_H
#define FSIGNRESTRICTIONS_CORE_H

#include "tm_platform.h"
#include "rng_tidymacro.h"

// Search for an orthonormal rotation of a reduced-form covariance matrix whose
// implied impact (or short-horizon) responses satisfy a sign-restriction
// pattern.  Port of SignRestrictions.m from Cesa-Bianchi's VAR Toolbox 4.0.
//
// Column convention.  `Bfix` holds columns of B that are already identified by
// another scheme (an external instrument under ident = "sign+iv"); those
// columns are held fixed and only the remaining ones are rotated.  Pass an
// empty matrix for plain sign restrictions.

// Per-worker scratch.  Everything that would otherwise be allocated inside the
// rotation loop lives here and is resized at most once per posterior draw.
struct SignRotScratch {
    arma::mat  C;            // N x N   lower Cholesky of sigma
    arma::mat  startingMat;  // N x N   fixed columns + orthonormal completion
    arma::mat  rotated;      // N x m   rotated free block
    arma::mat  termaa;       // N x N   candidate B before column reordering
    arma::mat  Qs;           // m x m   Haar rotation of the free block
    std::vector<arma::mat> signed_basis; // restricted rows x free columns, by shock
    std::vector<arma::uword> n_restr;      // constrained variables per shock
    std::vector<double> orientation;
    bool restrictions_ready = false;
    bool infeasible = false;         // impact signs certified unattainable for this sigma
    bool impact_match_first = false; // Bianchi-Sokol VARirSR: match at h=0, screen later
    std::vector<char>       used;   // free column already matched to a shock
    std::vector<arma::uword> order; // column permutation applied at the end
};

// Prepare the parts of the search that depend only on (sigma, Bfix): the
// Cholesky factor and the orthonormal completion.  Call once per posterior
// draw, then call fSignRotation_cpp repeatedly.
void fSignRotationPrep_cpp(const arma::mat& sigma,
                           const arma::mat& Bfix,
                           tidymacro::RNG&  rng,
                           SignRotScratch&  scr);

// One rotation search.  Returns true and fills `B_out` when a rotation
// satisfying SIGN is found within `sr_rot` attempts; `n_tried` always reports
// how many rotations were drawn.  When the free subspace is small enough for a
// linear-infeasibility certificate to prove that no rotation can satisfy the
// impact signs, `scr.infeasible` is set and the search returns at once with
// `n_tried = 0`.  `wold` supplies the Wold multipliers of the
// current draw and is read only for slices 0 .. sr_hor-1 (slice 0 must be the
// identity); it is ignored when sr_hor == 1.
bool fSignRotation_cpp(const arma::mat&  SIGN,
                       const arma::cube& wold,
                       int               sr_hor,
                       int               sr_rot,
                       int               n_fixed,
                       tidymacro::RNG&   rng,
                       SignRotScratch&   scr,
                       arma::mat&        B_out,
                       int&              n_tried);

// Entry points of fSignRestrictions_cpp() / fSignRestrictionsAll_cpp()
// (argument checks + one search / the Bianchi-Sokol collector). Bfix and
// beta are optional (nullptr = not supplied).
struct SignRotationOneResult {
    arma::mat B;
    int  n_tried;
    bool found;
};
struct SignRotationAllResult {
    arma::cube Ball;
    int  n_found;
    int  n_tried;
    int  n_ruled_out;
    bool infeasible;
    bool found;
};
SignRotationOneResult fSignRestrictionsOne_cpp(const arma::mat& sigma, const arma::mat& SIGN, int sr_hor, int sr_rot,
    const arma::mat* Bfix, const arma::mat* beta, int p, int c, int seed);
SignRotationAllResult fSignRestrictionsCollect_cpp(const arma::mat& sigma, const arma::mat& SIGN, int sr_hor, int sr_rot,
    const arma::mat* Bfix, const arma::mat* beta, int p, int c, int seed);

#endif // FSIGNRESTRICTIONS_CORE_H
