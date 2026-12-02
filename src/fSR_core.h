#ifndef FSR_CORE_H
#define FSR_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"
#include "fVARPosterior_core.h"
#include "fCheckNarrative_core.h"
#include <functional>
#include <string>
#include <vector>

// Bayesian sign / narrative / sign+IV restrictions (port of SR.m, VAR
// Toolbox 4.0). Draw slot d has its own platform-stable RNG stream, so R and
// Python give the same draws for the same seed, whatever the thread count.

// Optional host allocator for the two largest outputs (IRall, VDall:
// slice_sz x ndraws, column-major). R hands out NumericMatrix storage so the
// draws are returned without a copy; nullptr / unset pointers => the result
// owns the memory.
using SRAllocator = std::function<void(int slice_sz, int ndraws,
                                       double*& ir_mem, double*& vd_mem)>;

struct SRResult {
    arma::cube IRmed, VDmed;                     // N x N x nsteps
    std::vector<arma::cube> IRlo, IRhi, VDlo, VDhi;   // one per band level
    arma::cube Ball;                             // N x N x n_ok
    arma::cube beta_all;                         // k x N x n_ok
    arma::mat  Bmed, Bfp;
    arma::cube IRfp, VDfp;
    int        fp_index = 0;                     // 1-based
    arma::vec  weights;                          // n_ok
    arma::ivec n_tried;                          // n_ok
    double accept_rate = 0, ndraws_tried = 0, n_param_draws = 0, n_ruled_out = 0;
    int n_ok = 0, n_failed = 0, n_errors = 0;
    std::string first_error;
    arma::vec levels;                            // band coverage levels
    VARResult var;                               // OLS VAR (beta, residuals, sigma)
    int N = 0, nsteps = 0, slice_sz = 0;
    // Draws: slice_sz x ndraws; the first n_ok columns are the accepted ones
    // (packed in order). May alias host memory (see SRAllocator).
    arma::mat IRall, VDall;
};

// Narrative indices are 1-based (residual-sample periods), empty = none.
// Bfix / exog / bands_conf / fitted_var: nullptr = not supplied.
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
                      const SRAllocator& alloc);

#endif // FSR_CORE_H
