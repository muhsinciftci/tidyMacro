#ifndef FBOOTSTRAPIVRECOVER_CORE_H
#define FBOOTSTRAPIVRECOVER_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"
#include "fBootstrapIVInvertible_core.h"   // IVBootBandsResult
#include <vector>

// iid bootstrap of the recoverability-robust IV IRF (instrument regenerated
// from z(t) = delta(F) e(t) + v(t)). Indices drawn on the main thread
// (tm_randi_ivec); the draws run in an OpenMP region.
arma::cube fBootstrapIVRecover_cpp(
    const arma::mat& y,
    const arma::vec& instr,
    const VARResult& var_result,
    const arma::vec& noise,
    const arma::vec& delta,
    int nboot, int p, int c, int r, int hor,
    const arma::ivec& cumu, int n_threads,
    std::vector<unsigned char>& ok,
    bool unit, double size, int unit_idx);

// Argument checks of fBootstrapIVRecover() (main thread).
void fCheckIVRecoverArgs_cpp(const arma::mat& y, const arma::vec& instr,
                             const VARResult& vr, const arma::vec& noise,
                             const arma::vec& delta, int nboot, int r, int hor,
                             double conf, double conf2, bool unit, double size,
                             int unit_var);

// Checks + draws + bands (unit_var is 1-based, as in R).
IVBootBandsResult fBootstrapIVRecoverBands_cpp(
    const arma::mat& y, const arma::vec& instr, const VARResult& vr,
    const arma::vec& noise, const arma::vec& delta,
    int nboot, int p, int c, int r, int hor, const arma::ivec& cumu,
    double conf, double conf2, int n_threads,
    bool unit, double size, int unit_var);

#endif // FBOOTSTRAPIVRECOVER_CORE_H
