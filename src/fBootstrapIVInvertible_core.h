#ifndef FBOOTSTRAPIVINVERTIBLE_CORE_H
#define FBOOTSTRAPIVINVERTIBLE_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"
#include "fGetBands_core.h"
#include <vector>

// Wild-bootstrap draws of the invertibility-robust (Stock-Watson) IV IRF.
// Rademacher signs are drawn on the main thread (tm_randu_vec); the draws
// run in an OpenMP region. ok[b] = 1 marks a successful draw.
arma::cube fBootstrapIVInvertible_cpp(
    const arma::mat& y,
    const arma::vec& instr,
    const VARResult& var_result,
    int nboot, int p, int c, int hor,
    const arma::ivec& cumu, int n_threads,
    std::vector<unsigned char>& ok,
    bool unit, double size, int unit_idx);

// Bands of fBootstrapIVInvertible() / fBootstrapIVRecover(): failed draws
// dropped (fKeepValidSlices_cpp), then both percentile bands in one pass.
struct IVBootBandsResult {
  FGetBands2Result bands;
  arma::cube draws;    // N x (hor+1) x kept draws
};

// Argument checks of fBootstrapIVInvertible() (main thread), in the order and
// with the messages of the R function.
void fCheckIVInvertibleArgs_cpp(const arma::mat& y, const arma::vec& instr,
                                const VARResult& vr, int nboot, int hor,
                                double conf, double conf2, bool unit,
                                double size, int unit_var);

// Checks + draws + bands (unit_var is 1-based, as in R).
IVBootBandsResult fBootstrapIVInvertibleBands_cpp(
    const arma::mat& y, const arma::vec& instr, const VARResult& vr,
    int nboot, int p, int c, int hor, const arma::ivec& cumu,
    double conf, double conf2, int n_threads,
    bool unit, double size, int unit_var);

#endif // FBOOTSTRAPIVINVERTIBLE_CORE_H
