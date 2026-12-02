#ifndef FHISTDEC_CORE_H
#define FHISTDEC_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"
// Struct to hold historical decomposition results
struct HistDecResult {
    arma::mat histdec;  // (T-p) x N matrix: contribution of each shock to the series
    arma::vec ystar;    // (T-p) x 1 demeaned series
};

// Internal C++ function (for use in other C++ code)
HistDecResult fHistDec_cpp(const arma::mat& y,
                           const VARResult& var_result,
                           const arma::mat& K,
                           int series);


// fHistDec() argument checks + fHistDec_cpp; shared by the R and Python front ends.
HistDecResult fHistDecChecked_cpp(const arma::mat& y,
                                  const VARResult& var_result,
                                  const arma::mat& K,
                                  int series);

#endif // FHISTDEC_CORE_H
