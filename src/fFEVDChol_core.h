#ifndef FEVD_CHOL_CORE_H
#define FEVD_CHOL_CORE_H

#include "tm_platform.h"

// Struct to hold Cholesky FEVD results
struct FEVDCholResult {
  arma::cube fevd;  // N x N x (horizon+1) forecast error variance decomposition
                    // fevd(i, j, h) = share of variance of variable i at horizon h
                    // explained by shock j
};

// Internal C++ function (for use in other C++ code)
FEVDCholResult fFEVDChol_cpp(const arma::cube& chol_irf);

// N x horizon shares of one shock (1-indexed), with range check.
arma::mat fFEVDCholShock_cpp(const arma::cube& fevd, int shock);

#endif // FEVD_CHOL_CORE_H
