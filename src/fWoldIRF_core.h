#ifndef FWOLDIRF_CORE_H
#define FWOLDIRF_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"  // VARResult

// Struct to hold Wold IRF results
struct WoldIRFResult {
  arma::cube irfwold; // N x N x (horizon+1) cube of impulse response functions
};

// Internal C++ function (for use in other C++ code)
// Accepts VARResult struct directly for efficient C++ to C++ calls
WoldIRFResult fWoldIRF_cpp(const VARResult& var_result, int horizon);

// Same multipliers written into a caller-owned cube, which is reused when it
// already has the right size.  For hot loops that redraw beta.
void fWoldIRF_into_cpp(const arma::mat& beta, int c, int p, int horizon,
                       arma::cube& irfwold);

#endif // FWOLDIRF_CORE_H
