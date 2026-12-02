#ifndef FCHECKSTABILITY_CORE_H
#define FCHECKSTABILITY_CORE_H

#include "tm_platform.h"
#include "fVAR_core.h"  // VARResult

// Struct to hold VAR stability results
struct StabilityResult {
  double max_eig;  // Largest eigenvalue modulus max_i |lambda_i|
  bool stable;     // true if max_eig < 1
};

// Internal C++ function (for use in other C++ code)
// Accepts VARResult struct directly for efficient C++ to C++ calls
StabilityResult fCheckStability_cpp(const VARResult& var_result);

// Overload for callers that hold raw coefficients rather than a VARResult
StabilityResult fCheckStability_cpp(const arma::mat& beta, int c, int p);

#endif // FCHECKSTABILITY_CORE_H
