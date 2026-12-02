#ifndef FLAGMAKERMATRIX_CORE_H
#define FLAGMAKERMATRIX_CORE_H

#include "tm_platform.h"

// (T-p) x (N*p) lag matrix: all N variables at lag 1, then lag 2, ...
arma::mat fLagMakerMatrix_cpp(const arma::mat& y, int p);

#endif // FLAGMAKERMATRIX_CORE_H
