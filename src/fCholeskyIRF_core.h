#ifndef FCHOLESKY_IRF_CORE_H
#define FCHOLESKY_IRF_CORE_H

#include "tm_platform.h"

// Structural IRF: slice h = wold.slice(h) * S.
arma::cube fCholeskyIRF_cpp(const arma::cube& wold, const arma::mat& S);

#endif // FCHOLESKY_IRF_CORE_H
