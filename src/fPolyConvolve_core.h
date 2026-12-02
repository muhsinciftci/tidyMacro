#ifndef FPOLYCONVOLVE_CORE_H
#define FPOLYCONVOLVE_CORE_H

#include "tm_platform.h"

arma::cube fPolyConvolve_cpp(const arma::cube& A, const arma::cube& B, int nlags);

#endif // FPOLYCONVOLVE_CORE_H
