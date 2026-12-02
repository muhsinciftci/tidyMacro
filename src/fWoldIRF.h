#ifndef FWOLDIRF_H
#define FWOLDIRF_H

#include <RcppArmadillo.h>
#include "fVAR.h"          // VARResult (+ R helpers)
#include "fWoldIRF_core.h" // WoldIRFResult, fWoldIRF_cpp, fWoldIRF_into_cpp

// R wrapper function (for calling from R)
arma::cube fWoldIRF(const Rcpp::List& fVAR, int horizon);

#endif // FWOLDIRF_H
