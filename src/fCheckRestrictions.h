#ifndef FCHECKRESTRICTIONS_H
#define FCHECKRESTRICTIONS_H

#include <RcppArmadillo.h>
#include "fCheckRestrictions_core.h"  // shared core

// R wrapper (shock: 1-indexed; hor_vec: 1-indexed horizon numbers)
int fCheckRestrictions(const arma::cube&   irf,
                       int                 shock,
                       const arma::rowvec& restr,
                       const arma::uvec&   hor_vec);

#endif // FCHECKRESTRICTIONS_H
