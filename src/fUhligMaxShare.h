#ifndef FUHLIG_MAXSHARE_H
#define FUHLIG_MAXSHARE_H

#include <RcppArmadillo.h>
#include "fUhligMaxShare_core.h"  // fUhligMaxShare_cpp, fCheckSVARPointArgs_cpp

// R wrapper (idx is 1-based)
arma::vec fUhligMaxShare(const arma::cube& wold, const arma::mat& S, int idx);

#endif // FUHLIG_MAXSHARE_H
