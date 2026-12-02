#ifndef FUHLIG_MAXSHARE_CORE_H
#define FUHLIG_MAXSHARE_CORE_H

#include "tm_platform.h"

// wold: N x N x H cube (H = horizon+1), S: N x N lower Cholesky, idx: 0-based
arma::vec fUhligMaxShare_cpp(const arma::cube& wold, const arma::mat& S, int idx);

// Shared checks of the point-estimate functions fUhligMaxShare, fUhligIRF and
// fMaxIRF (idx 1-based; `idx_name` is the argument name in the message).
void fCheckSVARPointArgs_cpp(const arma::cube& wold, const arma::mat& S,
                             int idx, const char* idx_name);

#endif // FUHLIG_MAXSHARE_CORE_H
