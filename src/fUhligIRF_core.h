#ifndef FUHLIGIRF_CORE_H
#define FUHLIGIRF_CORE_H

#include "tm_platform.h"

// Uhlig max-share structural IRF (N x H), idx 1-based, with checks.
arma::mat fUhligIRF_cpp(const arma::cube& wold, const arma::mat& S, int idx);

#endif // FUHLIGIRF_CORE_H
