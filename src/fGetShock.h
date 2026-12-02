#ifndef FGETSHOCK_H
#define FGETSHOCK_H

#include <RcppArmadillo.h>
#include <string>
#include "fGetShock_core.h"  // fGetShock_cpp (shared core)

// R wrapper function (for calling from R)
arma::vec fGetShock(const arma::mat& residuals, const arma::mat& sigma_full,
                    const arma::vec& s, double shockSize,
                    std::string normalize);

#endif // FGETSHOCK_H
