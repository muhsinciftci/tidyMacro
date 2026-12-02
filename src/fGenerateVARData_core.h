#ifndef FGENERATEVARDATA_CORE_H
#define FGENERATEVARDATA_CORE_H

#include "tm_platform.h"

// Simulate a VAR forward from the first p rows of y with given residuals.
arma::mat fGenerateVARData_cpp(const arma::mat& y,
                               int p,
                               int c,
                               const arma::mat& beta,
                               const arma::mat& residuals);

#endif // FGENERATEVARDATA_CORE_H
