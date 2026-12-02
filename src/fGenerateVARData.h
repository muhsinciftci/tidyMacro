#ifndef FGENERATEVARDATA_H
#define FGENERATEVARDATA_H

#include <RcppArmadillo.h>
#include "fGenerateVARData_core.h"  // fGenerateVARData_cpp (shared core)

// Function declaration
arma::mat fGenerateVARData(const arma::mat& y, 
                           int p, 
                           int c, 
                           const arma::mat& beta, 
                           const arma::mat& residuals);

#endif // FGENERATEVARDATA_H
