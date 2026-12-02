#ifndef FGENERATEQ_H
#define FGENERATEQ_H

#include <RcppArmadillo.h>
#include "fGenerateQ_core.h"  // shared core

// R wrapper
arma::mat fGenerateQ(int N);

#endif // FGENERATEQ_H
