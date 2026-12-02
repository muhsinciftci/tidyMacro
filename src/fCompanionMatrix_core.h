#ifndef FCOMPANIONMATRIX_CORE_H
#define FCOMPANIONMATRIX_CORE_H

#include "tm_platform.h"

// Struct to hold companion matrix results
struct CompanionMatrixResult {
  arma::mat comp;  // Companion matrix (Np x Np)
  int N;           // Number of variables in the VAR system
};

// Internal C++ function (for use in other C++ code)
CompanionMatrixResult fCompanionMatrix_cpp(arma::mat beta, int c, int p);

#endif // FCOMPANIONMATRIX_CORE_H
