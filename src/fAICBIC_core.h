#ifndef FAICBIC_CORE_H
#define FAICBIC_CORE_H

#include "tm_platform.h"

// Struct to hold AIC/BIC results
struct AICBICResult {
  int aic; // Optimal lag length by Akaike IC
  int bic; // Optimal lag length by Bayesian IC
  int hq;  // Optimal lag length by Hannan-Quinn IC
};

// Information criteria for p = 1..pmax (exog_ptr = nullptr: no exogenous).
AICBICResult fAICBIC_cpp(const arma::mat& y, int pmax, int c,
                         const arma::mat* exog_ptr);

#endif // FAICBIC_CORE_H
