#ifndef FTESTHETERORANK_CORE_H
#define FTESTHETERORANK_CORE_H

#include "tm_platform.h"

// Tests that the last K - r structural shocks e2_t = A2 u_t (A = B^-1, rows
// r+1..K) have no (conditional) heteroskedasticity, i.e. that at most r shocks
// are heteroskedastic. Port of svar_sv_tests.m (Bertsche and Braun,
// "Identification of Structural Vector Autoregressions by Stochastic
// Volatility", replication code github.com/r-a-braun/SVAR-SV):
//   Q1: Lanne and Saikkonen (2007) portmanteau test on xi_t = e2_t' e2_t
//   Q2: Lanne and Saikkonen (2007) multivariate portmanteau on vech(e2_t e2_t')
//   LM: Luetkepohl and Milunovich (2016) LM test, VAR(lags) on vech(e2_t e2_t')
// p-values are computed by the caller (chi-square with the returned df).

struct HeteroRankTestResult {
  double Q1, Q2, LM;
  double df_Q1, df_Q2, df_LM;
};

HeteroRankTestResult fTestHeteroRankStats_cpp(const arma::mat& u,
                                              const arma::mat& B,
                                              int r, int lags);

#endif // FTESTHETERORANK_CORE_H
