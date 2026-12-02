#define ARMA_DONT_USE_OPENMP

#include "fBootstrapChol_core.h"
#include "fCholeskyIRF_core.h"

SVARBootResult fBootstrapChol_cpp(const arma::mat& y, const VARResult& var_result,
                                  int nboot, int horizon, double conf, double conf2,
                                  const std::string& bootscheme,
                                  const arma::mat* exog_ptr, int n_threads, bool verbose) {
  fCheckBootArgs_cpp(y, var_result, nboot, horizon, conf, conf2);
  const int N = static_cast<int>(y.n_cols);

  SVARBootResult r = fBootstrapSVAR_cpp(
      y, var_result, nboot, horizon, bootscheme, exog_ptr, n_threads,
      N * N * (horizon + 1), "Cholesky",
      [](const VARResult& var_b, const arma::cube& wold_b, arma::vec& out) {
        bool chol_ok = true;
        const arma::mat S = fLowerChol_cpp(var_b.sigma, &chol_ok);
        if (!chol_ok) return false;
        out = arma::vectorise(fCholeskyIRF_cpp(wold_b, S));
        return true;
      }, verbose);
  fSVARBootBands_cpp(r, conf, conf2, n_threads, "fBootstrapChol");
  return r;
}
