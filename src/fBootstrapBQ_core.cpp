#define ARMA_DONT_USE_OPENMP

#include "fBootstrapBQ_core.h"
#include "fBQIRF_core.h"

SVARBootResult fBootstrapBQ_cpp(const arma::mat& y, const VARResult& var_result,
                                int nboot, int horizon, double conf, double conf2,
                                const std::string& bootscheme,
                                const arma::uvec& cumulate,
                                bool has_scaling, int scale_idx, double scale_size,
                                const arma::mat* exog_ptr, int n_threads, bool verbose) {
  fCheckBootArgs_cpp(y, var_result, nboot, horizon, conf, conf2);
  const int N = static_cast<int>(y.n_cols);
  const int H = horizon + 1;

  SVARBootResult r = fBootstrapSVAR_cpp(
      y, var_result, nboot, horizon, bootscheme, exog_ptr, n_threads,
      N * N * H, "Blanchard-Quah",
      [&](const VARResult& var_b, const arma::cube& wold_b, arma::vec& out) {
        // BQ identification: C1 = sum of Wold slices, D1 = lower chol of the
        // long-run covariance, K = C1 \ D1
        arma::mat C1(N, N, arma::fill::zeros);
        for (int h = 0; h < H; ++h) C1 += wold_b.slice(h);
        bool chol_ok = true;
        const arma::mat D1 = fLowerChol_cpp(C1 * var_b.sigma * C1.t(), &chol_ok);
        if (!chol_ok) return false;
        arma::mat K;
        if (!arma::solve(K, C1, D1)) return false;

        arma::cube irf = fBQIRF_cpp(wold_b, K, has_scaling, scale_idx, scale_size);
        if (has_scaling && !irf.is_finite()) return false;   // zero impact

        // Cumulate selected variables along the horizon
        for (arma::uword ci = 0; ci < cumulate.n_elem; ++ci)
          for (int j = 0; j < N; ++j) {
            arma::vec tmp = irf.tube(cumulate(ci), j);
            irf.tube(cumulate(ci), j) = arma::cumsum(tmp);
          }
        out = arma::vectorise(irf);
        return true;
      }, verbose);
  fSVARBootBands_cpp(r, conf, conf2, n_threads, "fBootstrapBQ");
  return r;
}
