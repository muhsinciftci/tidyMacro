#include "fHistDec_core.h"
#include "fWoldIRF_core.h"

// Internal C++ function
HistDecResult fHistDec_cpp(const arma::mat& y,
                           const VARResult& var_result,
                           const arma::mat& K,
                           int series) {

    const int T       = y.n_rows;
    const int N       = y.n_cols;
    const int p       = var_result.p;
    const int T_eff   = T - p;          // effective sample length after lags

    // 0-indexed series position
    const int s_idx = series - 1;

    // ------------------------------------------------------------------
    // 1. Structural shocks: e_struct = residuals * K^{-T}
    //    MATLAB: struct_shock = (K \ residuals')'
    //    i.e. solve K * X = residuals'  =>  X = K^{-1} * residuals'
    //    transposed: struct_shock = residuals * K^{-T}
    //    NOTE: K is NOT assumed lower triangular here — works for both
    //    Cholesky (lower triangular) and BQ (general) identification.
    // ------------------------------------------------------------------
    const arma::mat& residuals = var_result.residuals;   // (T-p) x N
    arma::mat struct_shock = arma::solve(K, residuals.t()).t();
    // result: (T-p) x N

    // ------------------------------------------------------------------
    // 2. Demeaned series for the variable of interest
    //    MATLAB: ystar = y(p+1:end, series) - mean(y(p+1:end, series))
    // ------------------------------------------------------------------
    arma::vec y_eff = y.submat(p, s_idx, T - 1, s_idx);  // (T-p) x 1
    arma::vec ystar = y_eff - arma::mean(y_eff);

    // ------------------------------------------------------------------
    // 3. Structural MA coefficients: ma_coeff(:,:,h) = wold(:,:,h) * K
    //    Compute Wold IRFs over the full effective sample length
    // ------------------------------------------------------------------
    WoldIRFResult wold_result = fWoldIRF_cpp(var_result, T_eff - 1);
    // wold_result.irfwold: N x N x T_eff cube (horizons 0 ... T_eff-1)

    // Pre-multiply each slice by K to get structural MA coefficients
    // ma_coeff: N x N x T_eff
    arma::cube ma_coeff(N, N, T_eff, arma::fill::none);
    for (int h = 0; h < T_eff; ++h) {
        ma_coeff.slice(h) = wold_result.irfwold.slice(h) * K;
    }

    // ------------------------------------------------------------------
    // 4. Historical decomposition
    //    histdec(t, j) = sum_{h=0}^{t} ma_coeff(s_idx, j, h) * struct_shock(t-h, j)
    //    MATLAB: squeeze(ma_coeff(series, j, 1:t))' * flipud(struct_shock(1:t, j))
    // ------------------------------------------------------------------
    arma::mat histdec(T_eff, N, arma::fill::zeros);

    for (int t = 0; t < T_eff; ++t) {
        for (int j = 0; j < N; ++j) {
            double contrib = 0.0;
            for (int h = 0; h <= t; ++h) {
                // ma_coeff(s_idx, j, h) * struct_shock(t - h, j)
                contrib += ma_coeff(s_idx, j, h) * struct_shock(t - h, j);
            }
            histdec(t, j) = contrib;
        }
    }

    HistDecResult result;
    result.histdec = histdec;
    result.ystar   = ystar;
    return result;
}

HistDecResult fHistDecChecked_cpp(const arma::mat& y,
                                  const VARResult& var_result,
                                  const arma::mat& K,
                                  int series) {
    const int N = y.n_cols;

    // Input validation
    if (K.n_rows != static_cast<arma::uword>(N) ||
        K.n_cols != static_cast<arma::uword>(N)) {
        tm_stop("K must be an N x N matrix (N = number of variables)");
    }
    if (series < 1 || series > N) {
        tm_stop("series must be between 1 and N (%d)", N);
    }

    return fHistDec_cpp(y, var_result, K, series);
}
