#include "fFEVDChol_core.h"

// Internal C++ function (called from other C++ code)
FEVDCholResult fFEVDChol_cpp(const arma::cube& chol_irf) {
    
    const int N = chol_irf.n_rows;
    const int H = chol_irf.n_slices;
    
    if (chol_irf.n_cols != static_cast<arma::uword>(N)) {
        tm_stop("chol_irf must be N x N x (horizon+1)");
    }
    
    // Pre-allocate FEVD cube: fevd(i, j, h) = share of variance of variable i 
    // at horizon h explained by shock j
    arma::cube fevd(N, N, H, arma::fill::zeros);
    arma::cube cumsum_sq(N, N, H, arma::fill::zeros);
    
    for (int h = 0; h < H; ++h) {
        if (h == 0) {
            cumsum_sq.slice(h) = arma::square(chol_irf.slice(h));
        } else {
            cumsum_sq.slice(h) = cumsum_sq.slice(h - 1) + arma::square(chol_irf.slice(h));
        }
        
        for (int i = 0; i < N; ++i) {
            double total_var = arma::accu(cumsum_sq.slice(h).row(i));
            
            if (total_var > 1e-15) {
                for (int j = 0; j < N; ++j) {
                    fevd(i, j, h) = cumsum_sq(i, j, h) / total_var;
                }
            } else {
                for (int j = 0; j < N; ++j) {
                    fevd(i, j, h) = 1.0 / N;
                }
            }
        }
    }
    
    FEVDCholResult result;
    result.fevd = fevd;
    return result;
}

arma::mat fFEVDCholShock_cpp(const arma::cube& fevd, int shock) {
    // Validate shock index
    const int N = fevd.n_rows;
    if (shock < 1 || shock > N) {
        tm_stop("shock must be between 1 and N (%d)", N);
    }
    // Extract N x horizon matrix for the specified shock (0-indexed: shock-1)
    arma::mat fevd_shock = fevd.col(shock - 1);  // N x H matrix
    return fevd_shock;
}
