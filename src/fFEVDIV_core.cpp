#include "fFEVDIV_core.h"

// Internal C++ function (called from other C++ code)
FEVDIVResult fFEVDIV_cpp(arma::vec s, arma::mat S, arma::cube wold, int N, int hor,
                         arma::mat sigma, arma::mat u, int T1, int p) {
    arma::vec scaler = s / arma::norm(arma::solve(S, s), 2);
    
    arma::mat ivirf_scaled = arma::zeros(N, hor + 1);
    for (int h = 0; h < hor + 1; h++) {
        ivirf_scaled.col(h) = wold.slice(h) * scaler;
    }
    
    arma::rowvec oil_news_unit_var = scaler.t() * arma::solve(sigma, u.t());
    
    arma::mat check_uv = oil_news_unit_var * oil_news_unit_var.t() / (T1 - 1 - p - N * p);
    
    // Get the total variation of the forecast errors
    arma::mat temp = arma::zeros(N, N);
    arma::mat denom = arma::zeros(N, hor + 1);
    for (int h = 0; h < hor + 1; h++) {
        temp = temp + wold.slice(h) * sigma * wold.slice(h).t();
        denom.col(h) = arma::diagvec(temp);  // we only want the variances, not the covariances
    }
    
    // Get the variation in forecast errors due to a specific shock
    arma::mat irf_sq = arma::square(ivirf_scaled);
    arma::mat num = arma::cumsum(irf_sq, 1);  // cumsum along rows (dimension 1)
    
    // Compute the share of the total
    arma::mat fFEVDIV_result = num / denom;
    
    // Return results as struct
    FEVDIVResult result;
    result.scaler = scaler;
    result.ivirf_scaled = ivirf_scaled;
    result.oil_news_unit_var = oil_news_unit_var;
    result.check_uv = check_uv;
    result.denom = denom;
    result.fFEVDIV = fFEVDIV_result;
    return result;
}
