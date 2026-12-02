#include "fAICBIC_core.h"
#include "fVAR_core.h"
#include <cmath>

// Internal C++ function (called from other C++ code)
// Calls fVAR_cpp directly - no list overhead in the loop!
AICBICResult fAICBIC_cpp(const arma::mat& y, int pmax, int c,
                         const arma::mat* exog_ptr) {

    const int T = y.n_rows;
    const int N = y.n_cols;

    const int M = (exog_ptr != nullptr) ? static_cast<int>(exog_ptr->n_cols) : 0;

    arma::vec aic(pmax);
    arma::vec bic(pmax);
    arma::vec hq(pmax);

    for (int p = 1; p <= pmax; ++p) {
        // Call fVAR_cpp directly - much faster than calling the R wrapper!
        VARResult var_result = fVAR_cpp(y, p, c, exog_ptr);
        const arma::mat& e = var_result.residuals;

        double a = std::log(arma::det((e.t() * e) / T));
        double b = (p * N * N + N + M) / static_cast<double>(T);

        aic(p - 1) = a + 2.0 * b;
        bic(p - 1) = a + std::log(static_cast<double>(T)) * b;
        hq(p - 1)  = a + 2.0 * b * std::log(std::log(static_cast<double>(T)));
    }

    // Return results as struct
    AICBICResult result;
    result.aic = aic.index_min() + 1;  // Implicit conversion from arma::uword to int
    result.bic = bic.index_min() + 1;  // Implicit conversion from arma::uword to int
    result.hq = hq.index_min() + 1;    // Implicit conversion from arma::uword to int
    return result;
}
