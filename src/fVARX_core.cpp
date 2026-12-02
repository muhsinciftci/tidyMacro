#include "fVARX_core.h"
#include "fLagMakerMatrix_core.h"
using namespace arma;

// Internal C++ function (called from other C++ code)
VARXResult fVARX_cpp(const arma::mat& y, const arma::mat& ex, int p, int c) {

    const int T = y.n_rows;
    const arma::mat yfinal = y.rows(p, T - 1);

    arma::mat X;
    if (c == 1) {
        X = arma::ones<arma::mat>(T - p, 1);
        X = arma::join_rows(X, fLagMakerMatrix_cpp(y, p));
        X = arma::join_rows(X, ex.rows(p, T - 1));
        if (p > 0) {
            X = arma::join_rows(X, fLagMakerMatrix_cpp(ex, p));
        }
    } else {
        X = fLagMakerMatrix_cpp(y, p);
        X = arma::join_rows(X, ex.rows(p, T - 1));
        if (p > 0) {
            X = arma::join_rows(X, fLagMakerMatrix_cpp(ex, p));
        }
    }

    const arma::mat beta = arma::solve(X.t() * X, X.t() * yfinal,
                                       arma::solve_opts::fast);

    // Return results as struct
    VARXResult result;
    result.beta = beta;
    result.residuals = yfinal - X * beta;
    return result;
}
