#include "fGenerateQ_core.h"
#include <stdexcept>

void fGenerateQ_inplace(arma::mat& Q,
                        arma::mat& R,
                        arma::mat& G,
                        const arma::uword N) {
    if (N == 0u) {
        tm_stop("N must be positive.");
    }

    tm_randn_fill(G, N, N);
    arma::qr_econ(Q, R, G);

    for (arma::uword j = 0; j < N; ++j) {
        if (R(j, j) < 0.0) {
            Q.col(j) *= -1.0;
        }
    }
}

void fGenerateQ_inplace(arma::mat& Q,
                        const arma::uword N,
                        tidymacro::RNG& rng) {
    if (N == 0u) {
        throw std::invalid_argument("N must be positive.");
    }

    // Gram-Schmidt on i.i.d. Gaussian columns yields the Q factor of the QR
    // decomposition with a positive diagonal in R, i.e. the Haar draw above.
    // Columns are filled in the same order as a column-major Gaussian matrix,
    // and a second orthogonalisation pass (CGS2) keeps Q orthonormal to
    // machine precision.
    Q.set_size(N, N);
    for (arma::uword j = 0; j < N; ++j) {
        double* q = Q.colptr(j);
        double nrm2 = 0.0;
        do {
            for (arma::uword i = 0; i < N; ++i) q[i] = rng.norm();
            for (int pass = 0; pass < 2; ++pass) {
                for (arma::uword l = 0; l < j; ++l) {
                    const double* ql = Q.colptr(l);
                    double d = 0.0;
                    for (arma::uword i = 0; i < N; ++i) d += ql[i] * q[i];
                    for (arma::uword i = 0; i < N; ++i) q[i] -= d * ql[i];
                }
            }
            nrm2 = 0.0;
            for (arma::uword i = 0; i < N; ++i) nrm2 += q[i] * q[i];
        } while (!(nrm2 > 1e-24));   // probability-zero degenerate draw
        const double inv = 1.0 / std::sqrt(nrm2);
        for (arma::uword i = 0; i < N; ++i) q[i] *= inv;
    }
}

arma::mat fGenerateQ_cpp(int N) {
    if (N <= 0) {
        tm_stop("N must be positive.");
    }

    arma::mat Q;
    arma::mat R;
    arma::mat G;
    fGenerateQ_inplace(Q, R, G, static_cast<arma::uword>(N));
    return Q;
}
