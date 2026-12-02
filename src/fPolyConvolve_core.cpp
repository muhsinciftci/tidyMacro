#include "fPolyConvolve_core.h"

arma::cube fPolyConvolve_cpp(const arma::cube& A, const arma::cube& B, int nlags) {
    int A1    = A.n_rows;
    int A3    = A.n_slices;
    int B2    = B.n_cols;
    int B3    = B.n_slices;
    int total = A3 + B3 - 1;

    arma::cube C(A1, B2, total, arma::fill::zeros);
    for (int a = 0; a < A3; a++)
        for (int b = 0; b < B3; b++)
            C.slice(a + b) += A.slice(a) * B.slice(b);

    return C.slices(0, nlags - 1);
}
