#include "fGenerateVARData_core.h"

arma::mat fGenerateVARData_cpp(const arma::mat& y,
                           int p,
                           int c,
                           const arma::mat& beta,
                           const arma::mat& residuals) {

    const int T  = y.n_rows;
    const int N  = y.n_cols;
    const int Np = N * p;

    arma::mat ynext(T, N, arma::fill::none);
    ynext.rows(0, p - 1) = y.rows(0, p - 1);

    arma::rowvec const_term;
    arma::mat    pi;

    if (c == 1) {
        const_term = beta.row(0);
        pi         = beta.rows(1, beta.n_rows - 1);
    } else {
        const_term = arma::zeros<arma::rowvec>(N);
        pi         = beta;
    }

    arma::vec ylag_vec(Np);
    for (int lag = 0; lag < p; ++lag) {
        for (int j = 0; j < N; ++j) {
            ylag_vec(lag * N + j) = y(p - 1 - lag, j);
        }
    }

    const int T_iter = T - p;
    for (int i = 0; i < T_iter; ++i) {
        for (int j = 0; j < N; ++j) {
            double sum = const_term(j);
            for (int k = 0; k < Np; ++k) {
                sum += pi(k, j) * ylag_vec(k);
            }
            sum += residuals(i, j);
            ynext(p + i, j) = sum;
        }
        for (int lag = 0; lag < p; ++lag) {
            for (int j = 0; j < N; ++j) {
                ylag_vec(lag * N + j) = ynext(p + i - lag, j);
            }
        }
    }

    return ynext;
}
