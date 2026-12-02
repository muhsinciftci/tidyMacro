#define ARMA_DONT_USE_OPENMP

#include "fHDShock_core.h"
#include "fVARPosterior_core.h"

HDShockResult fHDCompute_cpp(const arma::mat& y,
                             const arma::mat& beta,
                             const arma::mat& B,
                             int p, int c,
                             const arma::mat& exog) {

    const arma::uword N    = y.n_cols;
    const arma::uword Np   = N * static_cast<arma::uword>(p);
    const arma::uword nex  = exog.is_empty() ? 0u : exog.n_cols;

    if (B.n_rows != N || B.n_cols != N) tm_stop("B must be N x N.");
    if (beta.n_cols != N)               tm_stop("beta must have one column per variable.");

    arma::mat Y, X;
    fVARDesign_cpp(y, p, c, exog, Y, X);
    const arma::uword nobs = Y.n_rows;
    if (beta.n_rows != X.n_cols) tm_stop("beta and the VAR design are incompatible.");

    // Companion matrix of the endogenous lag block.
    arma::mat Fcomp(Np, Np, arma::fill::zeros);
    Fcomp.rows(0, N - 1) = beta.rows(c, c + Np - 1).t();
    if (Np > N) Fcomp.submat(N, 0, Np - 1, Np - N - 1) = arma::eye<arma::mat>(Np - N, Np - N);

    // Structural shocks e_t = B^{-1} u_t, stored as N x nobs.
    const arma::mat resid = Y - X * beta;
    arma::mat eps;
    if (!arma::solve(eps, B, resid.t())) tm_stop("The impact matrix B is singular.");

    arma::mat B_big(Np, N, arma::fill::zeros);
    B_big.rows(0, N - 1) = B;

    // ---- contribution of each structural shock ------------------------
    // Companion recursion  s_t = B_big e_t + Fcomp s_{t-1}, run once per shock.
    arma::cube shock(nobs + p, N, N, arma::fill::zeros);
    arma::vec  state(Np);
    for (arma::uword j = 0; j < N; ++j) {
        state.zeros();
        for (arma::uword t = 0; t < nobs; ++t) {
            state = Fcomp * state + B_big.col(j) * eps(j, t);
            for (arma::uword i = 0; i < N; ++i) shock(t + p, i, j) = state(i);
        }
    }

    // ---- initial condition --------------------------------------------
    // X.row(0) holds y_{0}, ..., y_{-p+1}: the state vector at the last
    // pre-sample date, propagated forward with no forcing.
    arma::mat init(nobs + p, N, arma::fill::zeros);
    state = X.row(0).cols(c, c + Np - 1).t();
    for (arma::uword i = 0; i < N; ++i) init(p - 1, i) = state(i);
    for (arma::uword t = 0; t < nobs; ++t) {
        state = Fcomp * state;
        for (arma::uword i = 0; i < N; ++i) init(t + p, i) = state(i);
    }

    // ---- intercept -----------------------------------------------------
    arma::mat cons(nobs + p, N, arma::fill::zeros);
    if (c > 0) {
        arma::vec CC(Np, arma::fill::zeros);
        CC.head(N) = beta.row(0).t();
        state.zeros();
        for (arma::uword t = 0; t < nobs; ++t) {
            state = Fcomp * state + CC;
            for (arma::uword i = 0; i < N; ++i) cons(t + p, i) = state(i);
        }
    }

    // ---- exogenous regressors ------------------------------------------
    arma::cube exo(nobs + p, N, std::max<arma::uword>(nex, 1u), arma::fill::zeros);
    if (nex > 0) {
        const arma::mat Xex = exog.rows(p, exog.n_rows - 1);
        for (arma::uword e = 0; e < nex; ++e) {
            arma::vec EE(Np, arma::fill::zeros);
            EE.head(N) = beta.row(c + Np + e).t();
            state.zeros();
            for (arma::uword t = 0; t < nobs; ++t) {
                state = Fcomp * state + EE * Xex(t, e);
                for (arma::uword i = 0; i < N; ++i) exo(t + p, i, e) = state(i);
            }
        }
    }

    // ---- total ----------------------------------------------------------
    arma::mat endo = init + cons;
    for (arma::uword j = 0; j < N; ++j) endo += shock.slice(j);
    if (nex > 0) for (arma::uword e = 0; e < nex; ++e) endo += exo.slice(e);

    // The first p rows are pre-sample; NaN-pad them so plots align with y.
    // `init` carries the state at row p-1, which is observable.
    const double nan = arma::datum::nan;
    for (arma::uword t = 0; t + 1 < static_cast<arma::uword>(p); ++t) {
        for (arma::uword i = 0; i < N; ++i) init(t, i) = nan;
    }
    for (arma::uword t = 0; t < static_cast<arma::uword>(p); ++t) {
        for (arma::uword i = 0; i < N; ++i) {
            for (arma::uword j = 0; j < N; ++j) shock(t, i, j) = nan;
            cons(t, i) = nan;
            endo(t, i) = nan;
            if (nex > 0) for (arma::uword e = 0; e < nex; ++e) exo(t, i, e) = nan;
        }
    }

    HDShockResult out;
    out.shock = shock;
    out.init  = init;
    out.cons  = cons;
    out.exo   = exo;
    out.endo  = endo;
    return out;
}
