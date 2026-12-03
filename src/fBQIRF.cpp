#include "fBQIRF.h"
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// fBQIRF_cpp, the scaling check and fBQIRFChecked_cpp live in fBQIRF_core.cpp
// (shared core).

// Parse an R `scaling = c(variable, size)` argument on the main thread.
// Shared by fBQIRF, fBootstrapBQ, fBootstrapMax and fBootstrapMaxCorrected.
void fParseScaling_cpp(Rcpp::Nullable<arma::vec> scaling, int N,
                       bool& has_scaling, int& idx_0based, double& shock_size) {
  arma::vec s;
  if (scaling.isNotNull()) s = Rcpp::as<arma::vec>(scaling);
  fCheckScaling_cpp(scaling.isNotNull() ? &s : nullptr, N,
                    has_scaling, idx_0based, shock_size);
}

//' Compute Blanchard-Quah (BQ) Impulse Response Functions
//'
//' @param wold Wold representation cube (N x N x horizon+1), where
//'   \code{wold[,,h]} contains the Wold IRF at horizon h
//' @param K N x N contemporaneous impact matrix from BQ identification,
//'   obtained by solving C(1) K = D, where D is the lower Cholesky
//'   factor of the long-run covariance matrix.
//' @param scaling Optional numeric vector \code{c(k, size)}. Applies the
//'   unit effect normalisation of Stock and Watson (2016, 2018) to every
//'   shock and sets shock \code{k} (1-based) to \code{size}: on impact,
//'   shock \code{k} moves variable \code{k} by \code{size} and every other
//'   shock \eqn{j} moves variable \eqn{j} by one unit. When omitted the
//'   shocks have unit standard deviation.
//'
//' @return A cube (N x N x horizon+1) of long-run identified impulse response
//'   functions.
//'
//' @details
//' Computes structural impulse response functions under the Blanchard-Quah
//' (1989) long-run identification scheme. For each horizon h the structural
//' IRF is computed as:
//' \deqn{IRF_h = \Psi_h \cdot K}
//' where \eqn{\Psi_h} is the Wold representation at horizon h and K is the
//' contemporaneous impact matrix implied by the long-run restrictions.
//'
//' By default the shocks have unit standard deviation. With
//' \code{scaling = c(k, size)} every shock is put on the unit effect
//' normalisation of Stock and Watson (2016, eq. 32): the responses to shock
//' \eqn{j} are divided by its impact response on variable \eqn{j},
//' \deqn{IRF_h[, j] \leftarrow IRF_h[, j] \, s_j / IRF_0[j, j],}{IRF_h[, j] <- IRF_h[, j] * s_j / IRF_0[j, j],}
//' with \eqn{s_k} = \code{size} and \eqn{s_j = 1} for \eqn{j \neq k}{j != k}. Shock
//' \code{k} then raises variable \code{k} by \code{size} on impact (e.g.
//' 0.25 for a 25 basis point rise in a policy rate measured in percent), and
//' every other shock raises its own variable by one unit. Each shock is
//' divided by its own impact response; a common factor for all shocks would
//' put the shocks other than \code{k} in arbitrary units. A zero impact
//' response cannot be normalised and is an error. To normalise a single
//' shock on any variable, use \code{fIRF(normalize = ...)}.
//'
//' Before version 1.2.0 the whole cube was divided by \eqn{IRF_0[k, k]}
//' and multiplied by \code{size}: shock \code{k} was the same as now,
//' the other shocks were not normalised on their own impact responses.
//'
//' @references
//' Blanchard, O. J., & Quah, D. (1989). The dynamic effects of aggregate
//' demand and supply disturbances. \emph{American Economic Review}, 79(4),
//' 655--673.
//'
//' Stock, J. H., & Watson, M. W. (2016). Dynamic factor models,
//' factor-augmented vector autoregressions, and structural vector
//' autoregressions in macroeconomics. In J. B. Taylor & H. Uhlig (Eds.),
//' \emph{Handbook of Macroeconomics} (Vol. 2A, pp. 415--525). Elsevier.
//'
//' Stock, J. H., & Watson, M. W. (2018). Identification and estimation of
//' dynamic causal effects in macroeconomics using external instruments.
//' \emph{Economic Journal}, 128(610), 917--948.
//'
//' @examples
//' set.seed(123)
//' y    <- matrix(rnorm(400), ncol = 2)
//' VAR  <- fVAR(y, p = 2, c = 1)
//' wold <- fWoldIRF(VAR, horizon = 20)
//'
//' # Map the long-run Cholesky factor to contemporaneous impacts
//' C1 <- apply(wold, c(1, 2), sum)
//' D1 <- t(chol(C1 %*% VAR$sigma %*% t(C1)))
//' K  <- solve(C1, D1)
//' bqirf <- fBQIRF(wold, K)
//' bqirf[, 1, 1]
//'
//' # Unit effect normalisation: shock 1 raises variable 1 by 0.25 on impact,
//' # shock 2 raises variable 2 by 1
//' bqirf_norm <- fBQIRF(wold, K, scaling = c(1, 0.25))
//' bqirf_norm[, , 1]
//'
//' @export
// [[Rcpp::export]]
arma::cube fBQIRF(const arma::cube& wold, const arma::mat& K,
                  Rcpp::Nullable<arma::vec> scaling = R_NilValue) {
  arma::vec s;
  if (scaling.isNotNull()) s = Rcpp::as<arma::vec>(scaling);
  return fBQIRFChecked_cpp(wold, K, scaling.isNotNull() ? &s : nullptr);
}
