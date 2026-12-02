#include <RcppArmadillo.h>
#include "fCheckRestrictions.h"
// [[Rcpp::depends(RcppArmadillo)]]

// Non-exported routines live in fCheckRestrictions_core.cpp (shared core).

//' Check Sign Restrictions for One Shock
//'
//' For a candidate orthonormal rotation Q applied to the Cholesky IRFs,
//' tests whether the impulse responses for a given shock satisfy the imposed
//' sign restrictions at all specified horizons.
//'
//' @param irf N x N x H cube of structural IRFs (e.g. \code{cholirf \%*\% Q}
//'   slice-by-slice).
//' @param shock Integer (1-indexed). Which column of \code{irf} to examine.
//' @param restr Numeric row vector of length N. Sign restrictions per variable:
//'   \code{+1} (must be positive), \code{-1} (must be negative), \code{0} (unrestricted).
//' @param hor_vec Integer vector of horizons to check (1-indexed, where 1 = impact).
//'
//' @return Integer scalar:
//'   \itemize{
//'     \item \code{+1} all restrictions pass at every checked horizon
//'     \item \code{ 0} all restrictions fail at every horizon; flipping the sign of
//'       this shock column would fix them all
//'     \item \code{-1} mixed result; this draw of Q must be discarded
//'   }
//'
//' @details
//' Implements the restriction-checking step of the algorithm in Rubio-Ramirez,
//' Waggoner & Zha (2010). Restrictions with \code{restr[i] = 0} are treated as
//' "generic" (no restriction) and are ignored when counting satisfied constraints.
//'
//' @examples
//' set.seed(123)
//' y        <- matrix(rnorm(600), ncol = 3)
//' VAR      <- fVAR(y, p = 2, c = 1)
//' wold     <- fWoldIRF(VAR, horizon = 20)
//' cholirf  <- fCholeskyIRF(wold, t(chol(VAR$sigma)))
//'
//' Q   <- fGenerateQ(3)
//' irf <- array(NA_real_, dim = dim(cholirf))
//' for (h in seq_len(dim(irf)[3])) irf[, , h] <- cholirf[, , h] %*% Q
//'
//' # Shock 3 should lower variables 1 and 2 and raise variable 3 on impact
//' fCheckRestrictions(irf, shock = 3, restr = c(-1, -1, 1), hor_vec = 1L)
//'
//' @seealso \code{\link{fGenerateQ}}, \code{\link{fSignRestr}}
//'
//' @export
// [[Rcpp::export]]
int fCheckRestrictions(const arma::cube&   irf,
                       int                 shock,
                       const arma::rowvec& restr,
                       const arma::uvec&   hor_vec) {
    return fCheckRestrictionsChecked_cpp(irf, shock, restr, hor_vec);
}
