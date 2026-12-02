#ifndef TM_PLATFORM_H
#define TM_PLATFORM_H

// -----------------------------------------------------------------------
// tm_platform.h — the only place where the shared C++ core touches a host.
//
// Files named *_core.cpp / *_core.h are compiled twice from the same
// source: into the R package (default) and into the Python extension
// (python/CMakeLists.txt defines TIDYMACRO_STANDALONE). They include this
// header instead of <RcppArmadillo.h> and use only arma::, std:: and the
// tm_* helpers below — never Rcpp:: or R::.
//
//   R build          tm_stop    -> Rcpp::stop       (same messages as before)
//                    tm_warning -> Rcpp::warning
//                    tm_printf  -> Rprintf
//                    tm_qnorm   -> R::qnorm
//                    tm_rand*   -> arma::randi / randu / randn = R's RNG
//                    tm_check_interrupt -> Rcpp::checkUserInterrupt
//                    Armadillo via RcppArmadillo (R's BLAS/LAPACK)
//   Standalone build tm_stop    -> throws std::runtime_error
//                    tm_warning -> per-thread buffer, raised by the binding
//                    tm_printf  -> std::printf
//                    tm_qnorm   -> Wichura AS241, the algorithm of R's qnorm
//                    tm_rand*   -> xoshiro256++ (rng_tidymacro.h), tm_set_seed
//                    tm_check_interrupt -> no-op
//                    plain Armadillo (+ OpenBLAS / LAPACK)
//
// The R build therefore runs exactly the calls it ran before the split.
// -----------------------------------------------------------------------

#ifdef TIDYMACRO_STANDALONE

#include <armadillo>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include "rng_tidymacro.h"

template <typename... Args>
[[noreturn]] inline void tm_stop(const char* fmt, Args... args) {
  char buf[2048];
  std::snprintf(buf, sizeof(buf), fmt, args...);
  throw std::runtime_error(buf);
}
[[noreturn]] inline void tm_stop(const char* msg) {
  throw std::runtime_error(msg);
}

template <typename... Args>
inline void tm_printf(const char* fmt, Args... args) {
  std::printf(fmt, args...);
}
inline void tm_printf(const char* msg) { std::fputs(msg, stdout); }

// Warnings are collected per thread and handed to the host language by the
// binding after the call (Python: warnings.warn). Call on the main thread.
inline std::vector<std::string>& tm_warning_buffer() {
  static thread_local std::vector<std::string> buf;
  return buf;
}
inline void tm_warning(const std::string& msg) { tm_warning_buffer().push_back(msg); }

// Main-thread random draws of the bootstrap plans. The standalone build uses
// the package's platform-stable generator (rng_tidymacro.h), so a seed gives
// the same draws on every OS. tm_set_seed() is called by the binding.
inline tidymacro::RNG& tm_rng() {
  static thread_local tidymacro::RNG rng(42);
  return rng;
}
inline void tm_set_seed(std::uint64_t seed) { tm_rng() = tidymacro::RNG(seed); }

// n integers uniform on {lo, ..., hi}
inline arma::uvec tm_randi_uvec(arma::uword n, int lo, int hi) {
  arma::uvec v(n);
  const double width = static_cast<double>(hi) - lo + 1.0;
  for (arma::uword i = 0; i < n; ++i) {
    arma::uword k = static_cast<arma::uword>(lo + std::floor(tm_rng().unif() * width));
    v(i) = std::min<arma::uword>(k, static_cast<arma::uword>(hi));
  }
  return v;
}
inline arma::ivec tm_randi_ivec(arma::uword n, int lo, int hi) {
  return arma::conv_to<arma::ivec>::from(tm_randi_uvec(n, lo, hi));
}
// n uniforms on (0, 1)
inline arma::vec tm_randu_vec(arma::uword n) {
  arma::vec v(n);
  for (arma::uword i = 0; i < n; ++i) v(i) = tm_rng().unif();
  return v;
}

// Fill G (n_rows x n_cols) with standard normals, column by column.
inline void tm_randn_fill(arma::mat& G, arma::uword n_rows, arma::uword n_cols) {
  G.set_size(n_rows, n_cols);
  for (arma::uword i = 0; i < G.n_elem; ++i) G(i) = tm_rng().norm();
}

// Long main-thread loops poll for a user interrupt (R only).
inline void tm_check_interrupt() {}

// Standard normal quantile, lower tail, p in (0, 1). Wichura (1988) AS241
// PPND16 — the algorithm and coefficients of R's qnorm() (nmath/qnorm.c).
inline double tm_qnorm(double p) {
  if (std::isnan(p) || p < 0.0 || p > 1.0) return arma::datum::nan;
  if (p == 0.0) return -arma::datum::inf;
  if (p == 1.0) return  arma::datum::inf;
  const double q = p - 0.5;
  double r, val;
  if (std::fabs(q) <= .425) {
    r = .180625 - q * q;
    val =
        q * (((((((r * 2509.0809287301226727 +
                   33430.575583588128105) * r + 67265.770927008700853) * r +
                 45921.953931549871457) * r + 13731.693765509461125) * r +
               1971.5909503065514427) * r + 133.14166789178437745) * r +
             3.387132872796366608)
        / (((((((r * 5226.495278852545925 +
                 28729.085735721942674) * r + 39307.89580009271061) * r +
               21213.794301586595867) * r + 5394.1960214247511077) * r +
             687.1870074920579083) * r + 42.313330701600911252) * r + 1.);
    return val;
  }
  const double lp = std::log((q > 0) ? (0.5 - p + 0.5) : p);
  r = std::sqrt(-lp);
  if (r <= 5.) {
    r += -1.6;
    val = (((((((r * 7.7454501427834140764e-4 +
                 .0227238449892691845833) * r + .24178072517745061177) *
               r + 1.27045825245236838258) * r +
              3.64784832476320460504) * r + 5.7694972214606914055) *
            r + 4.6303378461565452959) * r +
           1.42343711074968357734)
        / (((((((r *
                 1.05075007164441684324e-9 + 5.475938084995344946e-4) *
                r + .0151986665636164571966) * r +
               .14810397642748007459) * r + .68976733498510000455) *
             r + 1.6763848301838038494) * r +
            2.05319162663775882187) * r + 1.);
  } else {
    r += -5.;
    val = (((((((r * 2.01033439929228813265e-7 +
                 2.71155556874348757815e-5) * r +
                .0012426609473880784386) * r + .026532189526576123093) *
              r + .29656057182850489123) * r +
             1.7848265399172913358) * r + 5.4637849111641143699) *
           r + 6.6579046435011037772)
        / (((((((r *
                 2.04426310338993978564e-15 + 1.4215117583164458887e-7) *
                r + 1.8463183175100546818e-5) * r +
               7.868691311456132591e-4) * r + .0148753612908506148525)
             * r + .13692988092273580531) * r +
            .59983220655588793769) * r + 1.);
  }
  return (q < 0.0) ? -val : val;
}

#else  // ---- R package build (default) -----------------------------------

#include <RcppArmadillo.h>
#include <R_ext/Print.h>
#include <utility>

template <typename... Args>
[[noreturn]] inline void tm_stop(const char* fmt, Args&&... args) {
  Rcpp::stop(fmt, std::forward<Args>(args)...);
}

template <typename... Args>
inline void tm_printf(const char* fmt, Args&&... args) {
  Rprintf(fmt, std::forward<Args>(args)...);
}
// Plain-message overload: a format string that is not a literal triggers
// -Wformat-security (CRAN flags it), so print it through "%s".
inline void tm_printf(const char* msg) { Rprintf("%s", msg); }

inline double tm_qnorm(double p) { return R::qnorm(p, 0.0, 1.0, 1, 0); }

inline void tm_warning(const std::string& msg) { Rcpp::warning(msg); }

// Main-thread random draws: exactly the Armadillo calls the package always
// made, which RcppArmadillo routes to R's RNG (so set.seed() reproduces).
inline arma::uvec tm_randi_uvec(arma::uword n, int lo, int hi) {
  return arma::randi<arma::uvec>(n, arma::distr_param(lo, hi));
}
inline arma::ivec tm_randi_ivec(arma::uword n, int lo, int hi) {
  return arma::randi<arma::ivec>(n, arma::distr_param(lo, hi));
}
inline arma::vec tm_randu_vec(arma::uword n) { return arma::randu<arma::vec>(n); }
inline void tm_randn_fill(arma::mat& G, arma::uword n_rows, arma::uword n_cols) {
  G.randn(n_rows, n_cols);
}

inline void tm_check_interrupt() { Rcpp::checkUserInterrupt(); }

#endif  // TIDYMACRO_STANDALONE

#endif  // TM_PLATFORM_H
