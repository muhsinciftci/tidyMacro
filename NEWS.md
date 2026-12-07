# tidyMacro 1.2.0

## Internal

* The C++ code is being split into a shared core (`src/*_core.cpp`, plus
  `se_newey_west.cpp` and `lp_sample.h`) that is free of Rcpp, and thin
  Rcpp wrappers. The core is also compiled into the Python package
  (`python/`). Modules moved so far: `fLagMakerMatrix`, `fVAR`, `fWoldIRF`,
  `fCholeskyIRF`, `fFEVDChol`, `fLP`, `fCompanionMatrix`, `fCheckStability`,
  `fGetBands`, the bootstrap engine (`fBootstrapVAR`, bias correction),
  `fBootstrapChol` / `fBootstrapCholCorrected`, `fBQIRF`, `fBootstrapBQ`,
  `fMaxIRF`, `fBootstrapMax(Corrected)`, `fUhligMaxShare`, `fUhligIRF`,
  `fBootstrapUhlig(Corrected)`, `fOLS`, `fGetShock`, `fPolyConvolve`,
  `fSpectralFEVD`, `fGenerateVARData`, `fAICBIC`, `fVARX`, `fHistDec`,
  `fMBBVAR`, `fBootstrapIVMBB`, `fFEVDIV`, `fHDIV`, `fBootstrapHDIV`,
  `fMSW`, `fBootstrapIVInvertible`, `fBootstrapIVRecover`, the IV impact
  columns (`fRecoverBIV_cpp`, `fRecoverBIVMulti_cpp`) and the sign /
  narrative / sign+IV block (`fSignRestr` engine, `fVARPosterior_cpp`,
  `fSignRestrictions_cpp`, `fCheckNarrative_cpp`, `fGenerateQ`,
  `fCheckRestrictions`), the remaining local projections (`fLPIV`, `fNLLP`,
  `fLPPanel`, `fLPDID`, plus `se_cluster` and `panel_shift.h`),
  `fHDShock` and `fHeteroIRF` / `fBootstrapHetero`, so every function of the
  R package now has a Python twin. No user-visible change:
  results (including `set.seed()` bootstrap draws) and error messages are
  identical (checked by `tests/testthat/test-baseline.R` against the 1.1.2
  outputs).

## Bug fixes

* `fBootstrapIVRecover()` now checks that `delta` has `1 + N*(r+1)` values
  (the coefficients returned by `fTestInvertibility()`) and stops with an
  error otherwise. A `delta` of any other length used to crash the R session.

## Documentation

* The help pages of `Gali1999`, `Bloom2009` and `BeaudryPortier2014` now
  match the data: `Gali1999` has 307 quarters (1947 Q2 – 2023 Q4, dates are
  quarter starts), `Bloom2009` 611 months (July 1962 – May 2013), and
  `BeaudryPortier2014` 263 rows.

## New features

* `fIRF()` gains `normalize = list(variable, shock, size)` for a unit effect
  normalisation: the responses to `shock` are rescaled so that the impact
  response of `variable` equals `size` (e.g. 0.25 for a 25 basis point rate
  rise). Every bootstrap or posterior draw is scaled by its own impact
  response and the bands are recomputed from the scaled draws, so the band of
  `variable` collapses to `size` on impact. Supported for Cholesky,
  Blanchard-Quah, LR-max and Uhlig (with the bootstrap result as `bands`),
  `fSignRestr()` fits (needs `store_draws = TRUE`; weighted percentiles when
  narrative importance weights are used), `fBootstrapIVMBB()`,
  `fBootstrapHetero()`, `fMSW()` and LP fits. FEVDs and historical
  decompositions are unchanged. `fPlotIRF()` passes `normalize` through.
* `fBootstrapIVInvertible()` and `fBootstrapIVRecover()` gain `unit`, `size`,
  `unit_var` and `store_draws`. With `unit = TRUE`, each draw is normalised so
  that the impact response of `unit_var` equals `size`; `store_draws = TRUE`
  returns the draws.
* New `fHeteroCV()` and `fBootstrapHeteroCV()`: identification through
  heteroskedasticity from user-supplied regime dates, with no instrument
  (Rigobon 2003; Lanne and Luetkepohl 2008). `regime` marks each residual
  row as base (0), high variance (1) or unused (`NA`). `method = "LL"`
  returns the full decomposition Sigma0 = B B', Sigma1 = B diag(lambda) B'
  and the shock picked by `shock` (1 = largest variance ratio);
  `method = "RS"` gives the Rigobon-Sack column, valid when only one shock
  changes variance. The bootstrap resamples residuals within each regime
  with the dates fixed and also returns the lambdas of every draw. With
  fixed VAR coefficients the LL estimate is the maximum of the
  `svars::id.cv()` likelihood (validated in `inst/validation`).
* New `fTestHeteroCV()`: tests whether heteroskedasticity identifies the
  shocks with two volatility regimes (Luetkepohl, Meitz, Netsunajev and
  Saikkonen 2021). For every block of consecutive relative variances it tests
  H0: lambda_{s+1} = ... = lambda_{s+r} with the statistic of their eq. (15),
  asymptotically chi-square with (r + 2)(r - 1) / 2 degrees of freedom, and
  kurtosis parameters estimated per regime (`kurtosis = "estimate"`, the
  default) or set to zero (`"gaussian"`). The pairwise Wald test with one
  degree of freedom used elsewhere over-rejects when two lambdas are equal.
* New `fTestHeteroRank()`: tests that the last K - r structural shocks of a
  given B are homoskedastic, i.e. that at most r shocks are heteroskedastic
  (Lanne and Saikkonen 2007 Q1 and Q2 portmanteau tests, Luetkepohl and
  Milunovich 2016 LM test). Port of `svar_sv_tests.m` from the Bertsche and
  Braun SV-SVAR replication code; reproduces its saved outputs.

## Behaviour changes

* `fBootstrapMax()` / `fBootstrapMaxCorrected()`: `scaling = c(var, size)` now
  sets the impact response of `var` to `size`, as in `fBQIRF()` and
  `fBootstrapBQ()`. Before, it was set to `1 / size`. Results with
  `size = 1` are unchanged; for other sizes every response is multiplied by
  `size^2` relative to the old output.
* `fBootstrapMax()`: draws whose impact response of the scaling variable is
  zero are dropped (with the usual warning) instead of entering the bands
  unscaled.
* `fBQIRF()` and `fBootstrapBQ()`: `scaling = c(k, size)` now applies the
  unit effect normalisation of Stock and Watson (2016, 2018) to every shock:
  the responses to shock `j` are divided by its own impact response on
  variable `j` (shock `j` raises variable `j` by one unit on impact), and
  shock `k` is set to `size`. Before, the whole cube was divided by the
  impact response of shock `k`, so only shock `k` was normalised and the
  other shocks were in arbitrary units. The responses to shock `k` are
  unchanged.
* `fBQIRF()` and `fBootstrapBQ()`: `scaling` is validated, and a zero impact
  response is an error (`fBQIRF()`) or a dropped draw (`fBootstrapBQ()`)
  instead of `Inf`.
* Bootstrap draw arrays (`bootchol`, `bootbq`, `bootmax`, `bootuhlig`) store a
  failed draw as `NaN` rather than leaving its memory uninitialised. Bands
  are unaffected.
