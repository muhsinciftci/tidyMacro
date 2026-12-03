# Refactor safety net: every case in helper-baseline-cases.R must reproduce
# the output saved from the CRAN version by tools/make_baseline.R
# (boot_max_corrected already uses the 1.2.0 `scaling` convention, see NEWS;
# for bq_irf and boot_bq the Linux reference outputs were carried over to the
# 1.2.0 per-shock unit effect normalisation, column j * s_j / old[j, j, 1]).
#
# The reference files were generated on Linux (reference BLAS). On another
# platform (e.g. macOS Accelerate, -O3 -flto) the last bits can differ, so the
# default tolerance is 1e-8 (relative, via expect_equal). That still catches
# any real regression, which shows up far above 1e-8.
# Same-machine bit-identity (pre-refactor build vs new build) was checked
# separately. Set TIDYMACRO_BASELINE_STRICT=true to use 1e-12 for every case,
# e.g. when the reference files were regenerated on the machine running the
# tests. Exception in the default mode: nllp (nonlinear LP with HAC SEs) uses
# 1e-7, as in python/tests/test_against_r.py; its HAC SEs differ by ~1.5e-8
# relative between Linux and macOS.

test_that("baseline cases reproduce the saved reference outputs", {
  dir <- test_path("_baseline")
  skip_if_not(dir.exists(dir), "no baseline directory")
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  skip_if(length(files) == 0, "no baseline files")

  strict <- identical(tolower(Sys.getenv("TIDYMACRO_BASELINE_STRICT")), "true")
  tol <- if (strict) 1e-12 else 1e-8
  tol_case <- if (strict) numeric(0) else c(nllp = 1e-7)

  for (f in files) {
    nm <- tools::file_path_sans_ext(basename(f))
    expect_true(nm %in% names(baseline_cases), info = nm)
    old <- readRDS(f)
    new <- baseline_cases[[nm]]()$output
    tol_nm <- if (nm %in% names(tol_case)) tol_case[[nm]] else tol
    expect_equal(new, old, tolerance = tol_nm, info = nm)
  }
})
