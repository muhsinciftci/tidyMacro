# Refactor safety net: every case in helper-baseline-cases.R must reproduce
# the output saved from the CRAN version by tools/make_baseline.R.
# Same platform and BLAS => results are expected to be bit-identical; the
# tolerance only absorbs BLAS differences between machines.

test_that("baseline cases reproduce the saved reference outputs", {
  dir <- test_path("_baseline")
  skip_if_not(dir.exists(dir), "no baseline directory")
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  skip_if(length(files) == 0, "no baseline files")

  for (f in files) {
    nm <- tools::file_path_sans_ext(basename(f))
    expect_true(nm %in% names(baseline_cases), info = nm)
    old <- readRDS(f)
    new <- baseline_cases[[nm]]()$output
    expect_equal(new, old, tolerance = 1e-12, info = nm)
  }
})
