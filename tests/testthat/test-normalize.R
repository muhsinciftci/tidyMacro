# Unit effect normalisation: fIRF(normalize = ...) and the related C++ changes
# (inst/tidyMacro_unit_normalization_plan.md, sections 4, 5 and 7).

SIGN2 <- matrix(c(1, 1, -1, 1), 2, 2)   # shock 1: (+,+); shock 2: (-,+)

norm_fixture <- function() {
  y <- sim_var(T = 200L, seed = 11L)
  colnames(y) <- c("y1", "y2")
  fit  <- fVAR(y, p = 1L, c = 1L)
  wold <- fWoldIRF(fit, horizon = 6L)
  list(y = y, fit = fit, wold = wold,
       chol = fCholeskyIRF(wold, t(chol(fit$sigma))))
}

# Point and every band of `variable` on impact equal `size`; bands ordered.
expect_unit_impact <- function(d, variable, size) {
  imp <- d[d$variable == variable & d$horizon == 0L, ]
  expect_true(nrow(imp) > 0L)
  expect_equal(imp$point, rep(size, nrow(imp)), tolerance = 1e-12)
  b <- imp[!is.na(imp$band), ]
  expect_equal(b$lower, rep(size, nrow(b)), tolerance = 1e-10)
  expect_equal(b$upper, rep(size, nrow(b)), tolerance = 1e-10)
  expect_true(all(d$lower <= d$upper + 1e-12, na.rm = TRUE))
  expect_true(all(is.finite(d$point)))
}

test_that("normalize = NULL leaves fIRF output unchanged", {
  x <- norm_fixture()
  set.seed(1)
  boot <- fBootstrapChol(x$y, x$fit, 40L, 6L, n_threads = NT)
  expect_identical(fIRF(x$chol, bands = boot),
                   fIRF(x$chol, bands = boot, normalize = NULL))
})

test_that("Cholesky: every draw is scaled by its own impact response", {
  x <- norm_fixture()
  set.seed(2)
  boot <- fBootstrapChol(x$y, x$fit, 80L, 6L, n_threads = NT)
  d <- fIRF(x$chol, bands = boot, varnames = colnames(x$y),
            normalize = list(variable = "y2", shock = 2, size = 0.25))
  expect_equal(unique(d$shock), "Shock 2")
  expect_unit_impact(d, "y2", 0.25)

  # Section 9 of the plan, written out by hand
  dk <- sweep(boot$bootchol[, 2, , ], 3, 0.25 / boot$bootchol[2, 2, 1, ], `*`)
  q  <- function(p) apply(dk, c(1, 2), quantile, probs = p, type = 7)
  pt <- x$chol[, 2, ] * 0.25 / x$chol[2, 2, 1]
  b90 <- d[d$band == "90%", ]
  b90 <- b90[order(b90$horizon, match(b90$variable, colnames(x$y))), ]
  expect_equal(b90$point, as.vector(pt), tolerance = 1e-12)
  expect_equal(b90$lower, as.vector(q(0.05)), tolerance = 1e-12)
  expect_equal(b90$upper, as.vector(q(0.95)), tolerance = 1e-12)
})

test_that("BQ, LR-max and Uhlig bands collapse to size on impact", {
  x <- norm_fixture()
  C1 <- apply(x$wold, c(1, 2), sum)
  K  <- solve(C1, t(chol(C1 %*% x$fit$sigma %*% t(C1))))
  set.seed(3)
  bq <- fBootstrapBQ(x$y, x$fit, 60L, 6L, n_threads = NT)
  expect_unit_impact(fIRF(fBQIRF(x$wold, K), bands = bq,
                          normalize = list(variable = 1, shock = 1, size = 2)),
                     "y1", 2)
  S <- t(chol(x$fit$sigma))
  set.seed(4)
  mx <- fBootstrapMax(x$y, x$fit, 60L, 6L, var_idx = 1L, n_threads = NT)
  expect_unit_impact(fIRF(fMaxIRF(x$wold, S, 1L), bands = mx,
                          normalize = list(variable = 2, size = -0.5)),
                     "y2", -0.5)
  set.seed(5)
  uh <- fBootstrapUhlig(x$y, x$fit, 60L, 6L, idx = 1L, n_threads = NT)
  expect_unit_impact(fIRF(fUhligIRF(x$wold, S, 1L), bands = uh,
                          normalize = list(variable = 2, size = 1)),
                     "y2", 1)
})

test_that("LR-max scaling now sets the impact response to size, as BQ does", {
  x <- norm_fixture()
  set.seed(6)
  # LR-max leaves the first Cholesky shock out, so variable 1 has no impact
  # response; normalise on variable 2.
  mx <- fBootstrapMax(x$y, x$fit, 40L, 6L, var_idx = 1L,
                      scaling = c(2, 0.25), n_threads = NT)
  expect_equal(mx$bootmax[2, 1, ], rep(0.25, 40L), tolerance = 1e-12)
  expect_equal(mx$upper[2, 1], 0.25, tolerance = 1e-12)
  expect_equal(mx$lower[2, 1], 0.25, tolerance = 1e-12)
  # a variable without impact response cannot be used: every draw is dropped
  expect_error(fBootstrapMax(x$y, x$fit, 10L, 6L, var_idx = 1L,
                             scaling = c(1, 0.25), n_threads = NT),
               "every bootstrap draw failed")
})

test_that("BQ scaling rejects a zero impact response and bad arguments", {
  w <- array(0, c(2, 2, 3)); w[, , 1] <- diag(2)
  K <- matrix(c(0, 1, 1, 0), 2, 2)          # variable 1 does not react to shock 1
  expect_error(fBQIRF(w, K, scaling = c(1, 1)), "zero")
  expect_error(fBQIRF(w, diag(2), scaling = c(3, 1)), "out of range")
  expect_error(fBQIRF(w, diag(2), scaling = c(1, 0)), "nonzero")
  expect_error(fBQIRF(w, diag(2), scaling = 1), "variable index and shock size")
  expect_equal(fBQIRF(w, diag(2), scaling = c(2, 0.5))[2, 2, 1], 0.5)
})

test_that("BQ scaling is the unit effect normalisation of every shock", {
  x <- norm_fixture()
  w  <- x$wold
  C1 <- apply(w, c(1, 2), sum)
  K  <- solve(C1, t(chol(C1 %*% x$fit$sigma %*% t(C1))))
  raw <- fBQIRF(w, K)
  sc  <- fBQIRF(w, K, scaling = c(1, 0.25))
  # shock 1 -> variable 1 moves by 0.25, shock 2 -> variable 2 by 1 on impact
  expect_equal(diag(sc[, , 1]), c(0.25, 1), tolerance = 1e-12)
  # each shock is its own column rescaled by its own impact response
  expect_equal(sc[, 1, ], raw[, 1, ] * 0.25 / raw[1, 1, 1], tolerance = 1e-12)
  expect_equal(sc[, 2, ], raw[, 2, ] / raw[2, 2, 1], tolerance = 1e-12)

  set.seed(7)
  bq <- fBootstrapBQ(x$y, x$fit, 40L, 6L, scaling = c(1, 0.25), n_threads = NT)
  # every draw normalised with its own impact responses: bands collapse
  expect_equal(bq$bootbq[1, 1, 1, ], rep(0.25, 40L), tolerance = 1e-12)
  expect_equal(bq$bootbq[2, 2, 1, ], rep(1, 40L), tolerance = 1e-12)
  expect_equal(c(bq$upper[1, 1, 1], bq$lower[1, 1, 1]), c(0.25, 0.25), tolerance = 1e-12)
  expect_equal(c(bq$upper[2, 2, 1], bq$lower[2, 2, 1]), c(1, 1), tolerance = 1e-12)
})

test_that("fSignRestr: the R percentile code reproduces the C++ summaries", {
  y <- sim_sr_data()
  r <- fSignRestr(y, p = 1, sign = SIGN2, nsteps = 5L, ndraws = 40L,
                  n_threads = NT, seed = 3, conf = c(90, 68))
  m  <- matrix(r$IRall, ncol = dim(r$IRall)[4])
  nb <- tidyMacro:::.fIRF_norm_bands(m, c(90, 68), dim(r$IRmed))
  expect_equal(nb$median, r$IRmed, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(nb$bands[["90%"]]$lower, r$bands[["90"]]$IRinf,
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(nb$bands[["68%"]]$upper, r$bands[["68"]]$IRsup,
               tolerance = 1e-12, ignore_attr = TRUE)

  rw <- fSignRestr(y, p = 1, sign = SIGN2, nsteps = 5L, ndraws = 40L,
                   n_threads = NT, seed = 4, narr_weight_mc = 100,
                   narrative = list(sign = list(shock = 1, period = 100, sign = 1)))
  expect_gt(stats::sd(rw$weights), 0)
  mw  <- matrix(rw$IRall, ncol = dim(rw$IRall)[4])
  nbw <- tidyMacro:::.fIRF_norm_bands(mw, 90, dim(rw$IRmed), weights = rw$weights)
  expect_equal(nbw$median, rw$IRmed, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(nbw$bands[["90%"]]$lower, rw$bands[["90"]]$IRinf,
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("fSignRestr: normalised median and bands come from the draws", {
  y <- sim_sr_data()
  r <- fSignRestr(y, p = 1, sign = SIGN2, nsteps = 5L, ndraws = 60L,
                  n_threads = NT, seed = 5, conf = c(90, 68))
  d <- fIRF(r, normalize = list(variable = "b", shock = 1, size = 0.25))
  expect_unit_impact(d, "b", 0.25)
  expect_equal(sort(unique(d$band)), c("68%", "90%"))

  ratio <- sweep(r$IRall[, 1, , ], 3, 0.25 / r$IRall[2, 1, 1, ], `*`)
  med <- apply(ratio, c(1, 2), quantile, probs = 0.5, type = 7)
  b90 <- d[d$band == "90%", ]
  b90 <- b90[order(b90$horizon, match(b90$variable, c("a", "b"))), ]
  expect_equal(b90$point, as.vector(med), tolerance = 1e-12)
  # the median of ratios is not the rescaled IRmed
  expect_false(isTRUE(all.equal(as.vector(med),
                                as.vector(r$IRmed[, 1, ] * 0.25 / r$IRmed[2, 1, 1]))))

  rn <- fSignRestr(y, p = 1, sign = SIGN2, nsteps = 5L, ndraws = 20L,
                   n_threads = NT, seed = 5, store_draws = FALSE)
  expect_error(fIRF(rn, normalize = list(variable = 1, shock = 1, size = 1)),
               "store_draws = TRUE")
})

test_that("a zero impact response in some draws is an error with a count", {
  x <- norm_fixture()
  set.seed(7)
  boot <- fBootstrapChol(x$y, x$fit, 30L, 6L, n_threads = NT)
  boot$bootchol[2, 2, 1, c(3, 9)] <- 0
  expect_error(fIRF(x$chol, bands = boot,
                    normalize = list(variable = 2, shock = 2, size = 1)),
               "zero in 2 of 30 bootstrap draws")
  # Cholesky: variable 1 does not react on impact to shock 2
  expect_error(fIRF(x$chol, normalize = list(variable = 1, shock = 2, size = 1)),
               "zero")
})

test_that("draw sign flips give a warning, failed draws are skipped", {
  x <- norm_fixture()
  set.seed(8)
  boot <- fBootstrapChol(x$y, x$fit, 30L, 6L, n_threads = NT)
  boot$bootchol[, 1, , 4] <- -boot$bootchol[, 1, , 4]
  expect_warning(fIRF(x$chol, bands = boot,
                      normalize = list(variable = 1, shock = 1, size = 1)),
                 "opposite sign in 1 of 30")
  boot <- fBootstrapChol(x$y, x$fit, 30L, 6L, n_threads = NT)
  boot$bootchol[, , , 5] <- NaN                     # as stored for a failed draw
  d <- fIRF(x$chol, bands = boot, normalize = list(variable = 1, shock = 1, size = 1))
  expect_unit_impact(d, "y1", 1)
})

test_that("IV invertible / recoverable: unit = FALSE is unchanged, TRUE gives size", {
  x <- proxy_fixture(T = 120L)
  set.seed(34)
  a <- fBootstrapIVInvertible(x$y, x$instr, x$fit, nboot = 25L, p = 1L, c = 1L,
                              hor = 3L, cumu = integer(), n_threads = NT)
  set.seed(34)
  b <- fBootstrapIVInvertible(x$y, x$instr, x$fit, nboot = 25L, p = 1L, c = 1L,
                              hor = 3L, cumu = integer(), n_threads = NT,
                              unit = FALSE, size = 7)
  expect_identical(a, b)

  for (v in 1:2) {
    set.seed(34)
    u <- fBootstrapIVInvertible(x$y, x$instr, x$fit, nboot = 25L, p = 1L, c = 1L,
                                hor = 3L, cumu = 2L, n_threads = NT,
                                unit = TRUE, size = 0.25, unit_var = v,
                                store_draws = TRUE)
    for (nm in c("upper", "lower", "upper2", "lower2", "median"))
      expect_equal(u[[nm]][v, 1], 0.25, tolerance = 1e-12)
    expect_equal(u$draws[v, 1, ], rep(0.25, dim(u$draws)[3]), tolerance = 1e-12)
  }
  expect_error(fBootstrapIVInvertible(x$y, x$instr, x$fit, nboot = 5L, p = 1L,
                                      c = 1L, hor = 3L, cumu = integer(),
                                      unit = TRUE, unit_var = 3L), "unit_var")
  expect_error(fBootstrapIVInvertible(x$y, x$instr, x$fit, nboot = 5L, p = 1L,
                                      c = 1L, hor = 3L, cumu = integer(),
                                      unit = TRUE, size = 0), "size")

  r <- 1L
  eps <- x$fit$residuals
  n_eff <- nrow(eps) - r
  delta <- c(0, 1, 0.2, 0.45, 0.1)
  set.seed(35)
  noise <- rnorm(n_eff, sd = 0.15)
  instr <- numeric(nrow(x$y))
  instr[2:(nrow(x$y) - r)] <- cbind(1, eps[seq_len(n_eff), ], eps[2:(n_eff + 1L), ]) %*%
    delta + noise
  set.seed(36)
  a <- fBootstrapIVRecover(x$y, instr, x$fit, noise, delta, nboot = 20L, p = 1L,
                           c = 1L, r = r, hor = 3L, cumu = integer(), n_threads = NT)
  set.seed(36)
  b <- fBootstrapIVRecover(x$y, instr, x$fit, noise, delta, nboot = 20L, p = 1L,
                           c = 1L, r = r, hor = 3L, cumu = integer(), n_threads = NT,
                           unit = FALSE)
  expect_identical(a, b)
  set.seed(36)
  u <- fBootstrapIVRecover(x$y, instr, x$fit, noise, delta, nboot = 20L, p = 1L,
                           c = 1L, r = r, hor = 3L, cumu = integer(), n_threads = NT,
                           unit = TRUE, size = -2, unit_var = 2L)
  for (nm in c("upper", "lower", "median")) expect_equal(u[[nm]][2, 1], -2, tolerance = 1e-12)
})

test_that("MBB, Hetero and MSW are rescaled on their own variable only", {
  x <- proxy_fixture(T = 120L)
  set.seed(33)
  b <- suppressMessages(fBootstrapIVMBB(x$y, x$fit, x$Z, nboot = 20L, blocksize = 5L,
                                        adjustZ = x$adjust, adjustu = x$adjust,
                                        policyvar = 1L, horizon = 3L, n_threads = NT))
  d0 <- fIRF(b)
  d  <- fIRF(b, normalize = list(variable = 1, size = 0.25))
  expect_equal(d$point, d0$point * 0.25 / b$point[1, 1], tolerance = 1e-12)
  expect_equal(d$lower, d0$lower * 0.25 / b$point[1, 1], tolerance = 1e-12)
  expect_unit_impact(d, "y1", 0.25)
  dn <- fIRF(b, normalize = list(variable = 1, size = -1))
  expect_equal(dn$lower, -d0$upper, tolerance = 1e-12)
  expect_error(fIRF(b, normalize = list(variable = 2, size = 1)),
               "normalised on another variable")

  m <- fMSW(x$fit, x$Z, x$y, x$adjust, hor = 4L, nvar = 1L, scale = 1)
  dm <- fIRF(m, normalize = list(variable = 1, size = 0.25))
  expect_equal(dm$point, fIRF(m)$point * 0.25, tolerance = 1e-12)
  expect_error(fIRF(m, normalize = list(variable = 2, size = 1)), "another variable")

  inds <- as.integer(seq_len(nrow(x$Z)) %% 2 == 0)
  set.seed(9)
  h <- fBootstrapHetero(x$y, x$fit, x$Z * inds, inds, x$adjust, nboot = 20L,
                        blocksize = 5L, hor = 3L, nvar = 1L, scale = 10,
                        n_threads = NT)
  dh <- fIRF(h, normalize = list(variable = 1, size = 1))
  expect_equal(dh$point, fIRF(h)$point / 10, tolerance = 1e-12)
})

test_that("LP: unit responses are multiplied by size, sd responses refuse", {
  df <- sim_lp_df()
  f  <- fLP(y ~ x, data = df, horizons = 3L, shock = "x", n_threads = NT)
  d  <- fIRF(f, normalize = list(size = 0.25))
  expect_equal(d$point, fIRF(f)$point * 0.25, tolerance = 1e-12)
  expect_equal(d$upper, fIRF(f)$upper * 0.25, tolerance = 1e-12)
  expect_identical(fIRF(f, normalize = list(variable = "x", size = 0.25)), d)
  expect_error(fIRF(f, normalize = list(variable = "y", size = 1)), "fLPIV")
  fs <- fLP(y ~ x, data = df, horizons = 3L, shock = "x", shock_size = "sd",
            n_threads = NT)
  expect_error(fIRF(fs, normalize = list(size = 1)), "shock_size = \"unit\"")
})

test_that("invalid normalize arguments give R errors, never crashes", {
  x <- norm_fixture()
  set.seed(10)
  boot <- fBootstrapChol(x$y, x$fit, 20L, 6L, n_threads = NT)
  bad <- list(list(variable = 1, shock = 1, size = 0),
              list(variable = 1, shock = 1, size = NA),
              list(variable = 1, shock = 1, size = Inf),
              list(variable = 1, shock = 1, size = "a"),
              list(variable = 1, shock = 1, size = c(1, 2)),
              list(variable = 1, shock = 1),
              list(variable = "nope", shock = 1, size = 1),
              list(variable = 3, shock = 1, size = 1),
              list(variable = 1.5, shock = 1, size = 1),
              list(variable = 1, shock = 9, size = 1),
              list(variable = 1, size = 1),                 # two shocks
              list(variable = 1, shock = 1, size = 1, foo = 2),
              list(1, 1, 1),
              "y1")
  for (nz in bad)
    expect_error(fIRF(x$chol, bands = boot, varnames = colnames(x$y),
                      normalize = nz), "fIRF")
  expect_error(fIRF(x$chol, bands = boot[c("upper", "lower")],
                    normalize = list(variable = 1, shock = 1, size = 1)),
               "draws")
  expect_error(fIRF(fIRF(x$chol), normalize = list(variable = 1, size = 1)),
               "normalize")
})

test_that("fuzz: random valid normalisations always give a clean fIRF table", {
  x <- norm_fixture()
  set.seed(11)
  boot <- fBootstrapChol(x$y, x$fit, 30L, 6L, n_threads = NT)
  set.seed(12)
  for (i in seq_len(150)) {
    size <- sample(c(-1, 1), 1) * 10^runif(1, -6, 6)
    v <- sample(1:2, 1)
    s <- if (v == 1L) 1L else sample(1:2, 1)       # chol: y1 has no impact on shock 2
    if (runif(1) < 0.5) v <- colnames(x$y)[v]
    # cross responses (y2 to shock 1) change sign in some draws: warning only
    d <- suppressWarnings(fIRF(x$chol, bands = boot, varnames = colnames(x$y),
                               normalize = list(variable = v, shock = s,
                                                size = size)))
    expect_s3_class(d, "fIRF")
    vn <- if (is.character(v)) v else colnames(x$y)[v]
    imp <- d[d$variable == vn & d$horizon == 0L, ]
    expect_equal(imp$lower, rep(size, nrow(imp)), tolerance = 1e-9)
    expect_equal(imp$upper, rep(size, nrow(imp)), tolerance = 1e-9)
    expect_true(all(is.finite(c(d$point, d$lower, d$upper))))
    expect_true(all(d$lower <= d$upper))
  }
})

test_that("normalised results do not depend on the number of threads", {
  x <- norm_fixture()
  run <- function(nt) {
    set.seed(13)
    b <- fBootstrapChol(x$y, x$fit, 40L, 6L, n_threads = nt)
    fIRF(x$chol, bands = b, normalize = list(variable = 2, shock = 2, size = 0.25))
  }
  expect_identical(run(1L), run(2L))
  y <- sim_sr_data()
  sr <- function(nt) fIRF(fSignRestr(y, p = 1, sign = SIGN2, nsteps = 4L,
                                     ndraws = 30L, n_threads = nt, seed = 9),
                          normalize = list(variable = 1, shock = 1, size = 1))
  expect_identical(sr(1L), sr(2L))
})

test_that("FEVD is computed from unnormalised responses", {
  x <- norm_fixture()
  before <- fFEVDChol(x$chol)
  invisible(fIRF(x$chol, normalize = list(variable = 1, shock = 1, size = 0.25)))
  expect_identical(fFEVDChol(x$chol), before)
})

test_that("fPlotIRF passes normalize to fIRF", {
  x <- norm_fixture()
  set.seed(14)
  boot <- fBootstrapChol(x$y, x$fit, 30L, 6L, n_threads = NT)
  nz <- list(variable = "y2", shock = 2, size = 0.25)
  a <- fPlotIRF(x$chol, bands = boot, varnames = colnames(x$y),
                normalize = nz, return_data = TRUE)
  b <- fIRF(x$chol, bands = boot, varnames = colnames(x$y), normalize = nz)
  b$model <- ""
  expect_identical(a, b)
  # `shock` fills in normalize$shock
  c2 <- fPlotIRF(x$chol, bands = boot, varnames = colnames(x$y), shock = 2,
                 normalize = list(variable = "y2", size = 0.25),
                 return_data = TRUE)
  expect_identical(c2, a)
  expect_s3_class(fPlotIRF(x$chol, bands = boot, normalize = nz), "ggplot")
  expect_error(fPlotIRF(b, normalize = nz), "already built")
})
