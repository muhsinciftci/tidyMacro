# Identification through heteroskedasticity with regime dates (fHeteroCV)

hetero_cv_fixture <- function(n = 600, seed = 11) {
  set.seed(seed)
  B   <- matrix(c(1, 0.5, -0.3,
                  0.2, 1, 0.4,
                  -0.1, 0.3, 1), 3, byrow = TRUE)
  lam <- c(4, 1, 0.25)
  d   <- as.integer(seq_len(n) %% 4 == 0)          # every fourth period
  e   <- matrix(rnorm(n * 3), n, 3)
  e[d == 1, ] <- sweep(e[d == 1, ], 2, sqrt(lam), "*")
  A   <- diag(c(0.5, 0.3, 0.2))
  y   <- matrix(0, n + 1, 3)
  for (t in 2:(n + 1)) y[t, ] <- A %*% y[t - 1, ] + B %*% e[t - 1, ]
  fit <- fVAR(y, 1, 1)
  list(y = y, fit = fit, d = d, B = B, lam = lam)    # residual t <- shock t
}

ref_cov <- function(u, d) {
  list(S0 = crossprod(u[d == 0, , drop = FALSE]) / sum(d == 0),
       S1 = crossprod(u[d == 1, , drop = FALSE]) / sum(d == 1))
}

test_that("fHeteroCV (LL) decomposes both regime covariances", {
  x <- hetero_cv_fixture()
  r <- fHeteroCV(x$fit, x$d, hor = 10, nvar = 2, scale = 0.5)
  S <- ref_cov(x$fit$residuals, x$d)

  expect_equal(r$Sigma0, S$S0, tolerance = 1e-12)
  expect_equal(r$Sigma1, S$S1, tolerance = 1e-12)
  expect_equal(r$B %*% t(r$B), S$S0, tolerance = 1e-10)
  expect_equal(r$B %*% diag(drop(r$lambda)) %*% t(r$B), S$S1, tolerance = 1e-10)
  expect_true(all(diff(drop(r$lambda)) <= 0))
  expect_true(all(r$B[2, ] >= 0))
  expect_equal(drop(r$b1), r$B[, 1] * 0.5 / r$B[2, 1], tolerance = 1e-12)
  expect_equal(r$IRF[, 1], drop(r$b1), tolerance = 1e-12)
  expect_equal(unname(r$n), c(sum(x$d == 0), sum(x$d == 1)))

  wold <- fWoldIRF(x$fit, 10)
  expect_equal(r$IRF[, 7], drop(wold[, , 7] %*% r$b1), tolerance = 1e-12)
})

test_that("fHeteroCV matches the closed-form LL and RS estimators", {
  x <- hetero_cv_fixture()
  u <- x$fit$residuals
  S <- ref_cov(u, x$d)
  P <- t(chol(S$S0))
  e <- eigen(solve(P) %*% S$S1 %*% t(solve(P)), symmetric = TRUE)
  s_ll <- (P %*% e$vectors)[, 1]

  ll <- fHeteroCV(x$fit, x$d, hor = 4)
  rs <- fHeteroCV(x$fit, x$d, hor = 4, method = "RS")
  expect_equal(drop(ll$lambda), e$values, tolerance = 1e-10)
  expect_equal(drop(ll$b1), s_ll / s_ll[1], tolerance = 1e-10)
  expect_equal(drop(rs$b1), (S$S1 - S$S0)[, 1] / (S$S1 - S$S0)[1, 1],
               tolerance = 1e-12)
  expect_equal(rs$lambda, ll$lambda)
})

test_that("fHeteroCV recovers the impact column of the high-variance shock", {
  x <- hetero_cv_fixture(n = 8000, seed = 3)
  r <- fHeteroCV(x$fit, x$d, hor = 0)
  expect_equal(drop(r$b1), x$B[, 1] / x$B[1, 1], tolerance = 0.05)
  expect_equal(drop(r$lambda), x$lam, tolerance = 0.1)
  r3 <- fHeteroCV(x$fit, x$d, hor = 0, nvar = 3, shock = 3)
  expect_equal(drop(r3$b1), x$B[, 3] / x$B[3, 3], tolerance = 0.1)
})

test_that("fHeteroCV drops NA rows and accepts logical regimes", {
  x <- hetero_cv_fixture()
  d_na <- x$d
  d_na[1:100] <- NA
  r_na  <- fHeteroCV(x$fit, d_na, hor = 2)
  S     <- ref_cov(x$fit$residuals[-(1:100), ], x$d[-(1:100)])
  expect_equal(r_na$Sigma0, S$S0, tolerance = 1e-12)
  expect_equal(r_na$Sigma1, S$S1, tolerance = 1e-12)
  expect_equal(unname(r_na$n), c(sum(x$d[-(1:100)] == 0), sum(x$d[-(1:100)] == 1)))

  expect_identical(fHeteroCV(x$fit, x$d == 1, hor = 2), fHeteroCV(x$fit, x$d, hor = 2))
})

test_that("fBootstrapHeteroCV returns nested bands around the sample estimate", {
  x <- hetero_cv_fixture()
  set.seed(5)
  b <- fBootstrapHeteroCV(x$y, x$fit, x$d, nboot = 120, hor = 6, n_threads = 2)
  r <- fHeteroCV(x$fit, x$d, hor = 6)

  expect_equal(b$point, r$IRF)
  expect_equal(dim(b$lambda), c(3, 120))
  expect_equal(b$conf, c(90, 68))
  tol <- 1e-12
  expect_true(all(b$lower <= b$lower2 + tol))
  expect_true(all(b$lower2 <= b$upper2 + tol))
  expect_true(all(b$upper2 <= b$upper + tol))
  expect_equal(b$upper[1, 1], 1)   # normalised variable: impact fixed at scale
  expect_s3_class(fIRF(b), "fIRF")

  set.seed(5)
  b1 <- fBootstrapHeteroCV(x$y, x$fit, x$d, nboot = 120, hor = 6, n_threads = 1)
  expect_identical(b1$upper, b$upper)
  expect_identical(b1$lambda, b$lambda)
})

test_that("fHeteroCV rejects bad regimes and arguments", {
  x <- hetero_cv_fixture()
  expect_error(fHeteroCV(x$fit, x$d[-1]), "one entry per residual row")
  expect_error(fHeteroCV(x$fit, x$d * 2), "0 \\(base\\), 1")
  expect_error(fHeteroCV(x$fit, x$d, method = "ML"), "\"LL\" or \"RS\"")
  expect_error(fHeteroCV(x$fit, x$d, shock = 4), "'shock'")
  expect_error(fHeteroCV(x$fit, x$d, nvar = 0), "'nvar'")
  expect_error(fHeteroCV(x$fit, rep(0, length(x$d))), "at least 2")
  expect_error(fHeteroCV(x$fit, rep(1, length(x$d))), "base regime")
  expect_error(fBootstrapHeteroCV(x$y, x$fit, x$d, nboot = 0), "nboot")
})
