# Tests for identification through heteroskedasticity (fTestHeteroCV, fTestHeteroRank)

hetero_test_fixture <- function(n = 800, lam = c(4, 2, 1), seed = 21) {
  set.seed(seed)
  K <- length(lam)
  B <- diag(K) + 0.3 * matrix(c(0, 1, -1, 0.5, 0, 1, -0.5, 0.2, 0)[seq_len(K * K)], K)
  d <- as.integer(seq_len(n) > n / 2)                 # break in the middle
  e <- matrix(rnorm(n * K), n, K)
  e[d == 1, ] <- sweep(e[d == 1, , drop = FALSE], 2, sqrt(lam), "*")
  y <- matrix(0, n + 1, K)
  for (t in 2:(n + 1)) y[t, ] <- 0.4 * y[t - 1, ] + B %*% e[t - 1, ]
  list(fit = fVAR(y, 1, 1), d = d, B = B)
}

# base-R version of LMNS (2021) eq. 14-15
lmns_q <- function(u, d, gauss) {
  kurt <- function(x) {
    zw <- apply(x, 2, function(v) {
      m <- length(v); dv <- v - mean(v); s2 <- sum(dv^2) / (m - 1)
      z <- (sum(dv^4) - 6 * s2^2) / (m - 4)
      z / (m / (m - 1) * (s2^2 - z / m))
    })
    mean(zw) / 3 - 1
  }
  S0 <- crossprod(u[d == 0, ]) / sum(d == 0)
  S1 <- crossprod(u[d == 1, ]) / sum(d == 1)
  lam <- sort(Re(eigen(solve(S0, S1))$values), decreasing = TRUE)
  k <- if (gauss) c(0, 0) else c(kurt(u[d == 0, ]), kurt(u[d == 1, ]))
  T <- length(d); tau <- sum(d == 0) / T
  c2 <- 1 / ((1 + k[1]) / tau + (1 + k[2]) / (1 - tau))
  K <- ncol(u); q <- NULL
  for (r in K:2) for (s in 0:(K - r)) {
    l <- lam[(s + 1):(s + r)]
    q <- c(q, c2 * (-T * sum(log(l)) + T * r * log(mean(l))))
  }
  list(Q = q, lambda = lam, kappa = k)
}

# base-R version of svar_sv_tests.m (Bertsche-Braun)
ls_tests <- function(u, B, r, H) {
  A2 <- solve(B)[(r + 1):ncol(u), , drop = FALSE]
  e2 <- u %*% t(A2); T <- nrow(u); m <- ncol(e2)
  xi <- rowSums(e2^2); xi <- xi - mean(xi)
  eta <- t(apply(e2, 1, function(e) { M <- tcrossprod(e); M[lower.tri(M, diag = TRUE)] }))
  if (m == 1) eta <- t(eta)
  nu <- sweep(eta, 2, colMeans(eta))
  g0 <- sum(xi^2) / T
  q1 <- T * sum(sapply(1:H, function(h) (sum(xi[1:(T - h)] * xi[(h + 1):T]) / T / g0)^2))
  iG0 <- solve(crossprod(nu) / T)
  q2 <- sum(sapply(1:H, function(h) {
    Gh <- crossprod(nu[1:(T - h), , drop = FALSE], nu[(h + 1):T, , drop = FALSE]) / T
    T * sum(diag(t(Gh) %*% iG0 %*% Gh %*% iG0))
  }))
  Y <- eta[(H + 1):T, , drop = FALSE]
  Z <- cbind(1, do.call(cbind, lapply(1:H, function(j) eta[(H + 1 - j):(T - j), , drop = FALSE])))
  U <- Y - Z %*% solve(crossprod(Z), crossprod(Z, Y))
  lm <- T * ncol(eta) - T * sum(diag((crossprod(U) / (T - H)) %*% iG0))
  c(Q1 = q1, Q2 = q2, LM = lm)
}

test_that("fTestHeteroCV matches the LMNS (2021) statistic", {
  x <- hetero_test_fixture()
  u <- x$fit$residuals
  for (k in c("estimate", "gaussian")) {
    tt  <- fTestHeteroCV(x$fit, x$d, kurtosis = k)
    ref <- lmns_q(u, x$d, gauss = k == "gaussian")
    expect_equal(tt$statistic, ref$Q, tolerance = 1e-10)
    expect_equal(attr(tt, "lambda"), ref$lambda, tolerance = 1e-10)
    expect_equal(unname(attr(tt, "kappa")), ref$kappa, tolerance = 1e-10)
  }
  tt <- fTestHeteroCV(x$fit, x$d)
  expect_equal(tt$hypothesis, c("lambda1 = lambda2 = lambda3", "lambda1 = lambda2",
                                "lambda2 = lambda3"))
  expect_equal(tt$df, c(5, 2, 2))
  expect_equal(tt$p_value, pchisq(tt$statistic, tt$df, lower.tail = FALSE))
  expect_equal(attr(tt, "lambda"), drop(fHeteroCV(x$fit, x$d, hor = 0)$lambda),
               tolerance = 1e-10)
  expect_equal(attr(tt, "tau"), 0.5, tolerance = 0.01)
  expect_true(all(tt$p_value < 0.01))   # lambdas 4, 2, 1 are well separated
})

test_that("fTestHeteroCV drops NA rows and checks its input", {
  x <- hetero_test_fixture()
  d <- x$d
  d[1:50] <- NA
  ref <- lmns_q(x$fit$residuals[-(1:50), ], x$d[-(1:50)], gauss = FALSE)
  expect_equal(fTestHeteroCV(x$fit, d)$statistic, ref$Q, tolerance = 1e-10)
  expect_identical(fTestHeteroCV(x$fit, x$d == 1), fTestHeteroCV(x$fit, x$d))
  expect_error(fTestHeteroCV(x$fit, x$d[-1]), "one entry per residual row")
  expect_error(fTestHeteroCV(x$fit, x$d * 2), "0 \\(first regime\\), 1")
  expect_error(fTestHeteroCV(x$fit, replace(x$d, x$d == 1, c(1, 1, rep(0, 398)))),
               "more than 3 observations")
  expect_error(fTestHeteroCV(x$fit, x$d, kurtosis = "t"), "should be one of")
})

test_that("fTestHeteroRank matches svar_sv_tests and is rotation invariant", {
  x <- hetero_test_fixture(n = 400)
  u <- x$fit$residuals
  B <- t(chol(crossprod(u) / nrow(u)))
  for (r in 0:2) for (h in c(1, 3)) {
    tt <- fTestHeteroRank(u, B, r, lags = h)
    expect_equal(tt$statistic, unname(ls_tests(u, B, r, h)), tolerance = 1e-10)
    m <- 3 - r
    expect_equal(tt$df, c(h, rep(h * m^2 * (m + 1)^2 / 4, 2)))
  }
  # the tested shocks are only defined up to a rotation of their block
  R <- qr.Q(qr(matrix(c(1, 2, -1, 1), 2)))
  B_rot <- B
  B_rot[, 2:3] <- B[, 2:3] %*% R
  expect_equal(fTestHeteroRank(u, B_rot, 1, lags = 2)$statistic,
               fTestHeteroRank(u, B, 1, lags = 2)$statistic, tolerance = 1e-8)
  # one tested shock: Q2 equals Q1
  t2 <- fTestHeteroRank(u, B, 2, lags = 2)
  expect_equal(t2$statistic[1], t2$statistic[2], tolerance = 1e-10)
  expect_equal(nrow(fTestHeteroRank(u, B, 0, lags = c(1, 3, 6))), 9)
})

test_that("fTestHeteroRank checks its input", {
  x <- hetero_test_fixture(n = 200)
  u <- x$fit$residuals
  B <- diag(3)
  expect_error(fTestHeteroRank(u, diag(2), 0), "3 x 3")
  expect_error(fTestHeteroRank(u, B, 3), "'r' must be between 0 and 2")
  expect_error(fTestHeteroRank(u, B, 0, lags = 0), "'lags' must be at least 1")
  expect_error(fTestHeteroRank(u, B, 0.5), "single whole number")
  expect_error(fTestHeteroRank(u, matrix(1, 3, 3), 0), "singular")
})
