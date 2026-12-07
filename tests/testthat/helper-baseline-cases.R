# Regression baseline cases (refactor safety net).
#
# Each case returns list(inputs = <named list>, output = <result>). The
# outputs were saved from the CRAN version (1.1.2) by tools/make_baseline.R
# into tests/testthat/_baseline/<name>.rds; test-baseline.R recomputes them
# and requires them to be unchanged. The same inputs/outputs are exported
# for the Python package's cross-language tests (python/tests/reference/).
#
# Add a case here before moving a module into the shared C++ core.

.bl_sim_var <- function(Tn = 300L, seed = 11L) {
  set.seed(seed)
  A <- rbind(c(0.50, 0.10, 0.00),
             c(0.20, 0.40, 0.10),
             c(0.00, 0.15, 0.60))
  y <- matrix(0, Tn, 3)
  for (t in 2:Tn) y[t, ] <- A %*% y[t - 1, ] + rnorm(3)
  colnames(y) <- c("a", "b", "c")
  y
}

.bl_sim_lp <- function(n = 400L, seed = 12L) {
  set.seed(seed)
  x  <- rnorm(n)
  y  <- 0.8 * x + 0.4 * c(0, x[-n]) + rnorm(n, sd = 0.3)
  y2 <- 0.5 * cumsum(0.2 * x) + rnorm(n, sd = 0.5)
  data.frame(y = y, y2 = y2, x = x, z = rnorm(n))
}

.bl_gali <- function() {
  e <- new.env()
  utils::data("Gali1999", package = "tidyMacro", envir = e)
  as.matrix(e$Gali1999[, c("Productivity", "Hours")])
}

.bl_jt <- function() {
  e <- new.env()
  utils::data("JordaTaylor2025", package = "tidyMacro", envir = e)
  as.data.frame(e$JordaTaylor2025)
}

baseline_cases <- list(

  # ---- utilities -------------------------------------------------------
  lag_matrix = function() {
    y <- .bl_sim_var()
    list(inputs = list(y = y, p = 3L), output = fLagMakerMatrix(y, 3L))
  },

  # ---- VAR estimation --------------------------------------------------
  var_p2_c1 = function() {
    y <- .bl_sim_var()
    list(inputs = list(y = y, p = 2L, c = 1L), output = fVAR(y, 2L, 1L))
  },
  var_p4_c0 = function() {
    y <- .bl_sim_var()
    list(inputs = list(y = y, p = 4L, c = 0L), output = fVAR(y, 4L, 0L))
  },
  var_exog = function() {
    y <- .bl_sim_var()
    set.seed(13)
    ex <- matrix(rnorm(2 * nrow(y)), ncol = 2)
    list(inputs = list(y = y, p = 2L, c = 1L, exog = ex),
         output = fVAR(y, 2L, 1L, ex))
  },
  var_gali = function() {
    y <- .bl_gali()
    list(inputs = list(y = y, p = 4L, c = 1L), output = fVAR(y, 4L, 1L))
  },

  # ---- IRFs and FEVD ---------------------------------------------------
  wold_irf = function() {
    y <- .bl_sim_var()
    v <- fVAR(y, 2L, 1L)
    list(inputs = list(y = y, p = 2L, c = 1L, horizon = 20L),
         output = fWoldIRF(v, 20L))
  },
  chol_irf = function() {
    y <- .bl_sim_var()
    v <- fVAR(y, 2L, 1L)
    w <- fWoldIRF(v, 20L)
    S <- t(chol(v$sigma))
    list(inputs = list(y = y, p = 2L, c = 1L, horizon = 20L, S = S),
         output = fCholeskyIRF(w, S))
  },
  fevd_full = function() {
    y <- .bl_gali()
    v <- fVAR(y, 4L, 1L)
    ci <- fCholeskyIRF(fWoldIRF(v, 24L), t(chol(v$sigma)))
    list(inputs = list(chol_irf = ci, shock = 0L), output = fFEVDChol(ci, 0L))
  },
  fevd_shock2 = function() {
    y <- .bl_gali()
    v <- fVAR(y, 4L, 1L)
    ci <- fCholeskyIRF(fWoldIRF(v, 24L), t(chol(v$sigma)))
    list(inputs = list(chol_irf = ci, shock = 2L), output = fFEVDChol(ci, 2L))
  },

  # ---- LP engine (matrix level) ----------------------------------------
  lp_engine_basic = function() {
    d <- .bl_sim_lp()
    Y <- as.matrix(d[, c("y", "y2")]); X <- as.matrix(d[, c("x", "z")])
    list(inputs = list(Y = Y, X = X, H = 8L, shock_col = 0L, conf_level = 0.9,
                       nw_lags_base = 3L),
         output = fLP_cpp(Y, X, 8L, 0L, 0.9, 3L, n_threads = 2L))
  },
  lp_engine_full_prewhite = function() {
    d <- .bl_sim_lp()
    Y <- as.matrix(d[, "y", drop = FALSE]); X <- as.matrix(d[, c("x", "z")])
    list(inputs = list(Y = Y, X = X, H = 6L, shock_col = 0L, conf_level = 0.68,
                       nw_lags_base = 2L, store_full = TRUE, nw_prewhite = TRUE),
         output = fLP_cpp(Y, X, 6L, 0L, 0.68, 2L, store_full = TRUE,
                          n_threads = 2L, nw_prewhite = TRUE))
  },
  lp_engine_cumulative_pre = function() {
    d <- .bl_sim_lp()
    Y <- as.matrix(d[2:nrow(d), c("y", "y2")])
    X <- as.matrix(d[2:nrow(d), "x", drop = FALSE])
    pre <- as.matrix(d[1, c("y", "y2")])
    list(inputs = list(Y = Y, X = X, H = 5L, shock_col = 0L, conf_level = 0.95,
                       nw_lags_base = 1L, cumulative = TRUE, nw_offset = 0L,
                       Y_pre = pre),
         output = fLP_cpp(Y, X, 5L, 0L, 0.95, 1L, cumulative = TRUE,
                          n_threads = 2L, nw_offset = 0L, Y_pre = pre))
  },
  lp_engine_na_leads = function() {
    d <- .bl_sim_lp()
    X <- as.matrix(d[1:380, c("x", "z")])
    Y <- as.matrix(d[1:395, c("y", "y2")])
    Y[1:5, 2] <- NA            # leading gap in one outcome only
    Y[391:395, 1] <- NA        # trailing gap in the other
    list(inputs = list(Y = Y, X = X, H = 10L, shock_col = 0L, conf_level = 0.9,
                       nw_lags_base = 4L),
         output = fLP_cpp(Y, X, 10L, 0L, 0.9, 4L, n_threads = 2L))
  },

  # ---- LP user level (formula front end) --------------------------------
  flp_sim_lags = function() {
    d <- .bl_sim_lp()
    f <- suppressMessages(
      fLP(y ~ x + z + l(y, 1:2), data = d, horizons = 8L, shock = "x",
          conf = c(68, 90), n_threads = 2L))
    list(inputs = list(data = d), output = unclass(f)[c(
      "irfs", "irfs_se", "irfs_upper", "irfs_lower", "nobs", "nw_lags",
      "rhs_vars", "lhs_vars")])
  },
  flp_jt_cumulative_sd = function() {
    d <- .bl_jt()
    f <- suppressMessages(
      fLP(c(dLogCPI, dLogGDP) ~ RRShock + l(dLogCPI, 1:3) + l(dSTIR, 1:2),
          data = d, horizons = 12L, shock = "RRShock", cumulative = TRUE,
          shock_size = "sd", nw_offset = 0L, n_threads = 2L))
    list(inputs = list(data = d), output = unclass(f)[c(
      "irfs", "irfs_se", "irfs_upper", "irfs_lower", "nobs", "nw_lags",
      "rhs_vars", "lhs_vars")])
  },

  # ---- companion form, bands and bootstraps (slice 2) -------------------
  companion = function() {
    v <- fVAR(.bl_sim_var(), 2L, 1L)
    list(inputs = list(beta = v$beta, c = 1L, p = 2L),
         output = fCompanionMatrix(v$beta, 1L, 2L))
  },
  get_bands = function() {
    set.seed(41)
    b <- array(rnorm(3 * 13 * 250), c(3, 13, 250))
    list(inputs = list(bootirf = b, conf = 68), output = fGetBands(b, 68))
  },
  boot_var_residual = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(42)
    list(inputs = list(y = y, p = 2L, c = 1L),
         output = fBootstrapVAR(y, v, "residual"))
  },
  boot_var_wild = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(43)
    list(inputs = list(y = y, p = 2L, c = 1L),
         output = fBootstrapVAR(y, v, "wild"))
  },
  boot_chol = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(44)
    list(inputs = list(y = y, p = 2L, c = 1L, nboot = 200L, horizon = 12L),
         output = fBootstrapChol(y, v, 200L, 12L, conf = 90, conf2 = 68,
                                 n_threads = 2L))
  },
  boot_chol_wild_exog = function() {
    y <- .bl_sim_var()
    set.seed(13)
    ex <- matrix(rnorm(2 * nrow(y)), ncol = 2)
    v <- fVAR(y, 2L, 1L, ex)
    set.seed(45)
    list(inputs = list(y = y, p = 2L, c = 1L, exog = ex, nboot = 120L,
                       horizon = 10L),
         output = fBootstrapChol(y, v, 120L, 10L, conf = 95, conf2 = 68,
                                 bootscheme = "wild", exog = ex,
                                 n_threads = 2L))
  },
  boot_chol_corrected = function() {
    y <- .bl_gali(); v <- fVAR(y, 4L, 1L)
    set.seed(46)
    list(inputs = list(y = y, p = 4L, c = 1L, nboot1 = 100L, nboot2 = 150L,
                       horizon = 16L),
         output = fBootstrapCholCorrected(y, v, 100L, 150L, 16L,
                                          n_threads = 2L))
  },
  # Large run: only the bands are kept, for the Python Monte Carlo check.
  boot_chol_large = function() {
    y <- .bl_gali(); v <- fVAR(y, 4L, 1L)
    set.seed(47)
    r <- fBootstrapChol(y, v, 2000L, 12L, conf = 90, conf2 = 68, n_threads = 2L)
    list(inputs = list(y = y, p = 4L, c = 1L, nboot = 2000L, horizon = 12L),
         output = r[c("upper", "lower", "upper2", "lower2")])
  },

  # ---- tidy IRF tables (fIRF), the input of fPlotIRF --------------------
  firf_chol = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    pt <- fCholeskyIRF(fWoldIRF(v, 12L), t(chol(v$sigma)))
    set.seed(44)
    b <- fBootstrapChol(y, v, 200L, 12L, n_threads = 2L)
    d <- fIRF(pt, bands = b, varnames = colnames(y), cumulate = "b",
              scale = c(1, 2, -1))
    list(inputs = list(point = pt, upper = b$upper, lower = b$lower,
                       upper2 = b$upper2, lower2 = b$lower2, conf = b$conf),
         output = as.data.frame(d))
  },
  firf_lp = function() {
    d <- .bl_sim_lp()
    f <- suppressMessages(
      fLP(c(y, y2) ~ x + z + l(y, 1:2), data = d, horizons = 8L, shock = "x",
          conf = c(68, 90), n_threads = 2L))
    list(inputs = list(data = d),
         output = as.data.frame(fPlotIRF(LP = f, return_data = TRUE)))
  },

  # ---- Blanchard-Quah, LR-max, Uhlig max-share (slice 3) -----------------
  bq_irf = function() {
    y <- .bl_gali(); v <- fVAR(y, 4L, 1L); w <- fWoldIRF(v, 20L)
    C1 <- apply(w, c(1, 2), sum)
    K  <- solve(C1, t(chol(C1 %*% v$sigma %*% t(C1))))
    list(inputs = list(y = y, p = 4L, c = 1L, horizon = 20L, K = K),
         output = list(plain = fBQIRF(w, K), scaled = fBQIRF(w, K, c(1, 1))))
  },
  boot_bq = function() {
    y <- .bl_gali(); v <- fVAR(y, 4L, 1L)
    set.seed(51)
    list(inputs = list(y = y, p = 4L, c = 1L, nboot = 150L, horizon = 16L),
         output = fBootstrapBQ(y, v, 150L, 16L, cumulate = 1L,
                               scaling = c(1, 1), n_threads = 2L))
  },
  max_irf = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L); w <- fWoldIRF(v, 12L)
    S <- t(chol(v$sigma))
    list(inputs = list(y = y, p = 2L, c = 1L, horizon = 12L, S = S),
         output = fMaxIRF(w, S, 2L))
  },
  boot_max = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(52)
    list(inputs = list(y = y, p = 2L, c = 1L, nboot = 150L, horizon = 12L),
         output = fBootstrapMax(y, v, 150L, 12L, 2L, cumulate = 2L,
                                n_threads = 2L))
  },
  boot_max_corrected = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(53)
    list(inputs = list(y = y, p = 2L, c = 1L),
         output = fBootstrapMaxCorrected(y, v, 60L, 100L, 12L, 2L,
                                         scaling = c(2, 0.5), n_threads = 2L))
  },
  uhlig = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L); w <- fWoldIRF(v, 12L)
    S <- t(chol(v$sigma))
    list(inputs = list(y = y, p = 2L, c = 1L, horizon = 12L, S = S),
         output = list(share = fUhligMaxShare(w, S, 1L), irf = fUhligIRF(w, S, 1L)))
  },
  boot_uhlig = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(54)
    list(inputs = list(y = y, p = 2L, c = 1L, nboot = 150L, horizon = 12L),
         output = fBootstrapUhlig(y, v, 150L, 12L, 1L, cumulate = 3L,
                                  n_threads = 2L))
  },
  boot_uhlig_corrected = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(55)
    list(inputs = list(y = y, p = 2L, c = 1L),
         output = fBootstrapUhligCorrected(y, v, 60L, 100L, 12L, 1L,
                                           n_threads = 2L))
  },
  # Large runs: bands only, for the Python Monte Carlo check.
  boot_bq_large = function() {
    y <- .bl_gali(); v <- fVAR(y, 4L, 1L)
    set.seed(56)
    r <- fBootstrapBQ(y, v, 2000L, 16L, cumulate = 1L, n_threads = 2L)
    list(inputs = list(y = y), output = r[c("upper", "lower", "upper2", "lower2")])
  },
  boot_uhlig_large = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    set.seed(57)
    r <- fBootstrapUhlig(y, v, 2000L, 12L, 1L, n_threads = 2L)
    list(inputs = list(y = y), output = r[c("upper", "lower", "upper2", "lower2")])
  },

  # ---- OLS, VAR utilities, external instruments (slice 4) ---------------
  ols = function() {
    set.seed(61)
    X <- matrix(rnorm(300), 100); y <- X %*% c(1, -0.5, 0.2) + rnorm(100)
    list(inputs = list(y = y, X = X),
         output = list(white = fOLS(y, X, 1L, 0L), hac = fOLS(y, X, 1L, 4L),
                       noc = fOLS(y, X, 0L, 0L)))
  },
  var_utils = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    S <- t(chol(v$sigma)); s <- S[, 1] / S[1, 1]
    w <- fWoldIRF(v, 40L); D <- fCholeskyIRF(w, S)
    set.seed(62)
    ex <- matrix(rnorm(nrow(y)), ncol = 1)
    resid <- matrix(rnorm(3 * 298), ncol = 3)
    list(inputs = list(y = y, p = 2L, c = 1L, s = s, ex = ex, resid = resid),
         output = list(
           shock_unit = fGetShock(v$residuals, v$sigma, s, 2.5, "unit"),
           shock_sd   = fGetShock(v$residuals, v$sigma, s, 1, "sd"),
           poly       = fPolyConvolve(w[, , 1:6], D[, , 1:4], 7L),
           spec_f     = fSpectralFEVD(D, D[, 1, ], c(6, 32), 256L, TRUE),
           spec_l     = fSpectralFEVD(D, D[, 2, ], c(6, 32), 64L, FALSE),
           gen        = fGenerateVARData(y, 2L, 1L, v$beta, resid),
           aic        = fAICBIC(y, 6L, 1L),
           aic_exog   = fAICBIC(y, 4L, 1L, ex),
           varx       = fVARX(y, ex, 2L, 1L),
           histdec    = fHistDec(y, v, S, 2L)))
  },
  mbb_var = function() {
    v <- fVAR(.bl_sim_var(), 2L, 1L)
    set.seed(63)
    M <- matrix(ifelse(runif(298) < 0.3, rnorm(298), 0), ncol = 1)
    set.seed(64)
    r1 <- fMBBVAR(v$residuals, 2L, 0L)
    r2 <- fMBBVAR(v$residuals, 2L, 12L, M)
    list(inputs = list(eps = v$residuals, M = M), output = list(r1 = r1, r2 = r2))
  },
  iv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    s <- c(1, sum(Z * u[, 2]) / sum(Z * u[, 1]), sum(Z * u[, 3]) / sum(Z * u[, 1]))
    w <- fWoldIRF(v, 20L)
    list(inputs = list(y = y, p = 2L, c = 1L, Z = Z, rows = rows, s = s),
         output = list(
           fevd = fFEVDIV(s, t(chol(v$sigma)), w, 3L, 20L, v$sigma, u, nrow(u), 2L),
           hd   = fHDIV(u, v$sigma, s, v$beta, 1L, 2L),
           msw  = fMSW(v, Z, y, rows, hor = 12L, nvar = 1L, NWlags = 2L),
           msw2 = fMSW(v, Z[20:250, , drop = FALSE], y, c(20L, 250L), hor = 8L, nvar = 2L, scale = 0.5,
                       confidence = 0.68, NWlags = 0L)))
  },
  boot_ivmbb = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    set.seed(66)
    list(inputs = list(y = y, p = 2L, c = 1L, Z = Z, rows = rows),
         output = fBootstrapIVMBB(y, v, Z, 150L, 10L, rows, rows, 1L, 12L,
                                  conf = 90, conf2 = 68, n_threads = 2L))
  },
  boot_hdiv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    s <- c(1, sum(Z * u[, 2]) / sum(Z * u[, 1]), sum(Z * u[, 3]) / sum(Z * u[, 1]))
    set.seed(67)
    list(inputs = list(y = y, p = 2L, c = 1L, Z = Z, rows = rows, s = s),
         output = fBootstrapHDIV(y, v, Z, s, 100L, 10L, rows, rows, 1L,
                                 conf = 90, n_threads = 2L))
  },
  boot_ivmbb_large = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    set.seed(68)
    list(inputs = list(y = y),
         output = fBootstrapIVMBB(y, v, Z, 2000L, 10L, rows, rows, 1L, 12L,
                                  n_threads = 2L))
  },
  firf_iv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    set.seed(66)
    b <- fBootstrapIVMBB(y, v, Z, 150L, 10L, rows, rows, 1L, 12L, n_threads = 2L)
    m <- fMSW(v, Z, y, rows, hor = 12L, nvar = 1L, NWlags = 2L)
    list(inputs = list(y = y),
         output = list(ivmbb = as.data.frame(fIRF(b, varnames = c("a", "b", "c"))),
                       msw = as.data.frame(fIRF(m, varnames = c("a", "b", "c")))))
  },

  # ---- invertibility / recoverability, IV impact columns (slice 5) -----
  recover_biv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(74)
    Z  <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    Z2 <- cbind(Z, u[, 2] + rnorm(nrow(u), sd = 0.7))
    list(inputs = list(u = u, Z = Z, Z2 = Z2, sigma = v$sigma, ntot = 7L),
         output = list(single = fRecoverBIV_cpp(u, Z, v$sigma, 7L),
                       multi1 = fRecoverBIVMulti_cpp(u, Z, 7L),
                       multi2 = fRecoverBIVMulti_cpp(u, Z2, 7L)))
  },
  iv_tests = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(71)
    z <- u[, 1] + 0.3 * c(u[-1, 2], 0) + rnorm(nrow(u), sd = 0.5)
    list(inputs = list(z = z, eps = u),
         output = list(inv1 = fTestInvertibility(z, u, 1L),
                       inv2 = fTestInvertibility(z, u, 2L),
                       rec  = fTestRecoverability(fTestInvertibility(z, u, 2L)$fit, 3L)))
  },
  boot_ivinv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(71)
    z <- u[, 1] + 0.3 * c(u[-1, 2], 0) + rnorm(nrow(u), sd = 0.5)
    instr <- c(0, 0, z)
    set.seed(72)
    b1 <- fBootstrapIVInvertible(y, instr, v, 120L, 2L, 1L, 12L, cumu = 3L,
                                 n_threads = 2L, store_draws = TRUE)
    b2 <- fBootstrapIVInvertible(y, instr, v, 80L, 2L, 1L, 8L, cumu = integer(),
                                 conf = 95, conf2 = 50, n_threads = 1L,
                                 unit = TRUE, size = 0.25, unit_var = 2L)
    list(inputs = list(y = y, instr = instr, p = 2L, c = 1L),
         output = list(b1 = b1, b2 = b2))
  },
  boot_ivrec = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(71)
    z <- u[, 1] + 0.3 * c(u[-1, 2], 0) + rnorm(nrow(u), sd = 0.5)
    ti <- fTestInvertibility(z, u, 1L)
    instr <- c(0, 0, z)
    set.seed(73)
    b1 <- fBootstrapIVRecover(y, instr, v, ti$vt, ti$delta, 120L, 2L, 1L, 1L,
                              12L, cumu = 3L, n_threads = 2L, store_draws = TRUE)
    b2 <- fBootstrapIVRecover(y, instr, v, ti$vt, ti$delta, 80L, 2L, 1L, 1L,
                              8L, cumu = integer(), n_threads = 1L,
                              unit = TRUE, size = -1, unit_var = 1L)
    list(inputs = list(y = y, instr = instr, noise = ti$vt, delta = ti$delta,
                       p = 2L, c = 1L, r = 1L),
         output = list(b1 = b1, b2 = b2))
  },
  boot_ivinv_large = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(71)
    z <- u[, 1] + 0.3 * c(u[-1, 2], 0) + rnorm(nrow(u), sd = 0.5)
    ti <- fTestInvertibility(z, u, 1L)
    instr <- c(0, 0, z)
    set.seed(75)
    list(inputs = list(y = y, instr = instr, noise = ti$vt, delta = ti$delta),
         output = list(
           inv = fBootstrapIVInvertible(y, instr, v, 2000L, 2L, 1L, 12L,
                                        cumu = integer(), n_threads = 2L),
           rec = fBootstrapIVRecover(y, instr, v, ti$vt, ti$delta, 2000L, 2L, 1L,
                                     1L, 12L, cumu = integer(), n_threads = 2L)))
  },

  # ---- sign / narrative / sign+IV restrictions (slice 6) -----------------
  sign_tools = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    SIGN <- cbind(c(1, 1, 0), c(-1, 1, 0))
    set.seed(81)
    Q <- fGenerateQ(3L)
    w <- fWoldIRF(v, 6L)
    irf <- fCholeskyIRF(w, t(chol(v$sigma)))
    B <- t(chol(v$sigma))
    list(inputs = list(y = y, SIGN = SIGN, irf = irf, B = B, resid = v$residuals,
                       sigma = v$sigma, beta = v$beta),
         output = list(
           Q = Q,
           chk1 = fCheckRestrictions(irf, 1L, c(1, 1, 0), 1:3),
           chk2 = fCheckRestrictions(irf, 2L, c(1, -1, 0), 1L),
           chk3 = fCheckRestrictions(irf, 3L, c(1, 1, 1), 1:5),
           post = fVARPosterior_cpp(y, 2L, 1L, 5L, seed = 9L),
           one  = fSignRestrictions_cpp(v$sigma, SIGN, 3L, 400L, beta = v$beta,
                                        p = 2L, c = 1L, seed = 5L),
           all  = fSignRestrictionsAll_cpp(v$sigma, cbind(SIGN, c(0, 0, 1)), 1L, 300L,
                                           seed = 6L),
           narr = fCheckNarrative_cpp(B, v$residuals, narr_sign_shock = 1L,
                                      narr_sign_period = 40L, narr_sign_sign = 1,
                                      narr_dom_shock = 2L, narr_dom_period = 41L,
                                      narr_dom_var = 2L, n_mc = 200L, seed = 3L)))
  },
  sr_basic = function() {
    y <- .bl_sim_var()
    sign <- cbind(c(1, 1, 0), c(-1, 1, 0), c(0, 0, 1))
    list(inputs = list(y = y, sign = sign),
         output = unclass(fSignRestr(y, 2L, 1L, sign, nsteps = 12L, ndraws = 60L,
                                     sr_rot = 300L, conf = c(90, 68), seed = 7L,
                                     n_threads = 2L)))
  },
  sr_narr = function() {
    y <- .bl_sim_var()
    sign <- cbind(c(1, 1, 0), c(-1, 1, 0), c(0, 0, 1))
    narr <- list(sign = list(shock = 1L, period = 52L, sign = 1),
                 dom  = list(shock = 2L, period = 90L, var = 2L))
    list(inputs = list(y = y, sign = sign),
         output = list(
           ols = unclass(fSignRestr(y, 2L, 1L, sign, nsteps = 8L, ndraws = 40L,
                                    inference = 0L, narrative = narr,
                                    narr_weight_mc = 100L, seed = 11L,
                                    n_threads = 1L, store_draws = FALSE)),
           post = unclass(fSignRestr(y, 2L, 1L, sign,
                                     nsteps = 8L, ndraws = 30L, sr_hor = 2L,
                                     narrative = narr, resid_from_draw = TRUE,
                                     seed = 12L, n_threads = 2L)) ))
  },
  sr_iv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    set.seed(82)
    z <- c(rep(NA, 12), u[11:250, 1] + rnorm(240, sd = 0.5), rep(NA, 48))
    z2 <- cbind(z, c(rep(NA, 12), u[11:250, 2] + rnorm(240, sd = 0.7), rep(NA, 48)))
    sign1 <- cbind(c(0, 1, 1), c(0, -1, 1))
    sign2 <- matrix(c(0, 0, 1), ncol = 1)
    list(inputs = list(y = y, z = z, z2 = z2, sign1 = sign1, sign2 = sign2),
         output = list(
           k1 = unclass(fSignRestr(y, 2L, 1L, sign1, nsteps = 10L, ndraws = 40L,
                                   instrument = list(Z = z), seed = 13L,
                                   n_threads = 2L)),
           k2 = unclass(fSignRestr(y, 2L, 1L, sign2, nsteps = 10L, ndraws = 30L,
                                   instrument = list(Z = z2), seed = 14L,
                                   n_threads = 2L, store_draws = FALSE))))
  },
  firf_sign = function() {
    y <- .bl_sim_var()
    sign <- cbind(c(1, 1, 0), c(-1, 1, 0), c(0, 0, 1))
    fit <- fSignRestr(y, 2L, 1L, sign, nsteps = 12L, ndraws = 60L, sr_rot = 300L,
                      conf = c(90, 68), seed = 7L, n_threads = 2L)
    list(inputs = list(y = y),
         output = list(d = as.data.frame(fIRF(fit, shocknames = c("s1", "s2", "s3"))),
                       d68 = as.data.frame(fIRF(fit, conf = 68))))
  },

  # ---- LP-IV, nonlinear LP, panel LP, LP-DiD, HD of a shock (slice 7) ---
  lpiv = function() suppressWarnings({
    set.seed(91)
    n <- 300L
    z <- rnorm(n); u <- rnorm(n)
    D <- 0.8 * z + 0.5 * u + rnorm(n, sd = 0.3)
    y <- 0.6 * D + 0.3 * c(0, D[-n]) + u + rnorm(n, sd = 0.4)
    y2 <- cumsum(0.1 * D) + rnorm(n)
    w <- rnorm(n)
    df <- data.frame(y = y, y2 = y2, D = D, z = z, w = w)
    list(inputs = list(df = df),
         output = list(
           a = unclass(fLPIV(y ~ D + l(y, 1) + w, instruments = ~ z, data = df,
                             endog = "D", horizons = 6L, conf = c(90, 68),
                             cumulative = FALSE, n_threads = 2L)[c(
                               "irfs", "irfs_se", "Fstat_fs", "rsqr_fs", "nobs",
                               "irfs_upper", "irfs_lower")]),
           b = unclass(fLPIV(c(y, y2) ~ D + l(y, 1:2), instruments = ~ l(z, 0:1),
                             data = df, endog = "D", horizons = 4L,
                             nw_lags_iv = 2L, nw_prewhite = TRUE,
                             shock_size = "sd", n_threads = 1L)[c(
                               "irfs", "irfs_se", "Fstat_fs", "rsqr_fs", "nobs",
                               "irfs_upper", "irfs_lower")])))
  }),
  nllp = function() suppressWarnings({
    e <- new.env()
    utils::data("TenreyroThwaites2016", package = "tidyMacro", envir = e)
    tt <- as.data.frame(e$TenreyroThwaites2016)
    tt$GDP   <- 100 * tt$logGDP
    tt$trend <- seq_len(nrow(tt))
    z <- as.numeric(stats::filter(c(NA, diff(tt$GDP)), rep(1 / 4, 4), sides = 1))
    tt$Expansion <- plogis(3 * (z - mean(z, na.rm = TRUE)) / sd(z, na.rm = TRUE))
    tt <- tt[tt$Date >= as.Date("1968-10-01"), c("GDP", "RRShock", "FFR", "trend",
                                                 "Expansion")]
    keep <- c("irfs", "irfs_se", "irfs_cov", "diff", "diff_se", "nobs",
              "irfs_upper", "irfs_lower")
    st <- suppressMessages(fNLLP(GDP ~ RRShock + l(GDP, 1) + l(FFR, 1) + trend,
                                 data = tt, horizons = 8, shock = "RRShock",
                                 type = "state", state = "Expansion",
                                 common = "trend", regimes = c("Exp", "Rec"),
                                 balanced = TRUE, n_threads = 2,
                                 store_full = TRUE))
    sg <- fNLLP(GDP ~ RRShock + l(GDP, 1) + l(FFR, 1), data = tt, horizons = 6,
                shock = "RRShock", type = "sign", conf = c(90, 68), n_threads = 1)
    cu <- fNLLP(c(GDP, FFR) ~ RRShock + l(GDP, 1:2), data = tt, horizons = 5,
                shock = "RRShock", type = "cubic", cumulative = TRUE,
                nw_prewhite = TRUE, n_threads = 2)
    list(inputs = list(tt = tt),
         output = list(state = unclass(st)[c(keep, "betas", "ses")],
                       sign = unclass(sg)[keep], cubic = unclass(cu)[keep],
                       tidy_state = as.data.frame(tidy.fNLLP(st)),
                       tidy_sign = as.data.frame(tidy.fNLLP(sg, difference = FALSE)),
                       pred = as.data.frame(predict(cu, size = 2)),
                       pred_state = as.data.frame(predict(st, state = 0.3))))
  }),
  lppanel = function() {
    e <- new.env()
    utils::data("BankingDeregulation", package = "tidyMacro", envir = e)
    d <- as.data.frame(e$BankingDeregulation)[, c("id", "year", "lshare", "bank",
                                                  "unionmem")]
    keep <- c("irfs", "irfs_se", "irfs_upper", "irfs_lower", "nobs")
    a <- fLPPanel(lshare ~ bank + l(lshare, 1) | id + year, data = d,
                  panel_id = c("id", "year"), shock = "bank", horizons = 4L,
                  n_threads = 2L)
    b <- fLPPanel(lshare ~ bank + unionmem | id + year, data = d,
                  panel_id = c("id", "year"), shock = "bank", horizons = 3L,
                  ssc = "CR1", cluster = ~ id, cumulative = TRUE,
                  conf = c(95, 68), n_threads = 1L)
    c2 <- fLPPanel(lshare ~ bank + l(lshare, 1) | id + year, data = d,
                   panel_id = c("id", "year"), shock = "bank", horizons = 2L,
                   cluster = ~ id + year, n_threads = 2L)
    list(inputs = list(d = d),
         output = list(a = unclass(a)[keep], b = unclass(b)[keep],
                       c = unclass(c2)[keep], tidy = as.data.frame(tidy.fLPPanel(a))))
  },
  lpdid = function() {
    e <- new.env()
    utils::data("BankingDeregulation", package = "tidyMacro", envir = e)
    bd <- as.data.frame(e$BankingDeregulation)
    utils::data("DemocracyGrowth", package = "tidyMacro", envir = e)
    dg <- as.data.frame(e$DemocracyGrowth)[, c("id", "year", "lgdp", "dem")]
    a <- fLPDID(lshare ~ bank, data = bd, panel_id = c("id", "year"),
                treat = "bank", post = 5L, pre = 3L, n_threads = 2L)
    b <- suppressWarnings(fLPDID(lshare ~ bank + l(lshare, 1:2), data = bd,
                panel_id = c("id", "year"), treat = "bank", post = 4L, pre = 2L,
                reweight = TRUE, conf = 95, n_threads = 1L))
    c2 <- fLPDID(lgdp ~ dem + l(d(lgdp), 1:2), data = dg,
                 panel_id = c("id", "year"), treat = "dem", post = 4L, pre = 2L,
                 nonabsorbing = TRUE, L = 3L, ccc = 2L, n_threads = 2L)
    d2 <- fLPDID(lgdp ~ dem, data = dg, panel_id = c("id", "year"),
                 treat = "dem", post = 3L, pre = 2L, nonabsorbing = TRUE, L = 2L,
                 ccc = 1L, pmd = TRUE, n_threads = 2L)
    list(inputs = list(bd = bd[, c("id", "year", "lshare", "bank")], dg = dg),
         output = list(a = as.data.frame(a), b = as.data.frame(b),
                       c = as.data.frame(c2), d = as.data.frame(d2)))
  },
  hd_shock = function() {
    y <- .bl_sim_var()
    sign <- cbind(c(1, 1, 0), c(-1, 1, 0), c(0, 0, 1))
    fit <- fSignRestr(y, 2L, 1L, sign, nsteps = 6L, ndraws = 20L, seed = 7L,
                      n_threads = 1L)
    v <- fVAR(y, 2L, 1L)
    list(inputs = list(y = y, B = fit$Bmed, beta = v$beta),
         output = list(sr = fHDShock(fit, y = y),
                       raw = fHDShock(y, B = fit$Bmed, beta = v$beta, p = 2L,
                                      c = 1L)))
  },
  panel_engines = function() {
    e <- new.env()
    utils::data("BankingDeregulation", package = "tidyMacro", envir = e)
    bd <- as.data.frame(e$BankingDeregulation)
    bd <- bd[order(bd$id, bd$year), ]
    y  <- bd$lshare; tr <- bd$bank
    ii <- as.integer(bd$id); ti <- as.integer(bd$year - min(bd$year) + 1L)
    X0 <- matrix(0, length(y), 0)
    Xu <- matrix(bd$unionmem, ncol = 1)
    fe <- cbind(ii, ti); storage.mode(fe) <- "integer"
    list(inputs = list(y = y, tr = tr, ii = ii, ti = ti, Xu = Xu),
         output = list(
           did  = fLPDID_cpp(y, tr, X0, ii, ti, ii, 3L, 4L, FALSE, 0L, 1L, FALSE,
                             FALSE, 2L),
           didx = fLPDID_cpp(y, tr, Xu, ii, ti, ii, 2L, 3L, TRUE, 2L, 2L, TRUE,
                             FALSE, 1L),
           pan0 = fLPPanel_cpp(matrix(y), matrix(tr), Xu, matrix(0, length(y), 0), fe,
                               ii, ti, 3L, 0L, 0L, FALSE, 0L, 2L),
           pan1 = fLPPanel_cpp(matrix(y), matrix(tr), Xu, matrix(0, length(y), 0), fe,
                               ii, ti, 2L, 0L, 1L, TRUE, 1L, 1L)))
  },

  # ---- fIRF(normalize = ) ------------------------------------------------
  firf_norm = function() suppressWarnings(suppressMessages({
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    ci <- fCholeskyIRF(fWoldIRF(v, 8L), t(chol(v$sigma)))
    set.seed(5)
    boot <- fBootstrapChol(y, v, 60L, 8L, conf = 90, conf2 = 68, n_threads = 1L)
    u <- v$residuals
    set.seed(65)
    Z <- matrix(u[, 1] + rnorm(nrow(u), sd = 0.5), ncol = 1)
    rows <- c(1L, nrow(u))
    set.seed(66)
    ivm <- fBootstrapIVMBB(y, v, Z, 40L, 10L, rows, rows, 1L, 8L, conf = 90,
                           conf2 = 68, n_threads = 1L)
    sign <- cbind(c(1, 1, 0), c(-1, 1, 0), c(0, 0, 1))
    sr <- fSignRestr(y, 2L, 1L, sign, nsteps = 8L, ndraws = 30L, seed = 3L,
                     n_threads = 1L, conf = c(90, 68))
    narr <- list(sign = list(shock = 1L, period = 52L, sign = 1))
    srw <- fSignRestr(y, 2L, 1L, sign, nsteps = 8L, ndraws = 30L, seed = 4L,
                      narrative = narr, narr_weight_mc = 50L, n_threads = 1L)
    d <- .bl_sim_lp()
    lp <- fLP(y ~ x + l(y, 1), data = d, horizons = 6L, shock = "x", conf = c(90, 68))
    vn <- c("a", "b", "c")
    df <- function(x) as.data.frame(x)
    list(inputs = list(y = y, ci = ci, bootchol = boot$bootchol, lp_data = d,
                       ivm = ivm[c("point", "upper", "lower", "upper2", "lower2")]),
         output = list(
           chol   = df(fIRF(ci, bands = boot, varnames = vn,
                            normalize = list(variable = 2, shock = 1, size = 0.25))),
           point  = df(fIRF(ci, varnames = vn,
                            normalize = list(variable = "c", shock = 2, size = -1))),
           fixed  = df(fIRF(ivm, normalize = list(variable = 1, size = 0.25))),
           sign   = df(fIRF(sr, normalize = list(variable = 2, shock = 1, size = 1))),
           signw  = df(fIRF(srw, normalize = list(variable = 1, shock = 1, size = 0.5))),
           lp     = df(fIRF(lp, normalize = list(size = 0.25)))))
  })),

  # ---- heteroskedasticity with regime dates and its tests (new in 1.2.0) --
  hetero_cv = function() {
    set.seed(21)
    n <- 400
    B <- rbind(c(1, 0.5, -0.3), c(0.2, 1, 0.4), c(-0.1, 0.3, 1))
    reg <- as.numeric(seq_len(n) %% 3 == 0)
    e <- matrix(rnorm(n * 3), n, 3)
    e[reg == 1, ] <- sweep(e[reg == 1, ], 2, sqrt(c(4, 1.5, 0.5)), "*")
    y <- matrix(0, n + 1, 3)
    for (t in 2:(n + 1)) y[t, ] <- 0.5 * y[t - 1, ] + B %*% e[t - 1, ]
    v <- fVAR(y, 1L, 1L)
    reg_na <- reg
    reg_na[1:30] <- NA
    S <- t(chol(v$sigma))
    tst <- function(x) list(table = as.data.frame(x)[, c("first", "size", "statistic", "df", "p_value")],
                            lambda = attr(x, "lambda"), kappa = unname(attr(x, "kappa")),
                            tau = attr(x, "tau"))
    list(inputs = list(y = y, p = 1L, c = 1L, regime = reg, regime_na = reg_na),
         output = list(
           ll   = fHeteroCV(v, reg, hor = 6L, nvar = 2L, scale = 0.5)[c("IRF", "b1", "B", "lambda", "Sigma0", "Sigma1")],
           rs   = fHeteroCV(v, reg, hor = 6L, method = "RS")[c("IRF", "b1")],
           ll3  = fHeteroCV(v, reg_na, hor = 4L, nvar = 3L, shock = 3L)[c("IRF", "b1", "lambda")],
           test_est   = tst(fTestHeteroCV(v, reg)),
           test_gauss = tst(fTestHeteroCV(v, reg_na, kurtosis = "gaussian")),
           rank = as.data.frame(fTestHeteroRank(v$residuals, S, 1L, lags = c(1L, 3L)))[, c("lags", "statistic", "df", "p_value")]))
  },
  # fHeteroIRF / fBootstrapHetero: proxy with a larger shock variance in
  # treatment rows (every third) than in control rows (the others)
  hetero_iv = function() {
    y <- .bl_sim_var(); v <- fVAR(y, 2L, 1L)
    u <- v$residuals
    n <- nrow(u)
    set.seed(31)
    r1 <- as.integer(seq_len(n) %% 3 == 0)
    r2 <- 1L - r1
    z  <- ifelse(r1 == 1, 2 * u[, 1], 0.5 * u[, 1]) + rnorm(n, sd = 0.4)
    Z  <- matrix(z * r1)
    Zc <- matrix(z * r2)
    rows <- c(1L, n)
    sub  <- c(5L, n - 3L)
    w <- sub[1]:sub[2]
    set.seed(32)
    bt <- fBootstrapHetero(y, v, Z, r1, rows, nboot = 2000L, blocksize = 10L, hor = 8L,
                           nvar = 1L, scale = 1, n_threads = 2L, Zc = Zc, indsR2 = r2)
    list(inputs = list(y = y, Z = Z, Zc = Zc, r1 = r1, r2 = r2, rows = rows, sub = sub),
         output = list(
           pt   = fHeteroIRF(v, Z, rows, r1, hor = 8L, nvar = 1L, scale = 1, Zc = Zc, indsR2 = r2),
           pt0  = fHeteroIRF(v, Z[w, , drop = FALSE], sub, r1[w], hor = 5L, nvar = 2L, scale = 0.5),
           boot = bt))
  },

  # ---- plot data (return_data = TRUE / return_df = TRUE) -----------------
  plot_data = function() suppressWarnings(suppressMessages({
    y <- .bl_sim_var()
    v <- fVAR(y, 2L, 1L)
    S <- t(chol(v$sigma))
    hd <- list(a = fHistDec(y, v, S, 1L)$histdec, b = fHistDec(y, v, S, 2L)$histdec)
    dates <- seq(as.Date("2000-01-01"), by = "month", length.out = nrow(y))
    ci <- fCholeskyIRF(fWoldIRF(v, 8L), S)
    f3 <- fFEVDChol(ci, 0L)$fevd
    f2 <- fFEVDChol(ci, 2L)$fevd
    e <- new.env()
    utils::data("TenreyroThwaites2016", package = "tidyMacro", envir = e)
    tt <- as.data.frame(e$TenreyroThwaites2016)
    tt$GDP <- 100 * tt$logGDP
    z <- as.numeric(stats::filter(c(NA, diff(tt$GDP)), rep(1 / 4, 4), sides = 1))
    tt$Expansion <- plogis(3 * (z - mean(z, na.rm = TRUE)) / sd(z, na.rm = TRUE))
    tt <- tt[tt$Date >= as.Date("1968-10-01"), c("GDP", "RRShock", "FFR", "Expansion")]
    st <- fNLLP(GDP ~ RRShock + l(GDP, 1) + l(FFR, 1), data = tt, horizons = 6,
                shock = "RRShock", type = "state", state = "Expansion", n_threads = 1)
    s2 <- fNLLP(FFR ~ RRShock + l(FFR, 1), data = tt, horizons = 6, shock = "RRShock",
                type = "state", state = "Expansion", n_threads = 1)
    sg <- fNLLP(FFR ~ RRShock + l(FFR, 1), data = tt, horizons = 5, shock = "RRShock",
                type = "sign", conf = c(90, 68), n_threads = 1)
    df <- function(x) as.data.frame(x)
    list(inputs = list(y = y, tt = tt, dates = format(dates)),
         output = list(
           hd_resid  = df(fPlotHistDec(hd, shock = 2, shockname = "Demand", dates = dates,
                                       p = 2, return_data = TRUE)),
           hd_named  = df(fPlotHistDec(hd, shock = 1, shockname = "s1",
                                       shocknames = c("s1", "s2", "s3"),
                                       return_data = TRUE)),
           vd3       = df(fPlotVarDec(f3, c("a", "b", "c"), c("s1", "s2", "s3"),
                                      return_df = TRUE)),
           vd2       = df(fPlotVarDec(f2, c("a", "b", "c"), "s2", return_df = TRUE)),
           nllp_comp = df(fPlotNLLP(st, return_data = TRUE)),
           nllp_diff = df(fPlotNLLP(sg, what = "difference", scale = -2,
                                    return_data = TRUE)),
           nllp_two  = df(fPlotNLLP(st, s2, variables = c("FFR", "GDP"),
                                    return_data = TRUE))))
  }))
)
