# -----------------------------------------------------------------------
# fIRF-normalize.R — unit effect normalisation for fIRF(normalize = ...)
#
# Responses to one shock are rescaled so that the impact response of a
# chosen variable equals `size`. Every bootstrap / posterior draw is scaled
# by its own impact response and the bands are recomputed from the scaled
# draws (inst/tidyMacro_unit_normalization_plan.md, sections 3 and 6).
# Only the displayed responses change: FEVD and historical decompositions
# keep using the unnormalised output of the estimation functions.
#
# Author: Dr. Muhsin Ciftci
# -----------------------------------------------------------------------

# Relative threshold below which an impact response counts as zero.
.fIRF_norm_tol <- 1e-10

# Validate `normalize` and resolve variable / shock to indices.
.fIRF_norm_spec <- function(normalize, varnames, shocknames, N, S,
                            need_variable = TRUE) {
    if (!is.list(normalize))
        stop("fIRF: `normalize` must be a list(variable = , shock = , size = ).",
             call. = FALSE)
    bad <- setdiff(names(normalize), c("variable", "shock", "size"))
    if (is.null(names(normalize)) || any(names(normalize) == "") || length(bad))
        stop("fIRF: `normalize` may only contain named elements `variable`, ",
             "`shock` and `size`.", call. = FALSE)

    size <- normalize$size
    if (is.null(size))
        stop("fIRF: `normalize$size` is required (e.g. 0.25 for 25 basis ",
             "points on a rate in percent).", call. = FALSE)
    if (!is.numeric(size) || length(size) != 1L || !is.finite(size) || size == 0)
        stop("fIRF: `normalize$size` must be a single finite, nonzero number.",
             call. = FALSE)

    resolve <- function(val, nm, n, what) {
        if ((!is.numeric(val) && !is.character(val)) || length(val) != 1L ||
            is.na(val))
            stop(sprintf("fIRF: `normalize$%s` must be one name or index.", what),
                 call. = FALSE)
        if (is.character(val)) {
            idx <- match(val, nm)
            if (is.na(idx))
                stop(sprintf("fIRF: `normalize$%s` = \"%s\" not found. Available: %s.",
                             what, val, paste(nm, collapse = ", ")),
                     call. = FALSE)
            return(idx)
        }
        if (val != round(val) || val < 1 || val > n)
            stop(sprintf("fIRF: `normalize$%s` must be an index between 1 and %d.",
                         what, n), call. = FALSE)
        as.integer(val)
    }

    var_idx <- NA_integer_
    if (need_variable) {
        if (is.null(normalize$variable))
            stop("fIRF: `normalize$variable` is required.", call. = FALSE)
        var_idx <- resolve(normalize$variable,
                           .fIRF_names(varnames, N, "varnames", "y"), N,
                           "variable")
    }

    shock <- normalize$shock
    if (is.null(shock)) {
        if (S > 1L)
            stop(sprintf("fIRF: the result has %d shocks; set `normalize$shock`.",
                         S), call. = FALSE)
        shock <- 1L
    }
    shock_nm <- .fIRF_names(shocknames, S, "shocknames", "Shock")
    shock_idx <- resolve(shock, shock_nm, S, "shock")

    list(variable = var_idx, shock = shock_idx, size = as.numeric(size),
         shockname = shock_nm[shock_idx])
}

# Impact responses `b0` (one per draw) that cannot be normalised: numerically
# zero relative to the largest impact response of the same draw.
.fIRF_norm_check_b0 <- function(b0, impact_scale, what) {
    tiny <- !(abs(b0) > .fIRF_norm_tol * impact_scale)
    if (any(tiny))
        stop(sprintf(paste0("fIRF: the impact response of the normalisation ",
                            "variable is zero in %d of %d %s, so they cannot ",
                            "be normalised. Choose another variable or ",
                            "restrict its impact response."),
                     sum(tiny), length(b0), what), call. = FALSE)
    invisible(TRUE)
}

.fIRF_norm_sign_warn <- function(b0, ref_sign, what) {
    flip <- sign(b0) != ref_sign
    if (any(flip))
        warning(sprintf(paste0("fIRF: the impact response of the normalisation ",
                               "variable has the opposite sign in %d of %d %s; ",
                               "their responses change sign after ",
                               "normalisation and widen the bands. An impact ",
                               "sign restriction on that variable avoids this."),
                        sum(flip), length(b0), what), call. = FALSE)
    invisible(TRUE)
}

# R quantile(type = 7) for each row of a matrix (rows = cells, cols = draws).
.fIRF_row_pct <- function(m, pct) {
    t(apply(m, 1L, stats::quantile, probs = pct / 100, type = 7, names = FALSE))
}

# Weighted percentile of src/fSR.cpp (nth_pct_w): the i-th smallest draw sits
# at the midpoint of its weight cell, positions rescaled to [0, 100] and
# interpolated linearly. Equal weights give exactly type 7.
.fIRF_wpct <- function(v, w, pct) {
    o <- order(v)
    v <- v[o]
    w <- w[o]
    n <- length(v)
    if (n == 1L) return(rep(v, length(pct)))
    cum <- cumsum(w)
    c_mid <- cum - 0.5 * w
    c_first <- c_mid[1L]
    c_last  <- c_mid[n]
    if (!(c_last > c_first)) return(rep(v[n %/% 2L + 1L], length(pct)))
    vapply(pct, function(p) {
        target <- c_first + (p / 100) * (c_last - c_first)
        i <- which(c_mid >= target)[1L]
        if (is.na(i)) return(v[n])
        if (i == 1L || !(c_mid[i] > c_mid[i - 1L])) return(v[i])
        frac <- (target - c_mid[i - 1L]) / (c_mid[i] - c_mid[i - 1L])
        v[i - 1L] + frac * (v[i] - v[i - 1L])
    }, numeric(1))
}

# Band list (outer first) and median from a cells x draws matrix.
.fIRF_norm_bands <- function(m, levels, dims, weights = NULL) {
    pct <- c(50, as.vector(rbind(50 - levels / 2, 50 + levels / 2)))
    q <- if (is.null(weights) || all(weights == weights[1L])) {
        .fIRF_row_pct(m, pct)
    } else {
        t(apply(m, 1L, .fIRF_wpct, w = weights, pct = pct))
    }
    if (is.null(dim(q))) q <- matrix(q, ncol = length(pct))
    shape <- function(j) array(q[, j], dims)
    bands <- lapply(seq_along(levels), function(l)
        list(lower = shape(2L * l), upper = shape(2L * l + 1L)))
    names(bands) <- .fIRF_label(levels)
    list(median = shape(1L), bands = bands)
}

# --- Cholesky / BQ / LR-max / Uhlig: point estimate + bootstrap draws -------
.fIRF_norm_default <- function(point, bands, normalize, varnames, shocknames,
                               conf) {
    N <- dim(point)[1]
    S <- dim(point)[2]
    H <- dim(point)[3]
    sp <- .fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k <- sp$variable
    j <- sp$shock

    b0 <- point[k, j, 1L]
    .fIRF_norm_check_b0(b0, max(abs(point[, j, 1L])), "point estimates")
    pt <- point[, j, , drop = FALSE] * (sp$size / b0)

    if (is.null(bands))
        return(list(point = pt, bands = list(), shockname = sp$shockname))

    draws <- NULL
    for (nm in c("bootchol", "bootbq", "bootmax", "bootuhlig"))
        if (!is.null(bands[[nm]])) { draws <- bands[[nm]]; break }
    if (is.null(draws))
        stop("fIRF: `normalize` needs the bootstrap draws (bootchol, bootbq, ",
             "bootmax or bootuhlig) in `bands`; percentile bands alone cannot ",
             "be normalised.", call. = FALSE)

    dd <- dim(draws)
    if (length(dd) == 4L) {
        if (!identical(as.integer(dd[1:3]), as.integer(c(N, S, H))))
            stop("fIRF: bootstrap draws do not match the point estimate.",
                 call. = FALSE)
        draws <- draws[, j, , , drop = TRUE]
        dim(draws) <- c(N, H, dd[4])
    } else if (length(dd) == 3L) {
        if (S != 1L || !identical(as.integer(dd[1:2]), as.integer(c(N, H))))
            stop("fIRF: bootstrap draws do not match the point estimate.",
                 call. = FALSE)
    } else {
        stop("fIRF: unrecognised bootstrap draw array.", call. = FALSE)
    }
    B <- dim(draws)[3]
    m <- matrix(draws, N * H, B)
    m <- m[, colSums(!is.finite(m)) == 0L, drop = FALSE]   # failed draws
    if (!ncol(m))
        stop("fIRF: no valid bootstrap draws to normalise.", call. = FALSE)

    b0_d <- m[k, ]                      # row k = variable k at horizon 0
    .fIRF_norm_check_b0(b0_d, apply(abs(m[seq_len(N), , drop = FALSE]), 2L, max),
                        "bootstrap draws")
    .fIRF_norm_sign_warn(b0_d, sign(b0), "bootstrap draws")
    m <- sweep(m, 2L, sp$size / b0_d, `*`)

    lev <- if (!is.null(conf)) conf else if (!is.null(bands$conf)) bands$conf else c(90, 68)
    inner <- !is.null(bands$upper2) && !is.null(bands$lower2)
    if (inner && length(lev) < 2L)
        stop("fIRF: two bands found; `conf` needs two levels.", call. = FALSE)
    lev <- as.numeric(lev[seq_len(if (inner) 2L else 1L)])
    nb <- .fIRF_norm_bands(m, lev, c(N, 1L, H))
    list(point = pt, bands = nb$bands, shockname = sp$shockname)
}

# --- IV-MBB / heteroskedasticity / MSW: draws already normalised -----------
# These methods scale every draw so that one variable (policyvar / nvar) has a
# fixed impact response; the bands of that variable collapse on impact. For
# that variable, rescaling to `size` is a constant factor and exact for the
# percentile bands. For any other variable it would need the draws.
.fIRF_norm_fixed <- function(point, bands, normalize, varnames, shocknames) {
    N <- dim(point)[1]
    S <- dim(point)[2]
    sp <- .fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k <- sp$variable
    j <- sp$shock
    b0 <- point[k, j, 1L]
    .fIRF_norm_check_b0(b0, max(abs(point[, j, 1L])), "point estimates")

    tol <- 1e-8 * abs(b0)
    for (b in bands) {
        lo <- .fIRF_cube(b$lower, "lower")[k, j, 1L]
        up <- .fIRF_cube(b$upper, "upper")[k, j, 1L]
        if (!is.finite(lo) || !is.finite(up) ||
            abs(lo - b0) > tol || abs(up - b0) > tol)
            stop(sprintf(paste0("fIRF: this result was normalised on another ",
                                "variable (its band for '%s' does not collapse ",
                                "on impact). Use that variable (`policyvar` / ",
                                "`nvar` of the estimation) in `normalize`, or ",
                                "re-estimate with the desired variable."),
                         .fIRF_names(varnames, N, "varnames", "y")[k]),
                 call. = FALSE)
    }
    f <- sp$size / b0
    pt <- point[, j, , drop = FALSE] * f
    bands <- lapply(bands, function(b) {
        lo <- .fIRF_cube(b$lower, "lower")[, j, , drop = FALSE] * f
        up <- .fIRF_cube(b$upper, "upper")[, j, , drop = FALSE] * f
        list(lower = pmin(lo, up), upper = pmax(lo, up))
    })
    list(point = pt, bands = bands, shockname = sp$shockname)
}

# --- fSignRestr: posterior draws IRall (+ importance weights) ---------------
.fIRF_norm_sign <- function(x, normalize, levels, varnames, shocknames) {
    if (is.null(x$IRall))
        stop("fIRF: `normalize` needs the posterior draws; refit fSignRestr() ",
             "with store_draws = TRUE.", call. = FALSE)
    d <- dim(x$IRall)                    # N x N x nsteps x ndraws
    N <- d[1]; S <- d[2]; H <- d[3]; B <- d[4]
    sp <- .fIRF_norm_spec(normalize, varnames, shocknames, N, S)
    k <- sp$variable
    j <- sp$shock

    m <- x$IRall[, j, , , drop = TRUE]
    m <- matrix(m, N * H, B)
    b0_d <- m[k, ]
    .fIRF_norm_check_b0(b0_d, apply(abs(m[seq_len(N), , drop = FALSE]), 2L, max),
                        "posterior draws")
    ref <- sign(stats::median(b0_d))
    .fIRF_norm_sign_warn(b0_d, ref, "posterior draws")
    m <- sweep(m, 2L, sp$size / b0_d, `*`)

    w <- x$weights
    if (!is.null(w) && length(w) != B) w <- NULL
    nb <- .fIRF_norm_bands(m, levels, c(N, 1L, H), weights = w)
    list(point = nb$median, bands = nb$bands, shockname = sp$shockname)
}

# --- Local projections: responses per unit of the shock ---------------------
.fIRF_norm_lp <- function(d, x, normalize) {
    if (!is.list(normalize))
        stop("fIRF: `normalize` must be a list(variable = , shock = , size = ).",
             call. = FALSE)
    if (identical(x$shock_size, "sd"))
        stop("fIRF: this LP was estimated with shock_size = \"sd\". Re-estimate ",
             "with shock_size = \"unit\" to normalise the responses.",
             call. = FALSE)
    shocks <- unique(d$shock)
    norm <- normalize
    if (!is.null(norm$variable) && !inherits(x, "fLPPanel")) {
        # LP responses are per unit of the shock variable; the normalisation
        # variable can only be the shock (or the IV treatment) itself.
        if (!identical(as.character(norm$variable), as.character(x$shock)))
            stop(sprintf(paste0("fIRF: LP responses are per unit of the shock ",
                                "'%s'. To normalise on '%s', estimate fLPIV() ",
                                "with '%s' as the endogenous treatment."),
                         x$shock, norm$variable, norm$variable), call. = FALSE)
    }
    norm$variable <- NULL
    sp <- .fIRF_norm_spec(norm, NULL, shocks, 1L, length(shocks),
                          need_variable = FALSE)
    d <- d[d$shock == shocks[sp$shock], , drop = FALSE]
    lo <- d$lower * sp$size
    up <- d$upper * sp$size
    d$point <- d$point * sp$size
    d$lower <- pmin(lo, up)
    d$upper <- pmax(lo, up)
    d
}
