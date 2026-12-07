#' Test for Identification Through Heteroskedasticity with Regime Dates
#'
#' @export
fTestHeteroCV <- function(var_result, regime, kurtosis = c("estimate", "gaussian")) {
  kurtosis <- match.arg(kurtosis)
  res <- fTestHeteroCV_cpp(var_result, as.integer(regime),
                           estimate_kurtosis = kurtosis == "estimate")
  last <- res$first + res$size - 1
  hyp  <- vapply(seq_along(res$first), function(i) {
    paste0("lambda", res$first[i]:last[i], collapse = " = ")
  }, character(1))
  out <- tibble::tibble(
    hypothesis = hyp,
    first      = res$first,
    size       = res$size,
    statistic  = res$stat,
    df         = res$df,
    p_value    = stats::pchisq(res$stat, res$df, lower.tail = FALSE)
  )
  attr(out, "lambda") <- res$lambda
  attr(out, "kappa")  <- stats::setNames(res$kappa, c("regime0", "regime1"))
  attr(out, "tau")    <- res$tau
  attr(out, "n")      <- stats::setNames(res$n, c("regime0", "regime1"))
  out
}

#' Tests for the Number of Heteroskedastic Structural Shocks
#'
#' @export
fTestHeteroRank <- function(residuals, B, r, lags = 1) {
  residuals <- as.matrix(residuals)
  B <- as.matrix(B)
  if (length(r) != 1 || is.na(r) || r != round(r))
    stop("fTestHeteroRank: 'r' must be a single whole number.", call. = FALSE)
  if (length(lags) < 1 || anyNA(lags) || any(lags != round(lags)))
    stop("fTestHeteroRank: 'lags' must be whole numbers.", call. = FALSE)
  rows <- lapply(lags, function(h) {
    s <- fTestHeteroRank_cpp(residuals, B, as.integer(r), as.integer(h))
    tibble::tibble(
      test      = c("Q1", "Q2", "LM"),
      r         = r,
      lags      = h,
      statistic = unname(s[c("Q1", "Q2", "LM")]),
      df        = unname(s[c("df_Q1", "df_Q2", "df_LM")]),
      p_value   = stats::pchisq(statistic, df, lower.tail = FALSE)
    )
  })
  do.call(rbind, rows)
}
