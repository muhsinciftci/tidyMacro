# Datasets for the Python package, from the R package's data/ and R/data.R.
#
#   Rscript tools/make_py_data.R
#
# Writes python/src/tidyMacro/data/
#   <name>.csv.gz    one file per dataset; numbers with 17 significant digits
#                    (exact round trip), dates as ISO strings, NA as empty
#   datasets.json    per dataset: title, help text (from R/data.R), column
#                    types and descriptions, row count, and check values
#                    (NA counts, sums, first/last values) that the Python
#                    tests compare against the loaded data.
#
# Re-run after a dataset or its documentation changes.

suppressPackageStartupMessages(library(jsonlite))

root    <- normalizePath(".")
out_dir <- file.path(root, "python/src/tidyMacro/data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Help text: roxygen blocks of R/data.R -> plain text
# ---------------------------------------------------------------------------
rd_text <- function(x) {
  x <- gsub("\\\\%", "%", x)
  x <- gsub("\\\\dots(\\{\\})?", "...", x)
  x <- gsub("\\\\times(\\{\\})?", "x", x)
  repeat {                                   # innermost one-argument macros
    y <- gsub("\\\\(code|link|emph|strong|url|eqn|samp|var|pkg|dQuote|sQuote)\\{([^{}]*)\\}",
              "\\2", x)
    y <- gsub("\\\\doi\\{([^{}]*)\\}", "doi:\\1", y)
    y <- gsub("\\\\href\\{([^{}]*)\\}\\{([^{}]*)\\}", "\\2 (\\1)", y)
    if (identical(y, x)) break
    x <- y
  }
  x
}

parse_blocks <- function(file) {
  lines <- readLines(file, encoding = "UTF-8")
  blocks <- list()
  buf <- character()
  for (ln in lines) {
    if (startsWith(ln, "#'")) {
      buf <- c(buf, sub("^#' ?", "", ln))
    } else if (grepl('^"[A-Za-z0-9_.]+"\\s*$', ln)) {
      blocks[[gsub('"|\\s', "", ln)]] <- buf
      buf <- character()
    } else if (!nzchar(trimws(ln))) {
      next
    } else {
      buf <- character()
    }
  }
  blocks
}

# Split a block into title, description and @-sections.
split_block <- function(b) {
  tag <- rep(NA_character_, length(b))
  cur <- "description"
  for (i in seq_along(b)) {
    m <- regmatches(b[i], regexec("^@([a-z]+)\\s*(.*)$", b[i]))[[1]]
    if (length(m)) { cur <- m[2]; b[i] <- m[3] }
    tag[i] <- cur
  }
  sec <- split(b, factor(tag, levels = unique(tag)))
  desc <- sec$description
  first_blank <- which(!nzchar(trimws(desc)))[1]
  if (is.na(first_blank)) first_blank <- length(desc) + 1L
  sec$title <- paste(trimws(desc[seq_len(first_blank - 1L)]), collapse = " ")
  sec$description <- desc[-seq_len(first_blank)]
  sec
}

# \item{col}{desc} pairs of the @format section (desc may span lines and
# contain one level of nested braces after rd_text()).
format_items <- function(fmt) {
  txt <- rd_text(paste(trimws(fmt), collapse = " "))
  m <- gregexpr("\\\\item\\{([^{}]*)\\}\\{((?:[^{}]|\\{[^{}]*\\})*)\\}", txt, perl = TRUE)
  hits <- regmatches(txt, m)[[1]]
  out <- list()
  for (h in hits) {
    p <- regmatches(h, regexec("\\\\item\\{([^{}]*)\\}\\{(.*)\\}$", h, perl = TRUE))[[1]]
    out[[trimws(p[2])]] <- trimws(gsub("\\s+", " ", p[3]))
  }
  out
}

paragraphs <- function(x) {
  x <- rd_text(x)
  x <- gsub("\\\\(describe|itemize|enumerate)\\{", "", x)
  x <- gsub("\\\\item\\{([^{}]*)\\}\\{", "  * \\1: ", x)
  x <- gsub("\\\\item ", "  * ", x)
  x <- gsub("^\\s*\\}\\s*$", "", x)
  paste(x, collapse = "\n")
}

help_text <- function(name, sec, df, cols) {
  wrap <- function(s) paste(strwrap(s, width = 76), collapse = "\n")
  paras <- function(s) {
    s <- trimws(strsplit(s, "\n\\s*\n")[[1]])
    paste(vapply(s[nzchar(s)], function(p) {
      if (grepl("^\\s*\\*", p)) p else wrap(gsub("\\s*\n\\s*", " ", p))
    }, ""), collapse = "\n\n")
  }
  parts <- c(sec$title, "", paras(paragraphs(sec$description)))
  parts <- c(parts, "", sprintf("Format: a DataFrame with %d rows and %d columns:",
                                nrow(df), ncol(df)))
  for (nm in names(df)) {
    d <- cols[[nm]]
    parts <- c(parts, paste(strwrap(sprintf("%s: %s", nm, if (is.null(d)) "" else d),
                                    width = 74, indent = 2, exdent = 4), collapse = "\n"))
  }
  for (s in c("details", "references", "seealso")) {
    if (!is.null(sec[[s]]) && any(nzchar(trimws(sec[[s]])))) {
      head <- c(details = "Details", references = "References",
                seealso = "See also")[[s]]
      parts <- c(parts, "", paste0(head, ":"), paras(paragraphs(sec[[s]])))
    }
  }
  parts <- c(parts, "", "Example:", "  import tidyMacro as tm",
             sprintf('  df = tm.load_data("%s")', name))
  paste(parts, collapse = "\n")
}

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
col_type <- function(x) {
  if (inherits(x, "Date")) return("date")
  if (inherits(x, "POSIXct")) return("datetime")
  if (is.character(x)) return("string")
  if (is.logical(x)) return("logical")
  if (is.integer(x)) return("integer")
  if (is.numeric(x)) return("double")
  stop("unsupported column class: ", paste(class(x), collapse = "/"))
}

as_text <- function(x) {
  t <- col_type(x)
  out <- switch(t,
    date = format(x, "%Y-%m-%d"),
    datetime = format(x, "%Y-%m-%dT%H:%M:%S", tz = attr(x, "tzone") %||% "UTC"),
    double = sprintf("%.17g", x),
    integer = as.character(x),
    logical = ifelse(x, "TRUE", "FALSE"),
    string = x)
  out[is.na(x)] <- NA
  out
}

`%||%` <- function(a, b) if (is.null(a) || !nzchar(a)) b else a

checks <- function(x) {
  t <- col_type(x)
  ok <- x[!is.na(x)]
  ck <- list(na = sum(is.na(x)))
  if (t %in% c("double", "integer")) ck$sum <- if (length(ok)) sum(as.double(ok)) else 0
  if (length(ok)) {
    ck$first <- as_text(ok[1])
    ck$last  <- as_text(ok[length(ok)])
  }
  if (t == "string") ck$n_unique <- length(unique(ok))
  ck
}

blocks <- parse_blocks(file.path(root, "R/data.R"))
files  <- sort(list.files(file.path(root, "data"), pattern = "\\.rda$", full.names = TRUE))
meta   <- list()

for (f in files) {
  e <- new.env()
  nm <- load(f, envir = e)
  stopifnot(length(nm) == 1L)
  df <- as.data.frame(e[[nm]], stringsAsFactors = FALSE)
  if (!nm %in% names(blocks)) stop("no documentation block for ", nm, " in R/data.R")
  sec  <- split_block(blocks[[nm]])
  cols <- format_items(sec$format)

  txt <- as.data.frame(lapply(df, as_text), stringsAsFactors = FALSE,
                       check.names = FALSE)
  con <- gzfile(file.path(out_dir, paste0(nm, ".csv.gz")), "w")
  utils::write.csv(txt, con, row.names = FALSE, na = "")
  close(con)

  meta[[nm]] <- list(
    title   = sec$title,
    nrow    = nrow(df),
    columns = lapply(names(df), function(c) {
      list(name = c, type = col_type(df[[c]]),
           tz = if (inherits(df[[c]], "POSIXct")) attr(df[[c]], "tzone") %||% "UTC" else NULL,
           description = cols[[c]] %||% "",
           check = checks(df[[c]]))
    }),
    doc = help_text(nm, sec, df, cols))
  cat(sprintf("  %-24s %6d x %-3d\n", nm, nrow(df), ncol(df)))
}

writeLines(toJSON(meta, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"),
           file.path(out_dir, "datasets.json"), useBytes = TRUE)
cat(length(meta), "datasets written to", out_dir, "\n")
