# Run ONCE with the reference (pre-refactor) version of tidyMacro installed:
#
#   Rscript tools/make_baseline.R [lib_path] [case1,case2,...]
#
# Writes
#   tests/testthat/_baseline/<case>.rds    R regression baseline
#   python/tests/reference/<case>/         inputs + outputs for the Python
#                                          cross-language tests
#     manifest.json   one entry per array: path, type, dim, file
#     *.bin           little-endian float64 / int32 column-major data
#     *.csv           data frames (17 significant digits)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) .libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(tidyMacro))

root <- normalizePath(".")
env  <- new.env(parent = asNamespace("tidyMacro"))
sys.source(file.path(root, "tests/testthat/helper-baseline-cases.R"), envir = env)
cases <- env$baseline_cases
# Optional second argument: comma-separated case names to (re)write only those,
# e.g. cases added after the CRAN baseline:  Rscript tools/make_baseline.R <lib> hetero_cv
if (length(args) >= 2) {
  keep <- strsplit(args[2], ",", fixed = TRUE)[[1]]
  stopifnot(all(keep %in% names(cases)))
  cases <- cases[keep]
}

rds_dir <- file.path(root, "tests/testthat/_baseline")
py_dir  <- file.path(root, "python/tests/reference")
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(py_dir,  recursive = TRUE, showWarnings = FALSE)

# Flatten a nested list into path -> leaf.
flatten <- function(x, prefix = "") {
  if (is.data.frame(x)) return(stats::setNames(list(x), prefix))
  if (is.list(x)) {
    nm <- names(x)
    if (is.null(nm)) nm <- as.character(seq_along(x))
    out <- list()
    for (i in seq_along(x)) {
      p <- if (nzchar(prefix)) paste0(prefix, "/", nm[i]) else nm[i]
      out <- c(out, flatten(x[[i]], p))
    }
    return(out)
  }
  stats::setNames(list(x), prefix)
}

write_leaf <- function(x, path, dir) {
  file <- gsub("/", "__", path)
  if (is.data.frame(x)) {
    f <- paste0(file, ".csv")
    num <- vapply(x, is.numeric, logical(1))
    x[num] <- lapply(x[num], function(v) ifelse(is.na(v), NA, sprintf("%.17g", v)))
    utils::write.csv(x, file.path(dir, f), row.names = FALSE, na = "")
    return(list(path = path, type = "data.frame", file = f))
  }
  if (is.character(x)) return(list(path = path, type = "character", value = x))
  if (is.logical(x) && length(x) == 1) return(list(path = path, type = "logical", value = x))
  d <- if (is.null(dim(x))) length(x) else dim(x)
  f <- paste0(file, ".bin")
  con <- file(file.path(dir, f), "wb")
  if (is.integer(x)) {
    writeBin(as.integer(x), con, size = 4, endian = "little"); type <- "int32"
  } else {
    writeBin(as.double(x), con, size = 8, endian = "little"); type <- "float64"
  }
  close(con)
  list(path = path, type = type, dim = as.list(as.integer(d)), file = f)
}

for (nm in names(cases)) {
  res <- cases[[nm]]()
  saveRDS(res$output, file.path(rds_dir, paste0(nm, ".rds")))

  cdir <- file.path(py_dir, nm)
  dir.create(cdir, showWarnings = FALSE)
  leaves <- c(flatten(res$inputs, "inputs"), flatten(res$output, "output"))
  manifest <- lapply(names(leaves), function(p) write_leaf(leaves[[p]], p, cdir))
  writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE,
                              digits = NA),
             file.path(cdir, "manifest.json"))
  cat(sprintf("  %-28s %d arrays\n", nm, length(manifest)))
}
cat("tidyMacro", as.character(utils::packageVersion("tidyMacro")),
    "baseline written.\n")
