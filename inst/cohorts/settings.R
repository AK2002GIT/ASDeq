# settings.R
# The one place that says where the input data are and where the results go.
# Every script in R/ begins with source("settings.R"). Open codework.Rproj in RStudio first,
# so that the working directory is this codework folder.
#
# To run this code on another computer, change DATA_DIR below to the folder that holds
# raw/ (the downloaded datasets, see docs/data_download_guide.md). Nothing else needs changing.

DATA_DIR <- normalizePath(file.path("..", "data"), winslash = "/", mustWork = FALSE)

# Outputs of the cleaned scripts. They never overwrite the original project results.
RESULTS_DIR <- "results"

# The original project results, used by the scripts in checks/ to show that the cleaned code gives
# the same numbers, and by R/24 and R/25 to copy the saved package runs of the reported run (the
# author's choice, 15 Oct 2026; on a computer without them those runs are computed).
ORIGINAL_RESULTS_DIR <- normalizePath(file.path("..", "results"), winslash = "/", mustWork = FALSE)
ORIGINAL_PROCESSED_DIR <- normalizePath(file.path("..", "data", "processed"), winslash = "/", mustWork = FALSE)
# Python of the MEBOCOST environment (R/25 runs python/25_MEBOCOST_package.py with it).
# Change it here, or set the environment variable MEBOCOST_PYTHON, on another computer.
MEBOCOST_PYTHON <- Sys.getenv("MEBOCOST_PYTHON", "C:/Users/ASUS/mebocost_env/Scripts/python.exe")

if (!dir.exists(file.path(DATA_DIR, "raw"))) {
  stop("Raw data folder not found: ", file.path(DATA_DIR, "raw"),
       "\nSet DATA_DIR in settings.R (see docs/data_download_guide.md).")
}

for (d in c("processed", "tables", "figures", "logs")) {
  dir.create(file.path(RESULTS_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

# Path helpers
raw_path  <- function(...) file.path(DATA_DIR, "raw", ...)          # downloaded inputs (read only)
proc_path <- function(...) file.path(RESULTS_DIR, "processed", ...) # intermediate objects
res_path  <- function(...) file.path(RESULTS_DIR, ...)              # main result objects
tab_path  <- function(...) file.path(RESULTS_DIR, "tables", ...)    # result tables
fig_path  <- function(...) file.path(RESULTS_DIR, "figures", ...)   # figures
orig_path <- function(...) file.path(ORIGINAL_RESULTS_DIR, ...)     # original results (checks only)

# with_log("05_section1_pseudobulk", { ... })
# Runs one section, prints to the console and to results/logs/<name>.txt at the same time,
# and always closes the log, also when the section stops with an error.
with_log <- function(name, code) {
  f <- file.path(RESULTS_DIR, "logs", paste0(name, ".txt"))
  con <- file(f, open = "wt")
  sink(con, split = TRUE)
  on.exit({ sink(); close(con) }, add = TRUE)
  cat("Section:", name, "| started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
  tryCatch(force(code), error = function(e) {
    cat("\nERROR in", name, ":", conditionMessage(e), "\n")
    stop(e)
  })
  cat("\nSection", name, "finished", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
  invisible(f)
}

# check_typed("label", typed, calculated)
# Some old scripts typed a printed result by hand into a saved table. The cleaned scripts keep the
# typed value (so no reported number changes) and check it against the value the code calculates.
# must_match = TRUE stops the script on a mismatch (typed values used in later calculations);
# must_match = FALSE only reports it (text cells of the paper tables, read by eye in the log).
check_typed <- function(label, typed, calculated, must_match = TRUE) {
  ok <- isTRUE(all.equal(unname(typed), unname(calculated)))
  cat(sprintf("Typed value check, %s: typed %s | calculated %s | %s\n", label,
              paste(typed, collapse = ", "), paste(calculated, collapse = ", "),
              if (ok) "MATCH" else "NO MATCH"))
  if (!ok && must_match) stop("Typed value for ", label, " does not match the calculation")
  invisible(ok)
}
