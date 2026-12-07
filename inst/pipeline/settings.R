# settings.R (ASDeq)
# The one place that says where the inputs are and where the ASDeq results go.
# Open ASDeq.Rproj in RStudio first, so that the working directory is this ASDeq folder.
# ASDeq reads the cleaned Paper 1 results (codework/results) and the raw data of the Paper 1
# folder; it never writes there. Its own outputs go to ASDeq/results only.

PAPER1_DIR   <- normalizePath("..", winslash = "/", mustWork = TRUE)
CODEWORK_DIR <- file.path(PAPER1_DIR, "codework")
CW_RESULTS   <- file.path(CODEWORK_DIR, "results")
DATA_RAW     <- file.path(PAPER1_DIR, "data", "raw")
RESULTS_DIR  <- "results"

if (!dir.exists(CW_RESULTS)) stop("codework/results not found next to the ASDeq folder: ", CW_RESULTS)
if (!dir.exists(DATA_RAW))   stop("data/raw not found in the Paper 1 folder: ", DATA_RAW)
for (d in c("logs", "atlas", "validation", "tables")) {
  dir.create(file.path(RESULTS_DIR, d), recursive = TRUE, showWarnings = FALSE)
}

cw_res   <- function(...) file.path(CW_RESULTS, ...)                # cleaned Paper 1 results (read only)
cw_proc  <- function(...) file.path(CW_RESULTS, "processed", ...)   # cleaned Paper 1 intermediate objects (read only)
raw_path <- function(...) file.path(DATA_RAW, ...)                  # downloaded raw data (read only)
res_path <- function(...) file.path(RESULTS_DIR, ...)               # ASDeq outputs

# ---- helpers added in T-2 (24 Oct 2026) ----
cw_proc <- if (exists("cw_proc")) cw_proc else function(...) file.path(CW_RESULTS, "processed", ...)

# with_log("02_name", { ... }): runs one section, prints to the console and to results/logs/<name>.txt,
# always closes the log, also when the section stops with an error.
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

# check_equal("label", a, b, tol): prints MATCH or NO MATCH and stops on a mismatch (V1 is a hard gate).
check_equal <- function(label, a, b, tol = 1e-8) {
  ok <- isTRUE(all.equal(unname(as.numeric(a)), unname(as.numeric(b)), tolerance = tol))
  cat(sprintf("V1 check, %s: %s | %s\n", label, if (ok) "MATCH" else "NO MATCH",
              paste(c(format(as.numeric(a), digits = 10), "vs", format(as.numeric(b), digits = 10)), collapse = " ")))
  if (!ok) stop("V1 reproduction failed for ", label, "; the build stops here (prespecification 4.1)")
  invisible(TRUE)
}

# md5_check(files): compares the md5 of each input with the T-1 record (results/logs/01_input_md5.csv).
md5_check <- function(files) {
  ref <- read.csv(res_path("logs", "01_input_md5.csv"), stringsAsFactors = FALSE)
  for (f in files) {
    rel <- sub(paste0("^", PAPER1_DIR, "/"), "", f)
    now <- unname(tools::md5sum(f))
    was <- ref$md5[match(rel, ref$file)]
    if (is.na(was)) { cat("md5 not in the T-1 record:", rel, "| now", now, "\n"); next }
    if (!identical(now, was)) stop("md5 changed since T-1: ", rel)
    cat("md5 same as T-1:", rel, "\n")
  }
  invisible(TRUE)
}
