# dev/05_document_and_test.R
# ASDeq package, chat T-5 (27 Oct 2026). Section 1: writes the package documentation files (roxygen2) and runs the tests.
# Run with ASDeq_pkg/ASDeq.Rproj open:  source("dev/05_document_and_test.R")
# Writes: NAMESPACE and man/ (by roxygen2); log dev/logs/05_document_and_test_log.txt
# Prints test names, counts and maximum differences only. No gene value.
# Time: about 1 to 3 minutes.

if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
need <- c("devtools", "roxygen2", "testthat", "data.table", "Matrix", "metafor")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss) > 0)
  stop("Install these packages first, then run again:\n  install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")

dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "05_document_and_test_log.txt"), open = "wt")
sink(log_con, split = TRUE)
tryCatch({
  cat("Section: 05_document_and_test | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n")
  cat("devtools", as.character(packageVersion("devtools")), "| roxygen2", as.character(packageVersion("roxygen2")),
      "| testthat", as.character(packageVersion("testthat")), "| data.table", as.character(packageVersion("data.table")), "\n\n")

  cat("---- 1. document() ----\n")
  devtools::document()
  cat("\nNAMESPACE:\n"); cat(readLines("NAMESPACE"), sep = "\n")

  cat("\n---- 2. test() ----\n")
  res <- devtools::test(reporter = "summary", stop_on_failure = FALSE)
  d <- as.data.frame(res)
  cat("\n---- 3. results per test ----\n")
  print(d[, c("file", "test", "nb", "failed", "skipped", "error", "warning")], row.names = FALSE)
  cat(sprintf("\nTOTAL: %d expectations | failed %d | errors %d | warnings %d | skipped %d\n",
              sum(d$nb), sum(d$failed), sum(d$error), sum(d$warning), sum(d$skipped)))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) cat("\nERROR in 05_document_and_test:", conditionMessage(e), "\n"),
   finally = { sink(); close(log_con) })
