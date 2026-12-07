# dev/12_batch_B.R - one run for T-5c: (1) roxygen documentation and all tests (script 05), (2) the files-stage check on the real
# research results (script 10), (3) R CMD check and the coverage table (script 11). It stops at the first problem.
# Run from ASDeq_pkg:  source("dev/12_batch_B.R")
# Logs: dev/logs/05_document_and_test_log.txt, 10_check_rebuild_files_log.txt, 11_check_and_coverage_log.txt. Time: about 15 to 35 minutes.
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"
tryCatch({
  status <- "tests"
  source("dev/05_document_and_test.R")
  tot <- grep("^TOTAL:", readLines("dev/logs/05_document_and_test_log.txt", warn = FALSE), value = TRUE)
  cat("\n", tot, "\n")
  num <- function(key) as.integer(sub(paste0(".*", key, " ([0-9]+).*"), "\\1", tot))
  if (length(tot) != 1L || num("failed") != 0L || num("errors") != 0L || num("warnings") != 0L)
    stop("The tests did not all pass. Attach dev/logs/05_document_and_test_log.txt.")
  status <- "files check"
  if (!isTRUE(source("dev/10_check_rebuild_files.R")$value)) stop("The files-stage check found a difference. Attach dev/logs/10_check_rebuild_files_log.txt.")
  status <- "R CMD check and coverage"
  res <- source("dev/11_check_and_coverage.R")$value
  if (is.null(res)) stop("The check script stopped. Attach dev/logs/11_check_and_coverage_log.txt.")
  cat(sprintf("\nBATCH B DONE: tests all passed | files check equal | R CMD check %d errors, %d warnings, %d notes | coverage %s%%\n",
              res$errors, res$warnings, res$notes, res$coverage))
  status <- "finished"
}, error = function(e) { close_sinks(); cat("\nSTOPPED at", status, ":", conditionMessage(e), "\n") })
cat("\nbatch B:", status, "\n")
