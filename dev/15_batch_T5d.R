# dev/15_batch_T5d.R - one run for chat T-5d (15 Nov 2026). Starting it is Ak's approval of Amendment 13 (A13.0).
# (1) dev/13: the L1 data file L1-2 with the array-scale check, its checks, and the swap of the file;
# (2) dev/14: the data file of the one-gene page and the check file for the page code;
# (3) dev/05: roxygen documentation and all tests; (4) dev/10: the files stage of asdeq_rebuild() against the new package files;
# (5) dev/11: R CMD check and the coverage table. It stops at the first problem.
# Run from ASDeq_pkg (open ASDeq_pkg/ASDeq.Rproj first):  source("dev/15_batch_T5d.R")
# Logs: dev/logs/13_T5d_fallback_log.txt, 14_build_site_log.txt, 05_document_and_test_log.txt, 10_check_rebuild_files_log.txt,
# 11_check_and_coverage_log.txt. Time: a guess of 30 to 50 minutes (the R CMD check and the coverage run the tests twice more).
# Close other programs; keep the laptop from sleeping.
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"; t_batch <- Sys.time()
tryCatch({
  status <- "13 L1-2 data file"
  ver <- readRDS(file.path("inst", "extdata", "asdeq_L1.rds"))$meta$data_version
  done13 <- identical(ver, "L1-2") && file.exists("dev/logs/13_T5d_fallback_log.txt") &&
    any(grepl("^All checks passed", readLines("dev/logs/13_T5d_fallback_log.txt", warn = FALSE)))
  if (done13) cat("dev/13 already done in an earlier run (L1-2 in place, all checks passed): skipped\n") else
    if (!isTRUE(source("dev/13_T5d_fallback.R")$value)) stop("dev/13 stopped or a check failed. Attach dev/logs/13_T5d_fallback_log.txt.")
  status <- "14 page data"
  if (!isTRUE(source("dev/14_build_site.R")$value)) stop("dev/14 stopped. Attach dev/logs/14_build_site_log.txt.")
  status <- "05 tests"
  source("dev/05_document_and_test.R")
  tot <- grep("^TOTAL:", readLines("dev/logs/05_document_and_test_log.txt", warn = FALSE), value = TRUE)
  cat("\n", tot, "\n")
  num <- function(key) as.integer(sub(paste0(".*", key, " ([0-9]+).*"), "\\1", tot))
  if (length(tot) != 1L || num("failed") != 0L || num("errors") != 0L || num("warnings") != 0L)
    stop("The tests did not all pass. Attach dev/logs/05_document_and_test_log.txt.")
  status <- "10 files check"
  if (!isTRUE(source("dev/10_check_rebuild_files.R")$value)) stop("The files-stage check found a difference. Attach dev/logs/10_check_rebuild_files_log.txt.")
  status <- "11 R CMD check and coverage"
  res <- source("dev/11_check_and_coverage.R")$value
  if (is.null(res)) stop("The check script stopped. Attach dev/logs/11_check_and_coverage_log.txt.")
  cat(sprintf("\nBATCH T-5d DONE in %.0f min: L1-2 in place | page data written | tests all passed | files check equal | R CMD check %d errors, %d warnings, %d notes | coverage %s%%\n",
              as.numeric(difftime(Sys.time(), t_batch, units = "mins")), res$errors, res$warnings, res$notes, res$coverage))
  status <- "finished"
}, error = function(e) { close_sinks(); cat("\nSTOPPED at", status, ":", conditionMessage(e), "\n") })
cat("\nbatch T-5d:", status, "\n")
