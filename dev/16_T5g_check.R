# dev/16_T5g_check.R - one run for chat T-5g (7 Dec 2026), after the approved rewording of the shipped texts
# (no "L1", no cortex-paper mention, data version shown as "2", argument source_dir, version 1.0.0).
# (1) dev/14: the page data file again (version line now "Data version 2"); (2) dev/05: roxygen help pages and all tests;
# (3) dev/10: the files stage of asdeq_rebuild() against the package files; (4) dev/11: R CMD check and coverage.
# It stops at the first problem. Run from ASDeq_pkg (open ASDeq_pkg/ASDeq.Rproj first):  source("dev/16_T5g_check.R")
# Logs: dev/logs/14_build_site_log.txt, 05_document_and_test_log.txt, 10_check_rebuild_files_log.txt,
# 11_check_and_coverage_log.txt, and this run's summary in dev/logs/16_T5g_check_log.txt.
# Time: about 30 to 50 minutes in T-5d (measured then; the R CMD check and the coverage run the tests twice more).
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"; t_batch <- Sys.time(); summary_lines <- character()
note <- function(...) { s <- paste0(...); cat(s, "\n"); summary_lines <<- c(summary_lines, s) }
tryCatch({
  status <- "14 page data"
  if (!isTRUE(source("dev/14_build_site.R")$value)) stop("dev/14 stopped. Attach dev/logs/14_build_site_log.txt.")
  note("14 page data written: ", grep("data version", readLines("site/asdeq_data.js", n = 1L, warn = FALSE), value = TRUE))
  status <- "05 help pages and tests"
  source("dev/05_document_and_test.R")
  tot <- grep("^TOTAL:", readLines("dev/logs/05_document_and_test_log.txt", warn = FALSE), value = TRUE)
  note("05 ", tot)
  num <- function(key) as.integer(sub(paste0(".*", key, " ([0-9]+).*"), "\\1", tot))
  if (length(tot) != 1L || num("failed") != 0L || num("errors") != 0L || num("warnings") != 0L)
    stop("The tests did not all pass. Attach dev/logs/05_document_and_test_log.txt.")
  status <- "10 files check"
  if (!isTRUE(source("dev/10_check_rebuild_files.R")$value)) stop("The files-stage check found a difference. Attach dev/logs/10_check_rebuild_files_log.txt.")
  note("10 files stage: equal to the package files")
  status <- "11 R CMD check and coverage"
  res <- source("dev/11_check_and_coverage.R")$value
  if (is.null(res)) stop("The check script stopped. Attach dev/logs/11_check_and_coverage_log.txt.")
  note(sprintf("11 R CMD check %d errors, %d warnings, %d notes | coverage %s%%", res$errors, res$warnings, res$notes, res$coverage))
  note(sprintf("BATCH T-5g DONE in %.0f min", as.numeric(difftime(Sys.time(), t_batch, units = "mins"))))
  status <- "finished"
}, error = function(e) { close_sinks(); note("STOPPED at ", status, ": ", conditionMessage(e)) })
writeLines(c(paste("16_T5g_check |", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string), summary_lines, paste("status:", status)),
           file.path("dev", "logs", "16_T5g_check_log.txt"))
cat("\nbatch T-5g:", status, "\n")
