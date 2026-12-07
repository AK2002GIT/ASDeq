# dev/18_T5i_check.R - one run for chat T-5i (7 Dec 2026): checks for version 1.0.1 (page badge removed; no R code changed).
# (1) dev/05: help pages and all tests; (2) dev/11: R CMD check and coverage. It stops at the first problem.
# The cohorts and files stages are not rerun: no code or data file changed since the T-5h run of release v1.0.0.
# Run from ASDeq_pkg (open ASDeq_pkg/ASDeq.Rproj first):  source("dev/18_T5i_check.R")
# Logs: dev/logs/05_document_and_test_log.txt, 11_check_and_coverage_log.txt, and the summary dev/logs/18_T5i_check_log.txt.
# Time: about 5 to 10 minutes (the same two steps took part of the 14 minutes of the T-5h batch).
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"; t_batch <- Sys.time(); summary_lines <- character()
note <- function(...) { s <- paste0(...); cat(s, "\n"); summary_lines <<- c(summary_lines, s) }
tryCatch({
  status <- "version"
  v <- unname(read.dcf("DESCRIPTION")[1, "Version"])
  if (v != "1.0.1") stop("DESCRIPTION says version ", v, ", not 1.0.1.")
  note("DESCRIPTION version ", v)
  status <- "05 help pages and tests"
  source("dev/05_document_and_test.R")
  tot <- grep("^TOTAL:", readLines("dev/logs/05_document_and_test_log.txt", warn = FALSE), value = TRUE)
  note("05 ", tot)
  num <- function(key) as.integer(sub(paste0(".*", key, " ([0-9]+).*"), "\\1", tot))
  if (length(tot) != 1L || num("failed") != 0L || num("errors") != 0L || num("warnings") != 0L)
    stop("The tests did not all pass. Attach dev/logs/05_document_and_test_log.txt.")
  status <- "11 R CMD check and coverage"
  res <- source("dev/11_check_and_coverage.R")$value
  if (is.null(res)) stop("The check script stopped. Attach dev/logs/11_check_and_coverage_log.txt.")
  note(sprintf("11 R CMD check %d errors, %d warnings, %d notes | coverage %s%%", res$errors, res$warnings, res$notes, res$coverage))
  note(sprintf("BATCH T-5i DONE in %.0f min", as.numeric(difftime(Sys.time(), t_batch, units = "mins"))))
  status <- "finished"
}, error = function(e) { close_sinks(); note("STOPPED at ", status, ": ", conditionMessage(e)) })
writeLines(c(paste("18_T5i_check |", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string), summary_lines, paste("status:", status)),
           file.path("dev", "logs", "18_T5i_check_log.txt"))
cat("\nbatch T-5i:", status, "\n")
# ---- END OF SCRIPT ----
