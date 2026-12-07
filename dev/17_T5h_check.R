# dev/17_T5h_check.R - one run for chat T-5h (7 Dec 2026): the new cohorts stage of asdeq_rebuild() (the per-cohort scripts
# R/01 to R/05 of the original analysis, copied unchanged into inst/cohorts) and the release addresses in the manifest.
# (1) dev/05: help pages and all tests; (2) a dry run of the default plan with the md5 of every input, then a real run of the
# cohorts stage only (it writes only to ..\rebuild_check\T5h\run; the stored per-cohort results are read, never written);
# (3) dev/10: the files stage against the package files; (4) dev/11: R CMD check and coverage. It stops at the first problem.
# Run from ASDeq_pkg (open ASDeq_pkg/ASDeq.Rproj first; close other programs, R/05 needs about 8 GB):  source("dev/17_T5h_check.R")
# Logs: dev/logs/05_document_and_test_log.txt, 17_cohorts_stage_log.txt, 10_check_rebuild_files_log.txt,
# 11_check_and_coverage_log.txt, and this run's summary in dev/logs/17_T5h_check_log.txt.
# Time: about 35 to 60 minutes (a guess from the measured parts: the five scripts took about 12 minutes in the original run,
# the T-5g checks about 5 minutes).
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"; t_batch <- Sys.time(); summary_lines <- character()
note <- function(...) { s <- paste0(...); cat(s, "\n"); summary_lines <<- c(summary_lines, s) }
PAPER1 <- "D:/Academia/AK_MSc_Project/Ak/G6PD_ASDcortex_transcriptomic_reanalysis"
RUN    <- file.path(normalizePath("..", winslash = "/"), "rebuild_check", "T5h", "run")
tryCatch({
  status <- "05 help pages and tests"
  source("dev/05_document_and_test.R")
  tot <- grep("^TOTAL:", readLines("dev/logs/05_document_and_test_log.txt", warn = FALSE), value = TRUE)
  note("05 ", tot)
  num <- function(key) as.integer(sub(paste0(".*", key, " ([0-9]+).*"), "\\1", tot))
  if (length(tot) != 1L || num("failed") != 0L || num("errors") != 0L || num("warnings") != 0L)
    stop("The tests did not all pass. Attach dev/logs/05_document_and_test_log.txt.")

  status <- "17 cohorts stage"
  log_con <- file(file.path("dev", "logs", "17_cohorts_stage_log.txt"), open = "wt")
  sink(log_con, split = TRUE)
  ok17 <- tryCatch({
    cat("Section: 17_cohorts_stage | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
    devtools::load_all(quiet = TRUE)
    if (dir.exists(file.path(RUN, "cohorts"))) stop("The folder ", file.path(RUN, "cohorts"), " exists from an earlier try. Rename it, then run again.")
    cat("---- 1. dry run of the default plan, with the md5 of every input ----\n")
    plan <- asdeq_rebuild(PAPER1, work_dir = RUN, check_md5 = TRUE)
    print(plan)
    cat("\nInputs of the cohorts stage:\n")
    print(plan$inputs[grepl("cohorts", plan$inputs$needed_by), c("file", "found", "md5_ok")], row.names = FALSE)
    cat("\nR packages:\n"); print(plan$packages, row.names = FALSE)
    if (length(plan$problems)) stop("The dry run found problems; see above.")
    if (any(plan$inputs$md5_ok %in% FALSE)) stop("An input file differs from its md5 record; see above.")

    cat("\n---- 2. real run of the cohorts stage ----\n")
    t0 <- Sys.time()
    r <- asdeq_rebuild(PAPER1, work_dir = RUN, stages = "cohorts", dry_run = FALSE)
    cat(sprintf("cohorts stage: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    print(r)
    cat("\nCheck table (file, part, read by ASDeq, same, result, md5 of the file the same):\n")
    print(r$cohorts_check, row.names = FALSE)
    cat("\nSection 17_cohorts_stage finished", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
    TRUE
  }, error = function(e) { cat("\nERROR in 17_cohorts_stage:", conditionMessage(e), "\n"); FALSE },
     finally = { sink(); close(log_con) })
  if (!ok17) stop("The cohorts stage stopped. Attach dev/logs/17_cohorts_stage_log.txt.")
  ck <- utils::read.csv(file.path(RUN, "results", "cohorts", "cohorts_check.csv"), stringsAsFactors = FALSE)
  note(sprintf("17 cohorts stage: %d of %d parts read by ASDeq equal (%d identical); other parts that differ: %d; files with the same md5: %d of %d",
               sum(ck$used & ck$same), sum(ck$used), sum(ck$used & ck$result == "identical"), sum(!ck$used & !ck$same),
               length(unique(ck$file[ck$md5_same %in% TRUE])), length(unique(ck$file))))

  status <- "10 files check"
  if (!isTRUE(source("dev/10_check_rebuild_files.R")$value)) stop("The files-stage check found a difference. Attach dev/logs/10_check_rebuild_files_log.txt.")
  note("10 files stage: equal to the package files")
  status <- "11 R CMD check and coverage"
  res <- source("dev/11_check_and_coverage.R")$value
  if (is.null(res)) stop("The check script stopped. Attach dev/logs/11_check_and_coverage_log.txt.")
  note(sprintf("11 R CMD check %d errors, %d warnings, %d notes | coverage %s%%", res$errors, res$warnings, res$notes, res$coverage))
  note(sprintf("BATCH T-5h DONE in %.0f min", as.numeric(difftime(Sys.time(), t_batch, units = "mins"))))
  status <- "finished"
}, error = function(e) { close_sinks(); note("STOPPED at ", status, ": ", conditionMessage(e)) })
writeLines(c(paste("17_T5h_check |", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string), summary_lines, paste("status:", status)),
           file.path("dev", "logs", "17_T5h_check_log.txt"))
cat("\nbatch T-5h:", status, "\n")
