# dev/11_check_and_coverage.R
# ASDeq package, chat T-5c (27 Oct 2026). (1) R CMD check as CRAN, without the PDF manual (0 errors and 0 warnings are required;
# notes are listed), (2) the test coverage table (covr). The shuffle files in ..\release_assets are made available through the
# environment variable ASDEQ_DATA_DIR for this run only, so the tests that need them run too.
# Run from ASDeq_pkg:  source("dev/11_check_and_coverage.R")
# Logs: dev/logs/11_check_and_coverage_log.txt, dev/logs/11_coverage_table.csv, dev/logs/11_zero_coverage.csv
# Time: about 10 to 25 minutes. The last value is a list: errors, warnings, notes (counts) and the total coverage in percent.

if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
need <- c("devtools", "rcmdcheck", "covr", "testthat")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install these packages first, then run again:\n  install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "11_check_and_coverage_log.txt"), open = "wt")
sink(log_con, split = TRUE)
out <- tryCatch({
  cat("Section: 11_check_and_coverage | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
  rel <- normalizePath(file.path("..", "release_assets"), winslash = "/", mustWork = FALSE)
  if (dir.exists(rel)) { Sys.setenv(ASDEQ_DATA_DIR = rel); cat("ASDEQ_DATA_DIR for this run:", rel, "\n") } else cat("release_assets not found: tests that need the shuffles are skipped\n")

  cat("\n---- 1. document() ----\n")
  devtools::document()

  cat("\n---- 2. R CMD check (as CRAN, no manual) ----\n")
  chk <- devtools::check(document = FALSE, manual = FALSE, cran = TRUE, error_on = "never", quiet = TRUE)
  ne <- length(chk$errors); nw <- length(chk$warnings); nn <- length(chk$notes)
  cat(sprintf("\nR CMD check: %d errors | %d warnings | %d notes\n", ne, nw, nn))
  for (nm in c("errors", "warnings", "notes")) if (length(chk[[nm]])) { cat("\n--", toupper(nm), "--\n"); cat(chk[[nm]], sep = "\n\n") }

  cat("\n---- 3. coverage (covr, tests) ----\n")
  cov <- covr::package_coverage(type = "tests", quiet = TRUE)
  tl  <- covr::tally_coverage(cov, by = "line")
  tab <- do.call(rbind, lapply(split(tl, tl$filename), function(d)
    data.frame(file = d$filename[1], lines = nrow(d), covered = sum(d$value > 0), percent = round(100 * mean(d$value > 0), 1))))
  tab <- tab[order(tab$file), ]; rownames(tab) <- NULL
  total <- round(covr::percent_coverage(cov, by = "line"), 1)
  tab <- rbind(tab, data.frame(file = "TOTAL", lines = sum(tab$lines), covered = sum(tab$covered), percent = total))
  print(tab, row.names = FALSE)
  write.csv(tab, file.path("dev", "logs", "11_coverage_table.csv"), row.names = FALSE)
  zc <- covr::zero_coverage(cov)
  write.csv(zc, file.path("dev", "logs", "11_zero_coverage.csv"), row.names = FALSE)
  cat(sprintf("\nLines never run by the tests: %d (list in dev/logs/11_zero_coverage.csv)\n", tab$lines[tab$file == "TOTAL"] - tab$covered[tab$file == "TOTAL"]))
  cat("\nRESULT: errors", ne, "| warnings", nw, "| notes", nn, "| coverage", total, "%\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
  list(errors = ne, warnings = nw, notes = nn, coverage = total)
}, error = function(e) { cat("\nERROR in 11_check_and_coverage:", conditionMessage(e), "\n"); NULL },
   finally = { sink(); close(log_con) })
out
