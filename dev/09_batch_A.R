# 09_batch_A.R - one run for the gene-set batch: (1) roxygen documentation, (2) build the shuffle files, deciles and fixtures (script 08),
# (3) all tests (script 05). Logs: dev/logs/08_build_assets_log.txt and dev/logs/05_document_and_test_log.txt
# Run from ASDeq_pkg:  source("dev/09_batch_A.R")
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
res <- tryCatch({
  devtools::document()
  source("dev/08_build_assets.R")
  source("dev/05_document_and_test.R")
  "finished"
}, error = function(e) { close_sinks(); cat("\nSTOPPED:", conditionMessage(e), "\n"); "stopped" })
cat("\nbatch A:", res, "\n")
