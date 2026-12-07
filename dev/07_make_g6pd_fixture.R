# 07_make_g6pd_fixture.R - writes tests/testthat/fixtures/g6pd_original_analysis.csv, the reference values for the G6PD reproduction
# test (T4). Source: the cortex paper Balasundar (2026), [Paper 1 citation], folder
# D:\Academia\AK_MSc_Project\Ak\G6PD_ASDcortex_transcriptomic_reanalysis\ (objects G6PD_meta_equivalence.rds and
# tables/G6PD_equivalence_bound_sensitivity.csv inside codework/results). Read only. G6PD is the reproduction gene, so its values are fine to store.
# Run from ASDeq_pkg:  source("dev/07_make_g6pd_fixture.R")   Log: dev/logs/07_make_g6pd_fixture_log.txt
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
dir.create("dev/logs", showWarnings = FALSE); dir.create("tests/testthat/fixtures", recursive = TRUE, showWarnings = FALSE)
sink("dev/logs/07_make_g6pd_fixture_log.txt", split = TRUE)
cat("Section: 07_make_g6pd_fixture |", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")
cw <- "D:/Academia/AK_MSc_Project/Ak/G6PD_ASDcortex_transcriptomic_reanalysis/codework/results"
f1 <- file.path(cw, "G6PD_meta_equivalence.rds"); f2 <- file.path(cw, "tables", "G6PD_equivalence_bound_sensitivity.csv")
for (f in c(f1, f2)) { if (!file.exists(f)) stop("Not found: ", f); cat("read:", f, "| md5", unname(tools::md5sum(f)), "\n") }
ref <- readRDS(f1); est <- as.data.frame(ref$g6pd_estimates); pr <- ref$g6pd_pooled
tab <- read.csv(f2, stringsAsFactors = FALSE)
coh <- c("GSE64018", "GSE28521_B", "Velmeshev_tissue")
nm5 <- c("pooled", "se", "ci90_low", "ci90_high", "het_p")
stopifnot(nrow(est) == 3L, all(nm5 %in% names(pr)), nrow(tab) == 5L, all(c("TOST_p", "equivalent") %in% names(tab)))
folds <- c(1.10, 1.15, 1.20, 1.25, 1.30)
fx <- rbind(
  data.frame(kind = "est_b",  name = coh, value = est$b),
  data.frame(kind = "est_se", name = coh, value = est$se),
  data.frame(kind = "pooled", name = nm5, value = as.numeric(unlist(pr[nm5]))),
  data.frame(kind = "tost_p", name = as.character(folds), value = tab$TOST_p),
  data.frame(kind = "tost_equivalent", name = as.character(folds), value = as.numeric(as.logical(tab$equivalent))))
write.csv(fx, "tests/testthat/fixtures/g6pd_original_analysis.csv", row.names = FALSE)
cat("\nwritten: tests/testthat/fixtures/g6pd_original_analysis.csv |", nrow(fx), "rows\n\n"); print(fx, digits = 10, row.names = FALSE)
cat("\n# ---- END OF SECTION 1 ----\n"); sink()
