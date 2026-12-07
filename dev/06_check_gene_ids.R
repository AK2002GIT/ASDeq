# 06_check_gene_ids.R - why do some Ensembl IDs of the pooled table fail to match the gene table? Prints counts and ID shapes only (no results).
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
dir.create("dev/logs", showWarnings = FALSE)
sink("dev/logs/06_check_gene_ids_log.txt", split = TRUE)
cat("Section: 06_check_gene_ids |", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")
l1 <- readRDS("inst/extdata/asdeq_L1.rds"); g <- as.data.frame(l1$genes)
ids <- list(pooled = unique(l1$pooled$ensembl), cohort = unique(l1$cohort$ensembl), loo = unique(l1$loo$ensembl), re = unique(l1$re$ensembl))
cat("gene table rows:", nrow(g), "| unique ensembl:", length(unique(g$ensembl)), "| with a dot (version):", sum(grepl("\\.", g$ensembl)), "\n")
cat("gene table ID shapes (first 3):", paste(head(g$ensembl, 3), collapse = ", "), "\n\n")
for (n in names(ids)) {
  x <- ids[[n]]; miss <- x[!x %in% g$ensembl]
  cat(sprintf("%-7s unique IDs %6d | with a dot %5d | not in gene table %5d\n", n, length(x), sum(grepl("\\.", x)), length(miss)))
  if (length(miss)) {
    cat("   shapes of missing IDs (first 5):", paste(head(miss, 5), collapse = ", "), "\n")
    cat("   missing after removing a version suffix:", sum(!sub("\\..*$", "", miss) %in% sub("\\..*$", "", g$ensembl)), "\n")
  }
}
cat("\n# ---- END OF SECTION 1 ----\n"); sink()
