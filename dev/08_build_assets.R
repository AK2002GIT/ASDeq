# 08_build_assets.R - builds (1) the three shuffle files (tier 3) in ..\release_assets with an md5 manifest,
# (2) inst/extdata/asdeq_expr_deciles.rds (expression deciles for check ii), (3) test fixtures for the oxidative phosphorylation reproduction.
# Reads research_record (read only) and the cortex paper Balasundar (2026), [Paper 1 citation], codework results at
# D:\Academia\AK_MSc_Project\Ak\G6PD_ASDcortex_transcriptomic_reanalysis\ (read only). Needs msigdbr for the Hallmark set.
# Run from ASDeq_pkg:  source("dev/08_build_assets.R")   Log: dev/logs/08_build_assets_log.txt   Time: a few minutes.
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
for (p in c("devtools", "msigdbr", "data.table")) if (!requireNamespace(p, quietly = TRUE)) stop("Please install ", p)
dir.create("dev/logs", showWarnings = FALSE)
sink("dev/logs/08_build_assets_log.txt", split = TRUE)
cat("Section: 08_build_assets |", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")
devtools::load_all(quiet = TRUE)
ROOT <- normalizePath("..", winslash = "/"); RR <- file.path(ROOT, "research_record", "results"); REL <- file.path(ROOT, "release_assets")
CW <- "D:/Academia/AK_MSc_Project/Ak/G6PD_ASDcortex_transcriptomic_reanalysis/codework/results"
dir.create(REL, showWarnings = FALSE); dir.create("tests/testthat/fixtures", showWarnings = FALSE, recursive = TRUE)
ver <- asdeq_l1()$meta$data_version
t0 <- Sys.time()

cat("==== 1. Shuffle files (tier 3), exact doubles, one file per cohort ====\n")
src <- file.path(RR, "validation", "SET_ref_matrices.rds"); cat("source:", src, "| md5", unname(tools::md5sum(src)), "\n")
refs <- readRDS(src)
stopifnot(identical(refs$tags, sprintf("REF_%d", 1001:1200)), identical(names(refs$genes), ASDEQ_SET$cohorts))
man <- list()
for (cn in ASDEQ_SET$cohorts) {
  x <- list(cohort = cn, tags = refs$tags, genes = refs$genes[[cn]], B = refs$B[[cn]], S = refs$S[[cn]], data_version = ver)
  f <- paste0("asdeq_shuffles_", cn, ".rds"); p <- file.path(REL, f)
  saveRDS(x, p)
  y <- readRDS(p); ok <- identical(y, x)
  man[[cn]] <- data.frame(file = f, cohort = cn, bytes = file.size(p), md5 = unname(as.character(tools::md5sum(p))), url = "", data_version = ver)
  cat(sprintf("  %-17s genes %6d | runs %d | %.1f MB | md5 %s | read back identical: %s\n", cn, length(x$genes), length(x$tags),
              file.size(p) / 1e6, man[[cn]]$md5, ok))
  if (!ok) stop("round trip failed for ", cn)
}
man <- do.call(rbind, man); rownames(man) <- NULL
write.csv(man, file.path(REL, "release_manifest.csv"), row.names = FALSE)
write.csv(man, "inst/extdata/release_manifest.csv", row.names = FALSE)
cat("manifest written to release_assets and inst/extdata (url column empty until the private release exists)\n")
rm(refs); invisible(gc())

cat("\n==== 2. Expression deciles for check (ii) ====\n")
obs <- asdeq_set_obs(asdeq_l1()$cohort)
a64 <- readRDS(file.path(CW, "GSE64018_all_results.rds"))
e64 <- stats::setNames(a64$res_main$baseMean, rownames(a64$res_main))
gc_t <- as.data.table(readRDS(file.path(CW, "processed", "GENCODE_v40_genes.rds")))
ok_nm <- !is.na(gc_t$gene_name) & gc_t$gene_name != ""; nm_n <- table(gc_t$gene_name[ok_nm]); one_nm <- names(nm_n)[nm_n == 1L]
sym2ens <- stats::setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)
tt <- readRDS(file.path(CW, "GSE28521_replication_results.rds"))$tt_B
tt <- tt[order(-tt$AveExpr), ]; tt <- tt[!duplicated(tt$symbol), ]
ens <- unname(sym2ens[tt$symbol]); keep <- !is.na(ens) & !duplicated(ens)
e28 <- stats::setNames(tt$AveExpr[keep], ens[keep])
tv <- readRDS(file.path(RR, "atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds"))
eV <- stats::setNames(tv$res$baseMean, tv$res$ensembl)
expr <- list(GSE64018 = e64, GSE28521_B = e28, Velmeshev_tissue = eV)
dec <- list()
for (cn in ASDEQ_SET$cohorts) {
  gn <- obs[[cn]]$ensembl; x <- expr[[cn]][gn]
  if (anyNA(x)) stop(cn, ": expression missing for ", sum(is.na(x)), " testable genes")
  d <- asdeq_set_deciles(x, gn); dec[[cn]] <- d
  cat(sprintf("  %-17s testable genes %6d | deciles %d | genes per decile %d to %d\n", cn, length(d), length(unique(d)), min(table(d)), max(table(d))))
}
saveRDS(dec, "inst/extdata/asdeq_expr_deciles.rds")
cat(sprintf("  saved inst/extdata/asdeq_expr_deciles.rds (%.2f MB)\n", file.size("inst/extdata/asdeq_expr_deciles.rds") / 1e6))

cat("\n==== 3. Fixtures for the oxidative phosphorylation reproduction (positive control, A10.11; failed gate S2, A11) ====\n")
hm <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
ox <- sort(unique(hm$ensembl_gene[hm$gs_name == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]))
writeLines(ox, "tests/testthat/fixtures/oxphos_ensembl.txt")
cat("  Hallmark set genes:", length(ox), "(research: 201) | msigdbr", as.character(utils::packageVersion("msigdbr")), "\n")
for (f in c("SET_control_results.csv", "SET_control_loo.csv", "SET_control_re.csv", "SET_control_matched.csv")) {
  file.copy(file.path(RR, "validation", f), file.path("tests/testthat/fixtures", f), overwrite = TRUE)
  cat("  fixture copied:", f, "\n")
}
cat(sprintf("\nTotal time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("\n# ---- END OF SECTION 1 ----\n"); sink()
