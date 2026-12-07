# dev/03_make_L1_tables.R
# ASDeq package, chat T-5 (27 Oct 2026). Section 1: builds inst/extdata/asdeq_L1.rds, the small data file inside the package.
# Reads (copy of the research results, read only): ../research_record/results/atlas/atlas_L1_labels_A8.rds and atlas_core.rds
# Writes: inst/extdata/asdeq_L1.rds ; log dev/logs/03_make_L1_tables_log.txt
# Run from the package project: open ASDeq_pkg/ASDeq.Rproj, then  source("dev/03_make_L1_tables.R")
# Prints counts, names and sizes only. No gene value is printed.
# Time: about 1 to 2 minutes; memory about 2 GB.

suppressPackageStartupMessages(library(data.table))
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
REC <- file.path("..", "research_record")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "03_make_L1_tables_log.txt"), open = "wt")
sink(log_con, split = TRUE)
tryCatch({
  cat("Section: 03_make_L1_tables | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
  sz <- function(f) sprintf("%.2f MB", file.size(f) / 1024^2)
  
  # ---- 1. inputs and their md5 against the verified list ----
  rels <- c("results/atlas/atlas_L1_labels_A8.rds", "results/atlas/atlas_core.rds")
  man  <- readLines(file.path("..", "research_record_MANIFEST_md5.txt"))
  man_md5 <- setNames(substr(man, 1, 32), substring(man, 35))
  for (rel in rels) {
    now <- unname(tools::md5sum(file.path(REC, rel)))
    ok  <- identical(now, unname(man_md5[rel]))
    cat(sprintf("md5 %s: %s\n", rel, if (ok) "same as the verified list" else "DIFFERENT"))
    stopifnot(ok)
  }
  L <- readRDS(file.path(REC, rels[1]))
  A <- readRDS(file.path(REC, rels[2]))
  
  # ---- 2. build the tables (old-BH label columns dropped, gene table trimmed) ----
  drop_bh <- function(x) { x <- as.data.table(x); bh <- grep("BH", names(x), value = TRUE); cat("dropped columns:", paste(bh, collapse = ", "), "\n"); x[, (bh) := NULL]; x }
  cat("\ncohort table:\n");  coh    <- drop_bh(L$cohort)
  cat("pooled table:\n");    pooled <- drop_bh(L$pooled)
  loo    <- as.data.table(A$loo)
  re     <- as.data.table(A$re)
  genes  <- as.data.table(A$genes)[, .(ensembl, symbol, gene_type, chr)]
  l1_sets <- c("GSE64018", "GSE28521", "Velmeshev_tissue")
  stopifnot(all(l1_sets %in% names(A$universes)))
  uni <- A$universes[l1_sets]
  meta <- list(
    data_version = "L1-1", built_on = format(Sys.time(), "%Y-%m-%d %H:%M"),
    source_md5 = man_md5[rels],
    labels_meta = L$meta, core_meta = A$meta,
    note = paste("Derived statistics only. Cohort and pooled labels follow the shuffle-calibrated rule of Amendment 8;",
                 "leave-one-out and random-effects labels are as built in T-2 (BH) and carry the A8.3 note."))
  out <- list(cohort = coh, pooled = pooled, loo = loo, re = re, genes = genes,
              universes = uni, platform = A$platform, meta = meta)
  rm(L, A); invisible(gc())
  
  # ---- 3. checks (counts and names only) ----
  cat("\n---- checks ----\n")
  stopifnot(nrow(coh) == 51747L, nrow(pooled) == 28002L)
  cat("rows: cohort", nrow(coh), "| pooled", nrow(pooled), "| loo", nrow(loo), "| re", nrow(re), "| genes", nrow(genes), "\n")
  cat("cohort table, rows per cohort:\n"); print(table(coh$cohort))
  cat("\ncohort labels (single-gene reading):\n");  print(coh[, .N, by = .(cohort, label_single)][order(cohort, -N)])
  cat("\ncohort labels (atlas-wide reading):\n");   print(coh[, .N, by = .(cohort, label_atlas)][order(cohort, -N)])
  cat("\npooled labels (single-gene reading):\n");  print(pooled[, .N, by = label_single][order(-N)])
  cat("\npooled labels (atlas-wide reading):\n");   print(pooled[, .N, by = label_atlas][order(-N)])
  cat("\nleave-one-out labels by omitted cohort:\n"); print(loo[, .N, by = .(omitted, label_single)][order(omitted, -N)])
  cat("\nrandom-effects labels:\n");                print(re[, .N, by = label_single][order(-N)])
  cat("\nall loo and re genes are in the pooled table:", all(loo$ensembl %in% pooled$ensembl), "and", all(re$ensembl %in% pooled$ensembl), "\n")
  cat("universe sizes:", paste(names(uni), lengths(uni), sep = " = ", collapse = " | "), "\n")
  cat("platform fields:", paste(names(out$platform), collapse = ", "), "\n")
  bad <- unlist(lapply(out[c("cohort", "pooled", "loo", "re", "genes")], function(x)
    grep("BH|gandal|sfari|brainspan|Individual|donor", names(x), ignore.case = TRUE, value = TRUE)))
  cat("forbidden column names found:", if (length(bad)) paste(bad, collapse = ", ") else "none", "\n")
  stopifnot(length(bad) == 0)
  
  # ---- 4. save and read back ----
  dir.create(file.path("inst", "extdata"), recursive = TRUE, showWarnings = FALSE)
  f_out <- file.path("inst", "extdata", "asdeq_L1.rds")
  saveRDS(out, f_out, compress = "xz")
  cat("\nsaved:", f_out, "| size", sz(f_out), "| md5", unname(tools::md5sum(f_out)), "\n")
  back <- readRDS(f_out)
  cat("read back identical to the object in memory:", identical(back, out), "\n")
  cat("elements:", paste(names(back), collapse = ", "), "\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) cat("\nERROR in 03_make_L1_tables:", conditionMessage(e), "\n"),
finally = { sink(); close(log_con) })