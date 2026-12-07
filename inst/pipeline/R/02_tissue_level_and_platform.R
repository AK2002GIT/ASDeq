# R/02_tissue_level_and_platform.R
# ASDeq, chat T-2 (24 Oct 2026). One section, three parts:
#   A. Structure of two saved objects not seen in T-1 (Velmeshev2023_obs.rds, Eyring_pseudobulk.rds):
#      class, columns, counts. No gene value.
#   B. Velmeshev 2019 tissue level for ALL genes (prespecification 3.3): the code of codework R/06
#      Section D, unchanged, with every gene kept. The G6PD result is checked against Paper 1
#      (V1, first part; G6PD is not blind). It is the only gene value this script prints.
#   C. Platform check (prespecification 3.5): slope and sign agreement of GSE28521 model B on GSE64018,
#      among genes with padj < 0.05 in GSE64018. Aggregates only.
# Run from the ASDeq folder (open ASDeq.Rproj first):  source("R/02_tissue_level_and_platform.R")
# Reads:  codework results (read only): processed/Velmeshev_pseudobulk.rds, Velmeshev_snRNA_results.rds,
#         GSE64018_all_results.rds, GSE28521_replication_results.rds, processed/GENCODE_v40_genes.rds,
#         processed/Velmeshev2023_obs.rds, processed/Eyring_pseudobulk.rds; raw/Velmeshev2019/meta.tsv
# Writes: results/atlas/Velmeshev2019_tissue_PFC_indep_all_genes.rds, results/atlas/platform_check.rds
# Log:    results/logs/02_tissue_level_and_platform.txt
# Time:   about 3-6 minutes; memory about 4 GB.

source("settings.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(Matrix)
  library(data.table)
})

with_log("02_tissue_level_and_platform", {
  t_start <- Sys.time()
  md5_check(c(cw_proc("Velmeshev_pseudobulk.rds"), raw_path("Velmeshev2019", "meta.tsv"),
              cw_res("Velmeshev_snRNA_results.rds"), cw_res("GSE64018_all_results.rds"),
              cw_res("GSE28521_replication_results.rds"), cw_proc("GENCODE_v40_genes.rds"),
              cw_proc("Velmeshev2023_obs.rds"), cw_proc("Eyring_pseudobulk.rds")))

  # ======== A. Structure of two objects not seen in T-1 ========
  cat("\n==== A. Structure (no gene values) ====\n")
  desc <- function(x) paste0(paste(class(x), collapse = "/"),
                             if (!is.null(dim(x))) paste0(" ", paste(dim(x), collapse = " x "))
                             else paste0(" length ", length(x)))
  obs <- readRDS(cw_proc("Velmeshev2023_obs.rds"))
  cat("Velmeshev2023_obs.rds:", desc(obs), "| columns:", paste(names(obs), collapse = ", "), "\n")
  cat("  nuclei per Lineage:\n"); print(table(obs$Lineage, useNA = "ifany"))
  cat("  donors (Individual):", length(unique(obs$Individual)),
      "| Age_days NA:", sum(is.na(obs$Age_days)), "| Lineage NA:", sum(is.na(obs$Lineage)), "\n")
  cat("  Age_Range values:", paste(sort(unique(obs$Age_Range)), collapse = " | "), "\n")
  cat("  datasets:", paste(sort(unique(obs$dataset)), collapse = " | "), "\n")
  rm(obs)

  ep <- readRDS(cw_proc("Eyring_pseudobulk.rds"))
  cat("Eyring_pseudobulk.rds:", desc(ep), "\n")
  idshare <- function(x, label) {
    rn <- rownames(x)
    if (is.null(rn)) { cat("  ", label, ": no rownames\n"); return(invisible()) }
    cat(sprintf("   %s: %d rownames | start with ENSG %d | duplicated %d\n", label, length(rn),
                sum(startsWith(rn, "ENSG")), sum(duplicated(rn))))
  }
  if (is.list(ep) && !is.data.frame(ep)) {
    for (n in names(ep)) {
      cat("  element", n, ":", desc(ep[[n]]), "\n")
      if (!is.null(dim(ep[[n]]))) idshare(ep[[n]], n)
    }
  } else if (!is.null(dim(ep))) idshare(ep, "object")
  rm(ep); invisible(gc())

  # ======== B. Velmeshev 2019 tissue level, all genes (code of R/06 Section D) ========
  cat("\n==== B. Velmeshev 2019 tissue level, all genes ====\n")
  pb    <- readRDS(cw_proc("Velmeshev_pseudobulk.rds"))
  vmeta <- fread(raw_path("Velmeshev2019", "meta.tsv"))
  smeta <- unique(vmeta[, .(sample, individual, region, diagnosis, age, sex,
                            rin = `RNA Integrity Number`)])
  ov    <- readRDS(cw_res("Velmeshev_snRNA_results.rds"))$overlap_donors

  samp   <- sub("__.*", "", colnames(pb))
  tissue <- sapply(split(seq_along(samp), samp), function(i) Matrix::rowSums(pb[, i, drop = FALSE]))
  cd <- as.data.frame(smeta[match(colnames(tissue), smeta$sample), ])
  rownames(cd) <- cd$sample
  sel <- cd$region == "PFC" & !(paste0("UMB", cd$individual) %in% ov)
  cat("Genes in the summed matrix:", nrow(tissue), "| samples:", ncol(tissue), "\n")
  cat("Donors shared with other cohorts (left out):", length(ov), "\n")
  cat("PFC samples used, by diagnosis:\n"); print(table(cd$diagnosis[sel]))
  cat("PFC samples used, by diagnosis and sex:\n"); print(table(cd$diagnosis[sel], cd$sex[sel]))

  cdd <- cd[sel, ]
  cdd$diagnosis <- factor(cdd$diagnosis, levels = c("Control", "ASD"))
  cdd$sex   <- factor(cdd$sex)
  cdd$age_s <- as.numeric(scale(cdd$age))
  cdd$rin_s <- as.numeric(scale(cdd$rin))
  dv <- DESeqDataSetFromMatrix(round(tissue[, sel]), cdd, ~ sex + age_s + rin_s + diagnosis)
  dv <- dv[rowSums(counts(dv) >= 10) >= 10, ]
  cat("Genes kept by the filter (>= 10 counts in >= 10 samples):", nrow(dv), "\n")
  dv <- DESeq(dv, quiet = TRUE)
  rv <- as.data.frame(results(dv, contrast = c("diagnosis", "ASD", "Control")))
  rv$ensembl <- rownames(rv)
  cat("Rows:", nrow(rv), "| pvalue NA:", sum(is.na(rv$pvalue)),
      "| padj NA with pvalue present:", sum(is.na(rv$padj) & !is.na(rv$pvalue)),
      "| lfcSE NA:", sum(is.na(rv$lfcSE)), "| genes at padj < 0.05:", sum(rv$padj < 0.05, na.rm = TRUE), "\n")

  # V1, first part: G6PD must equal the value Paper 1 used (typed there to 6 decimals)
  stopifnot("ENSG00000160211" %in% rv$ensembl)
  g6 <- rv[rv$ensembl == "ENSG00000160211", ]
  check_equal("Velmeshev tissue G6PD b and SE (6 decimals)",
              c(0.339462, 0.275839), round(c(g6$log2FoldChange, g6$lfcSE), 6), tol = 1e-12)

  saveRDS(list(res = rv,
               design = cdd[, c("sample", "individual", "diagnosis", "sex", "age", "rin")],
               genes_in_summed_matrix = rownames(tissue),
               genes_kept = rv$ensembl,
               overlap_donors = ov,
               made_on = format(Sys.time(), "%Y-%m-%d %H:%M")),
          res_path("atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds"))
  cat("Saved results/atlas/Velmeshev2019_tissue_PFC_indep_all_genes.rds\n")
  rm(pb, tissue, dv); invisible(gc())

  # ======== C. Platform check (prespecification 3.5) ========
  cat("\n==== C. Platform check: GSE28521 model B against GSE64018 ====\n")
  gc_t  <- readRDS(cw_proc("GENCODE_v40_genes.rds"))
  nm_n  <- table(gc_t$gene_name[!is.na(gc_t$gene_name) & gc_t$gene_name != ""])
  uniq_nm <- names(nm_n)[nm_n == 1L]
  sym2ens <- setNames(gc_t$gene_id[match(uniq_nm, gc_t$gene_name)], uniq_nm)
  cat("GENCODE v40 gene names used by exactly one gene_id:", length(uniq_nm),
      "| used by more than one:", sum(nm_n > 1L), "\n")

  ttB <- readRDS(cw_res("GSE28521_replication_results.rds"))$tt_B
  ttB$probe <- rownames(ttB)
  ttB <- ttB[order(-ttB$AveExpr), ]                    # highest mean expression first (probe rule 3.2)
  n_probes <- nrow(ttB)
  ttB <- ttB[!duplicated(ttB$symbol), ]                # one probe per symbol
  n_sym <- nrow(ttB)
  ttB$ensembl <- unname(sym2ens[ttB$symbol])
  n_nomatch <- sum(is.na(ttB$ensembl))
  ttB <- ttB[!is.na(ttB$ensembl), ]
  n_dup_ens <- sum(duplicated(ttB$ensembl))
  ttB <- ttB[!duplicated(ttB$ensembl), ]
  cat(sprintf("GSE28521 model B: %d probes | %d symbols after the probe rule | %d symbols not uniquely matched in GENCODE v40 | %d symbols sharing an Ensembl ID with a higher-expressed symbol | %d genes kept\n",
              n_probes, n_sym, n_nomatch, n_dup_ens, nrow(ttB)))

  r64 <- readRDS(cw_res("GSE64018_all_results.rds"))$res_main
  sig <- r64[!is.na(r64$padj) & r64$padj < 0.05, c("ensembl", "log2FoldChange")]
  m   <- merge(sig, ttB[, c("ensembl", "logFC")], by = "ensembl")
  slope <- sum(m$log2FoldChange * m$logFC) / sum(m$log2FoldChange^2)   # through the origin
  n_agree <- sum(sign(m$log2FoldChange) == sign(m$logFC))
  bt <- binom.test(n_agree, nrow(m), 0.5)
  flag <- slope < 0.5
  cat(sprintf("GSE64018 genes with padj < 0.05: %d | of them in GSE28521 model B: %d\n", nrow(sig), nrow(m)))
  cat(sprintf("Slope of GSE28521 logFC on GSE64018 log2FC (through the origin): %.3f\n", slope))
  cat(sprintf("Sign agreement: %d of %d (%.1f%%) | binomial P = %s\n", n_agree, nrow(m),
              100 * n_agree / nrow(m), format(bt$p.value, digits = 3)))
  cat("Rule 3.5: slope below 0.5 gives the flag 'platform scales differ' ->",
      if (flag) "FLAG ON" else "flag off", "\n")
  saveRDS(list(slope = slope, n_sig64 = nrow(sig), n_matched = nrow(m), n_agree = n_agree,
               binom_p = bt$p.value, flag = flag, rule = "slope < 0.5 gives the flag (prespecification 3.5)",
               n_probes = n_probes, n_symbols = n_sym, n_symbols_not_matched = n_nomatch,
               n_symbols_sharing_ensembl = n_dup_ens, n_genes_kept = nrow(ttB)),
          res_path("atlas", "platform_check.rds"))
  cat("Saved results/atlas/platform_check.rds\n")
  cat(sprintf("\nTime: %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
})
# ---- END OF SECTION 2 ----
