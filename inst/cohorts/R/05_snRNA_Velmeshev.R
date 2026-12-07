# R/05_snRNA_Velmeshev.R
# Single-nucleus RNA-seq of ASD and control cortex (Velmeshev et al. 2019; PFC and ACC):
# pseudobulk counts per sample and cell cluster, DESeq2 per cluster (ASD vs control),
# target genes per cluster, cell-cluster shares in PFC, fgsea on key sets per cluster, and
# oxidative phosphorylation sensitivity checks (PMI and sequencing batch added; donors shared
# with GSE64018, GSE28521 or Gandal 2022 left out).
#
# Old project script: scripts/05_snRNA_Velmeshev.R. The old script used objects left in memory
# by scripts 01-04 (sample tables, Gandal donor list, gene sets); this version loads or rebuilds
# each of them. One exploratory model (L2/3 only, not saved) was removed.
# Reads:  raw/Velmeshev2019/meta.tsv and raw/Velmeshev2019/rawMatrix/ (matrix.mtx, genes.tsv, barcodes.tsv)
#         results/processed/coldata_GSE64018.rds (01), results/GSE28521_replication_results.rds (03),
#         results/Gandal2022_lookup_results.rds (04)
# Writes: results/processed/Velmeshev_pseudobulk.rds, results/Velmeshev_pseudobulk_DE.rds,
#         results/Velmeshev_snRNA_results.rds and three CSV tables
# Time:   about 15 minutes; needs about 8 GB of free memory while the count matrix is read.

source("settings.R")
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(DESeq2)
  library(fgsea)
  library(msigdbr)
})

with_log("05_snRNA_Velmeshev", {

  coldata <- readRDS(proc_path("coldata_GSE64018.rds"))
  tc_meta <- readRDS(res_path("GSE28521_replication_results.rds"))$tc_meta
  gd_subj <- readRDS(res_path("Gandal2022_lookup_results.rds"))$gandal_subjects
  tg <- c("G6PD", "PGD", "PGLS", "H6PD", "TALDO1", "EIF4E", "RPL10", "SLC9A9", "PTEN")

  vmeta <- fread(raw_path("Velmeshev2019", "meta.tsv"))
  donors <- unique(vmeta[, .(individual, diagnosis, age, sex)])
  cat("Donors:", nrow(donors), "\n"); print(table(donors$diagnosis, donors$sex))
  samples <- unique(vmeta[, .(sample, individual, region, diagnosis)])
  print(table(samples$region, samples$diagnosis))

  # Donors also present in GSE64018, GSE28521 or Gandal 2022 (ids written as UMB<number>)
  vid <- paste0("UMB", donors$individual)
  cat("Donors also in the other cohorts:", vid[vid %in% c(coldata$brainid, tc_meta$donor, gd_subj)], "\n")

  # ---- Pseudobulk: sum the counts of all nuclei per sample and cell cluster ----
  trip <- fread(raw_path("Velmeshev2019", "rawMatrix", "matrix.mtx"), skip = 3, header = FALSE)
  genes_sn    <- fread(raw_path("Velmeshev2019", "rawMatrix", "genes.tsv"),    header = FALSE)
  barcodes_sn <- fread(raw_path("Velmeshev2019", "rawMatrix", "barcodes.tsv"), header = FALSE)
  counts_sn <- sparseMatrix(i = trip$V1, j = trip$V2, x = trip$V3,
                            dims = c(nrow(genes_sn), nrow(barcodes_sn)))
  rm(trip); invisible(gc())
  stopifnot(identical(barcodes_sn$V1, vmeta$cell))

  grp_f <- factor(paste(vmeta$sample, vmeta$cluster, sep = "__"))
  ind <- sparseMatrix(i = seq_along(grp_f), j = as.integer(grp_f), x = 1,
                      dims = c(length(grp_f), nlevels(grp_f)))
  pb <- counts_sn %*% ind
  colnames(pb) <- levels(grp_f)
  rownames(pb) <- genes_sn$V1
  n_nuclei <- as.vector(table(grp_f))
  cat("\nPseudobulk:", nrow(pb), "genes x", ncol(pb), "sample-cluster groups\n")
  print(summary(n_nuclei))
  saveRDS(pb, proc_path("Velmeshev_pseudobulk.rds"))
  rm(counts_sn, ind); invisible(gc())

  pb_info <- data.frame(group = colnames(pb), n_nuclei = n_nuclei)
  pb_info$sample  <- sub("__.*", "", pb_info$group)
  pb_info$cluster <- sub(".*__", "", pb_info$group)
  smeta <- unique(vmeta[, .(sample, individual, region, diagnosis, age, sex,
                            pmi = `post-mortem interval (hours)`,
                            rin = `RNA Integrity Number`, Capbatch, Seqbatch)])
  pb_info <- merge(pb_info, smeta, by = "sample")
  pb_info <- pb_info[match(colnames(pb), pb_info$group), ]
  stopifnot(identical(pb_info$group, colnames(pb)))

  # Groups with fewer than 10 nuclei are not used
  keep_g <- pb_info$n_nuclei >= 10
  print(table(keep_g))
  pfc <- keep_g & pb_info$region == "PFC"
  print(table(pb_info$cluster[pfc], pb_info$diagnosis[pfc]))

  # ---- DESeq2 per cluster: ~ sex + age + RIN + diagnosis ----
  run_ct <- function(ct, region = "PFC") {
    sel <- keep_g & pb_info$region == region & pb_info$cluster == ct
    cd  <- pb_info[sel, ]
    rownames(cd) <- cd$group
    cd$diagnosis <- factor(cd$diagnosis, levels = c("Control", "ASD"))
    cd$sex   <- factor(cd$sex)
    cd$age_s <- as.numeric(scale(cd$age))
    cd$rin_s <- as.numeric(scale(cd$rin))
    d <- DESeqDataSetFromMatrix(round(as.matrix(pb[, sel])), cd, ~ sex + age_s + rin_s + diagnosis)
    d <- d[rowSums(counts(d) >= 10) >= min(table(cd$diagnosis)), ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(results(d, contrast = c("diagnosis", "ASD", "Control"), alpha = 0.05))
    r$ensembl <- rownames(r)
    r
  }
  # A cluster with too few samples in one group cannot be fitted; it is recorded as NULL
  safe_ct <- function(ct, region) {
    tryCatch(run_ct(ct, region),
             error = function(e) { message(ct, " / ", region, ": ", conditionMessage(e)); NULL })
  }
  ct_list <- sort(unique(pb_info$cluster))
  res_pfc <- lapply(ct_list, safe_ct, region = "PFC"); names(res_pfc) <- ct_list
  res_acc <- lapply(ct_list, safe_ct, region = "ACC"); names(res_acc) <- ct_list
  saveRDS(list(pfc = res_pfc, acc = res_acc), res_path("Velmeshev_pseudobulk_DE.rds"))

  n_sig <- function(r) if (is.null(r)) NA else sum(r$padj < 0.05, na.rm = TRUE)
  cat("\nGenes at FDR < 0.05 per cluster:\n")
  print(rbind(PFC = sapply(res_pfc, n_sig), ACC = sapply(res_acc, n_sig)))

  # Target genes per cluster (log2 fold change; * = P < 0.05)
  tg_ids <- genes_sn$V1[match(tg, genes_sn$V2)]
  get_col <- function(res_list, col) sapply(res_list, function(r) r[match(tg_ids, r$ensembl), col])
  show_tab <- function(res_list) {
    lfc <- get_col(res_list, "log2FoldChange")
    p   <- get_col(res_list, "pvalue")
    out <- matrix(paste0(sprintf("%.2f", lfc), ifelse(!is.na(p) & p < 0.05, "*", "")),
                  nrow = nrow(lfc), dimnames = list(tg, colnames(lfc)))
    noquote(t(out))
  }
  cat("\nTarget genes, PFC:\n"); print(show_tab(res_pfc))
  cat("\nTarget genes, ACC:\n"); print(show_tab(res_acc))

  # ---- Cell-cluster shares in PFC (Wilcoxon, ASD vs control) ----
  prop   <- prop.table(table(vmeta$sample, vmeta$cluster), 1)
  s_diag <- smeta$diagnosis[match(rownames(prop), smeta$sample)]
  s_reg  <- smeta$region[match(rownames(prop), smeta$sample)]
  prop_test <- t(sapply(colnames(prop), function(ct) {
    x <- prop[s_reg == "PFC", ct]
    g <- s_diag[s_reg == "PFC"]
    c(ASD = mean(x[g == "ASD"]), CTL = mean(x[g == "Control"]), p = wilcox.test(x ~ g)$p.value)
  }))
  cat("\nCluster shares in PFC:\n"); print(round(prop_test, 3))

  # ---- fgsea per cluster on six key sets (NES; * = FDR < 0.05) ----
  hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
  c2       <- msigdbr(species = "Homo sapiens", collection = "C2")
  sets_sn <- c(split(hallmark$ensembl_gene, hallmark$gs_name)[c(
                 "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING",
                 "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                 "HALLMARK_INTERFERON_GAMMA_RESPONSE")],
               split(c2$ensembl_gene, c2$gs_name)["KEGG_PENTOSE_PHOSPHATE_PATHWAY"])
  names(sets_sn) <- c("OXPHOS", "MTORC1", "ROS", "TNFA", "IFNG", "KEGG_PPP")

  gsea_ct <- function(r) {
    rk <- r$stat
    names(rk) <- r$ensembl
    rk <- sort(rk[!is.na(rk)], decreasing = TRUE)
    set.seed(42)
    g <- fgsea(sets_sn, rk, minSize = 10, maxSize = 500, nproc = 1)
    g <- g[match(names(sets_sn), g$pathway), ]
    paste0(sprintf("%.2f", g$NES), ifelse(!is.na(g$padj) & g$padj < 0.05, "*", ""))
  }
  nes_ct <- t(sapply(res_pfc, gsea_ct))
  colnames(nes_ct) <- names(sets_sn)
  cat("\nKey sets per PFC cluster:\n"); print(noquote(nes_ct))

  # ---- Oxidative phosphorylation sensitivity checks ----
  s_pfc <- smeta[smeta$region == "PFC", ]
  print(table(s_pfc$Seqbatch, s_pfc$diagnosis))
  print(table(s_pfc$Capbatch, s_pfc$diagnosis))

  run_ct2 <- function(ct, region = "PFC",
                      design = ~ sex + age_s + rin_s + diagnosis,
                      exclude = character(0)) {
    sel <- keep_g & pb_info$region == region & pb_info$cluster == ct &
      !(paste0("UMB", pb_info$individual) %in% exclude)
    cd <- pb_info[sel, ]
    rownames(cd) <- cd$group
    cd$diagnosis <- factor(cd$diagnosis, levels = c("Control", "ASD"))
    cd$sex      <- factor(cd$sex)
    cd$Seqbatch <- factor(cd$Seqbatch)
    cd$age_s <- as.numeric(scale(cd$age))
    cd$rin_s <- as.numeric(scale(cd$rin))
    cd$pmi_s <- as.numeric(scale(cd$pmi))
    d <- DESeqDataSetFromMatrix(round(as.matrix(pb[, sel])), cd, design)
    d <- d[rowSums(counts(d) >= 10) >= min(table(cd$diagnosis)), ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(results(d, contrast = c("diagnosis", "ASD", "Control")))
    r$ensembl <- rownames(r)
    r
  }

  # PMI and sequencing batch added to the model
  res_pfc_sens <- lapply(ct_list, function(ct) tryCatch(
    run_ct2(ct, design = ~ sex + age_s + rin_s + pmi_s + Seqbatch + diagnosis),
    error = function(e) NULL))
  names(res_pfc_sens) <- ct_list

  oxphos_nes <- function(res_list) sapply(res_list, function(r) {
    if (is.null(r)) return(NA)
    rk <- r$stat; names(rk) <- r$ensembl
    rk <- sort(rk[!is.na(rk)], decreasing = TRUE)
    set.seed(42)
    round(fgsea(sets_sn["OXPHOS"], rk, minSize = 10, maxSize = 500, nproc = 1)$NES, 2)
  })

  # Donors shared with the other cohorts left out
  ov <- vid[vid %in% c(coldata$brainid, tc_meta$donor, gd_subj)]
  print(table(donors$diagnosis[vid %in% ov]))
  res_pfc_indep <- lapply(ct_list, function(ct) tryCatch(run_ct2(ct, exclude = ov),
                                                         error = function(e) NULL))
  names(res_pfc_indep) <- ct_list

  oxphos_all <- rbind(main        = oxphos_nes(res_pfc),
                      pmi_batch   = oxphos_nes(res_pfc_sens),
                      independent = oxphos_nes(res_pfc_indep))
  cat("\nOXPHOS NES per PFC cluster:\n"); print(oxphos_all)

  saveRDS(list(pb_info        = pb_info,
               res_pfc        = res_pfc,
               res_acc        = res_acc,
               res_pfc_sens   = res_pfc_sens,
               res_pfc_indep  = res_pfc_indep,
               prop_test      = prop_test,
               nes_ct         = nes_ct,
               oxphos_all     = oxphos_all,
               overlap_donors = ov),
          res_path("Velmeshev_snRNA_results.rds"))
  write.csv(prop_test,  res_path("Velmeshev_celltype_proportions_PFC.csv"))
  write.csv(nes_ct,     res_path("Velmeshev_celltype_pathway_NES_PFC.csv"))
  write.csv(oxphos_all, res_path("Velmeshev_OXPHOS_sensitivity.csv"))
  cat("Saved Velmeshev_pseudobulk_DE.rds, Velmeshev_snRNA_results.rds and three CSV tables\n")
})
# ---- END OF SCRIPT 05 ----
