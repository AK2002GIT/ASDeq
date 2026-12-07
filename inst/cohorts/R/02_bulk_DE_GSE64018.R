# R/02_bulk_DE_GSE64018.R
# Bulk RNA-seq analysis of GSE64018: gene filtering, quality checks, DESeq2 differential
# expression (ASD vs control), cell-type scores (BRETIGEA), models adjusted for microglia and
# neuron scores, sensitivity models (males only, seizure deaths removed, PMI added), and
# gene-set enrichment with fgsea (MSigDB Hallmark, KEGG legacy, GO biological process).
#
# Old project script: scripts/02_qc.R (same calculations in the same order; console checks
# kept as log lines; a repeated BRETIGEA call and install lines removed).
# Reads:  results/processed/counts_GSE64018.rds, results/processed/coldata_GSE64018.rds (script 01)
# Writes: results/processed/dds_GSE64018_fitted.rds, dds_GSE64018_mic_fitted.rds,
#         dds_GSE64018_micneu_fitted.rds, res_main_GSE64018.rds
#         results/GSE64018_all_results.rds and five CSV tables in results/
# Time:   about 5 minutes.
# Note:   the gene sets come from the msigdbr package; the version recorded in env/renv.lock
#         must be used to get the same sets.

source("settings.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(org.Hs.eg.db)
  library(BRETIGEA)
  library(fgsea)
  library(msigdbr)
})

with_log("02_bulk_DE_GSE64018", {

  m       <- readRDS(proc_path("counts_GSE64018.rds"))
  coldata <- readRDS(proc_path("coldata_GSE64018.rds"))

  # ---- Filtering and quality checks ----
  dds <- DESeqDataSetFromMatrix(countData = m, colData = coldata, design = ~ diagnosis)

  # Keep genes with at least 10 counts in at least 12 samples (the size of the smaller group)
  smallest_group <- 12
  keep <- rowSums(counts(dds) >= 10) >= smallest_group
  print(table(keep))
  dds <- dds[keep, ]

  vsd <- vst(dds, blind = TRUE)

  # Principal components of the 500 most variable genes, and their correlation with
  # diagnosis, sex, age, RIN, PMI and library size
  rv  <- rowVars(assay(vsd))
  top <- order(rv, decreasing = TRUE)[1:500]
  pca <- prcomp(t(assay(vsd)[top, ]))
  cat("\nVariance explained by PC1-PC5:\n"); print(round(summary(pca)$importance[2, 1:5], 3))
  cov_df <- data.frame(ASD        = as.numeric(coldata$diagnosis == "ASD"),
                       male       = as.numeric(coldata$sex == "M"),
                       age        = coldata$age,
                       rin        = coldata$rin,
                       pmi        = coldata$pmi,
                       sizeFactor = vsd$sizeFactor)
  cat("\nSpearman correlation of PC1-PC5 with sample variables:\n")
  print(round(cor(pca$x[, 1:5], cov_df, method = "spearman"), 2))

  # Reported sex against XIST and RPS4Y1 counts
  cat("\nSex check:\n")
  print(data.frame(reported_sex = coldata$sex,
                   XIST   = m["ENSG00000229807", ],
                   RPS4Y1 = m["ENSG00000129824", ]))

  # ---- Main model: ~ sex + age + RIN + diagnosis ----
  dds$age_s <- as.numeric(scale(dds$age))
  dds$rin_s <- as.numeric(scale(dds$rin))
  design(dds) <- ~ sex + age_s + rin_s + diagnosis
  dds <- DESeq(dds)
  saveRDS(dds, proc_path("dds_GSE64018_fitted.rds"))

  res <- results(dds, contrast = c("diagnosis", "ASD", "CTL"), alpha = 0.05)
  summary(res)

  res_df <- as.data.frame(res)
  res_df$ensembl <- rownames(res_df)
  res_df$symbol  <- mapIds(org.Hs.eg.db, keys = res_df$ensembl,
                           keytype = "ENSEMBL", column = "SYMBOL")
  cat("Genes without a gene symbol:", sum(is.na(res_df$symbol)), "\n")

  target_genes <- c("G6PD", "PGD", "PGLS", "H6PD", "TKTL1", "TALDO1",
                    "EIF4E", "RPL10", "SLC9A9", "PTEN")
  target_res <- res_df[res_df$symbol %in% target_genes,
                       c("symbol", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  cat("\nTarget genes, main model:\n"); print(target_res[match(target_genes, target_res$symbol), ])
  saveRDS(res_df, proc_path("res_main_GSE64018.rds"))

  # ---- Cell-type scores (BRETIGEA, 50 markers per cell type, SVD) ----
  data("markers_df_human_brain", package = "BRETIGEA")
  vst_mat  <- assay(vsd)
  sym      <- res_df$symbol[match(rownames(vst_mat), res_df$ensembl)]
  keep_sym <- !is.na(sym) & !duplicated(sym)
  vst_sym  <- vst_mat[keep_sym, ]
  rownames(vst_sym) <- sym[keep_sym]

  ct_scores <- findCells(inputMat = vst_sym, markers = markers_df_human_brain,
                         nMarker = 50, method = "SVD")

  # Each score should follow the mean z-score of its own markers
  ct_check <- sapply(colnames(ct_scores), function(ct) {
    genes <- markers_df_human_brain$markers[markers_df_human_brain$cell == ct]
    genes <- head(genes[genes %in% rownames(vst_sym)], 50)
    z     <- t(scale(t(vst_sym[genes, ])))
    cor(colMeans(z), ct_scores[, ct])
  })
  cat("\nCorrelation of each score with its mean marker z-score:\n"); print(round(ct_check, 2))
  stopifnot(identical(rownames(ct_scores), rownames(coldata)))

  ct_use  <- c("ast", "end", "mic", "neu", "oli")
  ct_test <- t(sapply(ct_use, function(ct) {
    x <- ct_scores[, ct]
    c(mean_ASD = mean(x[coldata$diagnosis == "ASD"]),
      mean_CTL = mean(x[coldata$diagnosis == "CTL"]),
      p_wilcox = wilcox.test(x ~ coldata$diagnosis)$p.value)
  }))
  cat("\nCell-type scores, ASD vs control (Wilcoxon):\n"); print(round(ct_test, 3))
  cat("\nSpearman correlation between cell-type scores:\n")
  print(round(cor(ct_scores[, ct_use], method = "spearman"), 2))

  # ---- Model adjusted for the microglia score ----
  dds_mic <- dds
  dds_mic$mic_s <- as.numeric(scale(ct_scores[, "mic"]))
  design(dds_mic) <- ~ sex + age_s + rin_s + mic_s + diagnosis
  dds_mic <- DESeq(dds_mic)
  res_mic <- results(dds_mic, contrast = c("diagnosis", "ASD", "CTL"), alpha = 0.05)
  summary(res_mic)
  saveRDS(dds_mic, proc_path("dds_GSE64018_mic_fitted.rds"))
  res_mic_df <- as.data.frame(res_mic)

  # ---- Gene-set enrichment (fgsea on the DESeq2 Wald statistic) ----
  hallmark      <- msigdbr(species = "Homo sapiens", collection = "H")
  hallmark_sets <- split(hallmark$ensembl_gene, hallmark$gs_name)

  rank_stat <- function(r) {
    rk <- r$stat
    names(rk) <- rownames(r)
    sort(rk[!is.na(rk)], decreasing = TRUE)
  }
  ranks <- res_df$stat
  names(ranks) <- res_df$ensembl
  ranks <- sort(ranks[!is.na(ranks)], decreasing = TRUE)
  cat("\nRanked genes:", length(ranks), "| Hallmark genes in the ranking:",
      sum(unique(hallmark$ensembl_gene) %in% names(ranks)), "of",
      length(unique(hallmark$ensembl_gene)), "\n")

  set.seed(42)
  gsea_main <- fgsea(pathways = hallmark_sets, stats = ranks, minSize = 15, maxSize = 500)
  gsea_main <- gsea_main[order(gsea_main$padj), ]
  cat("\nTop 15 Hallmark sets, main model:\n")
  print(head(gsea_main[, c("pathway", "NES", "pval", "padj", "size")], 15))

  extra <- rbind(
    msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY"),
    msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME"),
    msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
  )
  target_names <- c("KEGG_PENTOSE_PHOSPHATE_PATHWAY",
                    "GOBP_PENTOSE_PHOSPHATE_SHUNT",
                    "KEGG_MTOR_SIGNALING_PATHWAY",
                    "GOBP_TRANSLATIONAL_INITIATION",
                    "GOBP_CAP_DEPENDENT_TRANSLATIONAL_INITIATION")
  extra_sub   <- extra[extra$gs_name %in% target_names, ]
  target_sets <- split(extra_sub$ensembl_gene, extra_sub$gs_name)

  set.seed(42)
  gsea_target <- fgsea(pathways = target_sets, stats = ranks,
                       minSize = 10, maxSize = 500, nproc = 1)
  print(gsea_target[, c("pathway", "NES", "pval", "padj", "size")])

  ranks_mic <- rank_stat(res_mic_df)
  set.seed(42)
  gsea_mic_h <- fgsea(hallmark_sets, ranks_mic, minSize = 15, maxSize = 500, nproc = 1)
  set.seed(42)
  gsea_mic_t <- fgsea(target_sets,   ranks_mic, minSize = 10, maxSize = 500, nproc = 1)

  show_sets <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                 "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                 "HALLMARK_MTORC1_SIGNALING", "HALLMARK_HYPOXIA",
                 "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", target_names)
  main_all <- rbind(gsea_main, gsea_target)
  mic_all  <- rbind(gsea_mic_h, gsea_mic_t)
  cmp <- data.frame(pathway   = show_sets,
                    NES_main  = main_all$NES[match(show_sets, main_all$pathway)],
                    padj_main = main_all$padj[match(show_sets, main_all$pathway)],
                    NES_mic   = mic_all$NES[match(show_sets, mic_all$pathway)],
                    padj_mic  = mic_all$padj[match(show_sets, mic_all$pathway)])
  cmp[, -1] <- round(cmp[, -1], 4)

  # Leading-edge genes of two sets in the microglia-adjusted model
  show_le <- function(gsea_res, set_name) {
    ids <- gsea_res$leadingEdge[[which(gsea_res$pathway == set_name)]]
    data.frame(symbol  = res_df$symbol[match(ids, res_df$ensembl)],
               LFC_mic = round(res_mic_df[ids, "log2FoldChange"], 2),
               p_mic   = signif(res_mic_df[ids, "pvalue"], 2))
  }
  cat("\nLeading edge, KEGG PPP (microglia-adjusted):\n")
  print(show_le(gsea_mic_t, "KEGG_PENTOSE_PHOSPHATE_PATHWAY"))
  cat("\nLeading edge, Hallmark ROS (microglia-adjusted):\n")
  print(show_le(gsea_mic_h, "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY"))

  # ---- Model adjusted for microglia and neuron scores ----
  dds_cell <- dds
  dds_cell$mic_s <- as.numeric(scale(ct_scores[, "mic"]))
  dds_cell$neu_s <- as.numeric(scale(ct_scores[, "neu"]))
  design(dds_cell) <- ~ sex + age_s + rin_s + mic_s + neu_s + diagnosis
  dds_cell <- DESeq(dds_cell)
  res_cell <- results(dds_cell, contrast = c("diagnosis", "ASD", "CTL"), alpha = 0.05)
  summary(res_cell)
  saveRDS(dds_cell, proc_path("dds_GSE64018_micneu_fitted.rds"))
  res_cell_df <- as.data.frame(res_cell)

  ranks_cell <- rank_stat(res_cell_df)
  set.seed(42)
  gsea_cell_h <- fgsea(hallmark_sets, ranks_cell, minSize = 15, maxSize = 500, nproc = 1)
  set.seed(42)
  gsea_cell_t <- fgsea(target_sets,   ranks_cell, minSize = 10, maxSize = 500, nproc = 1)
  cell_all <- rbind(gsea_cell_h, gsea_cell_t)
  cmp$NES_cell  <- round(cell_all$NES[match(show_sets, cell_all$pathway)], 4)
  cmp$padj_cell <- round(cell_all$padj[match(show_sets, cell_all$pathway)], 4)
  cat("\nKey sets in the three models:\n"); print(cmp)

  # ---- Sensitivity models ----
  run_subset <- function(keep, design_formula) {
    d <- dds[, keep]
    d$diagnosis <- droplevels(d$diagnosis)
    d$sex       <- droplevels(d$sex)
    design(d)   <- design_formula
    d <- DESeq(d, quiet = TRUE)
    as.data.frame(results(d, contrast = c("diagnosis", "ASD", "CTL"), alpha = 0.05))
  }

  males     <- dds$sex == "M"                                   # males only
  res_males <- run_subset(males, ~ age_s + rin_s + diagnosis)
  cat("\nMales only:"); print(table(dds$diagnosis[males]))
  cat("Genes at FDR < 0.05:", sum(res_males$padj < 0.05, na.rm = TRUE), "\n")

  seizure    <- dds$death %in% c("Seizure Disorder", "Seizure Suspected")   # seizure deaths removed
  res_noseiz <- run_subset(!seizure, ~ sex + age_s + rin_s + diagnosis)
  cat("\nSeizure deaths removed:"); print(table(dds$diagnosis[!seizure]))
  cat("Genes at FDR < 0.05:", sum(res_noseiz$padj < 0.05, na.rm = TRUE), "\n")

  dds$pmi_s <- as.numeric(scale(dds$pmi))                       # PMI added to the model
  res_pmi   <- run_subset(rep(TRUE, ncol(dds)), ~ sex + age_s + rin_s + pmi_s + diagnosis)
  cat("\nPMI added - genes at FDR < 0.05:", sum(res_pmi$padj < 0.05, na.rm = TRUE), "\n")

  # Target genes and key sets across all six models
  ids <- rownames(target_res)
  all_res <- list(main  = res_df,    mic    = res_mic_df, cell = res_cell_df,
                  males = res_males, noseiz = res_noseiz, pmi  = res_pmi)
  lfc_tab <- sapply(all_res, function(r) round(r[ids, "log2FoldChange"], 2))
  p_tab   <- sapply(all_res, function(r) signif(r[ids, "pvalue"], 2))
  rownames(lfc_tab) <- rownames(p_tab) <- target_res$symbol
  cat("\nTarget gene log2 fold changes:\n"); print(lfc_tab)
  cat("\nTarget gene P values:\n"); print(p_tab)

  key_sets <- c(hallmark_sets[c("HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                                "HALLMARK_MTORC1_SIGNALING",
                                "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY")],
                target_sets[c("KEGG_PENTOSE_PHOSPHATE_PATHWAY",
                              "GOBP_PENTOSE_PHOSPHATE_SHUNT")])
  gsea_key <- function(r) {
    set.seed(42)
    fgsea(key_sets, rank_stat(r), minSize = 10, maxSize = 500, nproc = 1)
  }
  gsea_list <- lapply(all_res, gsea_key)
  nes_tab <- sapply(gsea_list, function(g) round(g$NES[match(names(key_sets), g$pathway)], 2))
  p_gsea  <- sapply(gsea_list, function(g) signif(g$pval[match(names(key_sets), g$pathway)], 2))
  rownames(nes_tab) <- rownames(p_gsea) <- sub("HALLMARK_|KEGG_|GOBP_", "", names(key_sets))
  cat("\nKey set NES across models:\n"); print(nes_tab)
  cat("\nKey set P values across models:\n"); print(p_gsea)

  # ---- Correlation of G6PD with the four target genes (raw, adjusted, cell-adjusted) ----
  genes_cor <- c("G6PD", "EIF4E", "RPL10", "SLC9A9", "PTEN")
  expr <- vst_sym[genes_cor, ]
  covs <- data.frame(sex = coldata$sex, age = coldata$age, rin = coldata$rin,
                     diagnosis = coldata$diagnosis,
                     mic = ct_scores[, "mic"], neu = ct_scores[, "neu"])
  resid_adj  <- t(apply(expr, 1, function(y) resid(lm(y ~ sex + age + rin + diagnosis, data = covs))))
  resid_cell <- t(apply(expr, 1, function(y) resid(lm(y ~ sex + age + rin + diagnosis + mic + neu, data = covs))))
  cor_tab <- rbind(
    raw      = cor(t(expr),       method = "spearman")["G6PD", -1],
    adjusted = cor(t(resid_adj),  method = "spearman")["G6PD", -1],
    adj_cell = cor(t(resid_cell), method = "spearman")["G6PD", -1]
  )
  cat("\nSpearman correlation with G6PD:\n"); print(round(cor_tab, 2))

  # Normalised counts of one gene (ENSG00000226958) by diagnosis, printed during quality checks
  g <- "ENSG00000226958"
  print(data.frame(diagnosis = coldata$diagnosis,
                   norm_count = round(counts(dds, normalized = TRUE)[g, ])))

  # ---- Save ----
  saveRDS(list(res_main  = res_df,    res_mic     = res_mic_df,  res_cell = res_cell_df,
               res_males = res_males, res_noseiz  = res_noseiz,  res_pmi  = res_pmi,
               ct_scores = ct_scores,
               gsea_main = gsea_main, gsea_target = gsea_target,
               gsea_mic  = gsea_mic_h, gsea_cell  = gsea_cell_h,
               lfc_tab = lfc_tab, p_tab = p_tab, nes_tab = nes_tab, p_gsea = p_gsea,
               cor_tab = cor_tab),
          res_path("GSE64018_all_results.rds"))
  write.csv(res_df[order(res_df$padj), ], res_path("GSE64018_DESeq2_main.csv"), row.names = FALSE)
  write.csv(lfc_tab, res_path("GSE64018_target_genes_LFC.csv"))
  write.csv(nes_tab, res_path("GSE64018_key_pathways_NES.csv"))
  write.csv(round(ct_scores, 3), res_path("GSE64018_celltype_scores.csv"))
  data.table::fwrite(gsea_main, res_path("GSE64018_GSEA_hallmark_main.csv"))
  cat("Saved GSE64018_all_results.rds and five CSV tables\n")
})
# ---- END OF SCRIPT 02 ----
