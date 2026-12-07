# R/04_extended_analyses.R
# Extended analyses of GSE64018 and look-ups in published resources:
#   A. Pathway scores (NRF2 targets, SREBP targets, mTORC1) and their correlation with G6PD
#   B. Genome-wide correlation of G6PD after adjustment, and the effect of sequencing metrics
#   C. The same correlations in GSE28521 (independent donors), with a random-gene comparison
#   D. Gandal et al. (2022) bulk and single-nucleus statistics for the target genes, donor overlap
#   E. SFARI gene scores and BrainSpan developmental expression of the target genes
#
# Old project script: scripts/04_extended_analyses.R (same calculations in the same order;
# exploratory prints of sheet names and file lists removed).
# Reads:  results/processed/dds_GSE64018_fitted.rds, results/GSE64018_all_results.rds (script 02)
#         results/GSE28521_replication_results.rds (script 03)
#         raw/GSE64018_series_matrix.txt.gz (sequencing metrics), raw/GSE28521_series_matrix.txt.gz
#         raw/Gandal2022/41586_2022_5377_MOESM3_ESM.xlsx, _MOESM5_ESM.xlsx, _MOESM10_ESM.xlsx
#           (supplementary data of Gandal et al. 2022, Nature, doi 10.1038/s41586-022-05377-7)
#         raw/SFARI/<SFARI Gene release>.csv, raw/BrainSpan/ (expression matrix and metadata)
# Writes: results/extended_correlation_results.rds, Gandal2022_lookup_results.rds,
#         Gandal2022_target_genes_bulk.csv, Gandal2022_target_genes_celltype.csv,
#         SFARI_BrainSpan_results.rds, BrainSpan_stage_means.csv
# Time:   about 3 minutes.

source("settings.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(msigdbr)
  library(GEOquery)
  library(limma)
  library(BRETIGEA)
  library(readxl)
  library(data.table)
})

with_log("04_extended_analyses", {

  dds       <- readRDS(proc_path("dds_GSE64018_fitted.rds"))
  all       <- readRDS(res_path("GSE64018_all_results.rds"))
  res_df    <- all$res_main
  ct_scores <- all$ct_scores

  vsd     <- vst(dds, blind = TRUE)
  vst_mat <- assay(vsd)
  sym     <- res_df$symbol[match(rownames(vst_mat), res_df$ensembl)]
  keep_sym <- !is.na(sym) & !duplicated(sym)
  vst_sym  <- vst_mat[keep_sym, ]
  rownames(vst_sym) <- sym[keep_sym]

  c2 <- msigdbr(species = "Homo sapiens", collection = "C2")
  nadph_genes <- c("G6PD", "PGD", "PGLS", "H6PD", "TKT", "TKTL1", "TALDO1",
                   "RPE", "RPIA", "ME1", "IDH1")

  # ======== A. Pathway scores ========
  # NRF2: 11 classic NRF2 target genes; SOD3 and GSR are dropped because they do not follow
  # the mean score (checked below), leaving nine genes
  nrf2_genes <- unique(c2$gene_symbol[c2$gs_name == "REACTOME_NFE2L2_REGULATING_ANTI_OXIDANT_DETOXIFICATION_ENZYMES"])
  nrf2_use <- setdiff(nrf2_genes, nadph_genes)
  nrf2_use <- nrf2_use[nrf2_use %in% rownames(vst_sym)]
  cat("Reactome NRF2 set genes in the data (NADPH genes removed):", length(nrf2_use), "\n")

  nrf2_targets <- c("GCLC", "GCLM", "GSR", "HMOX1", "NQO1", "PRDX1",
                    "SLC7A11", "SOD3", "SRXN1", "TXN", "TXNRD1")
  z <- t(scale(t(vst_sym[nrf2_targets, ])))
  cat("\nCorrelation of each NRF2 target with the 11-gene score:\n")
  print(round(cor(t(z), colMeans(z), method = "spearman")[, 1], 2))

  nrf2_final <- setdiff(nrf2_targets, c("SOD3", "GSR"))
  nrf2_score <- colMeans(t(scale(t(vst_sym[nrf2_final, ]))))
  cat("\nNRF2 score by diagnosis:\n"); print(tapply(nrf2_score, dds$diagnosis, mean))
  cat("Wilcoxon P:", wilcox.test(nrf2_score ~ dds$diagnosis)$p.value, "\n")
  cat("Correlation with cell-type scores:\n")
  print(round(cor(nrf2_score, ct_scores[, c("ast", "end", "mic", "neu", "oli")], method = "spearman"), 2))

  covs <- data.frame(sex = dds$sex, age = dds$age, rin = dds$rin,
                     diagnosis = dds$diagnosis,
                     mic = ct_scores[, "mic"], neu = ct_scores[, "neu"])
  adj <- function(y) resid(lm(y ~ sex + age + rin + diagnosis + mic + neu, data = covs))

  genes_test <- c("G6PD", "EIF4E", "RPL10", "SLC9A9", "PTEN")
  raw_cor <- cor(nrf2_score, t(vst_sym[genes_test, ]), method = "spearman")
  adj_cor <- cor(adj(nrf2_score), apply(vst_sym[genes_test, ], 1, adj), method = "spearman")
  cat("\nNRF2 score against the five genes:\n")
  print(round(rbind(raw = raw_cor[1, ], adjusted = adj_cor[1, ]), 2))

  # SREBP: Horton SREBF targets; genes kept when they correlate >= 0.3 with the mean score
  srebp_genes <- unique(c2$gene_symbol[c2$gs_name == "HORTON_SREBF_TARGETS"])
  srebp_use <- setdiff(srebp_genes, nadph_genes)
  srebp_use <- srebp_use[srebp_use %in% rownames(vst_sym)]
  zs  <- t(scale(t(vst_sym[srebp_use, ])))
  coh <- cor(t(zs), colMeans(zs), method = "spearman")[, 1]
  srebp_final <- names(coh)[coh >= 0.3]
  srebp_score <- colMeans(t(scale(t(vst_sym[srebp_final, ]))))
  cat("\nSREBP genes kept:", length(srebp_final), "\n")
  print(round(cor(srebp_score, ct_scores[, c("ast", "end", "mic", "neu", "oli")], method = "spearman"), 2))

  genes_mech <- c("G6PD", "PTEN")
  raw_s <- cor(srebp_score, t(vst_sym[genes_mech, ]), method = "spearman")
  adj_s <- cor(adj(srebp_score), apply(vst_sym[genes_mech, ], 1, adj), method = "spearman")
  print(round(rbind(raw = raw_s[1, ], adjusted = adj_s[1, ]), 2))

  # mTORC1: Hallmark set without NADPH, SREBP and NRF2 genes; same >= 0.3 rule
  hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
  mtor_genes <- unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_MTORC1_SIGNALING"])
  mtor_use <- setdiff(mtor_genes, c(nadph_genes, srebp_genes, nrf2_targets))
  mtor_use <- mtor_use[mtor_use %in% rownames(vst_sym)]
  zm    <- t(scale(t(vst_sym[mtor_use, ])))
  coh_m <- cor(t(zm), colMeans(zm), method = "spearman")[, 1]
  mtor_final <- names(coh_m)[coh_m >= 0.3]
  mtor_score <- colMeans(t(scale(t(vst_sym[mtor_final, ]))))
  cat("\nmTORC1 genes kept:", length(mtor_final), "\n")
  print(round(cor(mtor_score, ct_scores[, c("ast", "end", "mic", "neu", "oli")], method = "spearman"), 2))

  adj_mat <- cbind(G6PD   = adj(vst_sym["G6PD", ]),
                   PTEN   = adj(vst_sym["PTEN", ]),
                   mTORC1 = adj(mtor_score),
                   SREBP  = adj(srebp_score),
                   NRF2   = adj(nrf2_score))
  cat("\nAdjusted correlations:\n"); print(round(cor(adj_mat, method = "spearman"), 2))

  covs$mtor  <- mtor_score
  covs$srebp <- srebp_score
  adj2 <- function(y) resid(lm(y ~ sex + age + rin + diagnosis + mic + neu + mtor + srebp, data = covs))
  cat("G6PD-PTEN after also adjusting for mTORC1 and SREBP:",
      round(cor(adj2(vst_sym["G6PD", ]), adj2(vst_sym["PTEN", ]), method = "spearman"), 2), "\n")

  # ======== B. Genome-wide G6PD correlation and sequencing metrics ========
  X <- model.matrix(~ sex + age + rin + diagnosis + mic + neu, data = covs)
  R <- t(lm.fit(X, t(vst_sym))$residuals)
  g6pd_cor <- cor(R["G6PD", ], t(R), method = "spearman")[1, ]
  g6pd_cor <- sort(g6pd_cor[names(g6pd_cor) != "G6PD"])
  cat("\nRank of PTEN among", length(g6pd_cor), "genes:", which(names(g6pd_cor) == "PTEN"),
      "| genes with rho <= -0.71:", sum(g6pd_cor <= -0.71), "\n")
  print(head(round(g6pd_cor, 2), 15)); print(tail(round(g6pd_cor, 2), 15))

  # Sequencing quality metrics given in the GEO sample table of GSE64018
  meta <- pData(getGEO(filename = raw_path("GSE64018_series_matrix.txt.gz"),
                       GSEMatrix = TRUE, getGPL = FALSE))
  seq_cols <- c("gc.dropout.picard:ch1", "at.dropout.picard:ch1",
                "median.5to3prime.bias.picard:ch1", "median.3prime.bias.picard:ch1",
                "propexonicreads.htsc:ch1")
  seqm <- sapply(meta[, seq_cols], as.numeric)
  colnames(seqm) <- c("GC_drop", "AT_drop", "bias_5to3", "bias_3", "prop_exonic")
  rownames(seqm) <- rownames(meta)
  stopifnot(identical(rownames(seqm), colnames(vst_sym)))
  cat("\nAdjusted G6PD and PTEN against sequencing metrics:\n")
  print(round(cor(cbind(G6PD = R["G6PD", ], PTEN = R["PTEN", ]), seqm, method = "spearman"), 2))

  covs$gc <- seqm[, "GC_drop"]
  covs$at <- seqm[, "AT_drop"]
  X2 <- model.matrix(~ sex + age + rin + diagnosis + mic + neu + gc + at, data = covs)
  R2 <- t(lm.fit(X2, t(vst_sym))$residuals)
  g6pd_cor2 <- cor(R2["G6PD", ], t(R2), method = "spearman")[1, ]
  g6pd_cor2 <- sort(g6pd_cor2[names(g6pd_cor2) != "G6PD"])
  cat("\nAfter adding GC and AT dropout: G6PD-PTEN", round(g6pd_cor2["PTEN"], 2),
      "| PTEN rank", which(names(g6pd_cor2) == "PTEN"), "\n")
  print(c(before = sum(abs(g6pd_cor) >= 0.7), after = sum(abs(g6pd_cor2) >= 0.7)))
  cat("GC dropout ASD vs control, Wilcoxon P:", wilcox.test(seqm[, "GC_drop"] ~ dds$diagnosis)$p.value, "\n")
  cat("AT dropout ASD vs control, Wilcoxon P:", wilcox.test(seqm[, "AT_drop"] ~ dds$diagnosis)$p.value, "\n")

  # ======== C. GSE28521, independent donors ========
  rep     <- readRDS(res_path("GSE28521_replication_results.rds"))
  tc_meta <- rep$tc_meta
  eset2   <- getGEO(filename = raw_path("GSE28521_series_matrix.txt.gz"),
                    GSEMatrix = TRUE, destdir = raw_path())
  ex_tc  <- exprs(eset2)[, rownames(tc_meta)]
  sym_tc <- fData(eset2)$Symbol
  ok     <- rowSums(is.na(ex_tc)) == 0
  ex_tc  <- ex_tc[ok, ]
  sym_tc <- sym_tc[ok]
  o      <- order(rowMeans(ex_tc), decreasing = TRUE)
  keep_p <- o[!is.na(sym_tc[o]) & sym_tc[o] != "" & !duplicated(sym_tc[o])]
  ex_gene <- ex_tc[keep_p, ]
  rownames(ex_gene) <- sym_tc[keep_p]

  indep <- !tc_meta$shared
  Xr <- model.matrix(~ sex + diagnosis, data = tc_meta[indep, ])
  Rr <- t(lm.fit(Xr, t(ex_gene[, indep]))$residuals)
  rc <- cor(Rr["G6PD", ], t(Rr), method = "spearman")[1, ]
  rc <- sort(rc[names(rc) != "G6PD"])
  cat("\nGSE28521 model B: G6PD-PTEN", round(rc["PTEN"], 2), "| PTEN rank",
      which(names(rc) == "PTEN"), "of", length(rc), "\n")

  # Random-gene comparison in GSE64018: how often does a score of random genes correlate with
  # adjusted G6PD at least as strongly as the real score? The observed values (0.74, 0.50, 0.56)
  # are the adjusted correlations printed just below, rounded to two decimals as in the original
  # analysis; they are kept as typed so that the reported proportions are reproduced.
  adj3 <- function(y) resid(lm(y ~ sex + age + rin + diagnosis + mic + neu + gc + at, data = covs))
  adj_mat3 <- cbind(G6PD   = adj3(vst_sym["G6PD", ]),
                    mTORC1 = adj3(mtor_score),
                    SREBP  = adj3(srebp_score),
                    NRF2   = adj3(nrf2_score))
  cat("\nAdjusted correlations with G6PD (GC and AT dropout also adjusted):\n")
  print(round(cor(adj_mat3, method = "spearman")[1, -1], 2))

  g6_adj <- adj3(vst_sym["G6PD", ])
  rand_p <- function(n_genes, observed) {
    r <- replicate(1000, {
      gs <- sample(rownames(vst_sym), n_genes)
      s  <- colMeans(t(scale(t(vst_sym[gs, ]))))
      cor(g6_adj, adj3(s), method = "spearman")
    })
    mean(r >= observed)
  }
  set.seed(42)
  cat("Proportion of 1,000 random scores at least as high:\n")
  print(c(NRF2   = rand_p(length(nrf2_final),  0.74),
          SREBP  = rand_p(length(srebp_final), 0.50),
          mTORC1 = rand_p(length(mtor_final),  0.56)))

  # NRF2-G6PD correlation in GSE28521 (independent donors), adjusted for cell-type scores
  data("markers_df_human_brain", package = "BRETIGEA")
  ex_i <- ex_gene[, indep]
  ct_r <- findCells(inputMat = ex_i, markers = markers_df_human_brain, nMarker = 50, method = "SVD")
  ct_check_r <- sapply(c("ast", "end", "mic", "neu", "oli"), function(ct) {
    genes <- markers_df_human_brain$markers[markers_df_human_brain$cell == ct]
    genes <- head(genes[genes %in% rownames(ex_i)], 50)
    z     <- t(scale(t(ex_i[genes, ])))
    cor(colMeans(z), ct_r[, ct])
  })
  cat("\nGSE28521 cell-type score check:\n"); print(round(ct_check_r, 2))

  nrf2_r <- nrf2_final[nrf2_final %in% rownames(ex_i)]
  cov_r <- data.frame(sex = tc_meta$sex[indep], diagnosis = tc_meta$diagnosis[indep],
                      mic = ct_r[, "mic"], neu = ct_r[, "neu"])
  adj_r <- function(y) resid(lm(y ~ sex + diagnosis + mic + neu, data = cov_r))
  g6_r  <- adj_r(ex_i["G6PD", ])
  s_r   <- colMeans(t(scale(t(ex_i[nrf2_r, ]))))
  obs_r <- cor(g6_r, adj_r(s_r), method = "spearman")
  set.seed(42)
  rr <- replicate(1000, {
    gs <- sample(rownames(ex_i), length(nrf2_r))
    cor(g6_r, adj_r(colMeans(t(scale(t(ex_i[gs, ]))))), method = "spearman")
  })
  cat("GSE28521 NRF2-G6PD:", round(obs_r, 2), "| random scores at least as high:", mean(rr >= obs_r), "\n")

  saveRDS(list(nrf2_final  = nrf2_final,  srebp_final = srebp_final, mtor_final = mtor_final,
               nrf2_score  = nrf2_score,  srebp_score = srebp_score, mtor_score = mtor_score,
               seqm        = seqm,
               g6pd_cor    = g6pd_cor,    g6pd_cor2   = g6pd_cor2,
               g6pd_cor_28521 = rc,       ct_28521    = ct_r,
               nrf2_g6pd_28521 = obs_r),
          res_path("extended_correlation_results.rds"))

  # ======== D. Gandal et al. (2022) look-up ========
  gd3  <- raw_path("Gandal2022", "41586_2022_5377_MOESM5_ESM.xlsx")
  de_g <- read_excel(gd3, sheet = "DEGene_Statistics")
  tg <- c("G6PD", "PGD", "PGLS", "H6PD", "TALDO1", "EIF4E", "RPL10", "SLC9A9", "PTEN")
  gd_t <- as.data.frame(de_g[match(tg, de_g$external_gene_name),
                             c("external_gene_name",
                               "WholeCortex_ASD_logFC", "WholeCortex_ASD_FDR",
                               "ASD_BA41_42_22_logFC",  "ASD_BA41_42_22_FDR")])
  gd_t$GSE64018  <- all$lfc_tab[tg, "main"]
  gd_t$GSE28521B <- rep$rep_tab$logFC_B[match(tg, rep$rep_tab$symbol)]
  gd_t[, c(2, 4, 6, 7)] <- round(gd_t[, c(2, 4, 6, 7)], 2)
  gd_t[, c(3, 5)]       <- signif(gd_t[, c(3, 5)], 2)
  cat("\nGandal 2022 bulk statistics:\n"); print(gd_t)

  # Donor overlap between Gandal 2022 and the two cohorts
  gd1 <- read_excel(raw_path("Gandal2022", "41586_2022_5377_MOESM3_ESM.xlsx"), sheet = "datMeta_datSeq")
  ids64   <- dds$brainid
  ids28   <- tc_meta$donor
  gd_subj <- unique(gd1$subject)
  print(c(GSE64018 = sum(unique(ids64) %in% gd_subj), GSE28521 = sum(unique(ids28) %in% gd_subj)))
  cat("Donors not in Gandal 2022:", setdiff(unique(c(ids64, ids28)), gd_subj), "\n")

  # Single-nucleus statistics (sheet has one title row above the header)
  gd8 <- raw_path("Gandal2022", "41586_2022_5377_MOESM10_ESM.xlsx")
  sn  <- read_excel(gd8, sheet = "DEA_ASDvCTL_sumstats", skip = 1)
  sn_t <- sn[sn$gene %in% tg, ]
  cat("\nGandal 2022 single-nucleus rows for the target genes:", nrow(sn_t), "\n")
  print(sn_t[order(sn_t$gene, sn_t$region), ], n = 60, width = 200)

  saveRDS(list(gandal_bulk_targets = gd_t,
               gandal_sn_targets   = sn_t,
               gandal_subjects     = gd_subj,
               overlap_64018       = intersect(unique(ids64), gd_subj),
               overlap_28521       = intersect(unique(ids28), gd_subj)),
          res_path("Gandal2022_lookup_results.rds"))
  write.csv(gd_t, res_path("Gandal2022_target_genes_bulk.csv"), row.names = FALSE)
  write.csv(sn_t, res_path("Gandal2022_target_genes_celltype.csv"), row.names = FALSE)

  # ======== E. SFARI and BrainSpan ========
  sfari_file <- list.files(raw_path("SFARI"), pattern = "\\.csv$", full.names = TRUE)
  cat("\nSFARI release file:", basename(sfari_file), "\n")
  sfari <- read.csv(sfari_file)
  look <- c(tg, "TKT", "TKTL1", "RPE", "RPIA", "ME1", "IDH1")
  print(sfari[sfari$gene.symbol %in% look,
              c("gene.symbol", "gene.score", "syndromic", "genetic.category", "number.of.reports")])
  cat("Not in SFARI:", setdiff(look, sfari$gene.symbol), "\n")

  # BrainSpan: cortex samples, age in days post conception, six developmental stages
  bs_rows <- read.csv(raw_path("BrainSpan", "rows_metadata.csv"))
  bs_cols <- read.csv(raw_path("BrainSpan", "columns_metadata.csv"))
  age_num <- as.numeric(sub(" .*", "", bs_cols$age))
  unit    <- sub(".* ", "", bs_cols$age)
  bs_cols$days_pc <- ifelse(unit == "pcw", age_num * 7,
                            ifelse(unit == "mos", 266 + age_num * 30.4,
                                   266 + age_num * 365))
  ctx <- grepl("cortex", bs_cols$structure_name) & !grepl("cerebellar", bs_cols$structure_name)
  cat("\nBrainSpan cortex samples:", sum(ctx), "\n")

  bs_expr <- fread(raw_path("BrainSpan", "expression_matrix.csv"), header = FALSE)
  bs_mat  <- as.matrix(bs_expr[, -1])
  bs_t <- log2(bs_mat[match(tg, bs_rows$gene_symbol), ctx] + 1)
  rownames(bs_t) <- tg

  d <- bs_cols$days_pc[ctx]
  stage <- cut(d, breaks = c(0, 91, 168, 266, 631, 4646, Inf),
               labels = c("EarlyFetal", "MidFetal", "LateFetal",
                          "Infancy", "Childhood", "Adol_Adult"))
  print(table(stage))
  stage_mean <- sapply(split(seq_along(stage), stage),
                       function(i) rowMeans(bs_t[, i, drop = FALSE]))
  cat("\nMean log2 expression by stage:\n"); print(round(stage_mean, 2))
  cat("\nDifference from each gene's highest stage:\n"); print(round(stage_mean - apply(stage_mean, 1, max), 2))

  saveRDS(list(sfari_release  = basename(sfari_file),
               sfari_hits     = sfari[sfari$gene.symbol %in% look, ],
               sfari_absent   = setdiff(look, sfari$gene.symbol),
               bs_stage_mean  = stage_mean,
               bs_stage_n     = table(stage)),
          res_path("SFARI_BrainSpan_results.rds"))
  write.csv(round(stage_mean, 3), res_path("BrainSpan_stage_means.csv"))
  cat("\nSaved extended_correlation_results.rds, Gandal2022_lookup_results.rds, SFARI_BrainSpan_results.rds and three CSV tables\n")
})
# ---- END OF SCRIPT 04 ----
