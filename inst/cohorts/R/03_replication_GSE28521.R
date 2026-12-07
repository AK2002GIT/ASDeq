# R/03_replication_GSE28521.R
# Replication in an independent microarray cohort, GSE28521 (temporal cortex, ASD and control).
# Model A uses all temporal cortex samples; model B leaves out the donors that are also in
# GSE64018, so that it is fully independent. Limma differential expression, target genes,
# fgsea on key sets, and the correlation of G6PD with SLC9A9 and PTEN.
#
# Old project script: scripts/03_replication_GSE28521.R. The old script used objects left in
# memory by script 02 (sample table, target genes, gene sets, fold-change table); this version
# loads or rebuilds each of them itself. A repeated fgsea block was removed (same seed, same result).
# Reads:  raw/GSE28521_series_matrix.txt.gz and raw/GPL6883.soft.gz (GEO; downloaded if missing)
#         results/processed/coldata_GSE64018.rds (script 01), results/GSE64018_all_results.rds (script 02)
# Writes: results/GSE28521_replication_results.rds, GSE28521_target_genes.csv, GSE28521_key_pathways.csv
# Time:   about 1 minute.

source("settings.R")
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(fgsea)
  library(msigdbr)
})

with_log("03_replication_GSE28521", {

  coldata <- readRDS(proc_path("coldata_GSE64018.rds"))
  lfc_tab <- readRDS(res_path("GSE64018_all_results.rds"))$lfc_tab
  target_genes <- c("G6PD", "PGD", "PGLS", "H6PD", "TKTL1", "TALDO1",
                    "EIF4E", "RPL10", "SLC9A9", "PTEN")

  # Expression and probe annotation (the platform file GPL6883 gives the gene symbols)
  sm_file <- raw_path("GSE28521_series_matrix.txt.gz")
  eset2 <- if (file.exists(sm_file)) {
    getGEO(filename = sm_file, GSEMatrix = TRUE, destdir = raw_path())
  } else {
    getGEO("GSE28521", GSEMatrix = TRUE, destdir = raw_path())[[1]]
  }
  meta2 <- pData(eset2)
  print(table(meta2$`disease status:ch1`, meta2$`tissue (brain region):ch1`))

  # Donor id from the sample title; keep temporal cortex
  meta2$donor <- sub("_.*", "", sub("^[A-Z]_", "", meta2$title))
  temporal  <- meta2$`tissue (brain region):ch1` == "Temporal cortex"
  tc_donors <- meta2$donor[temporal]
  shared    <- intersect(tc_donors, coldata$brainid)
  cat("\nTemporal cortex samples:", length(tc_donors), "| donors also in GSE64018:", length(shared), "\n")
  print(shared)

  ex2   <- exprs(eset2)
  ex_tc <- ex2[, temporal]
  rowna <- rowSums(is.na(ex_tc))
  ex_tc  <- ex_tc[rowna == 0, ]
  sym_tc <- fData(eset2)$Symbol[rowna == 0]
  cat("Probes without missing values:", nrow(ex_tc), "\n")

  # Sex is not given in GEO; it is read from RPS4Y1 expression (male when > 10)
  sex_probes <- which(sym_tc %in% c("XIST", "RPS4Y1", "DDX3Y", "KDM5D"))
  sx <- t(ex_tc[sex_probes, , drop = FALSE])
  colnames(sx) <- sym_tc[sex_probes]
  cat("\nSex-chromosome genes by sample:\n")
  print(data.frame(diagnosis = meta2$`disease status:ch1`[temporal], round(sx, 1)))

  tc_meta <- data.frame(
    donor     = meta2$donor[temporal],
    diagnosis = factor(ifelse(meta2$`disease status:ch1`[temporal] == "autism", "ASD", "CTL"),
                       levels = c("CTL", "ASD")),
    sex       = factor(ifelse(sx[, "RPS4Y1"] > 10, "M", "F")),
    shared    = meta2$donor[temporal] %in% coldata$brainid,
    row.names = colnames(ex_tc)
  )
  cat("\nShared donors, sex read here against sex in GSE64018:\n")
  print(tc_meta[tc_meta$shared, ])
  print(coldata[coldata$brainid %in% tc_meta$donor, c("brainid", "sex", "diagnosis")])

  # ---- Model A: all temporal cortex samples ----
  design_A <- model.matrix(~ sex + diagnosis, data = tc_meta)
  fit_A <- eBayes(lmFit(ex_tc, design_A))
  tt_A  <- topTable(fit_A, coef = "diagnosisASD", number = Inf, sort.by = "none")
  tt_A$symbol <- sym_tc
  cat("\nModel A, probes at FDR < 0.05:", sum(tt_A$adj.P.Val < 0.05), "\n")

  # ---- Model B: donors shared with GSE64018 left out ----
  indep <- !tc_meta$shared
  design_B <- model.matrix(~ sex + diagnosis, data = tc_meta[indep, ])
  fit_B    <- eBayes(lmFit(ex_tc[, indep], design_B))
  tt_B     <- topTable(fit_B, coef = "diagnosisASD", number = Inf, sort.by = "none")
  tt_B$symbol <- sym_tc
  print(table(tc_meta$diagnosis[indep], tc_meta$sex[indep]))
  cat("Model B, probes at FDR < 0.05:", sum(tt_B$adj.P.Val < 0.05), "\n")

  rep_genes <- tt_A$symbol %in% target_genes
  rep_tab <- data.frame(symbol  = tt_A$symbol[rep_genes],
                        probe   = rownames(tt_A)[rep_genes],
                        logFC_A = round(tt_A$logFC[rep_genes], 2),
                        p_A     = signif(tt_A$P.Value[rep_genes], 2),
                        logFC_B = round(tt_B$logFC[rep_genes], 2),
                        p_B     = signif(tt_B$P.Value[rep_genes], 2))
  rep_tab$LFC_GSE64018 <- lfc_tab[rep_tab$symbol, "main"]
  cat("\nTarget genes:\n"); print(rep_tab)

  # ---- fgsea on key sets; one probe per gene (the one with the highest mean expression) ----
  ave_expr <- rowMeans(ex_tc)
  gene_rank <- function(tt) {
    tt_o <- tt[order(ave_expr, decreasing = TRUE), ]
    tt_o <- tt_o[!is.na(tt_o$symbol) & tt_o$symbol != "" & !duplicated(tt_o$symbol), ]
    rk <- tt_o$t
    names(rk) <- tt_o$symbol
    sort(rk, decreasing = TRUE)
  }
  ranks_A <- gene_rank(tt_A)
  ranks_B <- gene_rank(tt_B)

  hallmark  <- msigdbr(species = "Homo sapiens", collection = "H")
  extra     <- rbind(
    msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY"),
    msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"))
  extra_sub <- extra[extra$gs_name %in% c("KEGG_PENTOSE_PHOSPHATE_PATHWAY",
                                          "GOBP_PENTOSE_PHOSPHATE_SHUNT"), ]
  rep_sets <- c(split(hallmark$gene_symbol, hallmark$gs_name)[c(
                  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                  "HALLMARK_MTORC1_SIGNALING",
                  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
                  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE")],
                split(extra_sub$gene_symbol, extra_sub$gs_name)[c(
                  "KEGG_PENTOSE_PHOSPHATE_PATHWAY",
                  "GOBP_PENTOSE_PHOSPHATE_SHUNT")])

  set.seed(42)
  g_A <- fgsea(rep_sets, ranks_A, minSize = 10, maxSize = 500, nproc = 1)
  set.seed(42)
  g_B <- fgsea(rep_sets, ranks_B, minSize = 10, maxSize = 500, nproc = 1)
  rep_gsea <- data.frame(pathway = sub("HALLMARK_|KEGG_|GOBP_", "", names(rep_sets)),
                         NES_A   = round(g_A$NES[match(names(rep_sets), g_A$pathway)], 2),
                         p_A     = signif(g_A$pval[match(names(rep_sets), g_A$pathway)], 2),
                         NES_B   = round(g_B$NES[match(names(rep_sets), g_B$pathway)], 2),
                         p_B     = signif(g_B$pval[match(names(rep_sets), g_B$pathway)], 2),
                         size_B  = g_B$size[match(names(rep_sets), g_B$pathway)])
  cat("\nKey sets:\n"); print(rep_gsea)

  # ---- Correlation of G6PD with SLC9A9 and PTEN after sex and diagnosis ----
  o      <- order(ave_expr, decreasing = TRUE)
  keep_p <- o[!is.na(sym_tc[o]) & sym_tc[o] != "" & !duplicated(sym_tc[o])]
  ex_gene <- ex_tc[keep_p, ]
  rownames(ex_gene) <- sym_tc[keep_p]
  cor_rep <- function(samples) {
    e <- ex_gene[c("G6PD", "SLC9A9", "PTEN"), samples]
    r <- t(apply(e, 1, function(y) resid(lm(y ~ sex + diagnosis, data = tc_meta[samples, ]))))
    cor(t(r), method = "spearman")["G6PD", -1]
  }
  stopifnot(nrow(tc_meta) == 26)
  cor_AB <- rbind(A = cor_rep(rep(TRUE, 26)), B = cor_rep(indep))
  cat("\nSpearman correlation with G6PD:\n"); print(round(cor_AB, 2))

  saveRDS(list(tc_meta  = tc_meta,
               tt_A     = tt_A,
               tt_B     = tt_B,
               rep_tab  = rep_tab,
               rep_gsea = rep_gsea,
               cor_rep  = cor_AB),
          res_path("GSE28521_replication_results.rds"))
  write.csv(rep_tab,  res_path("GSE28521_target_genes.csv"), row.names = FALSE)
  write.csv(rep_gsea, res_path("GSE28521_key_pathways.csv"), row.names = FALSE)
  cat("Saved GSE28521_replication_results.rds and two CSV tables\n")
})
# ---- END OF SCRIPT 03 ----
