# R/03_atlas_build.R
# ASDeq, chat T-2 (24 Oct 2026). One section: the atlas of layers L1, L2, L3 and L5 (not L4, development: R/04).
# Follows docs/prespecification.md (with Amendments 1 and 2). For every gene x layer x model x unit it builds:
# estimate b (log2), SE, P, padj, the single-gene label, the atlas-wide label (BH-adjusted TOST q), the
# smallest excludable change 2^(|b| + 1.645 SE) and, if not testable, the reason code NT1-NT8.
# L1 pools GSE64018 main, GSE28521 model B and the Velmeshev tissue level (inverse variance, fixed effect),
# with random effects (k = 3) and leave-one-cohort-out beside it. L5 = Gandal 2022, SFARI, BrainSpan look-ups.
# It prints counts only (no single-gene value); the V1 comparison with Paper 1 is R/05.
# Run from the ASDeq folder:  source("R/03_atlas_build.R")
# Reads:  codework results (read only), data/raw (read only), results/atlas/ files of R/02
# Writes: results/atlas/atlas_core.rds, results/tables/atlas_counts_by_unit.csv, results/tables/atlas_nt_counts.csv
# Log:    results/logs/03_atlas_build.txt
# Time:   about 8-15 minutes (the Wamsley and Gandal Excel files are the slow part); memory about 6-8 GB.

source("settings.R")
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(metafor)
})

BOUND <- 0.263       # log2 equivalence bound (1.2-fold), as Paper 1
Z90   <- 1.645       # 90% CI multiplier, as Paper 1

with_log("03_atlas_build", {
  t_start <- Sys.time()
  sfari_file <- list.files(raw_path("SFARI"), pattern = "\\.csv$", full.names = TRUE)
  w_file     <- list.files(raw_path("Wamsley2024"), pattern = "\\.xlsx$", full.names = TRUE)
  stopifnot(length(sfari_file) == 1, length(w_file) == 1)
  md5_check(c(cw_res("GSE64018_all_results.rds"), cw_res("GSE64018_dtangle_adjusted_full.rds"),
              cw_proc("counts_GSE64018.rds"), cw_res("GSE28521_replication_results.rds"),
              cw_res("Velmeshev_snRNA_results.rds"), cw_res("Velmeshev_pseudobulk_DE.rds"),
              raw_path("Velmeshev2019", "rawMatrix", "genes.tsv"), cw_res("Eyring_DE.rds"),
              cw_proc("Eyring_pseudobulk.rds"), cw_proc("GENCODE_v40_genes.rds"), w_file, sfari_file,
              raw_path("Gandal2022", "41586_2022_5377_MOESM5_ESM.xlsx"),
              raw_path("BrainSpan", "rows_metadata.csv"), raw_path("BrainSpan", "columns_metadata.csv"),
              raw_path("BrainSpan", "expression_matrix.csv")))

  nt_rows <- list()
  nt_add <- function(dataset, item, n) nt_rows[[length(nt_rows) + 1]] <<- data.table(dataset = dataset, item = item, n = n)

  # ======== 0. Gene identity (rule 1.1, 1.2; Amendment 2.2, 2.3) ========
  cat("\n==== 0. Gene identity ====\n")
  gc_t <- as.data.table(readRDS(cw_proc("GENCODE_v40_genes.rds")))
  ok_nm <- !is.na(gc_t$gene_name) & gc_t$gene_name != ""
  nm_n  <- table(gc_t$gene_name[ok_nm])
  one_nm <- names(nm_n)[nm_n == 1L]
  sym2ens <- setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)
  mt    <- table(gc_t$mname[!is.na(gc_t$mname)])
  one_m <- names(mt)[mt == 1L]
  m2ens <- setNames(gc_t$gene_id[match(one_m, gc_t$mname)], one_m)
  cat("GENCODE v40 genes:", nrow(gc_t), "| names used by one gene:", length(one_nm),
      "| by more than one:", sum(nm_n > 1L), "| Eyring matrix names used by one gene:", length(one_m),
      "| by more than one:", sum(mt > 1L), "\n")
  plat <- readRDS(res_path("atlas", "platform_check.rds"))
  cat("Platform flag from R/02 (rule 3.5):", plat$flag, "\n")

  pieces <- list()
  univ   <- list()
  mk <- function(ens, b, se, p, padj, dataset, layer, model, unit, nt = NA_character_) {
    data.table(ensembl = ens, dataset = dataset, layer = layer, model = model, unit = unit,
               b = b, se = se, p = p, padj = padj, nt = nt)
  }

  # ======== 1. GSE64018 (L2; main model is also a cohort of L1) ========
  cat("\n==== 1. GSE64018 ====\n")
  a64  <- readRDS(cw_res("GSE64018_all_results.rds"))
  dt64 <- readRDS(cw_res("GSE64018_dtangle_adjusted_full.rds"))
  ens64 <- a64$res_main$ensembl
  stopifnot(identical(ens64, rownames(a64$res_main)))
  m64 <- list(main = a64$res_main, microglia = a64$res_mic, microglia_neuron = a64$res_cell,
              males_only = a64$res_males, seizure_removed = a64$res_noseiz, PMI_added = a64$res_pmi,
              dtangle = dt64$res_dtangle)
  for (nm in names(m64)) {
    x <- m64[[nm]]
    stopifnot(identical(rownames(x), ens64))
    pieces[[length(pieces) + 1]] <- mk(ens64, x$log2FoldChange, x$lfcSE, x$pvalue, x$padj,
                                       "GSE64018", "L2", nm, "bulk")
  }
  univ$GSE64018 <- rownames(readRDS(cw_proc("counts_GSE64018.rds")))
  cat("Models:", paste(names(m64), collapse = ", "), "| genes per model:", length(ens64),
      "| genes in the count matrix:", length(univ$GSE64018), "\n")

  # ======== 2. GSE28521 (L2; model B is also a cohort of L1) ========
  cat("\n==== 2. GSE28521 ====\n")
  rep28 <- readRDS(cw_res("GSE28521_replication_results.rds"))
  ge28 <- function(tt, model) {
    tt$probe <- rownames(tt)
    tt <- tt[order(-tt$AveExpr), ]                    # probe rule 3.2: highest mean expression
    n_probes <- nrow(tt)
    tt <- tt[!duplicated(tt$symbol), ]
    n_sym <- nrow(tt)
    ens <- unname(sym2ens[tt$symbol])
    n_no <- sum(is.na(ens))
    keep <- !is.na(ens) & !duplicated(ens)
    cat(sprintf("  %s: %d probes | %d symbols | %d symbols not uniquely matched (NT2) | %d genes kept\n",
                model, n_probes, n_sym, n_no, sum(keep)))
    nt_add("GSE28521", paste0(model, ": symbols not uniquely matched (NT2)"), n_no)
    tt <- tt[keep, ]
    list(dt = mk(ens[keep], tt$logFC, abs(tt$logFC / tt$t), tt$P.Value, tt$adj.P.Val,
                 "GSE28521", "L2", model, "temporal_cortex"),
         genes = ens[keep])
  }
  gA <- ge28(rep28$tt_A, "A_all_temporal")
  gB <- ge28(rep28$tt_B, "B_independent_donors")
  pieces[[length(pieces) + 1]] <- gA$dt
  pieces[[length(pieces) + 1]] <- gB$dt
  univ$GSE28521 <- union(gA$genes, gB$genes)

  # ======== 3. Velmeshev 2019: tissue level (L1 cohort) and clusters (L3) ========
  cat("\n==== 3. Velmeshev 2019 ====\n")
  tv <- readRDS(res_path("atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds"))
  pieces[[length(pieces) + 1]] <- mk(tv$res$ensembl, tv$res$log2FoldChange, tv$res$lfcSE, tv$res$pvalue,
                                     tv$res$padj, "Velmeshev2019", "L1_component", "tissue_PFC_independent", "tissue")
  univ$Velmeshev_tissue <- tv$genes_in_summed_matrix
  snr <- readRDS(cw_res("Velmeshev_snRNA_results.rds"))
  pde <- readRDS(cw_res("Velmeshev_pseudobulk_DE.rds"))
  cat("Velmeshev_pseudobulk_DE pfc and acc identical to res_pfc and res_acc of snRNA_results:",
      identical(pde$pfc, snr$res_pfc), identical(pde$acc, snr$res_acc), "\n")
  vmods <- list(PFC_main = snr$res_pfc, ACC_main = snr$res_acc,
                PFC_independent_donors = snr$res_pfc_indep, PFC_PMI_batch = snr$res_pfc_sens)
  n_unfit <- 0L
  for (mn in names(vmods)) {
    for (cl in names(vmods[[mn]])) {
      r <- vmods[[mn]][[cl]]
      if (is.null(r)) { n_unfit <- n_unfit + 1L; next }
      pieces[[length(pieces) + 1]] <- mk(r$ensembl, r$log2FoldChange, r$lfcSE, r$pvalue, r$padj,
                                         "Velmeshev2019", "L3", mn, cl)
    }
  }
  nt_add("Velmeshev2019", "cluster models not fitted (NT4)", n_unfit)
  vg <- fread(raw_path("Velmeshev2019", "rawMatrix", "genes.tsv"), header = FALSE)
  univ$Velmeshev2019 <- vg$V1
  cat("Cluster models read:", sum(lengths(vmods)), "| not fitted:", n_unfit, "| genes in the nuclei matrix:", length(univ$Velmeshev2019), "\n")

  # ======== 4. Eyring 2026 (L3) ========
  cat("\n==== 4. Eyring 2026 ====\n")
  ey  <- readRDS(cw_res("Eyring_DE.rds"))$main
  eyp <- readRDS(cw_proc("Eyring_pseudobulk.rds"))
  ey_names <- eyp$genes
  ey_ens <- unname(m2ens[ey_names])
  cat(sprintf("Matrix genes: %d | mapped to one Ensembl gene: %d | not mapped (NT2): %d\n",
              length(ey_names), sum(!is.na(ey_ens)), sum(is.na(ey_ens))))
  nt_add("Eyring2026", "matrix names not uniquely matched (NT2)", sum(is.na(ey_ens)))
  univ$Eyring <- ey_ens[!is.na(ey_ens)]
  n_drop <- 0L
  for (u in names(ey)) {
    d <- ey[[u]]
    e <- unname(m2ens[d$gene])
    n_drop <- n_drop + sum(is.na(e))
    k <- !is.na(e)
    pieces[[length(pieces) + 1]] <- mk(e[k], d$log2FoldChange[k], d$lfcSE[k], d$pvalue[k], d$padj[k],
                                       "Eyring2026", "L3", "main_model", u)
  }
  nt_add("Eyring2026", "table rows not matched to one Ensembl gene (NT2)", n_drop)
  rm(eyp); invisible(gc())
  cat("Units:", length(ey), "| table rows not matched:", n_drop, "\n")

  # ======== 5. Wamsley 2024 (L3, approximate SE) ========
  cat("\n==== 5. Wamsley 2024 ====\n")
  wd <- as.data.table(read_excel(w_file, skip = 2))
  setnames(wd, c("CELL TYPE", "logFC_ASD_vs_CTL", "pVal_ASD_vs_CTL", "FDR_pVal_ASD_vs_CTL"),
           c("unit", "b", "p", "padj"))
  wd <- wd[, .(unit, b, p, padj, gene)]
  cat("Rows:", nrow(wd), "| cell types:", uniqueN(wd$unit), "\n")
  wd[, ensembl := unname(sym2ens[gene])]
  n_w_nomatch <- uniqueN(wd[is.na(ensembl), gene])
  cat("Symbols not uniquely matched (NT2):", n_w_nomatch, "| rows dropped for that:", sum(is.na(wd$ensembl)), "\n")
  nt_add("Wamsley2024", "symbols not uniquely matched (NT2)", n_w_nomatch)
  wd <- wd[!is.na(ensembl)]
  wd[, dupn := .N, by = .(ensembl, unit)]
  wd[, nt := fifelse(dupn > 1L, "NT1", NA_character_)]
  cat("Gene x cell-type pairs on more than one row (NT1):", uniqueN(wd[dupn > 1L, paste(ensembl, unit)]), "\n")
  wd <- wd[!duplicated(wd, by = c("ensembl", "unit"))]
  wd[, se := fifelse(!is.na(nt) | is.na(p) | is.na(b) | p >= 0.999 | p <= 0 | b == 0,
                     NA_real_, abs(b) / qnorm(1 - p / 2))]
  wd[is.na(nt) & is.na(se), nt := "NT6"]
  cat("Rows with SE not derivable (NT6):", sum(wd$nt %in% "NT6"), "\n")
  univ$Wamsley <- unique(wd$ensembl)
  pieces[[length(pieces) + 1]] <- mk(wd$ensembl, wd$b, wd$se, wd$p, wd$padj,
                                     "Wamsley2024", "L3", "published_DEG_approx_SE", wd$unit, nt = wd$nt)
  rm(wd); invisible(gc())

  # ======== 6. Assemble, check, label ========
  cat("\n==== 6. Labels ====\n")
  units <- rbindlist(pieces, use.names = TRUE)
  rm(pieces); invisible(gc())
  units[, uid := paste(dataset, model, unit, sep = "|")]
  n_dup <- units[, sum(duplicated(paste(ensembl, uid)))]
  cat("Atlas unit rows:", nrow(units), "| unit tables:", uniqueN(units$uid), "| duplicated gene x unit rows:", n_dup, "\n")
  if (n_dup > 0) stop("Duplicated gene x unit rows; the build stops")

  units[is.na(nt) & (is.na(b) | is.na(se) | is.na(p) | !is.finite(se) | se <= 0), nt := "NT5"]
  units[, `:=`(lo = b - Z90 * se, hi = b + Z90 * se)]
  units[, changed := !is.na(padj) & padj < 0.05 & (is.na(nt) | nt == "NT6")]
  units[, `:=`(tost = NA_real_, q_tost = NA_real_)]
  units[is.na(nt), tost := pmax(pnorm((b - BOUND) / se), 1 - pnorm((b + BOUND) / se))]
  units[is.na(nt), q_tost := p.adjust(tost, "BH"), by = uid]
  units[, label_single := fifelse(changed, "Changed", fifelse(!is.na(nt), "Not testable",
                           fifelse(lo > -BOUND & hi < BOUND, "Equivalent", "Inconclusive")))]
  units[, label_atlas := fifelse(changed, "Changed", fifelse(!is.na(nt), "Not testable",
                           fifelse(q_tost < 0.05, "Equivalent", "Inconclusive")))]
  units[, excl_log2 := fifelse(is.na(nt), abs(b) + Z90 * se, NA_real_)]
  units[, `:=`(smallest_fold = 2^excl_log2, rules_out_1.2 = excl_log2 < BOUND)]
  units[, changed := NULL]
  if (units[, any(is.na(label_single) | is.na(label_atlas))]) stop("A label is empty; the build stops")
  s1 <- units[, .(rows = .N, Changed = sum(label_single == "Changed"),
                  Equiv_single = sum(label_single == "Equivalent"), Equiv_atlas = sum(label_atlas == "Equivalent"),
                  Inconclusive = sum(label_single == "Inconclusive"), Not_testable = sum(label_single == "Not testable")),
              by = .(dataset, layer, model)]
  print(s1, row.names = FALSE)
  nt_tab <- units[label_single == "Not testable", .N, by = .(dataset, nt)][order(dataset, nt)]
  cat("\nNot testable rows inside the unit tables (NT5, NT6 and NT1 duplicates):\n"); print(nt_tab, row.names = FALSE)

  # ======== 7. L1 pooled bulk cortex (rules 3.4, 3.5; Amendments 2.1, 2.6-2.8) ========
  cat("\n==== 7. L1 pooled bulk cortex ====\n")
  cn <- c("GSE64018", "GSE28521_B", "Velmeshev_tissue")
  src <- list(GSE64018 = units[dataset == "GSE64018" & model == "main"],
              GSE28521_B = units[dataset == "GSE28521" & model == "B_independent_donors"],
              Velmeshev_tissue = units[dataset == "Velmeshev2019" & model == "tissue_PFC_independent"])
  co <- rbindlist(lapply(cn, function(n) {
    x <- src[[n]][is.na(nt), .(ensembl, b, se, label_single, label_atlas)]
    x[, cohort := n]
    x
  }))
  co[, w := 1 / se^2]
  pl <- co[, {
    sw <- sum(w); bp <- sum(w * b) / sw
    .(k = .N, b_p = bp, se_p = sqrt(1 / sw), Q = sum(w * (b - bp)^2), cohorts = paste(cohort, collapse = "+"))
  }, by = ensembl]
  one <- co[, if (.N == 1L) .(label_single_1 = label_single, label_atlas_1 = label_atlas), by = ensembl]
  pl <- merge(pl, one, by = "ensembl", all.x = TRUE)
  pl[, `:=`(lo = b_p - Z90 * se_p, hi = b_p + Z90 * se_p, p = 2 * pnorm(-abs(b_p / se_p)))]
  pl[, Qp := fifelse(k > 1L, pchisq(Q, df = pmax(k - 1L, 1L), lower.tail = FALSE), NA_real_)]
  pl[, `:=`(q = NA_real_, tost = NA_real_, q_tost = NA_real_)]
  pl[k >= 2L, q := p.adjust(p, "BH")]
  pl[k >= 2L, tost := pmax(pnorm((b_p - BOUND) / se_p), 1 - pnorm((b_p + BOUND) / se_p))]
  pl[k >= 2L, q_tost := p.adjust(tost, "BH")]
  pl[, label_single := fifelse(k >= 2L, fifelse(q < 0.05, "Changed",
                         fifelse(lo > -BOUND & hi < BOUND, "Equivalent", "Inconclusive")), label_single_1)]
  pl[, label_atlas := fifelse(k >= 2L, fifelse(q < 0.05, "Changed",
                        fifelse(q_tost < 0.05, "Equivalent", "Inconclusive")), label_atlas_1)]
  pl[, c("label_single_1", "label_atlas_1") := NULL]
  pl[, single_cohort := k == 1L]
  pl[, excl_log2 := abs(b_p) + Z90 * se_p]
  pl[, `:=`(smallest_fold = 2^excl_log2, rules_out_1.2 = excl_log2 < BOUND)]
  pl[, platform_flag := isTRUE(plat$flag) & grepl("GSE28521_B", cohorts, fixed = TRUE)]
  cat("Pooled genes by number of cohorts k:\n"); print(pl[, .N, by = k][order(k)], row.names = FALSE)
  cat("Pooled labels by k (single-gene reading | atlas-wide reading):\n")
  print(pl[, .N, by = .(k, label_single)][order(k, label_single)], row.names = FALSE)
  print(pl[, .N, by = .(k, label_atlas)][order(k, label_atlas)], row.names = FALSE)
  cat("Rows carrying the platform flag:", sum(pl$platform_flag), "\n")

  # leave one cohort out and random effects, k = 3
  g3 <- pl[k == 3L, ensembl]
  wide <- dcast(co[ensembl %in% g3], ensembl ~ cohort, value.var = c("b", "se"))
  bm <- as.matrix(wide[, paste0("b_", cn), with = FALSE])
  sm <- as.matrix(wide[, paste0("se_", cn), with = FALSE])
  loo <- rbindlist(lapply(cn, function(om) {
    keep <- setdiff(cn, om)
    bb <- as.matrix(wide[, paste0("b_", keep), with = FALSE])
    ss <- as.matrix(wide[, paste0("se_", keep), with = FALSE])
    w <- 1 / ss^2
    x <- data.table(ensembl = wide$ensembl, omitted = om,
                    b_p = rowSums(w * bb) / rowSums(w), se_p = sqrt(1 / rowSums(w)))
    x[, `:=`(lo = b_p - Z90 * se_p, hi = b_p + Z90 * se_p, p = 2 * pnorm(-abs(b_p / se_p)))]
    x[, q := p.adjust(p, "BH")]
    x[, label_single := fifelse(q < 0.05, "Changed", fifelse(lo > -BOUND & hi < BOUND, "Equivalent", "Inconclusive"))]
    x
  }))
  t_re <- Sys.time()
  re_mat <- t(vapply(seq_len(nrow(bm)), function(i) {
    r <- tryCatch(suppressWarnings(rma(yi = bm[i, ], sei = sm[i, ], method = "REML", test = "knha", level = 90)),
                  error = function(e) NULL)
    if (is.null(r)) rep(NA_real_, 6) else c(as.numeric(r$beta), r$se, r$ci.lb, r$ci.ub, r$pval, r$tau2)
  }, numeric(6)))
  cat(sprintf("Random effects (REML, Hartung-Knapp) for %d genes with k = 3: %.1f min | fits that failed: %d\n",
              nrow(bm), as.numeric(difftime(Sys.time(), t_re, units = "mins")), sum(is.na(re_mat[, 1]))))
  re <- data.table(ensembl = wide$ensembl, b_re = re_mat[, 1], se_re = re_mat[, 2],
                   lo_re = re_mat[, 3], hi_re = re_mat[, 4], p_re = re_mat[, 5], tau2 = re_mat[, 6])
  re[, q_re := p.adjust(p_re, "BH")]
  re[, label_single := fifelse(is.na(q_re), NA_character_, fifelse(q_re < 0.05, "Changed",
                         fifelse(lo_re > -BOUND & hi_re < BOUND, "Equivalent", "Inconclusive")))]
  cmp <- merge(pl[k == 3L, .(ensembl, fixed = label_single)], re[, .(ensembl, random = label_single)], by = "ensembl")
  cat("Fixed against random effects (k = 3), label counts:\n"); print(table(cmp$fixed, cmp$random, dnn = c("fixed", "random")))
  cat("Leave-one-out labels (k = 3), by omitted cohort:\n"); print(loo[, .N, by = .(omitted, label_single)][order(omitted, label_single)], row.names = FALSE)

  # ======== 8. L5 look-ups (no labels) ========
  cat("\n==== 8. L5 look-ups ====\n")
  de_g <- as.data.table(read_excel(raw_path("Gandal2022", "41586_2022_5377_MOESM5_ESM.xlsx"), sheet = "DEGene_Statistics"))
  gandal <- de_g[, .(ensembl = sub("\\..*", "", ensembl_gene_id), symbol = external_gene_name,
                     WholeCortex_logFC = WholeCortex_ASD_logFC, WholeCortex_FDR = WholeCortex_ASD_FDR,
                     STG_BA41_42_22_logFC = ASD_BA41_42_22_logFC, STG_BA41_42_22_FDR = ASD_BA41_42_22_FDR)]
  rm(de_g)
  cat("Gandal 2022 genes:", nrow(gandal), "| duplicated IDs:", sum(duplicated(gandal$ensembl)), "\n")

  sf  <- read.csv(sfari_file, check.names = FALSE, stringsAsFactors = FALSE)
  sid <- sf[["ensembl-id"]]; ssy <- sf[["gene-symbol"]]
  valid  <- grepl("^ENSG[0-9]{11}$", sid)
  dup_id <- duplicated(sid) | duplicated(sid, fromLast = TRUE)
  sens <- ifelse(valid & !dup_id, sid, unname(sym2ens[ssy]))
  amb  <- !is.na(sens) & (duplicated(sens) | duplicated(sens, fromLast = TRUE))
  cat(sprintf("SFARI rows: %d | joined on a valid unique Ensembl ID: %d | by symbol: %d | not matched: %d | ambiguous (shared Ensembl ID): %d\n",
              nrow(sf), sum(valid & !dup_id), sum(!(valid & !dup_id) & !is.na(sens)), sum(is.na(sens)), sum(amb)))
  sfari <- data.table(ensembl = sens, symbol = ssy, gene_score = sf[["gene-score"]], syndromic = sf[["syndromic"]],
                      n_reports = sf[["number-of-reports"]], category = sf[["genetic-category"]], ambiguous = amb)[!is.na(ensembl)]
  cat("SFARI gene-score levels (rows kept):\n"); print(table(sfari$gene_score, useNA = "ifany"))
  sfari_release <- basename(sfari_file)

  bs_rows <- read.csv(raw_path("BrainSpan", "rows_metadata.csv"), stringsAsFactors = FALSE)
  bs_cols <- read.csv(raw_path("BrainSpan", "columns_metadata.csv"), stringsAsFactors = FALSE)
  age_num <- as.numeric(sub(" .*", "", bs_cols$age))
  age_unit <- sub(".* ", "", bs_cols$age)
  bs_cols$days_pc <- ifelse(age_unit == "pcw", age_num * 7,
                            ifelse(age_unit == "mos", 266 + age_num * 30.4, 266 + age_num * 365))
  ctx <- grepl("cortex", bs_cols$structure_name) & !grepl("cerebellar", bs_cols$structure_name)
  bs_expr <- fread(raw_path("BrainSpan", "expression_matrix.csv"), header = FALSE)
  bs_mat  <- as.matrix(bs_expr[, -1]); rm(bs_expr)
  bs_t <- log2(bs_mat[, ctx] + 1); rm(bs_mat)
  stage <- cut(bs_cols$days_pc[ctx], breaks = c(0, 91, 168, 266, 631, 4646, Inf),
               labels = c("EarlyFetal", "MidFetal", "LateFetal", "Infancy", "Childhood", "Adol_Adult"))
  cat("BrainSpan cortex samples by stage:\n"); print(table(stage, useNA = "ifany"))
  stage_mean <- sapply(split(seq_along(stage), stage), function(i) rowMeans(bs_t[, i, drop = FALSE]))
  bs <- cbind(data.table(ensembl = bs_rows$ensembl_gene_id, symbol = bs_rows$gene_symbol), as.data.table(stage_mean))
  cat("BrainSpan genes:", nrow(bs), "| duplicated Ensembl IDs:", sum(duplicated(bs$ensembl)), "(first kept)\n")
  bs <- bs[!duplicated(ensembl)]
  rm(bs_t); invisible(gc())

  # ======== 9. Save ========
  cat("\n==== 9. Save ====\n")
  genes_ann <- gc_t[, .(ensembl = gene_id, symbol = gene_name, gene_type, chr, start, end)]
  nt_dt <- rbindlist(nt_rows)
  setcolorder(units, c("ensembl", "dataset", "layer", "model", "unit", "b", "se", "p", "padj", "lo", "hi",
                       "tost", "q_tost", "label_single", "label_atlas", "smallest_fold", "rules_out_1.2", "nt", "uid"))
  units[, c("excl_log2") := NULL]
  setkey(units, ensembl)
  saveRDS(list(units = units, pooled = pl, loo = loo, re = re, genes = genes_ann, universes = univ,
               nt_counts = nt_dt, gandal = gandal, sfari = sfari, sfari_release = sfari_release, brainspan = bs,
               platform = plat,
               meta = list(bound_log2 = BOUND, z90 = Z90, made_on = format(Sys.time(), "%Y-%m-%d %H:%M"),
                           prespecification = "docs/prespecification.md with Amendments 1 and 2",
                           cohorts_L1 = cn)),
          res_path("atlas", "atlas_core.rds"))
  fwrite(units[, .N, by = .(dataset, layer, model, unit, label_single, label_atlas)],
         res_path("tables", "atlas_counts_by_unit.csv"))
  fwrite(nt_dt, res_path("tables", "atlas_nt_counts.csv"))
  cat("Saved results/atlas/atlas_core.rds (", round(file.size(res_path("atlas", "atlas_core.rds")) / 1e6), "MB ) and two count tables\n")
  cat(sprintf("\nTime: %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
})
# ---- END OF SECTION 3 ----
