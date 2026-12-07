# R/05_V1_reproduction.R
# ASDeq, chat T-2 (24 Oct 2026). V1, the hard gate (prespecification 4.1 with Amendment 3): the G6PD rows of the
# atlas must equal Paper 1. Steps (a) to (g) are written in Amendment 3. Any failed check stops the script
# (and so the build) with an error. G6PD is not blind (it is the reproduction gene), so its values are printed.
# Run from the ASDeq folder:  source("R/05_V1_reproduction.R")
# Reads:  results/atlas/atlas_core.rds, codework results (read only), processed/Velmeshev_pseudobulk.rds
# Writes: results/validation/V1_reproduction_checks.csv
# Log:    results/logs/05_V1_reproduction.txt
# Time:   about 2 minutes.

source("settings.R")
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(Matrix)
})

checks <- list()
chk <- function(label, ok, detail = "") {
  cat(sprintf("V1 %-78s %s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL", detail))
  checks[[length(checks) + 1]] <<- data.table(check = label, pass = isTRUE(ok), detail = detail)
  if (!isTRUE(ok)) stop("V1 failed: ", label, " (the build stops, prespecification 4.1)")
  invisible(TRUE)
}
eq <- function(a, b, tol = 1e-8) isTRUE(all.equal(unname(as.numeric(a)), unname(as.numeric(b)), tolerance = tol))
pool_fn <- function(b, se) {
  w <- 1 / se^2; p <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w)); Q <- sum(w * (b - p)^2)
  c(pooled = p, se = s, ci90_low = p - 1.645 * s, ci90_high = p + 1.645 * s,
    het_p = if (length(b) > 1) pchisq(Q, df = length(b) - 1, lower.tail = FALSE) else NA_real_)
}
tost_fn <- function(pooled, se, bounds) sapply(bounds, function(b) max(pnorm((pooled - b) / se), 1 - pnorm((pooled + b) / se)))

with_log("05_V1_reproduction", {
  t_start <- Sys.time()
  md5_check(c(cw_res("G6PD_meta_equivalence.rds"), cw_res("tables", "G6PD_equivalence_bound_sensitivity.csv"),
              cw_res("tables", "Eyring_single_genes.csv"), cw_res("GSE64018_dtangle_adjusted_full.rds"),
              cw_res("Velmeshev_snRNA_results.rds"), cw_res("GSE64018_all_results.rds"),
              cw_res("GSE28521_replication_results.rds"), cw_proc("Velmeshev_pseudobulk.rds"),
              raw_path("Velmeshev2019", "meta.tsv"), cw_proc("GENCODE_v40_genes.rds")))
  A <- readRDS(res_path("atlas", "atlas_core.rds"))
  U <- A$units; PL <- A$pooled
  g6 <- "ENSG00000160211"
  chk("G6PD ID is G6PD in GENCODE v40", A$genes[ensembl == g6, symbol] == "G6PD")

  # ---- (a) cohort values ----
  cat("\n==== (a) Cohort values ====\n")
  ref <- readRDS(cw_res("G6PD_meta_equivalence.rds"))
  est <- as.data.table(ref$g6pd_estimates)
  u1 <- U[ensembl == g6 & dataset == "GSE64018" & model == "main"]
  u2 <- U[ensembl == g6 & dataset == "GSE28521" & model == "B_independent_donors"]
  u3 <- U[ensembl == g6 & dataset == "Velmeshev2019" & model == "tissue_PFC_independent"]
  chk("(a) one atlas row per cohort", nrow(u1) == 1 && nrow(u2) == 1 && nrow(u3) == 1)
  chk("(a) GSE64018 b and SE equal Paper 1 (1e-8)", eq(c(u1$b, u1$se), c(est$b[1], est$se[1])))
  chk("(a) GSE28521 model B b and SE equal Paper 1 (1e-8)", eq(c(u2$b, u2$se), c(est$b[2], est$se[2])))
  chk("(a) Velmeshev tissue b and SE equal the typed value (6 decimals)",
      eq(round(c(u3$b, u3$se), 6), round(c(est$b[3], est$se[3]), 6), 1e-12))
  chk("(a) cohort values round to the R/15 typed values (3 decimals)",
      eq(round(c(u1$b, u2$b, u3$b), 3), c(0.179, -0.010, 0.339), 1e-12) &&
      eq(round(c(u1$se, u2$se, u3$se), 3), c(0.212, 0.127, 0.276), 1e-12))

  # ---- (b) pooled ----
  cat("\n==== (b) Pooled reading ====\n")
  pr <- ref$g6pd_pooled
  nm5 <- c("pooled", "se", "ci90_low", "ci90_high", "het_p")
  chk("(b) R/06 formula on Paper 1 inputs equals g6pd_pooled (1e-10)",
      eq(pool_fn(est$b, est$se)[nm5], unlist(pr[nm5]), 1e-10))
  pg <- PL[ensembl == g6]
  chk("(b) atlas pooled row has k = 3 and the three cohorts", pg$k == 3L && pg$cohorts == "GSE64018+GSE28521_B+Velmeshev_tissue")
  # Amendment 4: allowance = largest change of each quantity when the typed Velmeshev b and SE are moved by +-5e-7
  base <- pool_fn(est$b, est$se)[nm5]
  corners <- expand.grid(db = c(-5e-7, 5e-7), ds = c(-5e-7, 5e-7))
  allow <- apply(sapply(seq_len(nrow(corners)), function(i)
    abs(pool_fn(est$b + c(0, 0, corners$db[i]), est$se + c(0, 0, corners$ds[i]))[nm5] - base)), 1, max) + 1e-12
  atl <- c(pooled = pg$b_p, se = pg$se_p, ci90_low = pg$lo, ci90_high = pg$hi, het_p = pg$Qp)
  dif <- abs(atl - unlist(pr[nm5]))
  print(data.frame(quantity = nm5, paper1 = unlist(pr[nm5]), atlas = atl, difference = dif, allowance = allow), row.names = FALSE, digits = 10)
  chk("(b) atlas pooled b, SE, CI, heterogeneity P within the rounding allowance of Paper 1 (Amendment 4)",
      all(dif <= allow), sprintf("largest difference / allowance = %.2f", max(dif / allow)))
  chk("(b) atlas single-gene label for the pooled row is Equivalent, flagged for platform",
      pg$label_single == "Equivalent" && isTRUE(pg$platform_flag), paste("atlas-wide label:", pg$label_atlas))

  # ---- (c) bound table ----
  cat("\n==== (c) Equivalence across bounds ====\n")
  tab <- fread(cw_res("tables", "G6PD_equivalence_bound_sensitivity.csv"))
  est3 <- c(0.179, -0.010, 0.339); se3 <- c(0.212, 0.127, 0.276)
  w3 <- 1 / se3^2; pooled3 <- sum(w3 * est3) / sum(w3); se_p3 <- sqrt(1 / sum(w3))
  bnds <- log2(c(1.10, 1.15, 1.20, 1.25, 1.30))
  chk("(c) R/15 formula on 3-decimal inputs reproduces the five printed TOST P (3 digits)",
      eq(signif(tost_fn(pooled3, se_p3, bnds), 3), tab$TOST_p, 1e-12))
  chk("(c) smallest bound from 3-decimal inputs is 1.19", round(2^(abs(pooled3) + qnorm(0.95) * se_p3), 2) == 1.19)
  ta <- tost_fn(pg$b_p, pg$se_p, bnds)
  chk("(c) atlas TOST P within 5% of the printed values", all(abs(ta / tab$TOST_p - 1) <= 0.05),
      paste(signif(ta, 3), collapse = " / "))
  chk("(c) atlas gives the same Equivalent decision at the five bounds", identical(as.logical(ta < 0.05), as.logical(tab$equivalent)))
  chk("(c) atlas smallest excludable change rounds to 1.19", round(pg$smallest_fold, 2) == 1.19, sprintf("%.4f-fold", pg$smallest_fold))

  # ---- (d) printed values ----
  cat("\n==== (d) Printed Paper 1 values ====\n")
  chk("(d) pooled b rounds to 0.08", round(pg$b_p, 2) == 0.08)
  chk("(d) 90% CI in percent is -6 and +19", eq(round(100 * (2^c(pg$lo, pg$hi) - 1)), c(-6, 19), 1e-12))
  chk("(d) heterogeneity P rounds to 0.45", round(pg$Qp, 2) == 0.45)
  gb <- function(m) U[ensembl == g6 & dataset == "GSE64018" & model == m]
  chk("(d) sensitivity b: PMI +0.20, seizure donors removed +0.20, males only +0.24",
      eq(round(c(gb("PMI_added")$b, gb("seizure_removed")$b, gb("males_only")$b), 2), c(0.20, 0.20, 0.24), 1e-12))
  dtg <- gb("dtangle")
  chk("(d) dtangle b, SE, P round to -0.014, 0.271, 0.958", eq(round(c(dtg$b, dtg$se, dtg$p), 3), c(-0.014, 0.271, 0.958), 1e-12))
  dtr <- readRDS(cw_res("GSE64018_dtangle_adjusted_full.rds"))$res_dtangle
  chk("(d) dtangle row equals the codework object (1e-8)",
      eq(c(dtg$b, dtg$se, dtg$p), as.numeric(dtr[g6, c("log2FoldChange", "lfcSE", "pvalue")])))
  gd <- A$gandal[ensembl == g6]
  chk("(d) Gandal whole cortex logFC 0.00 and FDR 0.96", nrow(gd) == 1 && round(gd$WholeCortex_logFC, 2) == 0 && round(gd$WholeCortex_FDR, 2) == 0.96,
      sprintf("logFC %.4f, FDR %.4f", gd$WholeCortex_logFC, gd$WholeCortex_FDR))
  chk("(d) G6PD is absent from the SFARI table", !(g6 %in% A$sfari$ensembl))
  wg <- U[ensembl == g6 & dataset == "Wamsley2024"]
  chk("(d) Wamsley: 35 cell types with a G6PD row", nrow(wg) == 35L, paste(nrow(wg), "rows"))
  chk("(d) Wamsley: log2FC range -0.065 to +0.018", eq(round(range(wg$b), 3), c(-0.065, 0.018), 1e-12),
      paste(round(range(wg$b), 4), collapse = " to "))
  chk("(d) Wamsley: 4 cell types with FDR < 0.05 (Changed)", sum(wg$label_single == "Changed") == 4L)

  # ---- (e) Eyring ----
  cat("\n==== (e) Eyring units ====\n")
  ey <- fread(cw_res("tables", "Eyring_single_genes.csv"))[model == "main" & gene == "G6PD"]
  chk("(e) Paper 1 table has 15 Eyring rows for G6PD: 11 count-filter units + 4 Not testable (unit) (Amendment 5)",
      nrow(ey) == 15L && sum(ey$label == "Not testable (unit)") == 4L)
  for (k in seq_len(nrow(ey))) {
    ua <- U[ensembl == g6 & dataset == "Eyring2026" & unit == ey$unit[k]]
    if (grepl("^Not testable", ey$label[k])) {
      chk(paste0("(e) Eyring ", ey$unit[k], ": no atlas row (below count filter, NT3), as Paper 1"), nrow(ua) == 0L)
    } else {
      chk(paste0("(e) Eyring ", ey$unit[k], ": b, SE, P, padj and label equal Paper 1"),
          nrow(ua) == 1L && eq(c(ua$b, ua$se, ua$p, ua$padj), c(ey$log2FC[k], ey$lfcSE[k], ey$pvalue[k], ey$padj[k])) &&
          ua$label_single == ey$label[k], paste("label", ua$label_single))
    }
  }

  # ---- (f) Velmeshev clusters ----
  cat("\n==== (f) Velmeshev cluster models ====\n")
  snr <- readRDS(cw_res("Velmeshev_snRNA_results.rds"))
  vm <- list(PFC_main = snr$res_pfc, ACC_main = snr$res_acc,
             PFC_independent_donors = snr$res_pfc_indep, PFC_PMI_batch = snr$res_pfc_sens)
  for (mn in names(vm)) {
    n_ok <- 0L; n_abs <- 0L; n_bad <- 0L
    for (cl in names(vm[[mn]])) {
      r <- vm[[mn]][[cl]]; row <- r[r$ensembl == g6, ]
      ua <- U[ensembl == g6 & dataset == "Velmeshev2019" & model == mn & unit == cl]
      if (nrow(row) == 0L) { n_abs <- n_abs + 1L; if (nrow(ua) != 0L) n_bad <- n_bad + 1L
      } else if (nrow(ua) == 1L && eq(c(ua$b, ua$se, ua$p, ua$padj), c(row$log2FoldChange, row$lfcSE, row$pvalue, row$padj))) {
        n_ok <- n_ok + 1L
      } else n_bad <- n_bad + 1L
    }
    chk(paste0("(f) Velmeshev ", mn, ": G6PD rows equal the saved object"), n_bad == 0L,
        sprintf("%d clusters equal, %d without a G6PD row", n_ok, n_abs))
  }

  # ---- (g) other genes by the original path ----
  cat("\n==== (g) ACTB, GAPDH, PGD by the original code path ====\n")
  gc_t <- as.data.table(readRDS(cw_proc("GENCODE_v40_genes.rds")))
  nm_n <- table(gc_t$gene_name[!is.na(gc_t$gene_name) & gc_t$gene_name != ""])
  one_nm <- names(nm_n)[nm_n == 1L]
  sym2ens <- setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)
  # copy of codework R/06 Section D (refit)
  pb    <- readRDS(cw_proc("Velmeshev_pseudobulk.rds"))
  vmeta <- fread(raw_path("Velmeshev2019", "meta.tsv"))
  smeta <- unique(vmeta[, .(sample, individual, region, diagnosis, age, sex, rin = `RNA Integrity Number`)])
  ov    <- snr$overlap_donors
  samp   <- sub("__.*", "", colnames(pb))
  tissue <- sapply(split(seq_along(samp), samp), function(i) Matrix::rowSums(pb[, i, drop = FALSE]))
  cd <- as.data.frame(smeta[match(colnames(tissue), smeta$sample), ]); rownames(cd) <- cd$sample
  sel <- cd$region == "PFC" & !(paste0("UMB", cd$individual) %in% ov)
  cdd <- cd[sel, ]
  cdd$diagnosis <- factor(cdd$diagnosis, levels = c("Control", "ASD")); cdd$sex <- factor(cdd$sex)
  cdd$age_s <- as.numeric(scale(cdd$age)); cdd$rin_s <- as.numeric(scale(cdd$rin))
  dv <- DESeqDataSetFromMatrix(round(tissue[, sel]), cdd, ~ sex + age_s + rin_s + diagnosis)
  dv <- dv[rowSums(counts(dv) >= 10) >= 10, ]
  dv <- DESeq(dv, quiet = TRUE)
  rv <- results(dv, contrast = c("diagnosis", "ASD", "Control"))
  rm(pb, tissue, dv); invisible(gc())
  all64 <- readRDS(cw_res("GSE64018_all_results.rds"))$res_main
  tt28  <- readRDS(cw_res("GSE28521_replication_results.rds"))$tt_B
  for (sym in c("ACTB", "GAPDH", "PGD")) {
    id <- unname(sym2ens[sym]); stopifnot(!is.na(id))
    coh <- list()
    r <- all64[all64$ensembl == id, ]
    if (nrow(r) == 1L) coh[["GSE64018"]] <- c(r$log2FoldChange, r$lfcSE)
    tt <- tt28[tt28$symbol == sym, ]
    if (nrow(tt) > 0L) { tt <- tt[which.max(tt$AveExpr), ]; coh[["GSE28521_B"]] <- c(tt$logFC, tt$logFC / tt$t) }
    if (id %in% rownames(rv)) coh[["Velmeshev_tissue"]] <- c(rv[id, "log2FoldChange"], rv[id, "lfcSE"])
    cm <- do.call(rbind, coh)
    po <- pool_fn(cm[, 1], cm[, 2])
    pa <- PL[ensembl == id]
    chk(paste0("(g) ", sym, ": cohorts and pooled b, SE equal the original path (1e-8)"),
        nrow(pa) == 1L && pa$cohorts == paste(names(coh), collapse = "+") && pa$k == length(coh) &&
        eq(c(pa$b_p, pa$se_p), c(po["pooled"], po["se"])) && (length(coh) == 1L || eq(pa$Qp, po["het_p"])),
        sprintf("k = %d, pooled %.4f", length(coh), po["pooled"]))
  }

  ck <- rbindlist(checks)
  dir.create(res_path("validation"), showWarnings = FALSE)
  fwrite(ck, res_path("validation", "V1_reproduction_checks.csv"))
  cat(sprintf("\nV1 PASSED: %d of %d checks. Time %.1f min\n", sum(ck$pass), nrow(ck),
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
})
# ---- END OF SECTION 5 ----
