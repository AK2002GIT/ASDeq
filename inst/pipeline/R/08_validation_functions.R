# R/08_validation_functions.R
# ASDeq, chat T-3 (24 Oct 2026). Functions for V2 to V6, as fixed in Amendment 6 of docs/prespecification.md.
# This file only DEFINES functions (nothing is run when it is sourced). R/08_step0_checks.R, R/09, R/10 ... source it.
#   init_validation()       loads inputs once into the object VC; builds two caches (GSE28521 intensities, Velmeshev tissue matrix)
#   draw_planted()          the 500 planted genes (A6.4)
#   make_shuffle(seed)      the shuffled designs of the three cohorts (A6.3)
#   plant_counts(), plant_array()   planting (A6.1, A6.5)
#   fit_64(), fit_28(), fit_vel()   the three refits (A6.2)
#   label_cohort(), pool_L1()       the labels and the L1 pooling, the code of R/03 section 7 of the atlas (A6.7)
#   run_one(tag, seed, level)       one complete run, saved in results/validation/runs/<tag>.rds
# Needs: settings.R sourced first (R/08_step0_checks.R does it).

if (!exists("res_path")) source("settings.R")
suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(limma)
  library(Matrix)
  library(GEOquery)
  library(seqgendiff)
})

BOUND <- 0.263
Z90   <- 1.645
LEVELS <- list(strong = list(code = 1L, size = log2(1.5)),
               weak   = list(code = 2L, size = log2(1.2)),
               bound  = list(code = 3L, size = 0.263))

# near_all(a, b, tol): same NA positions and |a - b| <= tol x max(1, |b|) everywhere; returns ok and the largest difference
near_all <- function(a, b, tol = 1e-8) {
  a <- as.numeric(a); b <- as.numeric(b)
  if (length(a) != length(b)) return(list(ok = FALSE, maxdiff = NA_real_, why = "different lengths"))
  if (!identical(is.na(a), is.na(b))) return(list(ok = FALSE, maxdiff = NA_real_, why = "NA positions differ"))
  d <- abs(a - b); lim <- tol * pmax(1, abs(b)); use <- !is.na(d)
  list(ok = all(d[use] <= lim[use]), maxdiff = if (any(use)) max(d[use]) else 0, why = "")
}

# ---------------------------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------------------------
init_validation <- function() {
  if (exists("VC", envir = .GlobalEnv, inherits = FALSE)) return(invisible(TRUE))
  V <- new.env()
  dir.create(res_path("validation", "runs"), recursive = TRUE, showWarnings = FALSE)
  cat("Loading the inputs of V2 to V6 ...\n")
  V$A     <- readRDS(res_path("atlas", "atlas_core.rds"))
  V$a64   <- readRDS(cw_res("GSE64018_all_results.rds"))
  V$cnt64 <- readRDS(cw_proc("counts_GSE64018.rds"))
  V$cd64  <- readRDS(cw_proc("coldata_GSE64018.rds"))
  if (!identical(rownames(V$cd64), colnames(V$cnt64))) stop("GSE64018 coldata rows and count columns differ")

  # symbol to Ensembl, as the atlas (rule 1.2, A2.2)
  gc_t  <- as.data.table(readRDS(cw_proc("GENCODE_v40_genes.rds")))
  ok_nm <- !is.na(gc_t$gene_name) & gc_t$gene_name != ""
  nm_n  <- table(gc_t$gene_name[ok_nm])
  one_nm <- names(nm_n)[nm_n == 1L]
  V$sym2ens <- setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)

  # GSE28521: intensities of the temporal cortex samples, as codework R/03 (cache after the first read)
  rep28 <- readRDS(cw_res("GSE28521_replication_results.rds"))
  V$tt_B    <- rep28$tt_B
  V$tc_meta <- rep28$tc_meta
  cache28 <- res_path("validation", "cache_GSE28521.rds")
  if (!file.exists(cache28)) {
    cat("  building cache_GSE28521.rds (first time only) ...\n")
    sm_file <- raw_path("GSE28521_series_matrix.txt.gz")
    eset2   <- GEOquery::getGEO(filename = sm_file, GSEMatrix = TRUE, getGPL = FALSE)
    meta2   <- Biobase::pData(eset2)
    temporal <- meta2$`tissue (brain region):ch1` == "Temporal cortex"
    ex_tc <- Biobase::exprs(eset2)[, temporal]
    ex_tc <- ex_tc[rowSums(is.na(ex_tc)) == 0, ]
    saveRDS(list(ex_tc = ex_tc, made_on = format(Sys.time(), "%Y-%m-%d %H:%M")), cache28)
  }
  V$ex_tc <- readRDS(cache28)$ex_tc
  if (!identical(rownames(V$ex_tc), rownames(V$tt_B))) stop("GSE28521 probes differ from tt_B")
  if (!identical(colnames(V$ex_tc), rownames(V$tc_meta))) stop("GSE28521 samples differ from tc_meta")
  V$indep <- !V$tc_meta$shared
  # probe of each gene, the atlas rule (highest AveExpr in the real tt_B, first per symbol, unique Ensembl), fixed for all runs
  tt <- V$tt_B
  tt$probe <- rownames(tt)
  tt <- tt[order(-tt$AveExpr), ]
  tt <- tt[!duplicated(tt$symbol), ]
  ens  <- unname(V$sym2ens[tt$symbol])
  keep <- !is.na(ens) & !duplicated(ens)
  V$probe_map <- data.table(probe = tt$probe[keep], ensembl = ens[keep])

  # Velmeshev 2019 tissue level, PFC, independent donors: the summed matrix, as ASDeq R/02 section B (cache)
  tv <- readRDS(res_path("atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds"))
  cacheV <- res_path("validation", "cache_Velmeshev_tissue.rds")
  if (!file.exists(cacheV)) {
    cat("  building cache_Velmeshev_tissue.rds (first time only, a few minutes) ...\n")
    pb    <- readRDS(cw_proc("Velmeshev_pseudobulk.rds"))
    vmeta <- fread(raw_path("Velmeshev2019", "meta.tsv"))
    smeta <- unique(vmeta[, .(sample, individual, region, diagnosis, age, sex, rin = `RNA Integrity Number`)])
    ov    <- readRDS(cw_res("Velmeshev_snRNA_results.rds"))$overlap_donors
    samp   <- sub("__.*", "", colnames(pb))
    tissue <- sapply(split(seq_along(samp), samp), function(i) Matrix::rowSums(pb[, i, drop = FALSE]))
    cd <- as.data.frame(smeta[match(colnames(tissue), smeta$sample), ])
    rownames(cd) <- cd$sample
    sel <- cd$region == "PFC" & !(paste0("UMB", cd$individual) %in% ov)
    cdd <- cd[sel, ]
    cdd$diagnosis <- factor(cdd$diagnosis, levels = c("Control", "ASD"))
    cdd$sex <- factor(cdd$sex)
    saveRDS(list(tissue = round(tissue[, sel]),
                 design = cdd[, c("sample", "individual", "diagnosis", "sex", "age", "rin")],
                 made_on = format(Sys.time(), "%Y-%m-%d %H:%M")), cacheV)
    rm(pb, tissue); invisible(gc())
  }
  cv <- readRDS(cacheV)
  V$tissue <- cv$tissue
  V$vdes   <- cv$design
  if (!identical(colnames(V$tissue), tv$design$sample) || !all(as.character(V$vdes$diagnosis) == as.character(tv$design$diagnosis)))
    stop("Velmeshev tissue cache differs from the saved design of R/02")

  pp <- draw_planted(V$A, V$a64)
  V$planted     <- pp$planted
  V$pool_decile <- pp$pool_decile
  assign("VC", V, envir = .GlobalEnv)
  cat("Inputs loaded.\n")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------------------
# A6.4 the 500 planted genes
# ---------------------------------------------------------------------------------------------------------
draw_planted <- function(A, a64) {
  g3  <- sort(A$pooled$ensembl[A$pooled$k == 3L])
  bm  <- a64$res_main[g3, "baseMean"]
  dec <- cut(bm, breaks = unique(quantile(bm, probs = seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE)
  set.seed(20261023)
  out <- vector("list", 10)
  for (d in 1:10) {
    gd   <- g3[dec == d]
    pick <- sample(gd, 50)
    sgn  <- sample(rep(c(1, -1), 25))
    out[[d]] <- data.table(ensembl = pick, decile = d, direction = sgn)
  }
  list(planted = rbindlist(out), pool_decile = data.table(ensembl = g3, decile = as.integer(dec)))
}

# ---------------------------------------------------------------------------------------------------------
# A6.3 shuffled designs
# ---------------------------------------------------------------------------------------------------------
shuffle_one <- function(real_dx, sex, asd_label, ctl_label) {
  n  <- length(real_dx)
  nA <- sum(real_dx == asd_label)
  cells <- list(c(ctl_label, "F"), c(ctl_label, "M"), c(asd_label, "F"), c(asd_label, "M"))
  idx <- lapply(cells, function(cc) which(real_dx == cc[1] & sex == cc[2]))
  nc  <- lengths(idx)
  if (sum(nc) != n) stop("shuffle: samples outside the four cells")
  odd <- which(nc %% 2L == 1L)
  e   <- nA - sum(nc %/% 2L)
  if (e < 0 || e > length(odd)) stop("shuffle: e is not between 0 and the number of odd cells")
  to_asd <- odd[sample.int(length(odd), e)]
  grp <- rep(NA_character_, n)
  for (j in seq_along(idx)) {
    nj <- nc[j]
    if (nj == 0L) next
    perm <- idx[[j]][sample.int(nj)]
    h <- nj %/% 2L
    if (h > 0L) {
      grp[perm[seq_len(h)]]     <- asd_label
      grp[perm[h + seq_len(h)]] <- ctl_label
    }
    if (nj %% 2L == 1L) grp[perm[nj]] <- if (j %in% to_asd) asd_label else ctl_label
  }
  if (anyNA(grp) || sum(grp == asd_label) != nA) stop("shuffle: group sizes are wrong")
  grp
}

make_shuffle <- function(seed) {
  set.seed(seed)
  g64 <- shuffle_one(as.character(VC$cd64$diagnosis), as.character(VC$cd64$sex), "ASD", "CTL")
  md  <- VC$tc_meta[VC$indep, ]
  g28 <- shuffle_one(as.character(md$diagnosis), as.character(md$sex), "ASD", "CTL")
  gv  <- shuffle_one(as.character(VC$vdes$diagnosis), as.character(VC$vdes$sex), "ASD", "Control")
  list(seed = seed, g64 = g64, g28 = g28, gv = gv)
}

# ---------------------------------------------------------------------------------------------------------
# A6.1 and A6.5 planting
# ---------------------------------------------------------------------------------------------------------
plant_counts <- function(M, group, asd_label, cf, seed_thin) {
  z <- as.numeric(group == asd_label)
  set.seed(seed_thin)
  th  <- seqgendiff::thin_diff(mat = M, design_fixed = matrix(z, ncol = 1), coef_fixed = matrix(cf, ncol = 1))
  out <- th$mat
  dimnames(out) <- dimnames(M)
  out
}

# adds cf (one value per probe) to the log2 intensities of the shuffled ASD samples (columns of ex given by cols)
plant_array <- function(ex, probes, cols, cf) {
  ex2 <- ex
  ex2[probes, cols] <- ex2[probes, cols] + cf
  ex2
}

# ---------------------------------------------------------------------------------------------------------
# A6.2 the three refits (return one row per gene: ensembl, b, se, p, padj)
# ---------------------------------------------------------------------------------------------------------
fit_64 <- function(counts, group) {
  cd <- VC$cd64
  cd$diagnosis <- factor(group, levels = c("CTL", "ASD"))
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = cd, design = ~ diagnosis)
  keep <- rowSums(counts(dds) >= 10) >= 12
  dds <- dds[keep, ]
  dds$age_s <- as.numeric(scale(dds$age))
  dds$rin_s <- as.numeric(scale(dds$rin))
  design(dds) <- ~ sex + age_s + rin_s + diagnosis
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("diagnosis", "ASD", "CTL"), alpha = 0.05))
  data.table(ensembl = rownames(res), b = res$log2FoldChange, se = res$lfcSE, p = res$pvalue, padj = res$padj)
}

fit_vel <- function(counts, group) {
  cd <- VC$vdes
  cd$diagnosis <- factor(group, levels = c("Control", "ASD"))
  cd$age_s <- as.numeric(scale(cd$age))
  cd$rin_s <- as.numeric(scale(cd$rin))
  dv <- DESeqDataSetFromMatrix(round(counts), cd, ~ sex + age_s + rin_s + diagnosis)
  dv <- dv[rowSums(counts(dv) >= 10) >= 10, ]
  dv <- DESeq(dv, quiet = TRUE)
  rv <- as.data.frame(results(dv, contrast = c("diagnosis", "ASD", "Control")))
  data.table(ensembl = rownames(rv), b = rv$log2FoldChange, se = rv$lfcSE, p = rv$pvalue, padj = rv$padj)
}

# raw limma table of model B (all probes, same order as tt_B); group = shuffled or real labels of the 18 samples
fit_28_raw <- function(ex, group) {
  md <- VC$tc_meta[VC$indep, ]
  md$diagnosis <- factor(group, levels = c("CTL", "ASD"))
  design_B <- model.matrix(~ sex + diagnosis, data = md)
  fit <- eBayes(lmFit(ex[, VC$indep], design_B))
  topTable(fit, coef = "diagnosisASD", number = Inf, sort.by = "none")
}

fit_28 <- function(ex, group) {
  tt  <- fit_28_raw(ex, group)
  idx <- match(VC$probe_map$probe, rownames(tt))
  data.table(ensembl = VC$probe_map$ensembl, b = tt$logFC[idx], se = abs(tt$logFC[idx] / tt$t[idx]),
             p = tt$P.Value[idx], padj = tt$adj.P.Val[idx])
}

# ---------------------------------------------------------------------------------------------------------
# A6.7 labels and L1 pooling (the code of ASDeq R/03 sections 6 and 7)
# ---------------------------------------------------------------------------------------------------------
is_testable <- function(d) !is.na(d$b) & !is.na(d$se) & !is.na(d$p) & is.finite(d$se) & d$se > 0

label_cohort <- function(d) {      # d: testable rows of one cohort
  d <- copy(d)
  d[, `:=`(lo = b - Z90 * se, hi = b + Z90 * se)]
  d[, tost := pmax(pnorm((b - BOUND) / se), 1 - pnorm((b + BOUND) / se))]
  d[, q_tost := p.adjust(tost, "BH")]
  d[, is_changed := !is.na(padj) & padj < 0.05]
  d[, label_single := fifelse(is_changed, "Changed", fifelse(lo > -BOUND & hi < BOUND, "Equivalent", "Inconclusive"))]
  d[, label_atlas  := fifelse(is_changed, "Changed", fifelse(q_tost < 0.05, "Equivalent", "Inconclusive"))]
  d[, is_changed := NULL]
  d
}

pool_L1 <- function(co) {          # co: ensembl, cohort, b, se, label_single, label_atlas (testable, labelled rows of the cohorts)
  co <- copy(co[, .(ensembl, cohort, b, se, label_single, label_atlas)])
  co[, w := 1 / se^2]
  pl <- co[, {
    sw <- sum(w); bp <- sum(w * b) / sw
    .(k = .N, b_p = bp, se_p = sqrt(1 / sw), Q = sum(w * (b - bp)^2), cohorts = paste(cohort, collapse = "+"))
  }, by = ensembl]
  one <- co[, if (.N == 1L) .(label_single_1 = label_single, label_atlas_1 = label_atlas), by = ensembl]
  if (!all(c("label_single_1", "label_atlas_1") %in% names(one))) {
    one <- data.table(ensembl = character(), label_single_1 = character(), label_atlas_1 = character())
  }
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
  pl[, excl_log2 := NULL]
  pl
}

# ---------------------------------------------------------------------------------------------------------
# One complete run (A6.7). level: "none" (V4 shuffles), "strong", "weak" (V2) or "bound" (V3)
# ---------------------------------------------------------------------------------------------------------
run_one <- function(tag, seed, level = c("none", "strong", "weak", "bound")) {
  level <- match.arg(level)
  file <- res_path("validation", "runs", paste0(tag, ".rds"))
  if (file.exists(file)) { cat(sprintf("%-10s already done, skipped\n", tag)); return(invisible(NULL)) }
  t0 <- Sys.time()
  sh <- make_shuffle(seed)
  PL <- VC$planted
  if (level == "none") {
    M64 <- VC$cnt64; Mv <- VC$tissue; ex <- VC$ex_tc
  } else {
    L  <- LEVELS[[level]]
    cf <- L$size * PL$direction
    cf64 <- numeric(nrow(VC$cnt64)); cf64[match(PL$ensembl, rownames(VC$cnt64))] <- cf
    cfv  <- numeric(nrow(VC$tissue)); cfv[match(PL$ensembl, rownames(VC$tissue))] <- cf
    M64 <- plant_counts(VC$cnt64,  sh$g64, "ASD", cf64, seed + 1000L * L$code + 100L * 1L)
    Mv  <- plant_counts(VC$tissue, sh$gv,  "ASD", cfv,  seed + 1000L * L$code + 100L * 2L)
    probes <- VC$probe_map$probe[match(PL$ensembl, VC$probe_map$ensembl)]
    cols   <- which(VC$indep)[sh$g28 == "ASD"]
    ex <- plant_array(VC$ex_tc, probes, cols, cf)
  }
  tm <- numeric(3)
  s <- Sys.time(); f64 <- fit_64(M64, sh$g64);  tm[1] <- as.numeric(difftime(Sys.time(), s, units = "secs"))
  s <- Sys.time(); f28 <- fit_28(ex, sh$g28);   tm[2] <- as.numeric(difftime(Sys.time(), s, units = "secs"))
  s <- Sys.time(); fv  <- fit_vel(Mv, sh$gv);   tm[3] <- as.numeric(difftime(Sys.time(), s, units = "secs"))
  rm(M64, Mv, ex); invisible(gc())
  fits <- list(GSE64018 = f64, GSE28521_B = f28, Velmeshev_tissue = fv)
  p_nonNA <- lapply(fits, function(f) f$p[!is.na(f$p)])
  co <- rbindlist(lapply(names(fits), function(n) {
    f <- fits[[n]]
    f <- f[is_testable(f)]
    x <- label_cohort(f)
    x[, cohort := n]
    x
  }))
  pl <- pool_L1(co)
  pl[, planted := ensembl %in% PL$ensembl]
  pl[, direction := PL$direction[match(ensembl, PL$ensembl)]]
  pl[, decile := VC$pool_decile$decile[match(ensembl, VC$pool_decile$ensembl)]]
  out <- list(tag = tag, seed = seed, level = level, pooled = pl, cohort = co, p_nonNA = p_nonNA,
              n_rows = vapply(fits, nrow, integer(1)), design = sh, secs_fits = tm,
              made_on = format(Sys.time(), "%Y-%m-%d %H:%M"))
  saveRDS(out, file)
  cat(sprintf("%-10s done in %.1f min (GSE64018 %.0f s, GSE28521 %.0f s, Velmeshev %.0f s) | genes pooled k>=2: %d | Changed %d\n",
              tag, as.numeric(difftime(Sys.time(), t0, units = "mins")), tm[1], tm[2], tm[3],
              sum(pl$k >= 2L), sum(pl$k >= 2L & pl$label_single == "Changed")))
  invisible(NULL)
}
# ---- END OF FUNCTIONS (R/08) ----
