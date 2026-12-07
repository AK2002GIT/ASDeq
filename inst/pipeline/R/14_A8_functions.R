# R/14_A8_functions.R
# ASDeq, chat T-3b (24 Oct 2026). Amendment 8 of docs/prespecification.md: the shuffle-calibrated Changed rule (A8.2) and
# the self-checks of A8.4 (i), (ii) and (iv). Check (iii) needs the 200 reference runs and is done in R/15.
# Sourcing this file (1) defines the functions and (2) runs the self-checks once (log results/logs/14_A8_selfchecks.txt).
# Later scripts set A8_SKIP_CHECKS <- TRUE before sourcing it, so the checks are not repeated.
# Nothing here refits a model or reads a data set: the checks use made-up numbers only.
# Run from the ASDeq folder:  source("R/14_A8_functions.R")
#   a8_check_r08()            stops if R/08 is not the file named in Amendment 8 (md5)
#   a8_make_ref(p_list)       one reference: the P values of the reference runs of one reading
#   a8_q_sam(p, ref)          q_SAM of A8.2 for one reading of one data set
#   a8_label(...)             the labels of 2.1 and 2.2, with the A8 Changed
#   a8_relabel(co, pl, refs)  relabels the cohort and pooled tables of one run (or the atlas L1 tables)
#   a8_relabel_run(r, refs)   the same for one saved run object of R/08
#   a8_build_refs()           reads the 200 REF runs once and caches the four references (used from R/15 on)

if (!exists("res_path")) source("settings.R")
suppressPackageStartupMessages(library(data.table))

A8 <- list(R08_MD5    = "009d5386b6c28ca71696cdf57de9248d",   # md5 of R/08 on 24 Oct 2026 (A8.1)
           REF_SEEDS  = 1001:1200,
           ALPHA      = 0.05,
           BOUND      = 0.263,
           READINGS   = c("pooled", "GSE64018", "GSE28521_B", "Velmeshev_tissue"),
           TEST_SEEDS = c(1:100, 101:105, 201:240))

a8_check_r08 <- function() {
  now  <- unname(tools::md5sum("R/08_validation_functions.R"))
  same <- identical(now, A8$R08_MD5)
  cat("md5 of R/08:", now, if (same) "(same as in Amendment 8)" else "(DIFFERENT from Amendment 8)", "\n")
  if (!same) stop("R/08 has changed since Amendment 8; the work stops (A8.1)")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------------------
# A8.2 the rule
# ---------------------------------------------------------------------------------------------------------
# p_list: one numeric vector of P values per reference run (NA removed here). Weight of each P = 1 / m_j.
a8_make_ref <- function(p_list) {
  p_list <- lapply(p_list, function(x) as.numeric(x[!is.na(x)]))
  m_j <- lengths(p_list)
  if (length(p_list) == 0L || any(m_j == 0L)) stop("A8: a reference run has no P value")
  p_all <- unlist(p_list, use.names = FALSE)
  w_all <- rep(1 / m_j, m_j)
  o <- order(p_all)
  list(p = p_all[o], cw = cumsum(w_all[o]), n_ref = length(p_list), m_j = m_j)
}

# Vbar(t) = (1 / n_ref) x sum_j [#P_j <= t] x m / m_j ; R(t) = #P <= t ; FDRhat = min(1, Vbar / R) ;
# q_SAM(i) = smallest FDRhat(p_l) over p_l >= p_i. NA P values stay NA and do not count in m.
a8_q_sam <- function(p, ref) {
  q  <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (!any(ok)) return(q)
  x <- as.numeric(p[ok]); m <- length(x)
  i_ref <- findInterval(x, ref$p)                          # number of reference P <= t (all runs together)
  vbar  <- (m / ref$n_ref) * c(0, ref$cw)[i_ref + 1L]
  r_t   <- findInterval(x, sort(x))                        # number of P <= t in this reading
  fdr   <- pmin(1, vbar / r_t)
  o  <- order(x, decreasing = TRUE)
  qq <- numeric(m); qq[o] <- cummin(fdr[o])
  q[ok] <- qq
  q
}

# the label expressions of R/08 (label_cohort, pool_L1), with the A8 Changed in place of the BH Changed
a8_label <- function(is_changed, lo, hi, q_tost) {
  B <- A8$BOUND
  list(single = fifelse(is_changed, "Changed", fifelse(lo > -B & hi < B, "Equivalent", "Inconclusive")),
       atlas  = fifelse(is_changed, "Changed", fifelse(q_tost < 0.05, "Equivalent", "Inconclusive")))
}

a8_relabel <- function(co, pl, refs) {
  need_co <- c("ensembl", "cohort", "p", "padj", "lo", "hi", "q_tost", "label_single", "label_atlas")
  need_pl <- c("ensembl", "k", "p", "q", "lo", "hi", "q_tost", "label_single", "label_atlas")
  if (!all(need_co %in% names(co)) || !all(need_pl %in% names(pl))) stop("a8_relabel: a column is missing")
  if (!all(A8$READINGS %in% names(refs))) stop("a8_relabel: a reference is missing")
  co <- copy(as.data.table(co)); pl <- copy(as.data.table(pl))
  # the three cohort readings
  co[, q_sam := NA_real_]
  for (n in setdiff(A8$READINGS, "pooled")) {
    i <- which(co$cohort == n)
    if (length(i)) set(co, i, "q_sam", a8_q_sam(co$p[i], refs[[n]]))
  }
  co[, changed_BH := !is.na(padj) & padj < A8$ALPHA]
  co[, changed_A8 := !is.na(q_sam) & q_sam < A8$ALPHA & !is.na(padj)]      # padj NA cannot be Changed (rule 2.1)
  lc <- a8_label(co$changed_A8, co$lo, co$hi, co$q_tost)
  co[, `:=`(label_single_BH = label_single, label_atlas_BH = label_atlas)]
  co[, `:=`(label_single = lc$single, label_atlas = lc$atlas)]
  # the pooled reading, k >= 2
  pl[, `:=`(label_single_BH = label_single, label_atlas_BH = label_atlas, q_sam = NA_real_, changed_BH = NA, changed_A8 = NA)]
  i2 <- which(pl$k >= 2L)
  if (length(i2)) {
    set(pl, i2, "q_sam", a8_q_sam(pl$p[i2], refs[["pooled"]]))
    set(pl, i2, "changed_BH", !is.na(pl$q[i2]) & pl$q[i2] < A8$ALPHA)
    set(pl, i2, "changed_A8", !is.na(pl$q_sam[i2]) & pl$q_sam[i2] < A8$ALPHA)
    lp <- a8_label(pl$changed_A8[i2], pl$lo[i2], pl$hi[i2], pl$q_tost[i2])
    set(pl, i2, "label_single", lp$single); set(pl, i2, "label_atlas", lp$atlas)
  }
  # k = 1: the label of the one cohort (A8.2)
  i1 <- which(pl$k == 1L)
  if (length(i1)) {
    if (anyDuplicated(co$ensembl[co$ensembl %in% pl$ensembl[i1]])) stop("a8_relabel: a k = 1 gene has more than one cohort row")
    j <- match(pl$ensembl[i1], co$ensembl)
    if (anyNA(j)) stop("a8_relabel: a k = 1 gene has no cohort row")
    if (!identical(pl$label_single_BH[i1], co$label_single_BH[j]) || !identical(pl$label_atlas_BH[i1], co$label_atlas_BH[j]))
      stop("a8_relabel: the old k = 1 labels differ from the old cohort labels")
    set(pl, i1, "label_single", co$label_single[j]); set(pl, i1, "label_atlas", co$label_atlas[j])
    set(pl, i1, "changed_BH", co$changed_BH[j]);     set(pl, i1, "changed_A8", co$changed_A8[j])
    set(pl, i1, "q_sam", co$q_sam[j])
  }
  list(cohort = co, pooled = pl)
}

a8_relabel_run <- function(r, refs) {
  x <- a8_relabel(r$cohort, r$pooled, refs)
  r$cohort <- x$cohort; r$pooled <- x$pooled; r$a8 <- TRUE
  r
}

# ---------------------------------------------------------------------------------------------------------
# A8.1 the reference set (the 200 REF runs are made by R/15 with run_one of R/08)
# ---------------------------------------------------------------------------------------------------------
a8_ref_file <- function() res_path("validation", "A8_reference_P.rds")

a8_build_refs <- function() {
  f <- a8_ref_file()
  if (file.exists(f)) return(readRDS(f))
  tags  <- sprintf("REF_%d", A8$REF_SEEDS)
  files <- res_path("validation", "runs", paste0(tags, ".rds"))
  miss  <- tags[!file.exists(files)]
  if (length(miss)) stop("A8: ", length(miss), " reference runs are missing (first: ", miss[1], ")")
  pl <- setNames(lapply(A8$READINGS, function(n) vector("list", length(tags))), A8$READINGS)
  info <- vector("list", length(tags))
  cat("Reading the 200 reference runs ...\n")
  for (i in seq_along(tags)) {
    r <- readRDS(files[i])
    if (as.integer(r$seed) != A8$REF_SEEDS[i] || r$level != "none") stop("A8: ", tags[i], " has a wrong seed or level")
    s2 <- r$pooled[k >= 2L]
    pl$pooled[[i]] <- s2$p
    for (n in A8$READINGS[-1]) pl[[n]][[i]] <- r$cohort[cohort == n]$p
    info[[i]] <- data.table(tag = tags[i], pooled_k2 = nrow(s2),
                            n_GSE64018 = sum(r$cohort$cohort == "GSE64018"), n_GSE28521_B = sum(r$cohort$cohort == "GSE28521_B"),
                            n_Velmeshev = sum(r$cohort$cohort == "Velmeshev_tissue"),
                            asd_64 = sum(r$design$g64 == "ASD"), n_64 = length(r$design$g64),
                            asd_28 = sum(r$design$g28 == "ASD"), n_28 = length(r$design$g28),
                            asd_v = sum(r$design$gv == "ASD"), n_v = length(r$design$gv))
    if (i %% 50L == 0L) cat("  ", i, "of 200\n")
  }
  out <- list(refs = lapply(pl, a8_make_ref), info = rbindlist(info), made_on = format(Sys.time(), "%Y-%m-%d %H:%M"))
  saveRDS(out, f)
  out
}

# ---------------------------------------------------------------------------------------------------------
# A8.4 self-checks (i), (ii), (iv); made-up numbers only
# ---------------------------------------------------------------------------------------------------------
a8_selfchecks <- function() {
  a8_check_r08()
  res <- list()

  cat("\n==== (i) made-up example: 10 genes, 3 reference runs, q_SAM worked out by hand ====\n")
  p   <- c(1e-5, 2e-5, 5e-5, 0.001, 0.004, 0.01, 0.02, 0.05, 0.5, 0.5)
  ref <- a8_make_ref(list(c(0.0003, 0.03, 0.3, 0.6, 0.8), c(0.002, 0.04, 0.4, 0.7, NA), c(0.0002, 0.006, 0.06, 0.5, 0.95)))
  q_hand <- c(0, 0, 0, 1/3, 17/42, 17/42, 17/42, 13/24, 43/60, 43/60)
  q <- a8_q_sam(p, ref)
  print(data.table(gene = 1:10, p = p, q_SAM = round(q, 6), by_hand = round(q_hand, 6)), row.names = FALSE)
  res$i_q_by_hand  <- isTRUE(all.equal(q, q_hand, tolerance = 1e-12))
  q_na <- a8_q_sam(c(p[1:3], NA, p[4:10]), ref)
  res$i_NA_kept    <- isTRUE(all.equal(q_na, c(q_hand[1:3], NA, q_hand[4:10]), tolerance = 1e-12))

  co <- data.table(ensembl = paste0("g", 1:11), cohort = c(rep("GSE64018", 10), "Velmeshev_tissue"),
                   b  = c(0.5, 0.05, -0.5, 0.3, 0, rep(0.1, 5), 0.5),
                   se = c(0.1, 0.05, 0.1, 0.1, 0.1, rep(0.2, 5), 0.1),
                   p = c(p, 0.3), padj = c(0.01, NA, 0.01, rep(0.5, 8)),
                   q_tost = c(0.9, 0.01, 0.9, 0.6, 0.2, rep(0.5, 5), 0.9),
                   label_single = "old", label_atlas = "old")
  co[, `:=`(lo = b - 1.645 * se, hi = b + 1.645 * se)]
  pl <- data.table(ensembl = co$ensembl, k = c(rep(2L, 10), 1L), p = c(p, 0.3), q = 0.5,
                   lo = co$lo, hi = co$hi, q_tost = co$q_tost, label_single = "old", label_atlas = "old")
  refs <- list(pooled = ref, GSE64018 = ref, GSE28521_B = ref, Velmeshev_tissue = a8_make_ref(list(c(0.1, 0.5, 0.9))))
  x <- a8_relabel(co, pl, refs)
  C <- "Changed"; E <- "Equivalent"; I <- "Inconclusive"
  exp_co_single <- c(C, E, C, I, E, I, I, I, I, I, I);  exp_co_atlas <- c(C, E, C, I, I, I, I, I, I, I, I)
  exp_pl_single <- c(C, C, C, I, E, I, I, I, I, I, I);  exp_pl_atlas <- c(C, C, C, I, I, I, I, I, I, I, I)
  print(data.table(gene = co$ensembl, padj = co$padj, cohort_single = x$cohort$label_single, cohort_atlas = x$cohort$label_atlas,
                   pooled_k = pl$k, pooled_single = x$pooled$label_single, pooled_atlas = x$pooled$label_atlas), row.names = FALSE)
  res$i_labels_by_hand <- identical(x$cohort$label_single, exp_co_single) && identical(x$cohort$label_atlas, exp_co_atlas) &&
                          identical(x$pooled$label_single, exp_pl_single) && identical(x$pooled$label_atlas, exp_pl_atlas)
  res$i_old_labels_kept <- all(x$cohort$label_single_BH == "old") && all(x$pooled$label_atlas_BH == "old")
  res$i_changed_BH      <- identical(x$cohort$changed_BH, c(TRUE, FALSE, TRUE, rep(FALSE, 8))) &&
                           identical(x$pooled$changed_BH, rep(FALSE, 11))

  cat("\n==== (ii) same output twice, and the same labels when the gene order is shuffled ====\n")
  set.seed(20261024)
  pr <- runif(5000)^3
  rr <- a8_make_ref(lapply(1:20, function(j) runif(4000 + 50 * j)))
  q1 <- a8_q_sam(pr, rr); q2 <- a8_q_sam(pr, rr)
  o  <- sample.int(5000)
  q3 <- a8_q_sam(pr[o], rr)[order(o)]
  cat("made-up random example: 5,000 genes, 20 reference runs;", sum(q1 < 0.05), "genes Changed\n")
  same_dt <- function(a, b) identical(names(a), names(b)) && nrow(a) == nrow(b) && all(mapply(identical, a, b))
  x_again <- a8_relabel(co, pl, refs)
  res$ii_identical_twice   <- identical(q1, q2) && same_dt(x_again$cohort, x$cohort) && same_dt(x_again$pooled, x$pooled)
  res$ii_order_q_and_label <- isTRUE(all.equal(q3, q1, tolerance = 1e-14)) && identical(q3 < 0.05, q1 < 0.05)
  o2 <- sample.int(11)
  x2 <- a8_relabel(co[o2], pl[o2], refs)
  res$ii_order_relabel <- identical(x2$cohort[order(ensembl)]$label_single, x$cohort[order(ensembl)]$label_single) &&
                          identical(x2$pooled[order(ensembl)]$label_atlas,  x$pooled[order(ensembl)]$label_atlas)

  cat("\n==== (iv) no reference seed is a test seed (also the planting seeds of V2 and V3, A6.1) ====\n")
  thin  <- as.vector(outer(201:240, as.vector(outer(1000L * 1:3, 100L * 1:2, "+")), "+"))
  clash <- intersect(A8$REF_SEEDS, c(A8$TEST_SEEDS, thin))
  cat("reference seeds 1001 to 1200; test seeds 1 to 100, 101 to 105, 201 to 240; planting seeds", min(thin), "to", max(thin),
      "| shared seeds:", length(clash), "\n")
  res$iv_no_shared_seed <- length(clash) == 0L
  cat("REF runs already on disk:", sum(file.exists(res_path("validation", "runs", sprintf("REF_%d.rds", A8$REF_SEEDS)))), "(0 expected now)\n")

  vd <- data.table(check = names(res), pass = unlist(res))
  cat("\n==== Self-checks of Amendment 8 (A8.4 (i), (ii), (iv)) ====\n"); print(vd, row.names = FALSE)
  fwrite(vd, res_path("validation", "A8_selfchecks.csv"))
  if (!all(vd$pass)) stop("A8 self-check failed; the work stops (A8.4)")
  cat("All self-checks passed.\n")
  invisible(TRUE)
}

if (!exists("A8_SKIP_CHECKS") || !isTRUE(A8_SKIP_CHECKS)) with_log("14_A8_selfchecks", a8_selfchecks())
# ---- END OF R/14 ----
