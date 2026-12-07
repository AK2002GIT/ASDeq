# The array-scale check: Amendment 12 (A12.3) of the research record, the label of ASDeq since A12.4 (b), with the side
# readings and user bounds of Amendment 13 (A13.8 to A13.10; research_record/docs/prespecification.md).
# GSE28521 is a microarray whose fold changes are about one third of the RNA-seq ones (platform slope c0 = 0.334). For a row that
# includes GSE28521 model B, the array's b and SE are divided by c0 and the row is computed again. Equivalent is kept only if it
# holds on both scales; otherwise the row becomes Inconclusive. Changed (screening) and rows without GSE28521 are not touched. The
# smallest excludable change of such a row is the larger of the two values. Internal functions; no data are read here.

ASDEQ_ARRAY <- "GSE28521_B"
ASDEQ_L1_COHORTS <- c("GSE64018", "GSE28521_B", "Velmeshev_tissue")   # order of the research script R/03

# c0: the platform slope of the atlas (research script R/02, platform_check.rds)
asdeq_c0 <- function(platform) {
  c0 <- platform$slope
  if (!is.numeric(c0) || length(c0) != 1L || !is.finite(c0) || c0 <= 0)
    stop("The platform slope (c0) of the atlas is missing or not a positive number.", call. = FALSE)
  c0
}

# fixed-effect pool by gene (rule 3.4); one row per gene, in the order of first appearance
asdeq_pool_by <- function(id, b, se) {
  g <- factor(id, levels = unique(id))
  w <- 1 / se^2
  sw  <- as.vector(rowsum(w, g, reorder = FALSE))
  swb <- as.vector(rowsum(w * b, g, reorder = FALSE))
  k   <- as.vector(rowsum(rep(1L, length(id)), g, reorder = FALSE))
  bp <- swb / sw; sp <- sqrt(1 / sw)
  data.frame(ensembl = levels(g), k = as.integer(k), b = bp, se = sp,
             lo = bp - ASDEQ$z90 * sp, hi = bp + ASDEQ$z90 * sp, stringsAsFactors = FALSE)
}

# 90% interval strictly inside the bound (rule 2.2); a missing value is not inside
asdeq_inside <- function(lo, hi, bound) !is.na(lo) & !is.na(hi) & lo > -bound & hi < bound

# the fallback label: an Equivalent of a row with GSE28521 stays Equivalent only if it also holds on the rescaled values
asdeq_fb_label <- function(main, eq_resc, has28) {
  out <- main
  i <- has28 & main %in% "Equivalent" & !(eq_resc %in% TRUE)
  out[i] <- "Inconclusive"
  out
}

# smallest excludable change (log2) of the fallback: the larger of the main and the rescaled value for rows with GSE28521
asdeq_fb_excl <- function(b, se, b_resc, se_resc, has28) {
  e <- abs(b) + ASDEQ$z90 * se
  er <- abs(b_resc) + ASDEQ$z90 * se_resc
  ifelse(has28 & !is.na(er), pmax(e, er), e)
}

# the bound-free rescaled values of the four tables (A12.3, A13.8, A13.9). co holds the testable cohort rows.
asdeq_fb_rescale <- function(co, pl, loo, re, c0, refit_re = TRUE) {
  is28 <- co$cohort == ASDEQ_ARRAY
  bR <- ifelse(is28, co$b / c0, co$b)
  sR <- ifelse(is28, co$se / c0, co$se)
  cohort <- data.frame(b_resc = ifelse(is28, bR, NA_real_), se_resc = ifelse(is28, sR, NA_real_))
  cohort$lo_resc <- cohort$b_resc - ASDEQ$z90 * cohort$se_resc
  cohort$hi_resc <- cohort$b_resc + ASDEQ$z90 * cohort$se_resc

  pp <- asdeq_pool_by(co$ensembl, bR, sR)
  m <- match(pl$ensembl, pp$ensembl)
  if (anyNA(m)) stop("Array-scale check: a pooled gene has no cohort row.", call. = FALSE)
  if (any(pp$k[m] != pl$k)) stop("Array-scale check: the number of cohorts differs from the pooled table.", call. = FALSE)
  pooled <- data.frame(has_GSE28521 = pl$ensembl %in% co$ensembl[is28], b_p_resc = pp$b[m], se_p_resc = pp$se[m],
                       lo_resc = pp$lo[m], hi_resc = pp$hi[m])

  na_n <- function(n) rep(NA_real_, n)
  lr <- data.frame(b_p_resc = na_n(nrow(loo)), se_p_resc = na_n(nrow(loo)), lo_resc = na_n(nrow(loo)), hi_resc = na_n(nrow(loo)))
  for (om in setdiff(unique(loo$omitted), ASDEQ_ARRAY)) {
    i <- which(loo$omitted == om)
    keep <- co$cohort != om & co$ensembl %in% loo$ensembl[i]
    q <- asdeq_pool_by(co$ensembl[keep], bR[keep], sR[keep])
    j <- match(loo$ensembl[i], q$ensembl)
    if (anyNA(j) || any(q$k[j] != 2L)) stop("Array-scale check: a leave-one-out gene does not have two remaining cohorts.", call. = FALSE)
    lr$b_p_resc[i] <- q$b[j]; lr$se_p_resc[i] <- q$se[j]; lr$lo_resc[i] <- q$lo[j]; lr$hi_resc[i] <- q$hi[j]
  }

  rr <- data.frame(b_re_resc = na_n(nrow(re)), se_re_resc = na_n(nrow(re)), lo_re_resc = na_n(nrow(re)), hi_re_resc = na_n(nrow(re)))
  if (refit_re && nrow(re)) {
    ix <- split(seq_along(co$ensembl), co$ensembl)[re$ensembl]
    if (any(lengths(ix) != 3L)) stop("Array-scale check: a random-effects gene does not have three cohort rows.", call. = FALSE)
    fit <- vapply(ix, function(j) {
      j <- j[match(ASDEQ_L1_COHORTS, co$cohort[j])]
      r <- tryCatch(suppressWarnings(metafor::rma(yi = bR[j], sei = sR[j], method = "REML", test = "knha", level = 90)),
                    error = function(e) NULL)
      if (is.null(r)) rep(NA_real_, 4) else c(as.numeric(r$beta), r$se, r$ci.lb, r$ci.ub)
    }, numeric(4))
    fit <- matrix(fit, nrow = 4L)                 # 4 rows (estimate, SE, CI low, CI high), one column per gene
    rr$b_re_resc <- fit[1L, ]; rr$se_re_resc <- fit[2L, ]; rr$lo_re_resc <- fit[3L, ]; rr$hi_re_resc <- fit[4L, ]
  }
  list(cohort = cohort, pooled = pooled, loo = lr, re = rr, c0 = c0)
}

# the rescaled atlas-wide q at one bound: BH over all GSE28521 cohort rows, and over the k >= 2 rows of the rescaled pool;
# a k = 1 pooled row with GSE28521 takes the q of its cohort row (A12.3, A13.10)
asdeq_fb_q <- function(co, pl, bound) {
  is28 <- co$cohort == ASDEQ_ARRAY
  cq <- rep(NA_real_, nrow(co))
  cq[is28] <- p.adjust(asdeq_tost(co$b_resc[is28], co$se_resc[is28], bound), "BH")
  pq <- rep(NA_real_, nrow(pl))
  i2 <- which(pl$k >= 2L)
  pq[i2] <- p.adjust(asdeq_tost(pl$b_p_resc[i2], pl$se_p_resc[i2], bound), "BH")
  i1 <- which(pl$k == 1L & pl$has_GSE28521)
  pq[i1] <- cq[is28][match(pl$ensembl[i1], co$ensembl[is28])]
  list(cohort = cq, pooled = pq)
}

# applies the check to the tables at the default bound and stores the result (data version 2, stored as L1-2). Input: the tables with the
# main (A8) labels in label_single and label_atlas. Output: the same tables with the main values kept as *_main.
asdeq_apply_fallback <- function(l1, refit_re = TRUE) {
  B <- ASDEQ$bound
  co <- as.data.frame(l1$cohort, stringsAsFactors = FALSE); pl <- as.data.frame(l1$pooled, stringsAsFactors = FALSE)
  loo <- as.data.frame(l1$loo, stringsAsFactors = FALSE); re <- as.data.frame(l1$re, stringsAsFactors = FALSE)
  if ("label_single_main" %in% names(pl)) stop("The array-scale check was already applied to these tables.", call. = FALSE)
  need <- list(cohort = c("ensembl", "cohort", "b", "se", "label_single", "label_atlas"),
               pooled = c("ensembl", "k", "b_p", "se_p", "label_single", "label_atlas", "smallest_fold"),
               loo = c("ensembl", "omitted", "label_single"), re = c("ensembl", "label_single"))
  tabs <- list(cohort = co, pooled = pl, loo = loo, re = re)
  for (nm in names(need)) {
    miss <- setdiff(need[[nm]], names(tabs[[nm]]))
    if (length(miss)) stop("Array-scale check: the ", nm, " table has no column ", paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  rs <- asdeq_fb_rescale(co, pl, loo, re, asdeq_c0(l1$platform), refit_re)
  is28 <- co$cohort == ASDEQ_ARRAY

  co$label_single_main <- co$label_single; co$label_atlas_main <- co$label_atlas
  co <- cbind(co, rs$cohort)
  pl$label_single_main <- pl$label_single; pl$label_atlas_main <- pl$label_atlas; pl$smallest_fold_main <- pl$smallest_fold
  pl <- cbind(pl, rs$pooled)
  q <- asdeq_fb_q(co, pl, B)
  co$tost_resc <- ifelse(is28, asdeq_tost(co$b_resc, co$se_resc, B), NA_real_)
  co$q_tost_resc <- q$cohort
  co$label_single <- asdeq_fb_label(co$label_single_main, asdeq_inside(co$lo_resc, co$hi_resc, B), is28)
  co$label_atlas  <- asdeq_fb_label(co$label_atlas_main, q$cohort < ASDEQ$alpha, is28)

  pl$tost_resc <- ifelse(pl$k >= 2L, asdeq_tost(pl$b_p_resc, pl$se_p_resc, B), NA_real_)
  pl$q_tost_resc <- q$pooled
  pl$label_single <- asdeq_fb_label(pl$label_single_main, asdeq_inside(pl$lo_resc, pl$hi_resc, B), pl$has_GSE28521)
  pl$label_atlas  <- asdeq_fb_label(pl$label_atlas_main, q$pooled < ASDEQ$alpha, pl$has_GSE28521)
  ex <- asdeq_fb_excl(pl$b_p, pl$se_p, pl$b_p_resc, pl$se_p_resc, pl$has_GSE28521)
  pl$smallest_fold <- ifelse(pl$has_GSE28521, 2^ex, pl$smallest_fold_main)
  if ("rules_out_1.2" %in% names(pl)) pl$`rules_out_1.2` <- ifelse(pl$has_GSE28521, ex < B, pl$`rules_out_1.2`)

  loo$label_single_main <- loo$label_single
  loo <- cbind(loo, rs$loo)
  loo$label_single <- asdeq_fb_label(loo$label_single_main, asdeq_inside(loo$lo_resc, loo$hi_resc, B), loo$omitted != ASDEQ_ARRAY)
  re$label_single_main <- re$label_single
  re <- cbind(re, rs$re)
  re$label_single <- asdeq_fb_label(re$label_single_main, asdeq_inside(re$lo_re_resc, re$hi_re_resc, B), rep(TRUE, nrow(re)))

  dt <- data.table::as.data.table
  l1$cohort <- dt(co); l1$pooled <- dt(pl); l1$loo <- dt(loo); l1$re <- dt(re)
  l1$meta$fallback <- list(rule = "array-scale check, Amendment 12 (A12.3) and Amendment 13 (A13.8 to A13.10)", c0 = rs$c0,
                           bound_log2 = B, random_effects_refitted = refit_re)
  l1
}
