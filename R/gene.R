# asdeq_gene(): look up one gene in the pooled bulk cortex atlas ( GSE64018, GSE28521 model B, Velmeshev 2019 tissue level).
# Uses only the data file inside the package. The stored labels are read as they are; with a user bound, Equivalent and
# Inconclusive and the smallest-excludable-change flag are recomputed, with the array-scale check (R/fallback.R) applied after
# the main rule. Changed (screening) does not depend on the bound.

#' Look up one gene in the ASDeq atlas (pooled bulk cortex)
#'
#' Returns, for one gene, the estimate and 90% interval in each of the three bulk cohorts and in the pooled reading, the
#' label (Changed (screening), Equivalent, Inconclusive or Not testable) in the single-gene and atlas-wide readings, the
#' smallest fold change the data can rule out, the leave-one-cohort-out and random-effects readings, and the fixed
#' display texts that must be read with the labels.
#'
#' Every row that includes the microarray cohort GSE28521 carries the array-scale check: the array's estimate and standard
#' error are divided by the platform slope (0.334), the row is computed again, and Equivalent is kept only if it holds on both
#' scales. The smallest excludable change of such a row is the larger of the two values. The labels before the check are
#' returned beside the result (columns ending in `_main`) and are not the result.
#'
#' @param gene One gene: a symbol (it must match exactly one GENCODE v40 gene name) or an Ensembl gene ID (a version
#'   suffix is allowed).
#' @param bound Optional equivalence bound as a fold change above 1, for example `1.5`. The default (`NULL`) is
#'   0.263 log2 (about 1.2-fold), which you can change. The label Changed (screening) does not depend on the bound.
#' @return An object of class `asdeq_gene`: a list with `query`, `cohorts`, `pooled`, `loo`, `re` and `texts`.
#' @export
asdeq_gene <- function(gene, bound = NULL) {
  m  <- asdeq_match_gene(gene, asdeq_l1())
  bl <- asdeq_bound_log2(bound)
  res <- asdeq_gene_core(m$ensembl, bl, use_stored = is.null(bound))
  res$query <- list(input = gene, ensembl = m$ensembl, symbol = m$symbol,
                    bound_log2 = bl, bound_fold = 2^bl, default = is.null(bound))
  res$texts <- asdeq_gene_texts(res$cohorts, res$pooled, res$loo, res$re)
  class(res) <- "asdeq_gene"
  res
}

# one symbol or Ensembl ID -> Ensembl ID and symbol (rule 1.2: a symbol is used only when it matches exactly one gene)
# Some Ensembl IDs of the results tables (1,146 of 28,002) are not in GENCODE v40, so they have no gene name here; they are
# still found by their Ensembl ID, with symbol NA.
asdeq_match_gene <- function(gene, l1) {
  genes <- l1$genes
  if (!is.character(gene) || length(gene) != 1L || is.na(gene) || !nzchar(trimws(gene)))
    stop("`gene` must be one gene symbol or one Ensembl gene ID.", call. = FALSE)
  g <- trimws(gene)
  if (grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", g)) {
    id <- sub("\\..*$", "", g)
    i <- match(id, genes$ensembl)
    if (!is.na(i)) return(list(ensembl = id, symbol = genes$symbol[i]))
    if (id %in% l1$pooled$ensembl || id %in% l1$cohort$ensembl) return(list(ensembl = id, symbol = NA_character_))
    stop("Ensembl ID ", id, " was not found in GENCODE v40 or in the results tables.", call. = FALSE)
  }
  hit <- which(genes$symbol == g)
  if (length(hit) == 0L) hit <- which(toupper(genes$symbol) == toupper(g))
  if (length(hit) == 0L) stop("Symbol '", g, "' was not found among the GENCODE v40 gene names.", call. = FALSE)
  if (length(hit) > 1L)
    stop("Symbol '", g, "' belongs to more than one GENCODE v40 gene (not uniquely matched, NT2). Use an Ensembl ID.", call. = FALSE)
  list(ensembl = genes$ensembl[hit], symbol = genes$symbol[hit])
}

# atlas-wide TOST q for every row of the cohort table and of the pooled table at one bound, main and rescaled (array-scale
# check, A13.10), cached
asdeq_l1_q <- function(bound_log2) {
  key <- format(bound_log2, digits = 15)
  qs <- .asdeq_env$q
  if (is.null(qs)) qs <- list()
  if (is.null(qs[[key]])) {
    l1 <- asdeq_l1(); co <- l1$cohort; pl <- l1$pooled
    cq <- rep(NA_real_, nrow(co))
    for (cn in unique(co$cohort)) {
      i <- which(co$cohort == cn)
      cq[i] <- asdeq_atlas_q(co$b[i], co$se[i], bound_log2)
    }
    pq <- rep(NA_real_, nrow(pl))
    i <- which(pl$k >= 2L)
    pq[i] <- asdeq_atlas_q(pl$b_p[i], pl$se_p[i], bound_log2)
    fq <- asdeq_fb_q(co, pl, bound_log2)
    qs[[key]] <- list(cohort = cq, pooled = pq, cohort_resc = fq$cohort, pooled_resc = fq$pooled)
    .asdeq_env$q <- qs
  }
  .asdeq_env$q[[key]]
}

# the tables of one gene. use_stored = TRUE reads the stored labels; FALSE recomputes Equivalent and Inconclusive at bound_log2,
# first by the main rule and then with the array-scale check (A12.3, A13.8 to A13.10). Changed (screening) is never recomputed.
asdeq_gene_core <- function(id, bound_log2, use_stored) {
  l1 <- asdeq_l1(); co <- l1$cohort; pl <- l1$pooled
  q <- if (use_stored) NULL else asdeq_l1_q(bound_log2)
  universe <- c(GSE64018 = "GSE64018", GSE28521_B = "GSE28521", Velmeshev_tissue = "Velmeshev_tissue")
  ci <- which(co$ensembl == id)
  z <- ASDEQ$z90

  crow <- function(cn) {
    j <- ci[co$cohort[ci] == cn]
    if (length(j) == 0L) {
      nt <- if (id %in% l1$universes[[universe[[cn]]]]) "NT3" else "NT1"
      return(data.frame(cohort = cn, tested = FALSE, nt = nt, b = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_,
                        p = NA_real_, changed = NA, tost = NA_real_, q_tost = NA_real_,
                        label_single = "Not testable", label_atlas = "Not testable",
                        smallest_fold = NA_real_, rules_out = NA,
                        label_single_main = "Not testable", label_atlas_main = "Not testable", smallest_fold_main = NA_real_,
                        b_resc = NA_real_, se_resc = NA_real_, lo_resc = NA_real_, hi_resc = NA_real_, q_tost_resc = NA_real_,
                        stringsAsFactors = FALSE))
    }
    j <- j[1L]
    b <- co$b[j]; se <- co$se[j]; ch <- co$changed_A8[j]; is28 <- cn == ASDEQ_ARRAY
    qv <- if (use_stored) co$q_tost[j] else q$cohort[j]
    qr <- if (use_stored) co$q_tost_resc[j] else q$cohort_resc[j]
    if (use_stored) {
      ms <- co$label_single_main[j]; ma <- co$label_atlas_main[j]; fs <- co$label_single[j]; fa <- co$label_atlas[j]
    } else {
      ms <- asdeq_label(ch, co$lo[j], co$hi[j], reading = "single", bound = bound_log2)
      ma <- asdeq_label(ch, q_tost = qv, reading = "atlas", bound = bound_log2)
      fs <- asdeq_fb_label(ms, asdeq_inside(co$lo_resc[j], co$hi_resc[j], bound_log2), is28)
      fa <- asdeq_fb_label(ma, qr < ASDEQ$alpha, is28)
    }
    e_main <- abs(b) + z * se
    e <- asdeq_fb_excl(b, se, co$b_resc[j], co$se_resc[j], is28)
    data.frame(cohort = cn, tested = TRUE, nt = NA_character_, b = b, se = se, lo = co$lo[j], hi = co$hi[j], p = co$p[j],
               changed = ch, tost = asdeq_tost(b, se, bound_log2), q_tost = qv,
               label_single = fs, label_atlas = fa, smallest_fold = 2^e, rules_out = e < bound_log2,
               label_single_main = ms, label_atlas_main = ma, smallest_fold_main = 2^e_main,
               b_resc = co$b_resc[j], se_resc = co$se_resc[j], lo_resc = co$lo_resc[j], hi_resc = co$hi_resc[j], q_tost_resc = qr,
               stringsAsFactors = FALSE)
  }
  cohort_tab <- do.call(rbind, lapply(ASDEQ_L1_COHORTS, crow))

  pi <- which(pl$ensembl == id)
  if (length(pi) == 0L) {
    pooled <- data.frame(tested = FALSE, nt = "NT8", k = 0L, cohorts = NA_character_, b_p = NA_real_, se_p = NA_real_,
                         lo = NA_real_, hi = NA_real_, p = NA_real_, Q = NA_real_, Qp = NA_real_, changed = NA,
                         tost = NA_real_, q_tost = NA_real_, label_single = "Not testable", label_atlas = "Not testable",
                         smallest_fold = NA_real_, rules_out = NA, single_cohort = NA, platform_flag = NA,
                         label_single_main = "Not testable", label_atlas_main = "Not testable", smallest_fold_main = NA_real_,
                         has_GSE28521 = FALSE, b_p_resc = NA_real_, se_p_resc = NA_real_, lo_resc = NA_real_, hi_resc = NA_real_,
                         q_tost_resc = NA_real_, stringsAsFactors = FALSE)
  } else {
    i <- pi[1L]
    b <- pl$b_p[i]; se <- pl$se_p[i]; ch <- pl$changed_A8[i]; k <- pl$k[i]; h28 <- isTRUE(pl$has_GSE28521[i])
    if (k >= 2L) {
      qv <- if (use_stored) pl$q_tost[i] else q$pooled[i]
      qr <- if (use_stored) pl$q_tost_resc[i] else q$pooled_resc[i]
      if (use_stored) { ma <- pl$label_atlas_main[i]; fa <- pl$label_atlas[i] } else {
        ma <- asdeq_label(ch, q_tost = qv, reading = "atlas", bound = bound_log2)
        fa <- asdeq_fb_label(ma, qr < ASDEQ$alpha, h28)
      }
    } else {                                   # one cohort measured the gene: the label of that cohort's own table
      own <- cohort_tab[cohort_tab$tested, , drop = FALSE]
      qv <- own$q_tost[1L]; qr <- own$q_tost_resc[1L]; ma <- own$label_atlas_main[1L]; fa <- own$label_atlas[1L]
    }
    if (use_stored) { ms <- pl$label_single_main[i]; fs <- pl$label_single[i] } else {
      ms <- asdeq_label(ch, pl$lo[i], pl$hi[i], reading = "single", bound = bound_log2)
      fs <- asdeq_fb_label(ms, asdeq_inside(pl$lo_resc[i], pl$hi_resc[i], bound_log2), h28)
    }
    e_main <- abs(b) + z * se
    e <- asdeq_fb_excl(b, se, pl$b_p_resc[i], pl$se_p_resc[i], h28)
    pooled <- data.frame(tested = TRUE, nt = NA_character_, k = k, cohorts = pl$cohorts[i], b_p = b, se_p = se,
                         lo = pl$lo[i], hi = pl$hi[i], p = pl$p[i], Q = pl$Q[i], Qp = pl$Qp[i], changed = ch,
                         tost = asdeq_tost(b, se, bound_log2), q_tost = qv,
                         label_single = fs, label_atlas = fa, smallest_fold = 2^e, rules_out = e < bound_log2,
                         single_cohort = pl$single_cohort[i], platform_flag = pl$platform_flag[i],
                         label_single_main = ms, label_atlas_main = ma, smallest_fold_main = 2^e_main,
                         has_GSE28521 = h28, b_p_resc = pl$b_p_resc[i], se_p_resc = pl$se_p_resc[i],
                         lo_resc = pl$lo_resc[i], hi_resc = pl$hi_resc[i], q_tost_resc = qr, stringsAsFactors = FALSE)
  }

  loo <- l1$loo[l1$loo$ensembl == id, c("omitted", "b_p", "se_p", "lo", "hi", "p", "q", "label_single", "label_single_main",
                                         "b_p_resc", "se_p_resc", "lo_resc", "hi_resc"), drop = FALSE]
  if (!use_stored && nrow(loo) > 0L) {
    loo$label_single_main <- asdeq_label(loo$label_single_main == "Changed", loo$lo, loo$hi, reading = "single", bound = bound_log2)
    loo$label_single <- asdeq_fb_label(loo$label_single_main, asdeq_inside(loo$lo_resc, loo$hi_resc, bound_log2),
                                       loo$omitted != ASDEQ_ARRAY)
  }
  re <- l1$re[l1$re$ensembl == id, c("b_re", "se_re", "lo_re", "hi_re", "p_re", "tau2", "q_re", "label_single", "label_single_main",
                                     "b_re_resc", "se_re_resc", "lo_re_resc", "hi_re_resc"), drop = FALSE]
  if (!use_stored && nrow(re) > 0L && !is.na(re$label_single_main[1L])) {
    re$label_single_main <- asdeq_label(re$label_single_main == "Changed", re$lo_re, re$hi_re, reading = "single", bound = bound_log2)
    re$label_single <- asdeq_fb_label(re$label_single_main, asdeq_inside(re$lo_re_resc, re$hi_re_resc, bound_log2), TRUE)
  }
  rownames(loo) <- NULL; rownames(re) <- NULL
  list(cohorts = cohort_tab, pooled = pooled, loo = loo, re = re)
}

# the fixed display texts that apply to the result (ids of inst/extdata/display_texts.csv)
asdeq_gene_texts <- function(co, pl, loo, re) {
  ids <- character()
  l1_labels <- c(co$label_single, co$label_atlas, pl$label_single, pl$label_atlas)
  if (any(l1_labels == "Changed", na.rm = TRUE)) ids <- c(ids, "G1")
  if (any(c(loo$label_single, re$label_single) == "Changed", na.rm = TRUE)) ids <- c(ids, "G2")
  if (isTRUE(pl$platform_flag[1L])) ids <- c(ids, "G3")
  if (!is.na(pl$k[1L]) && pl$k[1L] >= 2L) ids <- c(ids, "G4")
  ids <- c(ids, "G5")
  if (nrow(re) > 0L && any(is.na(re$label_single))) ids <- c(ids, "G6")
  if (isTRUE(pl$single_cohort[1L])) ids <- c(ids, "G7")
  if (isTRUE(co$tested[co$cohort == ASDEQ_ARRAY])) ids <- c(ids, "G8")
  nts <- unique(c(co$nt, pl$nt)); nts <- nts[!is.na(nts)]
  ids <- unique(c(ids, nts))
  stats::setNames(asdeq_text(ids), ids)
}

#' @export
print.asdeq_gene <- function(x, ...) {
  q <- x$query
  num <- function(v, d = 3) ifelse(is.na(v), "", formatC(v, format = "f", digits = d))
  ci  <- function(lo, hi) ifelse(is.na(lo), "", paste0("[", num(lo), ", ", num(hi), "]"))
  cat("ASDeq gene lookup (pooled bulk cortex)\n")
  sym <- if (is.na(q$symbol) || !nzchar(q$symbol)) "no GENCODE v40 name" else q$symbol
  cat(sprintf("Gene: %s (%s) | bound: +/-%.3f log2 (%.3f-fold)%s\n\n", sym, q$ensembl, q$bound_log2, q$bound_fold,
              if (isTRUE(q$default)) ", default" else ", set by you"))
  co <- x$cohorts
  tab <- data.frame(cohort = co$cohort, b = num(co$b), se = num(co$se), CI90 = ci(co$lo, co$hi),
                    single = asdeq_display_label(co$label_single), atlas = asdeq_display_label(co$label_atlas),
                    smallest_fold = num(co$smallest_fold), reason = ifelse(is.na(co$nt), "", co$nt), stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  p <- x$pooled
  cat("\nPooled (fixed effect), k =", p$k, "\n")
  print(data.frame(b = num(p$b_p), se = num(p$se_p), CI90 = ci(p$lo, p$hi), P = num(p$p, 4),
                   single = asdeq_display_label(p$label_single), atlas = asdeq_display_label(p$label_atlas),
                   smallest_fold = num(p$smallest_fold), reason = ifelse(is.na(p$nt), "", p$nt), stringsAsFactors = FALSE),
        row.names = FALSE)
  if (nrow(x$loo) > 0L) {
    cat("\nLeave one cohort out (BH Changed; array-scale check applied):\n")
    print(data.frame(omitted = x$loo$omitted, b = num(x$loo$b_p), CI90 = ci(x$loo$lo, x$loo$hi),
                     label = asdeq_display_label(x$loo$label_single), stringsAsFactors = FALSE), row.names = FALSE)
  }
  if (nrow(x$re) > 0L) {
    cat("\nRandom effects (BH Changed; array-scale check applied):\n")
    r <- x$re
    print(data.frame(b = num(r$b_re), CI90 = ci(r$lo_re, r$hi_re),
                     label = ifelse(is.na(r$label_single), "not fitted", asdeq_display_label(r$label_single)),
                     stringsAsFactors = FALSE), row.names = FALSE)
  }
  chg <- rbind(
    data.frame(reading = co$cohort, single = co$label_single_main, atlas = co$label_atlas_main, fold = co$smallest_fold_main,
               changed = co$label_single != co$label_single_main | co$label_atlas != co$label_atlas_main, stringsAsFactors = FALSE),
    data.frame(reading = "pooled", single = p$label_single_main, atlas = p$label_atlas_main, fold = p$smallest_fold_main,
               changed = p$label_single != p$label_single_main | p$label_atlas != p$label_atlas_main, stringsAsFactors = FALSE),
    if (nrow(x$loo)) data.frame(reading = paste("without", x$loo$omitted), single = x$loo$label_single_main, atlas = "",
                                fold = NA_real_, changed = x$loo$label_single != x$loo$label_single_main, stringsAsFactors = FALSE),
    if (nrow(x$re)) data.frame(reading = "random effects", single = x$re$label_single_main, atlas = "", fold = NA_real_,
                               changed = x$re$label_single %in% "Inconclusive" & x$re$label_single_main %in% "Equivalent",
                               stringsAsFactors = FALSE))
  chg <- chg[chg$changed %in% TRUE, , drop = FALSE]
  if (nrow(chg)) {
    cat("\nBefore the array-scale check [G8] (main reading, for comparison; these labels are not the result):\n")
    print(data.frame(reading = chg$reading, single = asdeq_display_label(chg$single), atlas = asdeq_display_label(chg$atlas),
                     smallest_fold = num(chg$fold), stringsAsFactors = FALSE), row.names = FALSE)
  }
  cat("\nRead with these notes:\n")
  for (id in names(x$texts)) cat(strwrap(paste0("[", id, "] ", x$texts[[id]]), width = 90, exdent = 5), sep = "\n")
  invisible(x)
}
