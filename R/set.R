# asdeq_set(): look up a gene set in the pooled bulk cortex atlas (Amendments 10 and 11). Needs the reference shuffles (one-time download).

#' Look up a gene set in the ASDeq atlas (pooled bulk cortex)
#'
#' Scores a set of genes in the three bulk cohorts and in the pooled reading: the mean change of the set, its standard
#' error from 200 reference label shuffles, the shuffle P, the label (Changed (screening), Equivalent, Inconclusive or Not
#' testable), the smallest set-wide change the data can rule out, a flag for genes that may move in both directions, the
#' leave-one-cohort-out and random-effects readings, check (i) (set mean minus the mean of all measured genes) and check (ii)
#' (rank among 1,000 random sets of matching expression). Several sets can be given as a named list.
#'
#' The reference shuffles are large (about 150 MB for the three cohorts) and are found or downloaded once; see
#' [asdeq_data_dir()].
#'
#' @param genes A character vector (one set) or a named list of character vectors (several sets). Genes are Ensembl IDs
#'   (a version suffix is allowed) or symbols that match exactly one GENCODE v40 gene name.
#' @param bound Optional equivalence bound as a fold change above 1, for example `1.5`. Default: 0.263 log2 (about 1.2-fold).
#'   The label Changed (screening) does not depend on the bound.
#' @param data_dir Optional folder that holds the shuffle files; default [asdeq_data_dir()].
#' @param loo,re Give the leave-one-cohort-out and the random-effects readings (only for sets measured in all three cohorts).
#' @param rank Give check (ii), the rank among matched random sets (needs a few seconds per set).
#' @return An object of class `asdeq_set`: a list with `input`, `cohorts`, `pooled`, `loo`, `re`, `matched`, `texts`, `query`.
#' @export
asdeq_set <- function(genes, bound = NULL, data_dir = NULL, loo = TRUE, re = TRUE, rank = TRUE) {
  sets_in <- if (is.list(genes)) genes else list(set = genes)
  if (length(sets_in) == 0L) stop("`genes` is empty.", call. = FALSE)
  if (is.null(names(sets_in))) names(sets_in) <- paste0("set", seq_along(sets_in))
  if (anyNA(names(sets_in)) || any(!nzchar(names(sets_in))) || anyDuplicated(names(sets_in)))
    stop("Sets need unique, non-empty names.", call. = FALSE)
  if (!all(vapply(sets_in, is.character, TRUE))) stop("Each set must be a character vector of gene symbols or Ensembl IDs.", call. = FALSE)
  bl <- asdeq_bound_log2(bound)
  l1 <- asdeq_l1()
  known <- unique(c(l1$genes$ensembl, l1$pooled$ensembl, l1$cohort$ensembl))
  mt <- lapply(sets_in, asdeq_set_match, gene_table = l1$genes, known_ids = known)
  sets <- lapply(mt, `[[`, "ensembl")
  obs <- asdeq_set_obs_cached()
  ref <- asdeq_shuffles(data_dir)
  r <- asdeq_set_score(sets, obs, ref, platform = isTRUE(l1$platform$flag), re = re, loo = loo, bound = bl)
  if (length(sets) > 1L) { r$cohort <- asdeq_set_multi(r$cohort); r$pooled <- asdeq_set_multi(r$pooled) }
  for (tb in list(r$cohort, r$pooled)) asdeq_set_check_text(tb)
  for (nm in c("cohort", "pooled")) r[[nm]][, mixed_shown := mixed_flag & label %in% c("Equivalent", "Inconclusive")]
  matched <- if (rank) asdeq_set_rank(sets, obs, r$cohort) else NULL
  input <- data.frame(set_id = names(sets_in), n_input = vapply(mt, `[[`, 1L, "n_input"),
                      n_matched = lengths(sets), n_not_matched = vapply(mt, function(z) length(z$not_matched), 1L),
                      n_merged = vapply(mt, `[[`, 1L, "merged"),
                      not_matched = vapply(mt, function(z) paste(utils::head(z$not_matched, 20), collapse = ", "), ""),
                      stringsAsFactors = FALSE)
  plain <- function(x) { if (is.null(x)) return(NULL); x <- copy(x); setindex(x, NULL); as.data.frame(x) }
  out <- list(input = input, cohorts = plain(r$cohort), pooled = plain(r$pooled), loo = plain(r$loo), re = plain(r$re),
              matched = plain(matched),
              query = list(bound_log2 = bl, bound_fold = 2^bl, default = is.null(bound), n_sets = length(sets)))
  out$texts <- asdeq_set_texts(out)
  class(out) <- "asdeq_set"
  out
}

asdeq_set_obs_cached <- function() {
  if (is.null(.asdeq_env$set_obs)) .asdeq_env$set_obs <- asdeq_set_obs(asdeq_l1()$cohort)
  .asdeq_env$set_obs
}

# check (ii): the set's mean against 1,000 random sets of the same expression deciles (A10.3); seed restored afterwards
asdeq_set_rank <- function(sets, obs, cohort_tab) {
  dec <- asdeq_deciles()
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  rows <- list()
  for (cn in ASDEQ_SET$cohorts) for (s in names(sets)) {
    m <- cohort_tab[set_id == s & reading == cn]
    if (nrow(m) != 1L || !is.na(m$nt)) next
    ms <- asdeq_set_matched(sets[[s]], dec[[cn]], ASDEQ_SET$match_n, ASDEQ_SET$match_seed)
    Mm <- asdeq_set_means(ms, obs[[cn]])
    rows[[length(rows) + 1L]] <- data.table(set_id = s, reading = cn, M_set = m$M, matched_median = stats::median(Mm),
      matched_p05 = as.numeric(stats::quantile(Mm, 0.05)), matched_p95 = as.numeric(stats::quantile(Mm, 0.95)),
      share_matched_below_set = mean(Mm < m$M), share_abs_at_least = mean(abs(Mm) >= abs(m$M)))
  }
  if (length(rows)) rbindlist(rows) else NULL
}

asdeq_deciles <- function() {
  if (is.null(.asdeq_env$deciles)) {
    f <- system.file("extdata", "asdeq_expr_deciles.rds", package = "ASDeq")
    if (!nzchar(f)) stop("asdeq_expr_deciles.rds is missing from the package.", call. = FALSE)
    .asdeq_env$deciles <- readRDS(f)
  }
  .asdeq_env$deciles
}

# the fixed display texts that apply to a set result (ids of inst/extdata/display_texts.csv)
asdeq_set_texts <- function(x) {
  co <- x$cohorts; pl <- x$pooled
  lab <- c(co$label, pl$label)
  ids <- character()
  if (any(lab == "Changed (screening)", na.rm = TRUE)) ids <- c(ids, "S1")
  ids <- c(ids, "S2")
  ids <- c(ids, "S3")
  if (any(c(co$mixed_shown, pl$mixed_shown), na.rm = TRUE)) ids <- c(ids, "S4")
  ids <- c(ids, "S5")
  if (x$query$n_sets > 1L) ids <- c(ids, "S6")
  nts <- unique(c(co$nt, pl$nt)); nts <- nts[!is.na(nts)]
  if (length(nts)) ids <- c(ids, paste0("S7_", nts))
  if (any(co$low_coverage, na.rm = TRUE)) ids <- c(ids, "S7_LOWCOV")
  if (any(c(co$large_set), na.rm = TRUE)) ids <- c(ids, "S7_LARGE")
  ids <- c(ids, "S7_EXCL")
  if (any(pl$platform_flag, na.rm = TRUE)) ids <- c(ids, "G3")
  if (any(pl$platform_flag, na.rm = TRUE) || any(co$reading == ASDEQ_ARRAY & is.na(co$nt), na.rm = TRUE)) ids <- c(ids, "S8")
  if (any(pl$k >= 2L, na.rm = TRUE)) ids <- c(ids, "G4")
  ids <- c(ids, "G5")
  ids <- unique(ids)
  stats::setNames(asdeq_text(ids), ids)
}

#' @export
print.asdeq_set <- function(x, ...) {
  num <- function(v, d = 3) ifelse(is.na(v), "", formatC(v, format = "f", digits = d))
  ci  <- function(lo, hi) ifelse(is.na(lo), "", paste0("[", num(lo), ", ", num(hi), "]"))
  cat("ASDeq gene-set lookup (pooled bulk cortex)\n")
  cat(sprintf("Bound: +/-%.3f log2 (%.3f-fold)%s | %d set%s\n", x$query$bound_log2, x$query$bound_fold,
              if (isTRUE(x$query$default)) ", default" else ", set by you", x$query$n_sets, if (x$query$n_sets == 1L) "" else "s"))
  for (s in x$input$set_id) {
    inp <- x$input[x$input$set_id == s, ]
    cat(sprintf("\n== %s: %d genes given, %d matched, %d not matched, %d merged ==\n", s, inp$n_input, inp$n_matched, inp$n_not_matched, inp$n_merged))
    if (nzchar(inp$not_matched)) cat("   not matched (first 20):", inp$not_matched, "\n")
    rows <- rbind(
      data.frame(reading = x$cohorts$reading, set_id = x$cohorts$set_id, m = x$cohorts$m, M = x$cohorts$M, SE = x$cohorts$SE,
                 lo = x$cohorts$lo, hi = x$cohorts$hi, P = x$cohorts$P, label = x$cohorts$label, fold = x$cohorts$smallest_fold,
                 vs_rest = x$cohorts$vs_rest, low = x$cohorts$low_coverage, large = x$cohorts$large_set, mixed = x$cohorts$mixed_shown,
                 plat = FALSE, single = FALSE, stringsAsFactors = FALSE),
      data.frame(reading = "pooled", set_id = x$pooled$set_id, m = x$pooled$m, M = x$pooled$M, SE = x$pooled$SE,
                 lo = x$pooled$lo, hi = x$pooled$hi, P = x$pooled$P, label = x$pooled$label, fold = x$pooled$smallest_fold,
                 vs_rest = NA_real_, low = FALSE, large = FALSE, mixed = x$pooled$mixed_shown,
                 plat = x$pooled$platform_flag, single = x$pooled$single_cohort, stringsAsFactors = FALSE))
    rows <- rows[rows$set_id == s, ]
    flag <- function(i) paste(c(if (isTRUE(rows$low[i])) "low coverage", if (isTRUE(rows$large[i])) "large set",
                                if (isTRUE(rows$mixed[i])) "mixed direction?", if (isTRUE(rows$plat[i])) "platform scales differ",
                                if (isTRUE(rows$single[i])) "single cohort"), collapse = "; ")
    print(data.frame(reading = rows$reading, genes = rows$m, mean = num(rows$M), CI90 = ci(rows$lo, rows$hi), shuffle_P = num(rows$P),
                     label = rows$label, smallest_fold = num(rows$fold), check_i = num(rows$vs_rest),
                     flags = vapply(seq_len(nrow(rows)), flag, ""), stringsAsFactors = FALSE), row.names = FALSE)
    if (!is.null(x$matched)) {
      mm <- x$matched[x$matched$set_id == s, ]
      if (nrow(mm)) { cat("check (ii): share of 1,000 matched random sets with a lower mean\n")
        print(data.frame(reading = mm$reading, set_mean = num(mm$M_set), matched_median = num(mm$matched_median),
                         share_lower = num(mm$share_matched_below_set, 3), stringsAsFactors = FALSE), row.names = FALSE) }
    }
  }
  cat("\nRead with these notes:\n")
  for (id in names(x$texts)) cat(strwrap(paste0("[", id, "] ", x$texts[[id]]), width = 90, exdent = 5), sep = "\n")
  invisible(x)
}
