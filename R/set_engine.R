# Gene-set engine (Amendments 10 and 11): ported from research R/20_set_functions.R version 3 (md5 caa4ac327e3e8629647130f737eb0db7).
# Scoring, label, pooling and SE rules are unchanged; changes: functions renamed asdeq_set_*, the bound is an argument,
# the camera SE (limma) and the self-check log are left out (camera SE is reported only, in the rebuild function).
# Data enter as plain arguments: obs (testable rows per cohort), ref (the 200 reference shuffles, gene x run matrices).

ASDEQ_SET <- list(alpha = 0.05, min_genes = 5L, max_share = 0.5, large_share = 0.10, low_cov = 0.5, min_refs = 190L,
                  cohorts = c("GSE64018", "GSE28521_B", "Velmeshev_tissue"),
                  match_seed = 20261024, match_n = 1000L)

# Input matching (A10.2): Ensembl IDs (version removed) or symbols that match exactly one GENCODE v40 gene name.
# `known_ids` lists every Ensembl ID the package knows (gene table plus the IDs of the results tables).
asdeq_set_match <- function(genes, gene_table, known_ids = gene_table$ensembl) {
  g <- unique(trimws(as.character(genes))); g <- g[!is.na(g) & g != ""]
  is_id <- grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", g)
  ids <- sub("\\..*$", "", g[is_id]); ids_ok <- ids %in% known_ids
  nm <- gene_table$symbol[!is.na(gene_table$symbol) & gene_table$symbol != ""]
  nm_n <- table(nm); one <- names(nm_n)[nm_n == 1L]
  sym <- g[!is_id]; sym_ok <- sym %in% one
  all_ids <- unique(c(ids[ids_ok], gene_table$ensembl[match(sym[sym_ok], gene_table$symbol)]))
  not_matched <- c(g[is_id][!ids_ok], sym[!sym_ok])
  list(ensembl = all_ids, n_input = length(genes), not_matched = not_matched,
       merged = length(genes) - length(all_ids) - length(not_matched))
}

# reference shuffles -> matrices that make set means fast
asdeq_set_prepare <- function(ref) {
  ref$Fin <- ref$B0 <- ref$Z0 <- list()
  for (cn in names(ref$genes)) {
    Bm <- ref$B[[cn]]; Sm <- ref$S[[cn]]
    fin <- is.finite(Bm) & is.finite(Sm) & Sm > 0
    B0 <- Bm; B0[!fin] <- 0
    Z0 <- (Bm / Sm)^2; Z0[!fin] <- 0
    ref$Fin[[cn]] <- fin * 1; ref$B0[[cn]] <- B0; ref$Z0[[cn]] <- Z0
  }
  ref$B <- ref$S <- NULL
  ref
}

# testable rows of the cohort table (rule A2.6): finite b, se > 0, P not NA
asdeq_set_obs <- function(cohort_tab) {
  co <- as.data.table(cohort_tab)
  co <- co[is.finite(b) & is.finite(se) & se > 0 & !is.na(p)]
  lapply(stats::setNames(ASDEQ_SET$cohorts, ASDEQ_SET$cohorts), function(cn) co[cohort == cn, list(ensembl, b, se)])
}

asdeq_set_label <- function(M, SE, P, nt, bound = ASDEQ$bound) {
  lab <- fifelse(P < ASDEQ_SET$alpha, "Changed (screening)",
                 fifelse(M - ASDEQ$z90 * SE > -bound & M + ASDEQ$z90 * SE < bound, "Equivalent", "Inconclusive"))
  i <- !is.na(nt); lab[i] <- paste0("Not testable (", nt[i], ")")
  lab
}

asdeq_set_finish <- function(tab, bound = ASDEQ$bound) {
  num <- intersect(c("M", "SE", "P", "Tz", "P_mixed"), names(tab))
  tab[!is.na(nt), (num) := NA_real_]
  tab[, `:=`(lo = M - ASDEQ$z90 * SE, hi = M + ASDEQ$z90 * SE)]
  tab[, tost := pmax(pnorm((M - bound) / SE), 1 - pnorm((M + bound) / SE))]
  tab[, excl_log2 := abs(M) + ASDEQ$z90 * SE]
  tab[, `:=`(smallest_fold = 2^excl_log2, rules_out = excl_log2 < bound)]
  tab[, label := asdeq_set_label(M, SE, P, nt, bound)]
  tab[, mixed_flag := P_mixed < ASDEQ_SET$alpha]
  tab
}

# one cohort reading (A10.3, A10.4, A10.6, A10.7)
asdeq_set_cohort <- function(sets, obs, ref, cn, bound = ASDEQ$bound) {
  o <- obs[[cn]]; G <- nrow(o); ns <- length(sets)
  idx <- lapply(sets, function(s) which(o$ensembl %in% s))
  m   <- lengths(idx)
  ii  <- rep(seq_len(ns), m); jj <- unlist(idx, use.names = FALSE)
  I_o <- sparseMatrix(i = ii, j = jj, x = 1, dims = c(ns, G))
  M   <- as.numeric(I_o %*% o$b) / pmax(m, 1)
  Tz  <- as.numeric(I_o %*% ((o$b / o$se)^2)) / pmax(m, 1)
  ri  <- match(o$ensembl[jj], ref$genes[[cn]])
  if (anyNA(ri)) stop(cn, ": a testable set gene is missing from the reference shuffles", call. = FALSE)
  I_r <- sparseMatrix(i = ii, j = ri, x = 1, dims = c(ns, length(ref$genes[[cn]])))
  nF  <- as.matrix(I_r %*% ref$Fin[[cn]])
  Mj  <- as.matrix(I_r %*% ref$B0[[cn]]) / pmax(nF, 1)
  Tj  <- as.matrix(I_r %*% ref$Z0[[cn]]) / pmax(nF, 1)
  use <- nF >= ASDEQ_SET$min_genes
  Mj[!use] <- NA_real_; Tj[!use] <- NA_real_
  n_ref <- rowSums(use)
  SE  <- apply(Mj, 1, stats::sd, na.rm = TRUE)
  P   <- (1 + rowSums(abs(Mj) >= abs(M), na.rm = TRUE)) / (1 + n_ref)
  Pm  <- (1 + rowSums(Tj >= Tz, na.rm = TRUE)) / (1 + n_ref)
  nt  <- ifelse(m < ASDEQ_SET$min_genes, "NS1", ifelse(m > ASDEQ_SET$max_share * G, "NS2", NA_character_))
  tab <- data.table(set_id = names(sets), reading = cn, n_given = lengths(sets), m = m, G = G,
                    M = M, SE = SE, P = P, Tz = Tz, P_mixed = Pm, n_ref = n_ref, nt = nt)
  tab <- asdeq_set_finish(tab, bound)
  tab[, `:=`(low_coverage = m / n_given < ASDEQ_SET$low_cov, large_set = m > ASDEQ_SET$large_share * G,
             few_refs = n_ref < ASDEQ_SET$min_refs, vs_rest = M - mean(o$b))]
  list(tab = tab, Mj = Mj, Tj = Tj)
}

# pooling (A10.8): fixed effect over the cohorts that pass NS1/NS2; pooled shuffle P from the same shuffles
asdeq_set_pool <- function(cres, platform = TRUE, bound = ASDEQ$bound) {
  cns <- names(cres); tabs <- lapply(cres, `[[`, "tab"); ns <- nrow(tabs[[1]])
  for (cn in cns) if (!identical(tabs[[cn]]$set_id, tabs[[1]]$set_id)) stop("set order differs between cohorts")
  col <- function(v) { x <- do.call(cbind, lapply(tabs, function(t) t[[v]])); colnames(x) <- cns; x }
  inc <- col("nt"); inc <- is.na(inc); colnames(inc) <- cns
  W   <- ifelse(inc, 1 / col("SE")^2, 0)
  Mc0 <- ifelse(inc, col("M"), 0); Tc0 <- ifelse(inc, col("Tz"), 0); m0 <- ifelse(inc, col("m"), 0)
  k   <- rowSums(inc); sw <- rowSums(W)
  Mp  <- rowSums(W * Mc0) / sw; SEp <- sqrt(1 / sw)
  Q   <- rowSums(W * (Mc0 - Mp)^2)
  Qp  <- ifelse(k >= 2, pchisq(Q, df = pmax(k - 1, 1), lower.tail = FALSE), NA_real_)
  Tp  <- rowSums(m0 * Tc0) / rowSums(m0)
  J   <- ncol(cres[[1]]$Mj)
  Mpj <- matrix(0, ns, J); Tpj <- matrix(0, ns, J); usej <- matrix(TRUE, ns, J)
  for (cn in cns) {
    mj <- cres[[cn]]$Mj; tj <- cres[[cn]]$Tj; u <- !is.na(mj)
    usej <- usej & (u | !inc[, cn])
    mj[!u] <- 0; tj[!u] <- 0
    Mpj <- Mpj + W[, cn] * mj
    Tpj <- Tpj + m0[, cn] * tj
  }
  Mpj <- Mpj / sw; Tpj <- Tpj / rowSums(m0)
  Mpj[!usej] <- NA_real_; Tpj[!usej] <- NA_real_
  n_ref <- rowSums(usej)
  P   <- (1 + rowSums(abs(Mpj) >= abs(Mp), na.rm = TRUE)) / (1 + n_ref)
  Pm  <- (1 + rowSums(Tpj >= Tp, na.rm = TRUE)) / (1 + n_ref)
  tab <- data.table(set_id = tabs[[1]]$set_id, reading = "pooled", k = k,
                    cohorts = apply(inc, 1, function(r) paste(cns[r], collapse = "+")),
                    m = rowSums(m0), M = Mp, SE = SEp, P = P, Tz = Tp, P_mixed = Pm, n_ref = n_ref,
                    Q = Q, Qp = Qp, nt = ifelse(k == 0, "NS3", NA_character_))
  tab <- asdeq_set_finish(tab, bound)
  has28 <- if ("GSE28521_B" %in% cns) inc[, "GSE28521_B"] else rep(FALSE, ns)
  tab[, `:=`(single_cohort = k == 1, platform_flag = platform & has28 & k >= 2, few_refs = n_ref < ASDEQ_SET$min_refs)]
  list(tab = tab, Mj = Mpj)
}

asdeq_set_loo <- function(cres, pooled_tab, platform = TRUE, bound = ASDEQ$bound) {
  rows <- which(pooled_tab$k == 3L)
  if (!length(rows)) return(data.table(set_id = character(), omitted = character(), k = integer(), M = numeric(),
                                       SE = numeric(), lo = numeric(), hi = numeric(), P = numeric(), label = character()))
  rbindlist(lapply(names(cres), function(om) {
    sub <- lapply(cres[setdiff(names(cres), om)], function(x)
      list(tab = x$tab[rows], Mj = x$Mj[rows, , drop = FALSE], Tj = x$Tj[rows, , drop = FALSE]))
    p <- asdeq_set_pool(sub, platform, bound)$tab
    p[, omitted := om]
    p[, list(set_id, omitted, k, M, SE, lo, hi, P, label)]
  }))
}

# random effects beside the fixed effect for k = 3 (REML, Hartung-Knapp, 90%), labelled by its 90% interval only
asdeq_set_re <- function(cres, pooled_tab, bound = ASDEQ$bound) {
  rows <- which(pooled_tab$k == 3L)
  empty <- data.table(set_id = character(), M_re = numeric(), SE_re = numeric(), lo_re = numeric(), hi_re = numeric(),
                      p_re = numeric(), tau2 = numeric(), label_re = character())
  if (!length(rows)) return(empty)
  rbindlist(lapply(rows, function(i) {
    y <- vapply(cres, function(x) x$tab$M[i], 0); s <- vapply(cres, function(x) x$tab$SE[i], 0)
    f <- tryCatch(metafor::rma(yi = y, sei = s, method = "REML", test = "knha", level = 90), error = function(e) NULL)
    if (is.null(f)) return(data.table(set_id = pooled_tab$set_id[i], M_re = NA_real_, SE_re = NA_real_, lo_re = NA_real_,
                                      hi_re = NA_real_, p_re = NA_real_, tau2 = NA_real_, label_re = "random effects fit failed"))
    data.table(set_id = pooled_tab$set_id[i], M_re = as.numeric(f$b), SE_re = f$se, lo_re = f$ci.lb, hi_re = f$ci.ub,
               p_re = f$pval, tau2 = f$tau2,
               label_re = fifelse(f$ci.lb > -bound & f$ci.ub < bound, "Equivalent (random effects CI)", "Inconclusive (random effects CI)"))
  }))
}

asdeq_set_score <- function(sets, obs, ref, platform = TRUE, re = FALSE, loo = FALSE, bound = ASDEQ$bound) {
  cres <- lapply(stats::setNames(ASDEQ_SET$cohorts, ASDEQ_SET$cohorts), function(cn) asdeq_set_cohort(sets, obs, ref, cn, bound))
  pl   <- asdeq_set_pool(cres, platform, bound)
  out  <- list(cohort = rbindlist(lapply(cres, `[[`, "tab"), fill = TRUE), pooled = pl$tab)
  if (loo) out$loo <- asdeq_set_loo(cres, pl$tab, platform, bound)
  if (re)  out$re  <- asdeq_set_re(cres, pl$tab, bound)
  out
}

# several sets at once (A10.6): BH over the shuffle P and over the TOST P of the given sets, per reading
asdeq_set_multi <- function(tab) {
  tab <- copy(tab); tab[, `:=`(q_changed = NA_real_, q_tost = NA_real_, label_multi = label)]
  tab[is.na(nt), q_changed := stats::p.adjust(P, "BH"), by = reading]
  tab[is.na(nt), q_tost := stats::p.adjust(tost, "BH"), by = reading]
  tab[is.na(nt), label_multi := fifelse(q_changed < ASDEQ_SET$alpha, "Changed (screening)",
                                        fifelse(q_tost < ASDEQ_SET$alpha, "Equivalent", "Inconclusive"))]
  tab
}

asdeq_set_check_text <- function(tab) {
  bad <- is.na(tab$label) | tab$label == ""
  if (any(bad)) stop("empty label text in ", sum(bad), " rows (A10.7)", call. = FALSE)
  invisible(TRUE)
}

# set means only (no shuffles): used for the matched random sets of check (ii)
asdeq_set_means <- function(sets, o) {
  idx <- lapply(sets, function(s) which(o$ensembl %in% s)); m <- lengths(idx)
  I <- sparseMatrix(i = rep(seq_along(sets), m), j = unlist(idx, use.names = FALSE), x = 1, dims = c(length(sets), nrow(o)))
  as.numeric(I %*% o$b) / pmax(m, 1)
}

# expression deciles (A6.4 cut) and matched random sets (A10.3 check ii)
asdeq_set_deciles <- function(x, ids) stats::setNames(cut(x, unique(stats::quantile(x, seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE), ids)
asdeq_set_random  <- function(pool, size, n, seed) {
  set.seed(seed); s <- lapply(seq_len(n), function(i) sample(pool, size))
  names(s) <- sprintf("rand%d_%04d", size, seq_len(n)); s
}
asdeq_set_matched <- function(set_genes, dec, n, seed) {
  set.seed(seed)
  g <- intersect(set_genes, names(dec)); gs <- split(g, dec[g]); by_d <- split(names(dec), dec)
  s <- lapply(seq_len(n), function(i) unlist(lapply(names(gs), function(d) sample(by_d[[d]], length(gs[[d]]))), use.names = FALSE))
  names(s) <- sprintf("matched_%04d", seq_len(n)); s
}
