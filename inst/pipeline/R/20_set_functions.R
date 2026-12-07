# R/20_set_functions.R
# ASDeq, chat T-4 (25 Oct 2026). Amendment 10 (A10.2 to A10.8, A10.14) and gate S1 (A10.12).
# Sourcing this file DEFINES the gene-set functions; it then runs S1, unless SET_SKIP_CHECKS is TRUE (R/21 to R/23 set it).
# S1 uses a made-up example worked out by hand. The real reference runs are checked by size and missing-value counts only.
# One timing: 7,000 random sets scored on the saved shuffle V4_51 (only the time is printed; results are discarded).
# Version 2 (25 Oct 2026, 08:50 IST): toy cohort GSE28521_B enlarged to 16 genes (my first toy made 5-gene sets NS2 there);
# empty leave-one-out and random-effects tables keep their column names.
# Version 3 (25 Oct 2026, 08:57 IST): the "identical twice" check compares two results made back to back, with data.table's
# hidden auto-indexes removed (filtering the first result with == had added them). No rule changed.
# Run from the ASDeq folder:  source("R/20_set_functions.R")
# Writes: results/validation/SET_ref_matrices.rds (cache of REF_1001 to REF_1200), results/validation/SET_S1_checks.csv,
#         log results/logs/20_section1_set_functions_S1.txt

if (!exists("res_path")) source("settings.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(metafor); library(limma) })

SET <- list(bound = 0.263, z90 = 1.645, alpha = 0.05, min_genes = 5L, max_share = 0.5, large_share = 0.10,
            low_cov = 0.5, min_refs = 190L, rho_floor = 0.01,
            cohorts = c("GSE64018", "GSE28521_B", "Velmeshev_tissue"),
            four = c("EIF4E", "RPL10", "SLC9A9", "PTEN"))

# ---------------------------------------------------------------------------------------------------------
# Input matching (A10.2): Ensembl IDs (version removed) or symbols with exactly one GENCODE v40 gene_name
# ---------------------------------------------------------------------------------------------------------
set_match_input <- function(genes, gencode) {
  g <- unique(trimws(as.character(genes))); g <- g[!is.na(g) & g != ""]
  is_id <- grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", g)
  ids <- sub("\\..*$", "", g[is_id]); ids_ok <- ids %in% gencode$gene_id
  nm_n <- table(gencode$gene_name[!is.na(gencode$gene_name) & gencode$gene_name != ""])
  one  <- names(nm_n)[nm_n == 1L]
  sym  <- g[!is_id]; sym_ok <- sym %in% one
  all_ids <- unique(c(ids[ids_ok], gencode$gene_id[match(sym[sym_ok], gencode$gene_name)]))
  not_matched <- c(g[is_id][!ids_ok], sym[!sym_ok])
  list(ensembl = all_ids, n_input = length(genes), not_matched = not_matched,
       merged = length(genes) - length(all_ids) - length(not_matched))
}

# ---------------------------------------------------------------------------------------------------------
# Saved runs as gene x run matrices of b and se (A10.4); prepared once for fast set means
# ---------------------------------------------------------------------------------------------------------
set_read_runs <- function(tags, cache = NULL) {
  if (!is.null(cache) && file.exists(cache)) return(readRDS(cache))
  rdir  <- res_path("validation", "runs")
  first <- as.data.table(readRDS(file.path(rdir, paste0(tags[1], ".rds")))$cohort)
  genes <- lapply(setNames(SET$cohorts, SET$cohorts), function(cn) first[cohort == cn, ensembl])
  B <- lapply(genes, function(g) matrix(NA_real_, length(g), length(tags), dimnames = list(g, tags)))
  S <- B
  for (j in seq_along(tags)) {
    co <- as.data.table(readRDS(file.path(rdir, paste0(tags[j], ".rds")))$cohort)
    for (cn in SET$cohorts) {
      x <- co[cohort == cn]; i <- match(genes[[cn]], x$ensembl)
      B[[cn]][, j] <- x$b[i]; S[[cn]][, j] <- x$se[i]
    }
  }
  out <- list(tags = tags, genes = genes, B = B, S = S, made_on = format(Sys.time(), "%Y-%m-%d %H:%M"))
  if (!is.null(cache)) saveRDS(out, cache)
  out
}

set_prepare_ref <- function(ref) {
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

# testable rows of a cohort table (real atlas A8 cohort table or a saved run): A2.6
set_obs <- function(cohort_tab) {
  co <- as.data.table(cohort_tab)
  co <- co[is.finite(b) & is.finite(se) & se > 0 & !is.na(p)]
  lapply(setNames(SET$cohorts, SET$cohorts), function(cn) co[cohort == cn, .(ensembl, b, se)])
}

# ---------------------------------------------------------------------------------------------------------
# Labels (A10.6, A10.7)
# ---------------------------------------------------------------------------------------------------------
set_label <- function(M, SE, P, nt) {
  lab <- fifelse(P < SET$alpha, "Changed (screening)",
                 fifelse(M - SET$z90 * SE > -SET$bound & M + SET$z90 * SE < SET$bound, "Equivalent", "Inconclusive"))
  i <- !is.na(nt); lab[i] <- paste0("Not testable (", nt[i], ")")
  lab
}

set_finish <- function(tab) {
  num <- intersect(c("M", "SE", "P", "Tz", "P_mixed"), names(tab))
  tab[!is.na(nt), (num) := NA_real_]
  tab[, `:=`(lo = M - SET$z90 * SE, hi = M + SET$z90 * SE)]
  tab[, tost := pmax(pnorm((M - SET$bound) / SE), 1 - pnorm((M + SET$bound) / SE))]
  tab[, excl_log2 := abs(M) + SET$z90 * SE]
  tab[, `:=`(smallest_fold = 2^excl_log2, rules_out_1.2 = excl_log2 < SET$bound)]
  tab[, label := set_label(M, SE, P, nt)]
  tab[, mixed_flag := P_mixed < SET$alpha]
  tab
}

# ---------------------------------------------------------------------------------------------------------
# One cohort reading (A10.3, A10.4, A10.6, A10.7)
# ---------------------------------------------------------------------------------------------------------
set_cohort <- function(sets, obs, ref, cn) {
  o <- obs[[cn]]; G <- nrow(o); ns <- length(sets)
  idx <- lapply(sets, function(s) which(o$ensembl %in% s))
  m   <- lengths(idx)
  ii  <- rep(seq_len(ns), m); jj <- unlist(idx, use.names = FALSE)
  I_o <- sparseMatrix(i = ii, j = jj, x = 1, dims = c(ns, G))
  M   <- as.numeric(I_o %*% o$b) / pmax(m, 1)
  Tz  <- as.numeric(I_o %*% ((o$b / o$se)^2)) / pmax(m, 1)
  ri  <- match(o$ensembl[jj], ref$genes[[cn]])
  if (anyNA(ri)) stop(cn, ": a testable set gene is missing from the reference runs")
  I_r <- sparseMatrix(i = ii, j = ri, x = 1, dims = c(ns, length(ref$genes[[cn]])))
  nF  <- as.matrix(I_r %*% ref$Fin[[cn]])
  Mj  <- as.matrix(I_r %*% ref$B0[[cn]]) / pmax(nF, 1)
  Tj  <- as.matrix(I_r %*% ref$Z0[[cn]]) / pmax(nF, 1)
  use <- nF >= SET$min_genes
  Mj[!use] <- NA_real_; Tj[!use] <- NA_real_
  n_ref <- rowSums(use)
  SE  <- apply(Mj, 1, sd, na.rm = TRUE)
  P   <- (1 + rowSums(abs(Mj) >= abs(M), na.rm = TRUE)) / (1 + n_ref)
  Pm  <- (1 + rowSums(Tj >= Tz, na.rm = TRUE)) / (1 + n_ref)
  nt  <- ifelse(m < SET$min_genes, "NS1", ifelse(m > SET$max_share * G, "NS2", NA_character_))
  tab <- data.table(set_id = names(sets), reading = cn, n_given = lengths(sets), m = m, G = G,
                    M = M, SE = SE, P = P, Tz = Tz, P_mixed = Pm, n_ref = n_ref, nt = nt)
  tab <- set_finish(tab)
  tab[, `:=`(low_coverage = m / n_given < SET$low_cov, large_set = m > SET$large_share * G,
             few_refs = n_ref < SET$min_refs, vs_rest = M - mean(o$b))]
  list(tab = tab, Mj = Mj, Tj = Tj)
}

# ---------------------------------------------------------------------------------------------------------
# Pooling (A10.8): fixed effect over cohorts passing NS1/NS2, pooled shuffle P from the same seeds
# ---------------------------------------------------------------------------------------------------------
set_pool <- function(cres, platform = TRUE) {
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
  tab <- set_finish(tab)
  has28 <- if ("GSE28521_B" %in% cns) inc[, "GSE28521_B"] else rep(FALSE, ns)
  tab[, `:=`(single_cohort = k == 1, platform_flag = platform & has28 & k >= 2, few_refs = n_ref < SET$min_refs)]
  list(tab = tab, Mj = Mpj)
}

set_loo <- function(cres, pooled_tab, platform = TRUE) {
  rows <- which(pooled_tab$k == 3L)
  if (!length(rows)) return(data.table(set_id = character(), omitted = character(), k = integer(), M = numeric(),
                                       SE = numeric(), lo = numeric(), hi = numeric(), P = numeric(), label = character()))
  rbindlist(lapply(names(cres), function(om) {
    sub <- lapply(cres[setdiff(names(cres), om)], function(x)
      list(tab = x$tab[rows], Mj = x$Mj[rows, , drop = FALSE], Tj = x$Tj[rows, , drop = FALSE]))
    p <- set_pool(sub, platform)$tab
    p[, omitted := om]
    p[, .(set_id, omitted, k, M, SE, lo, hi, P, label)]
  }))
}

# random effects beside the fixed effect for k = 3 (A2.8 settings); labelled by its 90% CI only
set_re <- function(cres, pooled_tab) {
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
               label_re = fifelse(f$ci.lb > -SET$bound & f$ci.ub < SET$bound, "Equivalent (random effects CI)", "Inconclusive (random effects CI)"))
  }))
}

set_score <- function(sets, obs, ref, platform = TRUE, re = FALSE, loo = FALSE, keep_null = FALSE) {
  cres <- lapply(setNames(SET$cohorts, SET$cohorts), function(cn) set_cohort(sets, obs, ref, cn))
  pl   <- set_pool(cres, platform)
  out  <- list(cohort = rbindlist(lapply(cres, `[[`, "tab"), fill = TRUE), pooled = pl$tab)
  if (loo) out$loo <- set_loo(cres, pl$tab, platform)
  if (re)  out$re  <- set_re(cres, pl$tab)
  if (keep_null) out$null <- c(lapply(cres, `[[`, "Mj"), list(pooled = pl$Mj))
  out
}

# several sets at once (A10.6): BH over the given sets, per reading
set_multi <- function(tab) {
  tab <- copy(tab); tab[, `:=`(q_changed = NA_real_, q_tost = NA_real_, label_multi = label)]
  tab[is.na(nt), q_changed := p.adjust(P, "BH"), by = reading]
  tab[is.na(nt), q_tost := p.adjust(tost, "BH"), by = reading]
  tab[is.na(nt), label_multi := fifelse(q_changed < SET$alpha, "Changed (screening)",
                                        fifelse(q_tost < SET$alpha, "Equivalent", "Inconclusive"))]
  tab
}

set_check_text <- function(tab) {
  bad <- is.na(tab$label) | tab$label == ""
  if (any(bad)) stop("empty label text in ", sum(bad), " rows (A10.7)")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------------------
# Camera SE, reported only (A10.5): standardized residuals as limma::interGeneCorrelation, then per set
# ---------------------------------------------------------------------------------------------------------
set_resid_U <- function(y, design) {
  qrd <- qr(design)
  r   <- qr.qty(qrd, t(y))[-(1:qrd$rank), , drop = FALSE]
  U   <- t(r) / sqrt(colMeans(r^2))
  rownames(U) <- rownames(y)
  U
}
se_cam_formula <- function(s1, s2, m, rho) sqrt(s2 + rho * (s1^2 - s2)) / m

set_camera_se <- function(sets, obs_c, U) {
  o   <- obs_c[ensembl %in% rownames(U)]
  idx <- lapply(sets, function(s) which(o$ensembl %in% s)); m <- lengths(idx)
  I   <- sparseMatrix(i = rep(seq_along(sets), m), j = unlist(idx, use.names = FALSE), x = 1, dims = c(length(sets), nrow(o)))
  Ub  <- as.matrix(I %*% U[o$ensembl, , drop = FALSE]) / pmax(m, 1)
  vif <- m * rowMeans(Ub^2)
  rho_raw <- (vif - 1) / pmax(m - 1, 1)
  rho <- pmax(rho_raw, SET$rho_floor)
  se  <- se_cam_formula(as.numeric(I %*% o$se), as.numeric(I %*% o$se^2), pmax(m, 1), rho)
  se[m < SET$min_genes] <- NA_real_
  data.table(set_id = names(sets), m_cam = m, rho_raw = rho_raw, rho = rho, se_cam = se)
}

# ---------------------------------------------------------------------------------------------------------
# Random and matched sets (A10.3 check (ii), A10.9)
# ---------------------------------------------------------------------------------------------------------
set_deciles <- function(x, ids) setNames(cut(x, unique(quantile(x, seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE), ids)
set_random  <- function(pool, size, n, seed) {
  set.seed(seed); s <- lapply(seq_len(n), function(i) sample(pool, size))
  names(s) <- sprintf("rand%d_%04d", size, seq_len(n)); s
}
set_matched <- function(set_genes, dec, n, seed) {
  set.seed(seed)
  g <- intersect(set_genes, names(dec)); gs <- split(g, dec[g]); by_d <- split(names(dec), dec)
  s <- lapply(seq_len(n), function(i) unlist(lapply(names(gs), function(d) sample(by_d[[d]], length(gs[[d]]))), use.names = FALSE))
  names(s) <- sprintf("matched_%04d", seq_len(n)); s
}

# ---------------------------------------------------------------------------------------------------------
# Made-up example for S1 (values chosen so that every answer can be worked out by hand)
# GSE28521_B has 16 genes, so that 5-gene sets are not NS2 there (version 2)
# ---------------------------------------------------------------------------------------------------------
set_toy <- function() {
  mk <- function(ids, b) data.table(ensembl = ids, b = b, se = 0.1)
  gA <- c(paste0("g", 1:11), "g20")
  gB <- c(paste0("g", 1:5), "g20", paste0("g", 30:39))
  gC <- c(paste0("g", 1:4), paste0("g", 20:29))
  cons <- function(g, v) matrix(rep(v, each = length(g)), length(g), length(v), dimnames = list(g, paste0("R", seq_along(v))))
  list(obs = list(GSE64018 = mk(gA, c(0.1, 0.2, 0.3, 0.4, 0.5, 0, rep(0.5, 5), 0.1)),
                  GSE28521_B = mk(gB, rep(0.05, length(gB))),
                  Velmeshev_tissue = mk(gC, rep(0, length(gC)))),
       ref = list(tags = paste0("R", 1:3), genes = list(GSE64018 = gA, GSE28521_B = gB, Velmeshev_tissue = gC),
                  B = list(GSE64018 = cons(gA, c(-0.2, 0, 0.2)), GSE28521_B = cons(gB, c(-0.1, 0, 0.1)),
                           Velmeshev_tissue = cons(gC, c(-0.3, 0, 0.3))),
                  S = list(GSE64018 = cons(gA, rep(0.1, 3)), GSE28521_B = cons(gB, rep(0.1, 3)),
                           Velmeshev_tissue = cons(gC, rep(0.1, 3)))),
       sets = list(S1 = paste0("g", 1:5), S3 = paste0("g", 20:27), S4 = c(paste0("g", 1:5), paste0("h", 1:7)),
                   S5 = paste0("g", 7:11), S6 = c(paste0("g", 1:4), "g20")))
}

# ---------------------------------------------------------------------------------------------------------
# S1 self-checks (A10.12), the real reference cache, one timing
# ---------------------------------------------------------------------------------------------------------
if (!isTRUE(get0("SET_SKIP_CHECKS"))) with_log("20_section1_set_functions_S1", {
  t0 <- Sys.time()
  cat("md5 R/08_validation_functions.R:", unname(tools::md5sum("R/08_validation_functions.R")), "\n\n")
  S1 <- list()
  chk <- function(name, got, want, tol = 1e-10) {
    ok <- if (is.character(want) || is.logical(want)) identical(as.vector(got), as.vector(want)) else
      isTRUE(all.equal(as.numeric(got), as.numeric(want), tolerance = tol))
    S1[[length(S1) + 1L]] <<- data.table(check = name, ok = ok, got = paste(format(got, digits = 10), collapse = ","),
                                         want = paste(format(want, digits = 10), collapse = ","))
    cat(sprintf("%-62s %s\n", name, if (ok) "PASS" else paste("FAIL | got", paste(format(got, digits = 10), collapse = ","),
                                                              "| want", paste(format(want, digits = 10), collapse = ","))))
  }
  tt <- set_toy(); rt <- set_prepare_ref(tt$ref)

  cat("==== S1 (b1) same input twice, made back to back (data.table hidden indexes removed before the comparison) ====\n")
  strip <- function(x) lapply(x, function(d) { d <- copy(d); setindex(d, NULL); as.data.frame(d) })
  r1 <- set_score(tt$sets, tt$obs, rt, re = TRUE, loo = TRUE)
  r2 <- set_score(tt$sets, tt$obs, rt, re = TRUE, loo = TRUE)
  chk("same input twice: identical()", identical(strip(r1), strip(r2)), TRUE)
  rm(r1, r2)

  cat("\n==== S1 (a) made-up example, hand-worked values ====\n")
  r  <- set_score(tt$sets, tt$obs, rt, re = TRUE, loo = TRUE)
  g  <- function(tab, s, rd) tab[set_id == s & reading == rd]
  a <- g(r$cohort, "S1", "GSE64018")
  chk("S1 GSE64018 m", a$m, 5); chk("S1 GSE64018 mean", a$M, 0.3); chk("S1 GSE64018 SE", a$SE, 0.2)
  chk("S1 GSE64018 shuffle P", a$P, 1/4); chk("S1 GSE64018 mean z^2", a$Tz, 11); chk("S1 GSE64018 mixed P", a$P_mixed, 1/4)
  chk("S1 GSE64018 90% CI", c(a$lo, a$hi), c(0.3 - 1.645 * 0.2, 0.3 + 1.645 * 0.2))
  chk("S1 GSE64018 TOST P", a$tost, max(pnorm((0.3 - 0.263) / 0.2), 1 - pnorm((0.3 + 0.263) / 0.2)))
  chk("S1 GSE64018 smallest fold", a$smallest_fold, 2^(0.3 + 1.645 * 0.2)); chk("S1 GSE64018 rules out 1.2", a$rules_out_1.2, FALSE)
  chk("S1 GSE64018 label", a$label, "Inconclusive"); chk("S1 GSE64018 vs rest", a$vs_rest, 0.3 - 4.1 / 12)
  chk("S1 GSE64018 large-set flag (5 of 12)", a$large_set, TRUE); chk("S1 GSE64018 low coverage", a$low_coverage, FALSE)
  b <- g(r$cohort, "S1", "GSE28521_B")
  chk("S1 GSE28521_B mean", b$M, 0.05); chk("S1 GSE28521_B SE", b$SE, 0.1); chk("S1 GSE28521_B shuffle P", b$P, 3/4)
  chk("S1 GSE28521_B mixed P", b$P_mixed, 3/4); chk("S1 GSE28521_B label", b$label, "Equivalent")
  chk("S1 Velmeshev label (4 genes)", g(r$cohort, "S1", "Velmeshev_tissue")$label, "Not testable (NS1)")
  p <- g(r$pooled, "S1", "pooled")
  chk("S1 pooled k", p$k, 2); chk("S1 pooled mean", p$M, 0.1); chk("S1 pooled SE", p$SE, sqrt(1 / 125))
  chk("S1 pooled shuffle P", p$P, 3/4); chk("S1 pooled Q", p$Q, 1.25); chk("S1 pooled Q P", p$Qp, pchisq(1.25, 1, lower.tail = FALSE))
  chk("S1 pooled mean z^2", p$Tz, 5.625); chk("S1 pooled mixed P", p$P_mixed, 1/4); chk("S1 pooled label", p$label, "Equivalent")
  chk("S1 pooled platform flag", p$platform_flag, TRUE); chk("S1 pooled single cohort", p$single_cohort, FALSE)
  chk("S3 Velmeshev (8 of 14 genes)", g(r$cohort, "S3", "Velmeshev_tissue")$label, "Not testable (NS2)")
  chk("S3 GSE64018 (1 gene)", g(r$cohort, "S3", "GSE64018")$label, "Not testable (NS1)")
  chk("S3 pooled", g(r$pooled, "S3", "pooled")$label, "Not testable (NS3)")
  chk("S4 GSE64018 low coverage (5 of 12 given)", g(r$cohort, "S4", "GSE64018")$low_coverage, TRUE)
  chk("S4 GSE64018 mean equals S1", g(r$cohort, "S4", "GSE64018")$M, 0.3)
  p5 <- g(r$pooled, "S5", "pooled")
  chk("S5 pooled single cohort", p5$single_cohort, TRUE); chk("S5 pooled mean = cohort", p5$M, 0.5)
  chk("S5 pooled SE = cohort", p5$SE, 0.2); chk("S5 pooled P = cohort", p5$P, 1/4)
  chk("S6 pooled k", g(r$pooled, "S6", "pooled")$k, 3)
  lo6 <- r$loo[set_id == "S6" & omitted == "Velmeshev_tissue"]
  chk("S6 leave Velmeshev out: mean", lo6$M, (25 * 0.22 + 100 * 0.05) / 125); chk("S6 leave-one-out rows", nrow(r$loo[set_id == "S6"]), 3)
  chk("S6 random effects fitted", is.finite(r$re[set_id == "S6"]$M_re), TRUE)
  chk("label rule, P 0.01 gives Changed", set_label(0.3, 0.01, 0.01, NA_character_), "Changed (screening)")
  chk("label rule, CI inside gives Equivalent", set_label(0.0, 0.1, 0.5, NA_character_), "Equivalent")
  ml <- set_multi(r$cohort[reading == "GSE64018"])
  chk("multiple-set BH, GSE64018 (testable sets)", ml[is.na(nt)]$q_changed, p.adjust(ml[is.na(nt)]$P, "BH"))
  set_check_text(r$cohort); set_check_text(r$pooled)

  cat("\n==== S1 (b2) gene order shuffled ====\n")
  tp <- tt; set.seed(4242)
  for (cn in names(tp$obs)) {
    tp$obs[[cn]] <- tp$obs[[cn]][sample.int(nrow(tp$obs[[cn]]))]
    pp <- sample.int(length(tp$ref$genes[[cn]]))
    tp$ref$genes[[cn]] <- tp$ref$genes[[cn]][pp]
    tp$ref$B[[cn]] <- tp$ref$B[[cn]][pp, , drop = FALSE]; tp$ref$S[[cn]] <- tp$ref$S[[cn]][pp, , drop = FALSE]
  }
  r3 <- set_score(tp$sets, tp$obs, set_prepare_ref(tp$ref), re = TRUE, loo = TRUE)
  srt <- function(x) x[order(set_id, reading)]
  chk("shuffled gene order: same labels", c(srt(r3$cohort)$label, srt(r3$pooled)$label), c(srt(r$cohort)$label, srt(r$pooled)$label))
  chk("shuffled gene order: same means and SE", c(srt(r3$cohort)$M, srt(r3$pooled)$SE), c(srt(r$cohort)$M, srt(r$pooled)$SE))

  cat("\n==== S1 (c) camera SE pieces ====\n")
  set.seed(7)
  y <- matrix(rnorm(30 * 24), 30, 24); y[1:8, ] <- y[1:8, ] + matrix(rnorm(24), 8, 24, byrow = TRUE)
  rownames(y) <- paste0("x", 1:30); des <- model.matrix(~ gl(2, 12) + seq_len(24))
  cam <- set_camera_se(list(c1 = paste0("x", 1:8)), data.table(ensembl = rownames(y), b = 0, se = 0.1), set_resid_U(y, des))
  chk("set path rho equals limma interGeneCorrelation", cam$rho_raw, interGeneCorrelation(y[1:8, ], des)$correlation, tol = 1e-10)
  chk("camera SE formula (5 genes, se 0.1, rho 0.2) = 0.06", se_cam_formula(0.5, 0.05, 5, 0.2), 0.06)

  cat("\n==== S1 (d) seeds of Amendment 10 against earlier test seeds ====\n")
  thin_new <- with(expand.grid(s = 301:340, L = 4:6, c = 1:2), s + 1000L * L + 100L * c)
  new_seeds <- c(20261024, 20261024 + c(5, 10, 25, 50, 100, 200, 500), 20261025, 301:340, thin_new, 5000 + 51:100)
  thin_old <- with(expand.grid(s = c(101:105, 201:240), L = 1:3, c = 1:2), s + 1000L * L + 100L * c)
  old_seeds <- c(1:105, 201:240, 1001:1200, 20261023, thin_old)
  chk("no seed of A10 repeats inside A10", anyDuplicated(new_seeds), 0)
  chk("no seed of A10 equals an earlier test seed", length(intersect(new_seeds, old_seeds)), 0)

  S1t <- rbindlist(S1); fwrite(S1t, res_path("validation", "SET_S1_checks.csv"))
  cat(sprintf("\nS1: %d of %d checks pass\n", sum(S1t$ok), nrow(S1t)))
  if (!all(S1t$ok)) stop("S1 failed (A10.12); work stops here")

  cat("\n==== Real reference runs REF_1001 to REF_1200 (sizes and missing values only) ====\n")
  s <- Sys.time()
  refs <- set_read_runs(sprintf("REF_%d", 1001:1200), res_path("validation", "SET_ref_matrices.rds"))
  cat(sprintf("Cache read or built in %.0f s; file %.0f MB\n", as.numeric(difftime(Sys.time(), s, units = "secs")),
              file.size(res_path("validation", "SET_ref_matrices.rds")) / 1e6))
  chk("cache holds REF_1001 to REF_1200 in order", refs$tags, sprintf("REF_%d", 1001:1200))
  for (cn in SET$cohorts) {
    cat(sprintf("  %-17s genes %6d | runs %3d | non-finite b %d | non-finite se %d\n", cn, nrow(refs$B[[cn]]), ncol(refs$B[[cn]]),
                sum(!is.finite(refs$B[[cn]])), sum(!is.finite(refs$S[[cn]]))))
  }
  refp <- set_prepare_ref(refs); rm(refs); invisible(gc())

  cat("\n==== Timing: 7,000 random sets on the saved shuffle V4_51 (time only; results discarded) ====\n")
  obs51 <- set_obs(readRDS(res_path("validation", "runs", "V4_51.rds"))$cohort)
  pool  <- unique(unlist(lapply(obs51, `[[`, "ensembl")))
  tsets <- unlist(lapply(c(5, 10, 25, 50, 100, 200, 500), function(z) set_random(pool, z, 1000, 999)), recursive = FALSE)
  s <- Sys.time(); invisible(set_score(tsets, obs51, refp))
  cat(sprintf("set_score on %d sets: %.1f s\n", length(tsets), as.numeric(difftime(Sys.time(), s, units = "secs"))))
  rm(refp, tsets); invisible(gc())
  cat(sprintf("\nTotal time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
})
# ---- END OF SECTION 1 (R/20) ----
