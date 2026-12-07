# R/04_development_full_read.R
# ASDeq, chat T-2 (24 Oct 2026). Layer L4 (neurotypical development, context only; prespecification 3.8, Amendments 1.2, 2.9).
# Reads ALL 17,631 genes of raw/X of the Velmeshev et al. (2023) h5ad file in blocks of 40,000 nuclei and adds them
# straight into donor x lineage sums (no nuclei x genes matrix in memory), then does the codework R/13 calculation
# for every gene: log2(CPM + 1) of pseudobulks with >= 50 nuclei, per lineage lm(gene ~ log2(age in days)
# [+ dataset]), total = slope x log2 span of ages, BH over all lineage x gene pairs. A gene with non-zero counts in
# fewer than 20% of the pseudobulks of a lineage is NT7 there.
# V1 (development part): slope, P and total of the 13 genes x 7 lineages of Paper 1 must equal
# codework results/Velmeshev2023_dev_trends.rds (tolerance 1e-8); a mismatch stops the build.
# HOW TO RUN: MAX_BLOCKS_THIS_RUN below is 1 for the first run (timing of one block, then it stops).
# Change it to Inf and run again for the full read; finished blocks are kept in a checkpoint file, so a restart continues.
# Run from the ASDeq folder:  source("R/04_development_full_read.R")
# Reads:  raw/Velmeshev2023/velmeshev2023_cortex.h5ad, codework processed/Velmeshev2023_obs.rds,
#         codework results/Velmeshev2023_dev_trends.rds, processed/GENCODE_v40_genes.rds
# Writes: results/atlas/dev_checkpoint.rds (during the run), dev_group_sums.rds, dev_trends_all_genes.rds
# Log:    results/logs/04_development_full_read.txt (opened in append mode, so a restart continues the log)
# Time:   one block first (printed); memory about 3-4 GB.

MAX_BLOCKS_THIS_RUN <- Inf    # 1 = timing run; Inf = full run (set to Inf on 24 Oct 2026 after the timing run: 0.1 min per block)

source("settings.R")
suppressPackageStartupMessages({
  library(rhdf5)
  library(data.table)
  library(Matrix)
})

BLOCK <- 40000L

log_f <- file.path(RESULTS_DIR, "logs", "04_development_full_read.txt")
log_con <- file(log_f, open = "at")
sink(log_con, split = TRUE)
tryCatch({
  t_start <- Sys.time()
  cat("\nSection: 04_development_full_read | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "| MAX_BLOCKS_THIS_RUN =", MAX_BLOCKS_THIS_RUN, "\n")
  f <- raw_path("Velmeshev2023", "velmeshev2023_cortex.h5ad")
  md5_check(c(cw_proc("Velmeshev2023_obs.rds"), cw_proc("GENCODE_v40_genes.rds")))
  dir.create(res_path("atlas"), showWarnings = FALSE)
  ck_file <- res_path("atlas", "dev_checkpoint.rds")

  rd_cat <- function(path) {
    cats  <- h5read(f, paste0(path, "/categories"))
    codes <- h5read(f, paste0(path, "/codes"))
    out <- rep(NA_character_, length(codes)); ok <- codes >= 0
    out[ok] <- cats[codes[ok] + 1L]; out
  }

  # ---- cells, genes, groups ----
  obs <- readRDS(cw_proc("Velmeshev2023_obs.rds"))
  stopifnot(identical(as.character(obs$cell), as.character(h5read(f, "obs/_index"))))
  var_ens <- sub("\\..*$", "", as.character(h5read(f, "var/_index")))
  var_sym <- rd_cat("var/feature_name")
  stopifnot(identical(as.character(h5read(f, "raw/var/_index")), as.character(h5read(f, "var/_index"))))
  ngenes <- length(var_ens)
  cat(sprintf("Nuclei: %d | genes: %d | gene IDs in ENSG format: %d | duplicated IDs: %d\n",
              nrow(obs), ngenes, sum(grepl("^ENSG[0-9]{11}$", var_ens)), sum(duplicated(var_ens))))
  if (anyDuplicated(var_ens) > 0) stop("Duplicated gene IDs in the h5ad file; the build stops")

  key <- paste(obs$Individual, obs$Lineage, sep = "__")
  key[obs$Lineage == "OUT"] <- NA_character_
  gf <- factor(key)
  gi <- as.integer(gf)
  G  <- nlevels(gf)
  first <- match(levels(gf), key)
  grp <- data.table(group = levels(gf), Individual = obs$Individual[first], Lineage = obs$Lineage[first],
                    Age_Range = obs$Age_Range[first], Age_days = obs$Age_days[first], dataset = obs$dataset[first],
                    n = as.integer(table(gf)))
  cat("Donor x lineage groups:", G, "| nuclei in groups:", sum(grp$n), "| nuclei left out (lineage OUT):", sum(is.na(gi)), "\n")

  indptr <- as.numeric(h5read(f, "raw/X/indptr", bit64conversion = "double"))
  n <- length(indptr) - 1
  stopifnot(n == nrow(obs))
  starts <- seq(1, n, by = BLOCK)
  nb <- length(starts)

  # ---- blocks ----
  if (file.exists(ck_file)) {
    ck <- readRDS(ck_file); acc <- ck$acc; done <- ck$done
    cat("Checkpoint found: blocks done", done, "of", nb, "\n")
  } else {
    acc <- matrix(0, G, ngenes); done <- 0L
  }
  todo <- if (done < nb) seq(done + 1L, nb) else integer(0)
  if (is.finite(MAX_BLOCKS_THIS_RUN)) todo <- head(todo, MAX_BLOCKS_THIS_RUN)
  for (bi in todo) {
    t_b <- Sys.time()
    s <- starts[bi]; e <- min(s + BLOCK - 1, n)
    a <- indptr[s]; b <- indptr[e + 1]
    ind <- as.vector(h5read(f, "raw/X/indices", start = a + 1, count = b - a))
    dat <- as.numeric(h5read(f, "raw/X/data", start = a + 1, count = b - a))
    pl  <- indptr[s:(e + 1)] - a
    grp_nz <- rep.int(gi[s:e], times = diff(pl))
    stopifnot(length(grp_nz) == length(ind))
    ok <- !is.na(grp_nz)
    sp <- sparseMatrix(i = grp_nz[ok], j = as.integer(ind[ok]) + 1L, x = dat[ok], dims = c(G, ngenes))
    acc <- acc + as.matrix(sp)
    rm(ind, dat, grp_nz, ok, sp); invisible(gc())
    done <- bi
    saveRDS(list(acc = acc, done = done), ck_file, compress = FALSE)
    cat(sprintf("Block %d of %d (nuclei %d to %d) done in %.1f min | elapsed %.1f min\n", bi, nb, s, e,
                as.numeric(difftime(Sys.time(), t_b, units = "mins")),
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  h5closeAll()

  if (done < nb) {
    per_block <- as.numeric(difftime(Sys.time(), t_start, units = "mins")) / max(length(todo), 1)
    cat(sprintf("\nStopped after %d block(s): about %.1f min per block including start-up, so the full read of the remaining %d blocks would take about %.0f min (an estimate from this run; the measured time comes from the full run).\nSet MAX_BLOCKS_THIS_RUN <- Inf and run again.\n",
                length(todo), per_block, nb - done, per_block * (nb - done)))
  } else {
    # ---- sums to log2(CPM + 1) and the trend per lineage ----
    cat("\nAll blocks done. Trend calculation.\n")
    tot <- rowSums(acc)
    keep_g <- grp$n >= 50
    cat("Groups with >= 50 nuclei:", sum(keep_g), "of", G, "\n")
    saveRDS(list(sums = acc, groups = grp, genes = data.table(ensembl = var_ens, symbol = var_sym),
                 made_on = format(Sys.time(), "%Y-%m-%d %H:%M")), res_path("atlas", "dev_group_sums.rds"))
    Lmat <- log2(acc / tot * 1e6 + 1)
    lins <- c("ExNeu", "IN", "AST", "OPC", "MG", "VASC", "OL")
    res <- rbindlist(lapply(lins, function(l) {
      rows <- which(keep_g & grp$Lineage == l)
      d <- grp[rows]
      d[, log2age := log2(Age_days)]
      span <- log2(max(d$Age_days) / min(d$Age_days))
      X <- if (uniqueN(d$dataset) > 1) model.matrix(~ log2age + dataset, data = d) else model.matrix(~ log2age, data = d)
      Y <- Lmat[rows, , drop = FALSE]
      fit <- lm.fit(X, Y)
      if (fit$rank != ncol(X)) warning("Rank-deficient design in lineage ", l)
      df <- fit$df.residual
      sigma2 <- colSums(fit$residuals^2) / df
      xtx_inv <- chol2inv(qr.R(fit$qr)[seq_len(fit$rank), seq_len(fit$rank), drop = FALSE])
      slope <- fit$coefficients[2, ]
      se <- sqrt(sigma2 * xtx_inv[2, 2])
      tval <- slope / se
      pval <- 2 * pt(-abs(tval), df)
      nzfrac <- colMeans(acc[rows, , drop = FALSE] > 0)
      out <- data.table(ensembl = var_ens, lineage = l, n_pseudobulks = length(rows), slope = unname(slope),
                        se = unname(se), p = unname(pval), total = unname(slope * span), nonzero_frac = unname(nzfrac))
      cat(sprintf("  %s: %d pseudobulks, %d dataset(s), span %.2f log2 units, residual df %d\n", l, length(rows), uniqueN(d$dataset), span, df))
      out
    }))
    res[, nt := fifelse(nonzero_frac < 0.2, "NT7", NA_character_)]
    res[!is.na(nt), `:=`(slope = NA_real_, se = NA_real_, p = NA_real_, total = NA_real_)]
    res[, fdr := NA_real_]
    res[is.na(nt) & !is.na(p), fdr := p.adjust(p, "BH")]
    cat("\nLineage x gene pairs:", nrow(res), "| NT7:", sum(!is.na(res$nt)), "| tested:", sum(is.na(res$nt)), "\n")
    print(res[, .(tested = sum(is.na(nt)), NT7 = sum(!is.na(nt)), fdr_below_0.05 = sum(fdr < 0.05, na.rm = TRUE)), by = lineage], row.names = FALSE)

    # ---- V1, development part ----
    ref <- readRDS(cw_res("Velmeshev2023_dev_trends.rds"))
    gc_t <- as.data.table(readRDS(cw_proc("GENCODE_v40_genes.rds")))
    nm_n <- table(gc_t$gene_name[!is.na(gc_t$gene_name) & gc_t$gene_name != ""])
    one_nm <- names(nm_n)[nm_n == 1L]
    sym2ens <- setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)
    ref <- as.data.table(ref)
    ref[, ensembl := unname(sym2ens[gene])]
    stopifnot(!anyNA(ref$ensembl))
    mm <- merge(ref, res, by.x = c("lineage", "ensembl"), by.y = c("lineage", "ensembl"), suffixes = c("_p1", "_new"))
    cat("\nV1 development: Paper 1 rows", nrow(ref), "| matched rows", nrow(mm), "\n")
    stopifnot(nrow(mm) == nrow(ref))
    check_equal("development n pseudobulks (all rows)", mm$n, mm$n_pseudobulks, tol = 0)
    check_equal("development slope (all 13 genes x 7 lineages)", mm$slope_p1, mm$slope_new)
    check_equal("development P (all rows)", mm$p_p1, mm$p_new)
    check_equal("development total change (all rows)", mm$total_p1, mm$total_new)
    saveRDS(list(trends = res, groups = grp, lineages = lins, universe_genes = var_ens,
                 rule = "prespecification 3.8, Amendments 1.2 and 2.9", made_on = format(Sys.time(), "%Y-%m-%d %H:%M")),
            res_path("atlas", "dev_trends_all_genes.rds"))
    cat("Saved results/atlas/dev_trends_all_genes.rds and dev_group_sums.rds\n")
    cat(sprintf("\nTime this run: %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  cat("Section 04 finished", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
}, error = function(e) {
  cat("\nERROR:", conditionMessage(e), "\n")
}, finally = {
  try(h5closeAll(), silent = TRUE)
  sink()
  close(log_con)
})
# ---- END OF SECTION 4 ----
