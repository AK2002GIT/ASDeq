# R/18_A8_atlas_relabel.R
# ASDeq, chat T-3b (24 Oct 2026). Amendments 8 (A8.7, A8.8) and 9 (A9.5). Three parts, no refit of any model:
#  Part 1 (log 18_A8_atlas_relabel): the real atlas L1 tables (the three cohort readings and the pooled reading) relabelled by the
#         shuffle-calibrated Changed rule A8.2 with the references of R/15; saved as results/atlas/atlas_L1_labels_A8.rds
#         (atlas_core.rds is NOT changed). Only label counts are printed, plus the labels of the four V1 genes (G6PD, ACTB, GAPDH,
#         PGD), which must equal their old labels (A8.7; any difference stops the work). In the data the value stays "Changed";
#         it is displayed as "Changed (screening)" (A9.2).
#  Part 2: V1 (R/05) run again unchanged. Its T-2 log and table are first copied to *_T2 files so they are kept.
#  Part 3 (log 18_A8_V1_compare_and_descriptive): the new V1 table is compared with the T-2 table; then A8.8, descriptive only:
#         the A8.2 rule applied to the saved runs of seeds 1 to 50 (V4) and 101 to 105 (V2, V3), never used for a decision.
# Time: a few minutes. Run from the ASDeq folder:  source("R/18_A8_atlas_relabel.R")

source("settings.R")
A8_SKIP_CHECKS <- TRUE
source("R/14_A8_functions.R")

# ======== Part 1 ========
with_log("18_A8_atlas_relabel", {
  a8_check_r08()
  if (!file.exists(a8_ref_file())) stop("the reference set of R/15 is missing")
  refs <- a8_build_refs()$refs
  A <- readRDS(res_path("atlas", "atlas_core.rds"))
  U <- A$units
  src <- list(GSE64018         = U[dataset == "GSE64018" & model == "main"],
              GSE28521_B       = U[dataset == "GSE28521" & model == "B_independent_donors"],
              Velmeshev_tissue = U[dataset == "Velmeshev2019" & model == "tissue_PFC_independent"])
  co <- rbindlist(lapply(names(src), function(n) {
    x <- src[[n]][is.na(nt), .(ensembl, b, se, p, padj, lo, hi, q_tost, label_single, label_atlas)]
    x[, cohort := n]
    x
  }))
  kk <- merge(A$pooled[, .(ensembl, k)], co[, .N, by = ensembl], by = "ensembl", all = TRUE)
  if (kk[, any(is.na(k) | is.na(N) | k != N)]) stop("the cohort rows do not match k of the atlas pooled table")
  cat("Cohort rows:", nrow(co), "| pooled genes:", nrow(A$pooled), "(k >= 2:", sum(A$pooled$k >= 2L), ")\n")

  x <- a8_relabel(co, A$pooled, refs)

  cat("\n==== Label counts, old BH label (rows) against the A8.2 label (columns), single-gene reading ====\n")
  for (n in names(src)) {
    cat("\n--", n, "--\n"); print(table(BH = x$cohort[cohort == n]$label_single_BH, A8 = x$cohort[cohort == n]$label_single))
  }
  cat("\n-- pooled, k >= 2 --\n"); print(table(BH = x$pooled[k >= 2L]$label_single_BH, A8 = x$pooled[k >= 2L]$label_single))
  cat("\n-- pooled, all k, atlas-wide reading --\n"); print(table(BH = x$pooled$label_atlas_BH, A8 = x$pooled$label_atlas))
  if (x$pooled[, any(is.na(label_single) | is.na(label_atlas))]) stop("A label is empty; the work stops")

  cat("\n==== A8.7 label check of the four V1 genes ====\n")
  gid <- A$genes[symbol %in% c("G6PD", "ACTB", "GAPDH", "PGD"), .(ensembl, symbol)]
  if (nrow(gid) != 4L || anyDuplicated(gid$symbol)) stop("the four V1 genes are not found uniquely")
  lc <- merge(gid, x$cohort[, .(ensembl, cohort, old = label_single_BH, new = label_single, old_atlas = label_atlas_BH, new_atlas = label_atlas)],
              by = "ensembl")
  lp <- merge(gid, x$pooled[, .(ensembl, cohort = "pooled", old = label_single_BH, new = label_single, old_atlas = label_atlas_BH, new_atlas = label_atlas)],
              by = "ensembl")
  lab4 <- rbind(lc, lp)[order(symbol, cohort)]
  print(lab4[, .(symbol, reading = cohort, old, new, old_atlas, new_atlas)], row.names = FALSE)
  same4 <- lab4[, all(old == new & old_atlas == new_atlas)]
  fwrite(lab4, res_path("validation", "A8_V1_gene_labels.csv"))

  saveRDS(list(cohort = x$cohort, pooled = x$pooled,
               meta = list(rule = "Changed by A8.2 (shuffle-calibrated, references REF_1001 to REF_1200); shown as 'Changed (screening)' (A9.2)",
                           prespecification = "docs/prespecification.md with Amendments 1 to 9",
                           reference_made_on = a8_build_refs()$made_on, made_on = format(Sys.time(), "%Y-%m-%d %H:%M"))),
          res_path("atlas", "atlas_L1_labels_A8.rds"))
  cat("\nSaved results/atlas/atlas_L1_labels_A8.rds (atlas_core.rds unchanged)\n")
  if (!same4) stop("A8.7: a label of G6PD, ACTB, GAPDH or PGD differs from its old label; the work stops")
  cat("A8.7 label check: the four V1 genes keep their labels.\n")
})

# ======== Part 2: V1 again, unchanged (the T-2 log and table are kept) ========
for (f in c(res_path("logs", "05_V1_reproduction.txt"), res_path("validation", "V1_reproduction_checks.csv"))) {
  keep <- sub("(\\.[a-z]+)$", "_T2\\1", f)
  if (!file.exists(keep)) file.copy(f, keep)
}
source("R/05_V1_reproduction.R")

# ======== Part 3 ========
with_log("18_A8_V1_compare_and_descriptive", {
  v_old <- fread(res_path("validation", "V1_reproduction_checks_T2.csv"))
  v_new <- fread(res_path("validation", "V1_reproduction_checks.csv"))
  v1_same <- identical(v_old$check, v_new$check) && all(v_new$pass)
  cat(sprintf("V1 run again: %d of %d checks passed; same check list as T-2: %s\n", sum(v_new$pass), nrow(v_new),
              identical(v_old$check, v_new$check)))
  if (!v1_same) stop("V1 run again differs from T-2; the work stops")

  cat("\n==== A8.8 descriptive only: the A8.2 rule on the saved runs of seeds 1 to 50 and 101 to 105 (never used for a decision) ====\n")
  refs <- a8_build_refs()$refs
  rd <- function(tag) a8_relabel_run(readRDS(res_path("validation", "runs", paste0(tag, ".rds"))), refs)
  v4 <- rbindlist(lapply(1:50, function(s) {
    x <- rd(sprintf("V4_%02d", s)); s2 <- x$pooled[k >= 2L]
    data.table(seed = s, pooled_A8 = sum(s2$changed_A8), pooled_BH = sum(s2$changed_BH))
  }))
  cat(sprintf("V4 seeds 1 to 50: shuffles with any pooled Changed gene: A8.2 %d of 50 | old BH %d of 50\n",
              sum(v4$pooled_A8 > 0), sum(v4$pooled_BH > 0)))
  v2 <- rbindlist(lapply(c("V2s", "V2w"), function(pre) rbindlist(lapply(101:105, function(s) {
    x <- rd(sprintf("%s_%d", pre, s)); s2 <- x$pooled[k >= 2L]
    R <- sum(s2$changed_A8); V <- sum(s2$changed_A8 & !s2$planted)
    data.table(run = pre, seed = s, R = R, V = V, FDP = if (R == 0L) 0 else V / R)
  }))))
  print(v2[, .(run, seed, R, V, FDP = round(FDP, 4))], row.names = FALSE)
  cat(sprintf("V2 seeds 101 to 105, mean FDP under A8.2: strong %.4f | weak %.4f\n", mean(v2[run == "V2s"]$FDP), mean(v2[run == "V2w"]$FDP)))
  v3 <- sapply(101:105, function(s) { x <- rd(sprintf("V3_%d", s)); s2 <- x$pooled[k >= 2L & planted == TRUE]; mean(s2$label_single == "Equivalent") })
  cat(sprintf("V3 seeds 101 to 105, share Equivalent under A8.2: %s (mean %.4f)\n", paste(round(v3, 4), collapse = ", "), mean(v3)))
  fwrite(v4, res_path("validation", "A8_descriptive_V4_seeds_1_50.csv"))
  fwrite(v2, res_path("validation", "A8_descriptive_V2_seeds_101_105.csv"))
  cat("\nPart 3 done.\n")
})
# ---- END OF R/18 ----
