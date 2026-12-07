# dev/04_check_L1_file.R
# ASDeq package, chat T-5 (27 Oct 2026). Section 1: independent check of inst/extdata/asdeq_L1.rds.
# Why: script 03 printed "read back identical: FALSE". data.table keeps hidden pointer attributes that identical() sees,
# so this script compares the saved file with the sources table by table on plain data frames (names, rows, values).
# It also ties the pooled labels to the T-3b log (section 3) and looks at the one NA label of the random-effects table
# (column pattern only). Run with ASDeq_pkg/ASDeq.Rproj open:  source("dev/04_check_L1_file.R")
# Prints counts and names only. No gene value. Time: about 1 to 2 minutes; memory about 2 GB.

suppressPackageStartupMessages(library(data.table))
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
REC <- file.path("..", "research_record")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "04_check_L1_file_log.txt"), open = "wt")
sink(log_con, split = TRUE)
tryCatch({
  cat("Section: 04_check_L1_file | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")

  f_out <- file.path("inst", "extdata", "asdeq_L1.rds")
  cat("file:", f_out, "| size", sprintf("%.2f MB", file.size(f_out) / 1024^2), "| md5", unname(tools::md5sum(f_out)), "\n")
  back <- readRDS(f_out)
  L <- readRDS(file.path(REC, "results", "atlas", "atlas_L1_labels_A8.rds"))
  A <- readRDS(file.path(REC, "results", "atlas", "atlas_core.rds"))

  # ---- 1. table by table against the sources ----
  cat("\n---- 1. saved file against the sources ----\n")
  same <- function(label, a, b) {
    a <- as.data.frame(a); b <- as.data.frame(b)
    ok <- identical(names(a), names(b)) && nrow(a) == nrow(b) && isTRUE(all.equal(a, b, tolerance = 0, check.attributes = FALSE))
    cat(sprintf("  %-34s %s\n", label, if (ok) "SAME" else "DIFFERENT"))
    ok
  }
  keep_cols <- function(x) { x <- as.data.table(x); x[, setdiff(names(x), grep("BH", names(x), value = TRUE)), with = FALSE] }
  ok1 <- c(
    same("cohort table", back$cohort, keep_cols(L$cohort)),
    same("pooled table", back$pooled, keep_cols(L$pooled)),
    same("leave-one-out table", back$loo, A$loo),
    same("random-effects table", back$re, A$re),
    same("gene table (4 columns)", back$genes, as.data.table(A$genes)[, .(ensembl, symbol, gene_type, chr)]))
  ok1 <- c(ok1,
    identical(back$universes, A$universes[c("GSE64018", "GSE28521", "Velmeshev_tissue")]),
    identical(back$platform, A$platform))
  cat(sprintf("  %-34s %s\n", "universes (3 L1 datasets)", if (ok1[6]) "SAME" else "DIFFERENT"))
  cat(sprintf("  %-34s %s\n", "platform record", if (ok1[7]) "SAME" else "DIFFERENT"))

  # ---- 2. tie-out with the T-3b log ----
  cat("\n---- 2. tie-out with claude/log/T-3b.md, section 3 ----\n")
  tie <- function(label, got, want) {
    cat(sprintf("  %-52s got %5d | log %5d | %s\n", label, got, want, if (got == want) "MATCH" else "NO MATCH"))
    got == want
  }
  n_ch <- function(x) sum(x == "Changed", na.rm = TRUE)
  co <- back$cohort
  old <- as.data.table(A$pooled)[k >= 2, .(ensembl, old = label_single)]
  new <- back$pooled[k >= 2, .(ensembl, new = label_single)]
  m <- merge(old, new, by = "ensembl")
  stopifnot(nrow(m) == nrow(old), nrow(old) == nrow(new))
  g <- function(o, n) m[old == o & new == n, .N]
  ok2 <- c(
    tie("GSE64018 Changed (screening)", n_ch(co[cohort == "GSE64018"]$label_single), 1402L),
    tie("GSE28521_B Changed (screening)", n_ch(co[cohort == "GSE28521_B"]$label_single), 0L),
    tie("Velmeshev tissue Changed (screening)", n_ch(co[cohort == "Velmeshev_tissue"]$label_single), 0L),
    tie("pooled (k >= 2) Changed (screening)", n_ch(back$pooled[k >= 2]$label_single), 3L),
    tie("pooled (k >= 2): old BH Changed, now Inconclusive", g("Changed", "Inconclusive"), 613L),
    tie("pooled (k >= 2): old BH Changed, now Equivalent", g("Changed", "Equivalent"), 2L),
    tie("pooled (k >= 2): old BH Changed in total", m[old == "Changed", .N], 618L),
    tie("pooled (k >= 2): other rows whose label changed", m[old != "Changed" & old != new, .N], 0L))
  cat("\n  pooled (k >= 2), old label -> new label (counts):\n"); print(m[, .N, by = .(old, new)][order(old, new)])

  # ---- 3. empty or missing labels ----
  cat("\n---- 3. empty or missing label fields ----\n")
  chk <- list(cohort_single = back$cohort$label_single, cohort_atlas = back$cohort$label_atlas,
              pooled_single = back$pooled$label_single, pooled_atlas = back$pooled$label_atlas,
              loo_single = back$loo$label_single, re_single = back$re$label_single)
  for (nm in names(chk)) cat(sprintf("  %-14s NA: %d | empty text: %d\n", nm, sum(is.na(chk[[nm]])), sum(chk[[nm]] == "", na.rm = TRUE)))
  r_na <- back$re[is.na(label_single)]
  cat("\n  random-effects rows with an NA label:", nrow(r_na), "\n")
  if (nrow(r_na) > 0) {
    cat("  columns that are NA in those rows (names only):", paste(names(r_na)[colSums(is.na(r_na)) > 0], collapse = ", "), "\n")
    cat("  k of those genes in the pooled table:", paste(back$pooled[ensembl %in% r_na$ensembl, k], collapse = ", "), "\n")
    cat("  their cohort rows (count of cohorts present):", paste(co[ensembl %in% r_na$ensembl, .N, by = ensembl]$N, collapse = ", "), "\n")
  }

  # ---- 4. meta ----
  cat("\n---- 4. meta ----\n")
  cat("  data_version:", back$meta$data_version, "| built_on:", back$meta$built_on, "\n  note:", back$meta$note, "\n")

  cat("\nSUMMARY: file equals sources:", all(ok1), "| tie-out with T-3b:", all(ok2), "\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) cat("\nERROR in 04_check_L1_file:", conditionMessage(e), "\n"),
   finally = { sink(); close(log_con) })
