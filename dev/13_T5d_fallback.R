# dev/13_T5d_fallback.R
# ASDeq package, chat T-5d (15 Nov 2026). Builds the L1 data file of data version L1-2 (array-scale check of Amendment 12, A12.3,
# adopted by Amendment 13, A13.8 to A13.10, of ../research_record/docs/prespecification.md), checks it (A13.12) and, only when
# every check passes, puts it in place of inst/extdata/asdeq_L1.rds (the old file is kept as a copy in ..\rebuild_check\T5d).
# Reads (read only): ..\research_record\results (atlas, validation) and the cortex-paper codework results (PAPER1 below).
# Writes: ..\rebuild_check\T5d\ (package_files, copy of the old L1 file) and inst/extdata/asdeq_L1.rds.
# Log: dev/logs/13_T5d_fallback_log.txt. Prints counts, maximum differences and the G6PD row only (G6PD is not blind, A12.10).
# Run by dev/15_batch_T5d.R, or alone from ASDeq_pkg:  source("dev/13_T5d_fallback.R")
# Time: about 3 to 8 minutes; memory about 3 GB. The last value is TRUE (all checks passed, file replaced) or FALSE.

if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
if (!requireNamespace("devtools", quietly = TRUE)) stop("Please install devtools first.")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "13_T5d_fallback_log.txt"), open = "wt")
sink(log_con, split = TRUE)
ok13 <- tryCatch({
  cat("Section: 13_T5d_fallback | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n")
  ROOT   <- normalizePath("..", winslash = "/")
  PAPER1 <- "D:/Academia/AK_MSc_Project/Ak/G6PD_ASDcortex_transcriptomic_reanalysis"
  RES    <- file.path(ROOT, "research_record", "results")
  WK     <- file.path(ROOT, "rebuild_check", "T5d")
  OUT    <- file.path(WK, "package_files")
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  pre <- readLines(file.path(ROOT, "research_record", "docs", "prespecification.md"), warn = FALSE)
  a13 <- grep("^### Amendment 13", pre, value = TRUE)
  if (length(a13) != 1L) stop("Amendment 13 was not found exactly once in the pre-specification.")
  cat("Amendment of this run:", a13, "\n")
  cat("Started by Ak (A13.0, approval time):", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")
  FB <- file.path(RES, "atlas", "atlas_L1_fallback_labels_A12.rds")
  md5_fb <- unname(tools::md5sum(FB))
  cat("md5 of atlas_L1_fallback_labels_A12.rds:", md5_fb, if (identical(md5_fb, "a237366d686010bb4102d825f6775f27")) "(as in A13.12)" else "(DIFFERENT)", "\n")
  if (!identical(md5_fb, "a237366d686010bb4102d825f6775f27")) stop("The T-6b fallback file differs from A13.12.")

  devtools::load_all(quiet = TRUE)
  old_md5 <- unname(tools::md5sum(file.path("inst", "extdata", "asdeq_L1.rds")))
  cat("data version of the L1 file in the package now:", asdeq_l1()$meta$data_version, "| md5", old_md5, "\n")
  if (!identical(asdeq_l1()$meta$data_version, "L1-1")) stop("The package L1 file is not L1-1; was this script run before? Stop and ask.")

  cat("\n---- 1. files stage on the research results (package code with the array-scale check) ----\n")
  t0 <- Sys.time()
  r <- asdeq_build_files(work_dir = WK, results_dir = RES, codework_results = file.path(PAPER1, "codework", "results"),
                         out_dir = OUT, data_version = "L1-2", verbose = TRUE)
  cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(r$files, row.names = FALSE)
  cat("\nAgainst the old package files (the L1 tables are expected to differ now; the others must be TRUE):\n")
  print(r$comparison, row.names = FALSE)
  rest_same <- all(r$comparison$same_as_installed[!grepl("^L1 (cohort|pooled|loo|re)$", r$comparison$item)])
  rel <- read.csv(file.path(ROOT, "release_assets", "release_manifest.csv"), stringsAsFactors = FALSE)
  sh <- r$files[grepl("^asdeq_shuffles_", r$files$file), ]
  same_md5 <- identical(sh$md5[match(rel$file, sh$file)], rel$md5)
  cat("genes, universes, platform, deciles and shuffle files unchanged:", rest_same, "| shuffle md5 equal to release_assets:", same_md5, "\n")

  N <- readRDS(file.path(OUT, "asdeq_L1.rds"))
  co <- as.data.frame(N$cohort); pl <- as.data.frame(N$pooled); loo <- as.data.frame(N$loo); re <- as.data.frame(N$re)
  O <- asdeq_l1()
  chk <- list(rest_unchanged = rest_same, shuffle_md5 = same_md5)

  cat("\n---- 2. checks of A13.12 ----\n")
  mx <- function(a, b) { d <- abs(a - b); if (all(is.na(d))) 0 else max(d, na.rm = TRUE) }
  # main values unchanged against L1-1
  chk$b_main_labels_equal_L1_1 <- identical(co$label_single_main, O$cohort$label_single) && identical(co$label_atlas_main, O$cohort$label_atlas) &&
    identical(pl$label_single_main, O$pooled$label_single) && identical(pl$label_atlas_main, O$pooled$label_atlas) &&
    identical(loo$label_single_main, O$loo$label_single) && identical(re$label_single_main, O$re$label_single)
  chk$b_main_numbers_equal_L1_1 <- mx(pl$b_p, O$pooled$b_p) == 0 && mx(pl$smallest_fold_main, O$pooled$smallest_fold) == 0 &&
    mx(co$b, O$cohort$b) == 0 && mx(re$lo_re, O$re$lo_re) == 0
  # (b) c0 = 1 gives the main values
  r1 <- asdeq_fb_rescale(co, pl, loo, re, c0 = 1)
  d_pool <- max(mx(r1$pooled$b_p_resc, pl$b_p), mx(r1$pooled$se_p_resc, pl$se_p))
  kp <- loo$omitted != "GSE28521_B"
  d_loo <- max(mx(r1$loo$b_p_resc[kp], loo$b_p[kp]), mx(r1$loo$lo_resc[kp], loo$lo[kp]), mx(r1$loo$hi_resc[kp], loo$hi[kp]))
  d_re <- max(mx(r1$re$b_re_resc, re$b_re), mx(r1$re$lo_re_resc, re$lo_re), mx(r1$re$hi_re_resc, re$hi_re))
  na_re <- identical(is.na(r1$re$lo_re_resc), is.na(re$lo_re))
  cat(sprintf("(b) c0 = 1: max difference pool %.2e | leave-one-out %.2e | random effects %.2e | same failed fits %s\n", d_pool, d_loo, d_re, na_re))
  same1 <- identical(asdeq_fb_label(pl$label_single_main, asdeq_inside(r1$pooled$lo_resc, r1$pooled$hi_resc, ASDEQ$bound), pl$has_GSE28521), pl$label_single_main) &&
    identical(asdeq_fb_label(loo$label_single_main, asdeq_inside(r1$loo$lo_resc, r1$loo$hi_resc, ASDEQ$bound), kp), loo$label_single_main) &&
    identical(asdeq_fb_label(re$label_single_main, asdeq_inside(r1$re$lo_re_resc, r1$re$hi_re_resc, ASDEQ$bound), TRUE), re$label_single_main)
  chk$b_c0_1_gives_main <- d_pool < 1e-10 && d_loo < 1e-10 && d_re < 1e-8 && na_re && same1
  # (c) against the T-6b file
  Fx <- readRDS(FB); F <- as.data.frame(Fx$pooled)
  m <- match(pl$ensembl, F$ensembl)
  chk$c_same_genes <- nrow(F) == nrow(pl) && !anyNA(m)
  chk$c_same_c0 <- identical(Fx$c0, N$meta$fallback$c0)
  chk$c_fallback_labels <- identical(pl$label_single, F$label_single_fb[m]) && identical(pl$label_atlas, F$label_atlas_fb[m])
  chk$c_main_labels <- identical(pl$label_single_main, F$label_single[m]) && identical(pl$label_atlas_main, F$label_atlas[m])
  chk$c_has_GSE28521 <- identical(pl$has_GSE28521, F$has_GSE28521[m])
  d_c <- max(mx(pl$b_p_resc, F$b_p_resc[m]), mx(pl$se_p_resc, F$se_p_resc[m]), mx(pl$smallest_fold, F$smallest_fold_fb[m]))
  cat(sprintf("(c) against the T-6b file: max difference of rescaled b, SE and fallback fold %.2e\n", d_c))
  chk$c_numbers <- d_c < 1e-10
  # (d) U1
  p2 <- pl[pl$k >= 2L, ]
  u1 <- c(n = nrow(p2), atlas = sum(p2$label_atlas == "Equivalent"), single = sum(p2$label_single == "Equivalent"))
  cat("(d) genes with k >= 2:", u1[["n"]], "| Equivalent atlas-wide", u1[["atlas"]], "| single-gene", u1[["single"]], "\n")
  chk$d_U1 <- identical(unname(u1), c(17443L, 1143L, 4607L))
  # (e) k = 1 rows
  p1 <- pl[pl$k == 1L, ]; j <- match(p1$ensembl, co$ensembl)
  chk$e_k1_rows <- identical(p1$label_single, co$label_single[j]) && identical(p1$label_atlas, co$label_atlas[j])
  # (f) G6PD (not blind)
  g <- pl[pl$ensembl == "ENSG00000160211", ]
  cat("(f) G6PD: k", g$k, "| main", g$label_single_main, "/", g$label_atlas_main, sprintf("| %.3f-fold", g$smallest_fold_main),
      "| rescaled b", round(g$b_p_resc, 4), "SE", round(g$se_p_resc, 4), "| fallback", g$label_single, "/", g$label_atlas,
      sprintf("| %.3f-fold\n", g$smallest_fold))
  chk$f_G6PD <- g$label_single == "Inconclusive" && g$label_atlas == "Inconclusive" && round(g$smallest_fold, 3) == 1.364 &&
    round(g$b_p_resc, 4) == 0.1948 && round(g$se_p_resc, 4) == 0.1539 && g$label_single_main == "Equivalent"
  # forbidden names
  bad <- unlist(lapply(N[c("cohort", "pooled", "loo", "re", "genes")], function(x)
    grep("BH|gandal|sfari|brainspan|Individual|donor", names(x), ignore.case = TRUE, value = TRUE)))
  chk$no_forbidden_columns <- length(bad) == 0L

  cat("\n---- 3. label counts, main (rows) against after the check (columns) ----\n")
  tb <- function(a, b, title) { cat(title, "\n"); print(table(main = a, after = b, useNA = "ifany")) }
  i28 <- co$cohort == "GSE28521_B"
  tb(co$label_single_main[i28], co$label_single[i28], "GSE28521 cohort rows, single-gene:")
  tb(co$label_atlas_main[i28], co$label_atlas[i28], "GSE28521 cohort rows, atlas-wide:")
  tb(p2$label_single_main, p2$label_single, "pooled k >= 2, single-gene:")
  tb(p2$label_atlas_main, p2$label_atlas, "pooled k >= 2, atlas-wide:")
  tb(p1$label_single_main, p1$label_single, "pooled k = 1, single-gene:")
  for (om in unique(loo$omitted)) { s <- loo$omitted == om; tb(loo$label_single_main[s], loo$label_single[s], paste0("leave-one-out, without ", om, ":")) }
  tb(re$label_single_main, re$label_single, "random effects:")
  cat("random-effects refits with the array rescaled that failed:", sum(is.na(re$lo_re_resc)), "\n")

  cat("\n---- 4. verdict ----\n")
  vd <- data.frame(check = names(chk), pass = unlist(chk), row.names = NULL)
  print(vd, row.names = FALSE)
  if (!all(vd$pass)) stop("A check failed. The package L1 file was NOT replaced.")
  file.copy(file.path("inst", "extdata", "asdeq_L1.rds"), file.path(WK, "asdeq_L1_L1-1_before_T5d.rds"), overwrite = TRUE)
  stopifnot(identical(unname(tools::md5sum(file.path(WK, "asdeq_L1_L1-1_before_T5d.rds"))), old_md5))
  file.copy(file.path(OUT, "asdeq_L1.rds"), file.path("inst", "extdata", "asdeq_L1.rds"), overwrite = TRUE)
  cat("\nAll checks passed. inst/extdata/asdeq_L1.rds replaced by L1-2 | md5", unname(tools::md5sum(file.path("inst", "extdata", "asdeq_L1.rds"))),
      "| size", sprintf("%.2f MB", file.size(file.path("inst", "extdata", "asdeq_L1.rds")) / 1024^2),
      "\nThe old L1-1 file is kept at", file.path(WK, "asdeq_L1_L1-1_before_T5d.rds"), "\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
  TRUE
}, error = function(e) { cat("\nERROR in 13_T5d_fallback:", conditionMessage(e), "\n"); FALSE },
   finally = { sink(); close(log_con) })
ok13
