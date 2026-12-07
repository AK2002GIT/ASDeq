# dev/10_check_rebuild_files.R
# ASDeq package, chat T-5c (27 Oct 2026). Checks the "files" stage of asdeq_rebuild() on the real saved research results.
# The files it writes (L1 table, expression deciles, shuffle files, manifest) must equal the data files that are already in the
# package (inst/extdata) and in ..\release_assets (md5 of the shuffle files). Prints counts, names and TRUE/FALSE only.
# Reads (read only): ..\research_record\results and the cortex-paper codework results (path PAPER1 below).
# Writes only to the new folder ..\rebuild_check (scripts copy, settings.R, package_files\). The package files are not touched.
# Run from ASDeq_pkg:  source("dev/10_check_rebuild_files.R")     Log: dev/logs/10_check_rebuild_files_log.txt
# Time: about 2 to 5 minutes; memory about 3 GB. The last value of this script is TRUE (all equal) or FALSE.

if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
if (!requireNamespace("devtools", quietly = TRUE)) stop("Please install devtools first.")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "10_check_rebuild_files_log.txt"), open = "wt")
sink(log_con, split = TRUE)
ok <- tryCatch({
  cat("Section: 10_check_rebuild_files | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
  devtools::load_all(quiet = TRUE)
  ROOT   <- normalizePath("..", winslash = "/")
  PAPER1 <- "D:/Academia/AK_MSc_Project/Ak/G6PD_ASDcortex_transcriptomic_reanalysis"
  RES    <- file.path(ROOT, "research_record", "results")
  WK     <- file.path(ROOT, "rebuild_check")

  cat("---- 1. dry run of the files stage ----\n")
  plan <- asdeq_rebuild(PAPER1, work_dir = WK, stages = "files", results_dir = RES)
  print(plan)
  if (length(plan$problems)) stop("The dry run found problems; see above.")

  cat("\n---- 2. real run of the files stage ----\n")
  t0 <- Sys.time()
  r <- asdeq_rebuild(PAPER1, work_dir = WK, stages = "files", results_dir = RES, dry_run = FALSE)
  cat(sprintf("done in %.1f min\n\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(r$files, row.names = FALSE)
  cat("\nComparison with the data files of the package:\n"); print(r$comparison, row.names = FALSE)

  cat("\n---- 3. shuffle files against the release_assets manifest ----\n")
  rel <- read.csv(file.path(ROOT, "release_assets", "release_manifest.csv"), stringsAsFactors = FALSE)
  sh  <- r$files[grepl("^asdeq_shuffles_", r$files$file), ]
  same_md5 <- identical(sh$md5[match(rel$file, sh$file)], rel$md5)
  cat("md5 of the rebuilt shuffle files equal to release_assets/release_manifest.csv:", same_md5, "\n")
  cat("md5 of the rebuilt L1 file:", r$files$md5[r$files$file == "asdeq_L1.rds"], "(not expected equal to the shipped file: the build time is stored inside)\n")

  all_same <- all(r$comparison$same_as_installed) && same_md5
  cat("\nALL EQUAL:", all_same, "\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
  all_same
}, error = function(e) { cat("\nERROR in 10_check_rebuild_files:", conditionMessage(e), "\n"); FALSE },
   finally = { sink(); close(log_con) })
ok
