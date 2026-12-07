# R/15_A8_reference.R
# ASDeq, chat T-3b (24 Oct 2026). Amendment 8, A8.1 and A8.4 (iii): the reference set of 200 balanced shuffles of the REAL,
# unplanted data (seeds 1001 to 1200), each made with run_one(tag, seed, "none") of R/08 unchanged; then the four references
# of A8.2 are built once and cached (results/validation/A8_reference_P.rds), and self-check (iii) is run.
# No test seed is used here and no gene value is printed (only counts per run, as in R/10).
# Timing basis: one run took 0.4 min in V4 (log 10), so the 200 runs are expected to take about 80 to 90 minutes.
# Keep the laptop plugged in and stop it from sleeping (in V4 one run slowed to 14 minutes).
# Runs are saved as results/validation/runs/REF_1001.rds ...; a finished run is skipped, so the script can be started again.
# Run from the ASDeq folder:  source("R/15_A8_reference.R")
# Writes: runs/REF_*.rds, A8_reference_P.rds, A8_reference_info.csv, A8_selfcheck_iii.csv; log results/logs/15_A8_reference.txt

source("settings.R")
A8_SKIP_CHECKS <- TRUE
source("R/14_A8_functions.R")
source("R/08_validation_functions.R")

with_log("15_A8_reference", {
  t_start <- Sys.time()
  a8_check_r08()
  init_validation()
  seeds <- A8$REF_SEEDS
  cat("\n==== Reference runs (seeds 1001 to 1200, no planting) ====\n")
  s1 <- Sys.time()
  run_one(sprintf("REF_%d", seeds[1]), seeds[1], "none")
  cat(sprintf("First run timed: %.1f min, so about %.0f min for the remaining 199 (if not already done)\n",
              as.numeric(difftime(Sys.time(), s1, units = "mins")), 199 * as.numeric(difftime(Sys.time(), s1, units = "mins"))))
  for (sdd in seeds[-1]) run_one(sprintf("REF_%d", sdd), sdd, "none")

  cat("\n==== Building the four references of A8.2 ====\n")
  rf <- a8_build_refs()
  info <- rf$info
  fwrite(info, res_path("validation", "A8_reference_info.csv"))
  for (n in A8$READINGS) cat(sprintf("%-17s reference runs %d | P values per run: min %d, median %d, max %d\n", n, rf$refs[[n]]$n_ref,
                                     min(rf$refs[[n]]$m_j), as.integer(median(rf$refs[[n]]$m_j)), max(rf$refs[[n]]$m_j)))

  cat("\n==== Self-check (iii) of A8.4 ====\n")
  files_ok <- sum(file.exists(res_path("validation", "runs", sprintf("REF_%d.rds", seeds)))) == 200L && nrow(info) == 200L
  sizes_ok <- all(info$asd_64 == 12L & info$n_64 == 24L) && all(info$asd_28 == 9L & info$n_28 == 18L) &&
              all(info$asd_v == 11L & info$n_v == 21L)
  cat("Pooled genes with k >= 2 per run (printed, not a gate): min", min(info$pooled_k2), "| median", median(info$pooled_k2),
      "| max", max(info$pooled_k2), "\n")
  vd <- data.table(check = c("iii_200_REF_files", "iii_design_sizes_A6.3"), pass = c(files_ok, sizes_ok))
  print(vd, row.names = FALSE)
  fwrite(vd, res_path("validation", "A8_selfcheck_iii.csv"))
  cat(sprintf("\nTime: %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  if (!all(vd$pass)) stop("A8 self-check (iii) failed; the work stops (A8.4)")
  cat("Self-check (iii) passed. The reference set is ready.\n")
})
# ---- END OF R/15 ----
