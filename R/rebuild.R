# asdeq_rebuild(): rebuilds the ASDeq data files from the cleaned per-cohort results of the original analysis code and the raw data.
# The scripts that do the work are the research scripts of the ASDeq research record, copied unchanged into inst/pipeline
# (md5 list in inst/pipeline/pipeline_manifest.csv; the tests fail when a copy differs from its list).
# Stages: atlas (R/02, R/03) -> [development (R/04)] -> reference (R/15) -> labels (R/18 parts 1 and 2, with R/05 = V1)
#         -> files (package code: pooled bulk cortex table, expression deciles, shuffle files, manifest).

ASDEQ_STAGES <- c("atlas", "development", "reference", "labels", "files")

# what each stage must have produced, relative to the results folder
ASDEQ_STAGE_OUTPUTS <- list(
  atlas       = c("atlas/atlas_core.rds", "atlas/platform_check.rds", "atlas/Velmeshev2019_tissue_PFC_indep_all_genes.rds"),
  development = c("atlas/dev_group_sums.rds", "atlas/dev_trends_all_genes.rds"),
  reference   = "validation/A8_reference_P.rds",
  labels      = c("atlas/atlas_L1_labels_A8.rds", "validation/V1_reproduction_checks.csv"),
  files       = character()
)

# earlier stages whose results a stage reads
ASDEQ_STAGE_NEEDS <- list(reference = "atlas", labels = c("atlas", "reference"), files = c("atlas", "labels"))

ASDEQ_STAGE_INFO <- data.frame(
  stage = ASDEQ_STAGES,
  what = c("Velmeshev tissue-level refit, platform check and the atlas of all layers (R/02, R/03)",
           "full-gene development read of the large Velmeshev 2023 file (R/04)",
           "the 200 reference shuffles of the real data (R/15)",
           "shuffle-calibrated Changed labels and the V1 reproduction check (R/18 parts 1 and 2, R/05)",
           "the package data files: pooled bulk cortex table with the array-scale check, expression deciles, shuffle files, manifest (package code)"),
  time = c("5 to 20 min", "5 to 15 min (reads a 6 GB file)", "about 1 to 1.5 h (the research run took 64 min)",
           "a few minutes", "2 to 5 min"),
  stringsAsFactors = FALSE)

# input files that the T-1 record does not list
ASDEQ_EXTRA_INPUTS <- data.frame(
  file = c("codework/results/processed/Eyring_pseudobulk.rds", "data/raw/Velmeshev2023/velmeshev2023_cortex.h5ad"),
  needed_by = c("atlas,reference,labels", "development"), md5 = NA_character_, stringsAsFactors = FALSE)

#' Rebuild the ASDeq data files from the raw data
#'
#' Runs the research pipeline again, step by step, on your own computer, and writes the package data files (the pooled bulk cortex table,
#' the expression deciles and the three shuffle files with their manifest) into `out_dir`. The scripts are the research
#' scripts of the ASDeq research record, copied unchanged into the package (`inst/pipeline`); the function writes a
#' `settings.R` that points them to your folders, and every script checks its input files against the record of the
#' source folder (md5), so a changed input stops the run.
#'
#' The default is a **dry run**: it checks the pipeline scripts, the input files, the earlier results and the R packages,
#' prints the plan with the times of the research run, and writes nothing. A real run needs `dry_run = FALSE`.
#'
#' Stages, in this order: `"atlas"` (about 5 to 20 minutes), `"development"` (off by default; reads a 6 GB file),
#' `"reference"` (the 200 reference shuffles, about 1 to 1.5 hours), `"labels"` (a few minutes; this includes the V1
#' reproduction check, which stops the run if any check fails) and `"files"` (a few minutes). Each script runs in its own
#' R process and writes its log into `work_dir/results/logs`. A stage that is not selected needs its results to exist
#' already in `results_dir`. When a script stage is selected, `results_dir` must be `work_dir/results`, because the scripts
#' write there.
#'
#' @param source_dir Folder of the original per-cohort analysis (it holds `codework/` and `data/raw/`).
#' @param work_dir Folder for the copied scripts, `settings.R`, results and logs. Default: `ASDeq_rebuild` in the working
#'   directory.
#' @param stages Which stages to run (see Details).
#' @param dry_run `TRUE` (default): only check and print the plan.
#' @param out_dir Folder for the rebuilt package data files. Default: `package_files` inside `work_dir`.
#' @param results_dir Folder with the results of the stages. Default: `results` inside `work_dir`.
#' @param codework_dir,raw_dir Folders of the cleaned per-cohort results and of the raw data, if they are not
#'   `codework` and `data/raw` inside `source_dir`.
#' @param check_md5 If `TRUE`, the md5 of every input file is compared with the record already in the dry run (slow for
#'   large files).
#' @param verbose Print progress messages.
#' @param pipeline_dir Folder with the pipeline scripts (advanced; used by the tests).
#' @return An object of class `asdeq_rebuild` with the plan (`steps`), the state of the scripts, inputs, earlier results and
#'   packages, and a list of `problems`. After a real run it also holds the files written and a comparison with the data
#'   files of the installed package.
#' @examples
#' \dontrun{
#' # check everything and print the plan (nothing is run or written)
#' asdeq_rebuild(source_dir = "path/to/source_folder")
#' }
#' @export
asdeq_rebuild <- function(source_dir, work_dir = file.path(getwd(), "ASDeq_rebuild"),
                          stages = c("atlas", "reference", "labels", "files"), dry_run = TRUE,
                          out_dir = file.path(work_dir, "package_files"), results_dir = file.path(work_dir, "results"),
                          codework_dir = file.path(source_dir, "codework"), raw_dir = file.path(source_dir, "data", "raw"),
                          check_md5 = FALSE, verbose = TRUE, pipeline_dir = asdeq_pipeline_dir()) {
  stages <- asdeq_check_stages(stages)
  nz <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)
  source_dir <- nz(source_dir); work_dir <- nz(work_dir); out_dir <- nz(out_dir); results_dir <- nz(results_dir)
  codework_dir <- nz(codework_dir); raw_dir <- nz(raw_dir)

  man     <- asdeq_pipeline_manifest(pipeline_dir)
  scripts <- asdeq_script_state(man, pipeline_dir)
  inputs  <- asdeq_input_state(pipeline_dir, stages, codework_dir, raw_dir, check_md5)
  prereq  <- asdeq_prereq_state(stages, results_dir)
  pk      <- asdeq_package_state(man, pipeline_dir, stages)
  steps   <- asdeq_plan_steps(man, stages)

  problems <- character()
  if (any(!scripts$md5_ok))
    problems <- c(problems, paste0("Pipeline script does not match its md5 list: ", paste(scripts$file[!scripts$md5_ok], collapse = ", ")))
  if (any(!inputs$found))
    problems <- c(problems, paste0("Input file missing: ", inputs$file[!inputs$found]))
  if (check_md5 && any(!is.na(inputs$md5_ok) & !inputs$md5_ok))
    problems <- c(problems, paste0("Input file differs from the record (md5): ", inputs$file[!is.na(inputs$md5_ok) & !inputs$md5_ok]))
  if (nrow(prereq) > 0L && any(!prereq$found))
    problems <- c(problems, paste0("Result of an earlier stage missing (stage '", prereq$needs[!prereq$found], "'): ",
                                   prereq$file[!prereq$found]))
  if (any(!pk$installed))
    problems <- c(problems, paste0("R package not installed: ", paste(pk$package[!pk$installed], collapse = ", ")))
  if (any(stages %in% c("atlas", "development", "reference", "labels")) && !identical(results_dir, nz(file.path(work_dir, "results"))))
    problems <- c(problems, "results_dir must be work_dir/results when a script stage is selected (the scripts write there).")

  res <- structure(list(dry_run = dry_run, stages = stages,
                        paths = list(source_dir = source_dir, codework_dir = codework_dir, raw_dir = raw_dir, work_dir = work_dir,
                                     results_dir = results_dir, out_dir = out_dir),
                        steps = steps, scripts = scripts, inputs = inputs, prereqs = prereq, packages = pk,
                        problems = problems, files = NULL, comparison = NULL),
                   class = "asdeq_rebuild")
  if (dry_run) return(res)

  if (length(problems))
    stop("The rebuild cannot start:\n  ", paste(problems, collapse = "\n  "), "\nRun with dry_run = TRUE to see the whole plan.", call. = FALSE)

  say <- function(...) if (verbose) message(...)
  asdeq_prepare_work_dir(work_dir, pipeline_dir, man, source_dir, codework_dir, raw_dir)
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  for (s in stages) {
    t0 <- Sys.time()
    say("== Stage ", s, ": ", ASDEQ_STAGE_INFO$what[ASDEQ_STAGE_INFO$stage == s], " ==")
    if (s == "files") {
      out <- asdeq_build_files(work_dir, results_dir, file.path(codework_dir, "results"), out_dir, verbose = verbose)
      res$files <- out$files; res$comparison <- out$comparison
    } else {
      run <- man[man$stage == s & man$role == "run", , drop = FALSE]
      run <- run[order(run$order), , drop = FALSE]
      for (i in seq_len(nrow(run))) {
        say("  running ", run$file[i])
        status <- asdeq_run_script(work_dir, run$file[i], run$until[i])
        if (!identical(status, 0L))
          stop("The script ", run$file[i], " stopped (exit status ", status, "). See the logs in ", file.path(work_dir, "results", "logs"),
               " and the console_errors_ file there.", call. = FALSE)
      }
      miss <- ASDEQ_STAGE_OUTPUTS[[s]][!file.exists(file.path(work_dir, "results", ASDEQ_STAGE_OUTPUTS[[s]]))]
      if (length(miss)) stop("Stage ", s, " finished but did not write: ", paste(miss, collapse = ", "), call. = FALSE)
    }
    say("  stage ", s, " done in ", format(round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)), " min")
  }
  res$dry_run <- FALSE
  res
}

#' @export
print.asdeq_rebuild <- function(x, ...) {
  cat(if (x$dry_run) "ASDeq rebuild plan (dry run: nothing was run or written)\n" else "ASDeq rebuild (finished)\n")
  cat("  source folder      :", x$paths$source_dir, "\n")
  cat("  work folder        :", x$paths$work_dir, "\n")
  cat("  package files go to:", x$paths$out_dir, "\n\n")
  print(x$steps, row.names = FALSE)
  cat(sprintf("\nPipeline scripts matching their md5 list: %d of %d\n", sum(x$scripts$md5_ok), nrow(x$scripts)))
  cat(sprintf("Input files found: %d of %d\n", sum(x$inputs$found), nrow(x$inputs)))
  if (nrow(x$prereqs) > 0L) cat(sprintf("Earlier results found: %d of %d\n", sum(x$prereqs$found), nrow(x$prereqs)))
  cat(sprintf("R packages installed: %d of %d\n", sum(x$packages$installed), nrow(x$packages)))
  if (length(x$problems)) {
    cat("\nProblems:\n"); cat(paste0("  - ", x$problems), sep = "\n")
  } else cat("\nNo problems found.\n")
  if (!is.null(x$comparison)) { cat("\nComparison with the data files of the installed package:\n"); print(x$comparison, row.names = FALSE) }
  if (x$dry_run) cat("\nTo run: call asdeq_rebuild() again with dry_run = FALSE. Times are from the research run; your computer may differ.\n")
  invisible(x)
}

# ---------------------------------------------------------------------------------------------------------------------
# pieces (internal)
# ---------------------------------------------------------------------------------------------------------------------

asdeq_check_stages <- function(stages) {
  stages <- unique(as.character(stages))
  bad <- setdiff(stages, ASDEQ_STAGES)
  if (length(bad)) stop("Unknown stage: ", paste(bad, collapse = ", "), ". Stages are: ", paste(ASDEQ_STAGES, collapse = ", "), ".", call. = FALSE)
  if (!length(stages)) stop("No stage selected.", call. = FALSE)
  ASDEQ_STAGES[ASDEQ_STAGES %in% stages]
}

asdeq_pipeline_dir <- function() {
  d <- system.file("pipeline", package = "ASDeq")
  if (!nzchar(d)) stop("The pipeline folder is missing from the package.", call. = FALSE)
  d
}

asdeq_pipeline_manifest <- function(pipeline_dir = asdeq_pipeline_dir()) {
  f <- file.path(pipeline_dir, "pipeline_manifest.csv")
  if (!file.exists(f)) stop("pipeline_manifest.csv is missing from ", pipeline_dir, call. = FALSE)
  utils::read.csv(f, stringsAsFactors = FALSE, na.strings = character())
}

asdeq_script_state <- function(man, pipeline_dir) {
  p <- file.path(pipeline_dir, man$file)
  now <- ifelse(file.exists(p), unname(as.character(tools::md5sum(p))), NA_character_)
  data.frame(file = man$file, stage = man$stage, md5_listed = man$md5, md5_now = now,
             md5_ok = !is.na(now) & now == man$md5, stringsAsFactors = FALSE)
}

# input files of the stages, from the T-1 record (md5 of 27 files) plus the files that record does not list
asdeq_pipeline_inputs <- function(pipeline_dir = asdeq_pipeline_dir()) {
  rec <- utils::read.csv(file.path(pipeline_dir, "results", "logs", "01_input_md5.csv"), stringsAsFactors = FALSE)
  dev_only  <- c("codework/results/Velmeshev2023_dev_trends.rds", "data/raw/Velmeshev2023/meta.tsv")
  files_too <- c("codework/results/GSE64018_all_results.rds", "codework/results/GSE28521_replication_results.rds",
                 "codework/results/processed/GENCODE_v40_genes.rds")
  rec$needed_by <- ifelse(rec$file %in% dev_only, "development", "atlas,reference,labels")
  rec$needed_by[rec$file %in% files_too] <- "atlas,reference,labels,files"
  rbind(rec[, c("file", "needed_by", "md5")], ASDEQ_EXTRA_INPUTS[, c("file", "needed_by", "md5")])
}

asdeq_input_state <- function(pipeline_dir, stages, codework_dir, raw_dir, check_md5 = FALSE) {
  inp <- asdeq_pipeline_inputs(pipeline_dir)
  use <- vapply(strsplit(inp$needed_by, ",", fixed = TRUE), function(s) any(s %in% stages), TRUE)
  inp <- inp[use, , drop = FALSE]
  inp$path <- ifelse(startsWith(inp$file, "codework/"), file.path(codework_dir, sub("^codework/", "", inp$file)),
                     file.path(raw_dir, sub("^data/raw/", "", inp$file)))
  inp$found <- file.exists(inp$path)
  inp$bytes <- ifelse(inp$found, file.size(inp$path), NA_real_)
  inp$md5_ok <- NA
  if (check_md5) {
    chk <- inp$found & !is.na(inp$md5)
    inp$md5_ok[chk] <- unname(as.character(tools::md5sum(inp$path[chk]))) == inp$md5[chk]
  }
  rownames(inp) <- NULL
  inp[, c("file", "path", "found", "bytes", "md5", "md5_ok", "needed_by")]
}

asdeq_prereq_state <- function(stages, results_dir) {
  rows <- list()
  for (s in intersect(stages, names(ASDEQ_STAGE_NEEDS))) for (p in setdiff(ASDEQ_STAGE_NEEDS[[s]], stages))
    for (o in ASDEQ_STAGE_OUTPUTS[[p]])
      rows[[length(rows) + 1L]] <- data.frame(stage = s, needs = p, file = o, found = file.exists(file.path(results_dir, o)),
                                              stringsAsFactors = FALSE)
  if (!length(rows)) return(data.frame(stage = character(), needs = character(), file = character(), found = logical(),
                                       stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

# R packages named in the scripts of the selected stages (library(), requireNamespace() and pkg:: calls)
asdeq_script_packages <- function(files) {
  txt <- unlist(lapply(files, readLines, warn = FALSE), use.names = FALSE)
  txt <- sub("#.*$", "", txt)
  pick <- function(pattern) {
    m <- unlist(regmatches(txt, gregexpr(pattern, txt, perl = TRUE)), use.names = FALSE)
    sub(pattern, "\\1", m, perl = TRUE)
  }
  pk <- c(pick("library\\(([A-Za-z][A-Za-z0-9.]*)\\)"),
          pick("requireNamespace\\(\"([A-Za-z][A-Za-z0-9.]*)\""),
          pick("([A-Za-z][A-Za-z0-9.]*)::[A-Za-z._]"))
  base_pk <- c("base", "stats", "utils", "methods", "tools", "parallel", "graphics", "grDevices", "grid", "splines", "stats4", "compiler")
  sort(setdiff(unique(pk), base_pk))
}

asdeq_package_state <- function(man, pipeline_dir, stages) {
  fl <- man$file[man$stage %in% stages & startsWith(man$file, "R/")]
  pk <- asdeq_script_packages(file.path(pipeline_dir, fl))
  pk <- union(pk, c("data.table", "Matrix", "metafor"))       # needed by the files stage and by the scripts
  data.frame(package = pk, installed = unname(nzchar(vapply(pk, function(p) system.file(package = p), ""))), stringsAsFactors = FALSE)
}

asdeq_plan_steps <- function(man, stages) {
  rows <- list()
  for (s in stages) {
    info <- ASDEQ_STAGE_INFO[ASDEQ_STAGE_INFO$stage == s, ]
    run <- man[man$stage == s & man$role == "run", , drop = FALSE]
    run <- run[order(run$order), , drop = FALSE]
    scr <- if (nrow(run)) run$file else "(package code)"
    rows[[length(rows) + 1L]] <- data.frame(stage = s, script = scr, what = info$what, time_in_research_run = info$time,
                                            stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  out$order <- seq_len(nrow(out))
  out[, c("order", "stage", "script", "what", "time_in_research_run")]
}

# the settings.R of the research record with its three path lines replaced (all other lines unchanged)
asdeq_write_settings <- function(template, dest, source_dir, codework_dir, raw_dir) {
  x <- readLines(template, warn = FALSE)
  repl <- c(PAPER1_DIR = source_dir, CODEWORK_DIR = codework_dir, DATA_RAW = raw_dir)
  for (nm in names(repl)) {
    i <- grep(paste0("^", nm, "\\s*<-"), x)
    if (length(i) != 1L) stop("settings.R of the pipeline does not have exactly one line for ", nm, ".", call. = FALSE)
    x[i] <- sprintf("%-12s <- %s   # set by asdeq_rebuild()", nm, deparse(normalizePath(repl[[nm]], winslash = "/", mustWork = FALSE)))
  }
  writeLines(x, dest)
  invisible(dest)
}

asdeq_prepare_work_dir <- function(work_dir, pipeline_dir, man, source_dir, codework_dir, raw_dir) {
  dir.create(file.path(work_dir, "R"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(work_dir, "results", "logs"), recursive = TRUE, showWarnings = FALSE)
  for (f in man$file[startsWith(man$file, "R/")])
    file.copy(file.path(pipeline_dir, f), file.path(work_dir, f), overwrite = TRUE)
  file.copy(file.path(pipeline_dir, "results", "logs", "01_input_md5.csv"),
            file.path(work_dir, "results", "logs", "01_input_md5.csv"), overwrite = TRUE)
  asdeq_write_settings(file.path(pipeline_dir, "settings.R"), file.path(work_dir, "settings.R"), source_dir, codework_dir, raw_dir)
}

# the lines of the small runner file; with `until`, only the top-level expressions above the first line that contains it
asdeq_runner_lines <- function(script, until = "") {
  if (is.na(until) || !nzchar(until)) return(sprintf("source(%s, echo = FALSE)", deparse(script)))
  c(sprintf("f <- %s", deparse(script)),
    sprintf("stop_at <- grep(%s, readLines(f, warn = FALSE), fixed = TRUE)[1]", deparse(until)),
    "if (is.na(stop_at)) stop('stop marker not found in ', f)",
    "ex <- parse(file = f, keep.source = TRUE)",
    "last <- vapply(attr(ex, 'srcref'), function(s) as.integer(s[3]), 1L)",
    "for (i in which(last < stop_at)) eval(ex[[i]], envir = .GlobalEnv)")
}

# runs one script in its own R process with work_dir as the working directory; returns the exit status
asdeq_run_script <- function(work_dir, script, until = "") {
  base <- sub("\\.R$", "", basename(script))
  runner <- paste0("run_", base, ".R")
  dir.create(file.path(work_dir, "results", "logs"), recursive = TRUE, showWarnings = FALSE)
  writeLines(asdeq_runner_lines(script, until), file.path(work_dir, runner))
  errf <- file.path("results", "logs", paste0("console_errors_", base, ".txt"))
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  old_wd <- setwd(work_dir); on.exit(setwd(old_wd), add = TRUE)
  old_libs <- Sys.getenv("R_LIBS", unset = NA)
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  on.exit(if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs), add = TRUE)
  status <- suppressWarnings(system2(rscript, c("--no-save", "--no-restore", runner), stdout = "", stderr = errf))
  as.integer(status)
}

# the "files" stage: builds the package data files from the results of the earlier stages.
# Same steps as dev/03_make_L1_tables.R and dev/08_build_assets.R (sections 1 and 2) of the package project.
# data_version is the version of the data table (L1-2 is shown as data version 2); shuffle_version that of the shuffle files, which the array-scale check of
# data version L1-2 does not change, so they keep L1-1 and their md5 (Amendment 13, chat T-5d).
asdeq_build_files <- function(work_dir, results_dir, codework_results, out_dir, data_version = "L1-2", shuffle_version = "L1-1",
                              verbose = TRUE) {
  say <- function(...) if (verbose) message(...)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f_lab  <- file.path(results_dir, "atlas", "atlas_L1_labels_A8.rds")
  f_core <- file.path(results_dir, "atlas", "atlas_core.rds")
  f_tv   <- file.path(results_dir, "atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds")
  for (f in c(f_lab, f_core, f_tv)) if (!file.exists(f)) stop("Missing result file: ", f, call. = FALSE)

  say("  pooled bulk cortex table ...")
  L <- readRDS(f_lab); A <- readRDS(f_core)
  drop_bh <- function(x) {                      # the old-BH label columns are not shipped; a new table is returned (no := on a table read from a file)
    x <- data.table::as.data.table(x)
    x[, setdiff(names(x), grep("BH", names(x), value = TRUE)), with = FALSE]
  }
  coh    <- drop_bh(L$cohort)
  pooled <- drop_bh(L$pooled)
  loo    <- data.table::as.data.table(A$loo)
  re     <- data.table::as.data.table(A$re)
  genes  <- data.table::as.data.table(A$genes)[, c("ensembl", "symbol", "gene_type", "chr"), with = FALSE]
  l1_sets <- c("GSE64018", "GSE28521", "Velmeshev_tissue")
  if (!all(l1_sets %in% names(A$universes))) stop("atlas_core.rds has no universes for ", paste(l1_sets, collapse = ", "), call. = FALSE)
  meta <- list(data_version = data_version, built_on = format(Sys.time(), "%Y-%m-%d %H:%M"),
               source_md5 = stats::setNames(as.character(unname(tools::md5sum(c(f_lab, f_core)))),
                                            c("results/atlas/atlas_L1_labels_A8.rds", "results/atlas/atlas_core.rds")),
               labels_meta = L$meta, core_meta = A$meta,
               note = paste("Derived statistics only. Cohort and pooled labels follow the shuffle-calibrated rule of Amendment 8;",
                            "leave-one-out and random-effects labels are as built in T-2 (BH) and carry the A8.3 note.",
                            "Every row with GSE28521 carries the array-scale check (Amendment 12, A12.3; Amendment 13, A13.8 to",
                            "A13.10); the labels before the check are kept as *_main."))
  l1 <- list(cohort = coh, pooled = pooled, loo = loo, re = re, genes = genes, universes = A$universes[l1_sets],
             platform = A$platform, meta = meta)
  rm(L, A); invisible(gc())
  if (!nrow(coh) || !nrow(pooled)) stop("The cohort or pooled table is empty.", call. = FALSE)
  say("  array-scale check (A12.3, A13.8 to A13.10) ...")
  l1 <- asdeq_apply_fallback(l1)
  if (!all(loo$ensembl %in% pooled$ensembl) || !all(re$ensembl %in% pooled$ensembl))
    stop("Genes of the leave-one-out or random-effects table are missing from the pooled table.", call. = FALSE)
  bad <- unlist(lapply(l1[c("cohort", "pooled", "loo", "re", "genes")], function(x)
    grep("BH|gandal|sfari|brainspan|Individual|donor", names(x), ignore.case = TRUE, value = TRUE)))
  if (length(bad)) stop("Forbidden column names in the data table: ", paste(bad, collapse = ", "), call. = FALSE)
  f_l1 <- file.path(out_dir, "asdeq_L1.rds")
  saveRDS(l1, f_l1, compress = "xz")
  back <- readRDS(f_l1)       # data.table objects are never `identical` after a read (hidden pointer), so compare by value
  if (!all(vapply(names(l1), function(nm) isTRUE(all.equal(back[[nm]], l1[[nm]])), TRUE)))
    stop("The data file read back differs from the object written.", call. = FALSE)
  rm(back)

  say("  shuffle files ...")
  ref_in <- c(file.path(results_dir, "validation", "SET_ref_matrices.rds"),
              file.path(work_dir, "results", "validation", "SET_ref_matrices.rds"))
  ref_in <- ref_in[file.exists(ref_in)][1]
  if (is.na(ref_in)) ref_in <- asdeq_make_ref_cache(work_dir, results_dir)
  refs <- readRDS(ref_in)
  if (!identical(refs$tags, sprintf("REF_%d", 1001:1200)) || !identical(names(refs$genes), ASDEQ_SET$cohorts))
    stop("The reference matrices do not hold the runs REF_1001 to REF_1200 of the three cohorts.", call. = FALSE)
  man <- list()
  for (cn in ASDEQ_SET$cohorts) {
    x <- list(cohort = cn, tags = refs$tags, genes = refs$genes[[cn]], B = refs$B[[cn]], S = refs$S[[cn]], data_version = shuffle_version)
    f <- paste0("asdeq_shuffles_", cn, ".rds"); p <- file.path(out_dir, f)
    saveRDS(x, p)
    if (!identical(readRDS(p), x)) stop("The shuffle file for ", cn, " read back differs from the object written.", call. = FALSE)
    man[[cn]] <- data.frame(file = f, cohort = cn, bytes = file.size(p), md5 = unname(as.character(tools::md5sum(p))),
                            url = "", data_version = shuffle_version, stringsAsFactors = FALSE)
  }
  man <- do.call(rbind, man); rownames(man) <- NULL
  utils::write.csv(man, file.path(out_dir, "release_manifest.csv"), row.names = FALSE)
  rm(refs); invisible(gc())

  say("  expression deciles ...")
  a64 <- readRDS(file.path(codework_results, "GSE64018_all_results.rds"))
  e64 <- stats::setNames(a64$res_main$baseMean, rownames(a64$res_main))
  gc_t <- data.table::as.data.table(readRDS(file.path(codework_results, "processed", "GENCODE_v40_genes.rds")))
  ok_nm <- !is.na(gc_t$gene_name) & gc_t$gene_name != ""
  nm_n <- table(gc_t$gene_name[ok_nm]); one_nm <- names(nm_n)[nm_n == 1L]
  sym2ens <- stats::setNames(gc_t$gene_id[match(one_nm, gc_t$gene_name)], one_nm)
  tt <- readRDS(file.path(codework_results, "GSE28521_replication_results.rds"))$tt_B
  tt <- tt[order(-tt$AveExpr), ]; tt <- tt[!duplicated(tt$symbol), ]
  ens <- unname(sym2ens[tt$symbol]); keep <- !is.na(ens) & !duplicated(ens)
  e28 <- stats::setNames(tt$AveExpr[keep], ens[keep])
  tv <- readRDS(f_tv)
  eV <- stats::setNames(tv$res$baseMean, tv$res$ensembl)
  expr <- list(GSE64018 = e64, GSE28521_B = e28, Velmeshev_tissue = eV)
  obs <- asdeq_set_obs(as.data.frame(l1$cohort, stringsAsFactors = FALSE))
  dec <- list()
  for (cn in ASDEQ_SET$cohorts) {
    gn <- obs[[cn]]$ensembl; x <- expr[[cn]][gn]
    if (anyNA(x)) stop(cn, ": expression missing for ", sum(is.na(x)), " testable genes", call. = FALSE)
    dec[[cn]] <- asdeq_set_deciles(x, gn)
  }
  f_dec <- file.path(out_dir, "asdeq_expr_deciles.rds")
  saveRDS(dec, f_dec)

  files <- data.frame(file = c("asdeq_L1.rds", "asdeq_expr_deciles.rds", man$file, "release_manifest.csv"), stringsAsFactors = FALSE)
  files$bytes <- file.size(file.path(out_dir, files$file))
  files$md5 <- unname(as.character(tools::md5sum(file.path(out_dir, files$file))))
  comparison <- asdeq_compare_with_installed(l1, dec, man)
  utils::write.csv(comparison, file.path(out_dir, "rebuild_comparison.csv"), row.names = FALSE)
  utils::write.csv(files, file.path(out_dir, "rebuild_files.csv"), row.names = FALSE)
  list(files = files, comparison = comparison)
}

# builds results/validation/SET_ref_matrices.rds from the 200 saved reference runs, with set_read_runs() of the research
# script R/20 (the same function that made the file in the research run)
asdeq_make_ref_cache <- function(work_dir, results_dir) {
  same <- identical(normalizePath(results_dir, winslash = "/", mustWork = FALSE),
                    normalizePath(file.path(work_dir, "results"), winslash = "/", mustWork = FALSE))
  if (!same)
    stop("SET_ref_matrices.rds was not found in ", results_dir, ". It can only be made when results_dir is work_dir/results, ",
         "because the 200 reference runs must be there.", call. = FALSE)
  old <- setwd(work_dir); on.exit(setwd(old), add = TRUE)
  env <- new.env(parent = globalenv())
  sys.source("settings.R", envir = env)
  env$SET_SKIP_CHECKS <- TRUE
  sys.source(file.path("R", "20_set_functions.R"), envir = env)
  cache <- file.path("results", "validation", "SET_ref_matrices.rds")
  env$set_read_runs(sprintf("REF_%d", 1001:1200), cache)
  normalizePath(cache, winslash = "/")
}

# the rebuilt files against the data files of the installed package (same data version: all should read TRUE, built_on aside)
asdeq_compare_with_installed <- function(l1, dec, man) {
  old <- asdeq_l1()
  same_tab <- function(a, b) isTRUE(all.equal(as.data.frame(a, stringsAsFactors = FALSE), as.data.frame(b, stringsAsFactors = FALSE),
                                              check.attributes = FALSE))
  items <- c(paste0("table ", c("cohort", "pooled", "loo", "re", "genes")), "table universes", "table platform", "expression deciles")
  same <- c(vapply(c("cohort", "pooled", "loo", "re", "genes"), function(nm) same_tab(l1[[nm]], old[[nm]]), TRUE),
            isTRUE(all.equal(l1$universes, old$universes)), isTRUE(all.equal(l1$platform, old$platform)),
            identical(dec, asdeq_deciles()))
  mm <- asdeq_manifest()
  for (i in seq_len(nrow(man))) {
    items <- c(items, paste0("shuffle file ", man$cohort[i], " (md5 in the manifest)"))
    j <- match(man$file[i], mm$file)
    same <- c(same, !is.na(j) && identical(mm$md5[j], man$md5[i]))
  }
  data.frame(item = items, same_as_installed = unname(same), stringsAsFactors = FALSE)
}
