# T6: the rebuild function. Covers the pipeline copies, the dry run, the settings file, the runner (own R process, stop marker)
# and the "files" stage on small made-up results. Nothing here needs the real data; the real run takes hours and is not part of the tests.

pipe_dir <- function() asdeq_pipeline_dir()

# a made-up source folder that holds empty files with the names the given stages need
fake_source <- function(stages = c("cohorts", "atlas", "reference", "labels", "files")) {
  p <- tempfile("source")
  inp <- asdeq_pipeline_inputs(pipe_dir())
  use <- vapply(strsplit(inp$needed_by, ",", fixed = TRUE), function(s) any(s %in% stages), TRUE)
  for (f in inp$file[use]) {
    q <- file.path(p, f); dir.create(dirname(q), recursive = TRUE, showWarnings = FALSE); file.create(q)
  }
  p
}
new_work <- function() file.path(tempfile("work"), "w")        # does not exist yet

test_that("the pipeline copies match the md5 list and every script is listed", {
  man <- asdeq_pipeline_manifest()
  p <- file.path(pipe_dir(), man$file)
  expect_true(all(file.exists(p)))
  expect_equal(unname(as.character(tools::md5sum(p))), man$md5)
  expect_true(all(man$verified_against_research_record))
  on_disk <- paste0("R/", list.files(file.path(pipe_dir(), "R"), pattern = "\\.R$"))
  expect_setequal(on_disk, man$file[startsWith(man$file, "R/")])
  expect_true(all(man$stage %in% c("setup", ASDEQ_STAGES)))
  expect_true(all(man$role %in% c("setup", "support", "run")))
  expect_equal(man$until[man$file == "R/18_A8_atlas_relabel.R"], "# ======== Part 3")
  expect_equal(nrow(asdeq_pipeline_inputs(pipe_dir())), 34L)       # 27 in the T-1 record, 2 others, 5 raw files of the cohorts stage
})

test_that("a dry run prints the plan and writes nothing", {
  w <- new_work(); p <- file.path(tempfile("none"), "source")
  r <- asdeq_rebuild(p, work_dir = w)
  expect_s3_class(r, "asdeq_rebuild"); expect_true(r$dry_run)
  expect_false(dir.exists(w)); expect_false(dir.exists(p))
  expect_equal(r$stages, c("cohorts", "atlas", "reference", "labels", "files"))
  expect_equal(r$steps$script[r$steps$stage == "cohorts"],
               paste0("cohorts/R/", c("01_load_GSE64018.R", "02_bulk_DE_GSE64018.R", "03_replication_GSE28521.R",
                                      "04_extended_analyses.R", "05_snRNA_Velmeshev.R")))
  expect_equal(r$steps$script[r$steps$stage == "atlas"], c("R/02_tissue_level_and_platform.R", "R/03_atlas_build.R"))
  expect_equal(r$steps$script[r$steps$stage == "reference"], "R/15_A8_reference.R")
  expect_equal(r$steps$script[r$steps$stage == "labels"], "R/18_A8_atlas_relabel.R")
  expect_false("development" %in% r$steps$stage)
  expect_equal(r$steps$order, seq_len(nrow(r$steps)))
  expect_true(all(r$scripts$md5_ok))
  expect_false(any(r$inputs$found))
  expect_true(any(grepl("^Input file missing", r$problems)))
  out <- capture.output(print(r))
  expect_true(any(grepl("dry run", out))); expect_true(any(grepl("Problems", out)))
})

test_that("the dry run counts the input files that exist", {
  p <- fake_source()
  r <- asdeq_rebuild(p, work_dir = new_work())
  expect_true(all(r$inputs$found))
  expect_false(any(grepl("^Input file missing", r$problems)))
  expect_false("data/raw/Velmeshev2023/velmeshev2023_cortex.h5ad" %in% r$inputs$file)      # development not selected
  expect_true("data/raw/Velmeshev2019/rawMatrix/matrix.mtx" %in% r$inputs$file)              # cohorts selected by default
  expect_false("data/raw/Velmeshev2019/rawMatrix/matrix.mtx" %in% asdeq_rebuild(p, work_dir = new_work(), stages = "atlas")$inputs$file)
  r2 <- asdeq_rebuild(p, work_dir = new_work(), stages = c("atlas", "development"))
  expect_true("R/04_development_full_read.R" %in% r2$steps$script)
  expect_true("data/raw/Velmeshev2023/velmeshev2023_cortex.h5ad" %in% r2$inputs$file)
  expect_false(r2$inputs$found[r2$inputs$file == "data/raw/Velmeshev2023/velmeshev2023_cortex.h5ad"])
  r3 <- asdeq_rebuild(p, work_dir = new_work(), check_md5 = TRUE)             # the empty made-up files cannot match the record
  expect_true(any(grepl("differs from the record", r3$problems)))
})

test_that("stages that are left out need their results, and the stage names are checked", {
  p <- fake_source()
  r <- asdeq_rebuild(p, work_dir = new_work(), stages = "labels")
  expect_true(nrow(r$prereqs) > 0L); expect_false(any(r$prereqs$found))
  expect_true(any(grepl("earlier stage missing", r$problems)))
  r2 <- asdeq_rebuild(p, work_dir = new_work(), stages = "atlas", results_dir = tempfile("elsewhere"))
  expect_true(any(grepl("results_dir must be", r2$problems)))
  expect_error(asdeq_rebuild(p, stages = "nonsense"), "Unknown stage")
  expect_equal(asdeq_rebuild(p, work_dir = new_work(), stages = c("files", "atlas"))$stages, c("atlas", "files"))
  expect_equal(asdeq_rebuild(p, work_dir = new_work(), stages = c("files", "atlas", "cohorts"))$stages, c("cohorts", "atlas", "files"))
})

test_that("a changed pipeline script is found, and a real run refuses to start with problems", {
  tmp <- tempfile("pipe"); dir.create(tmp)
  file.copy(list.files(pipe_dir(), full.names = TRUE), tmp, recursive = TRUE)
  cat("# changed\n", file = file.path(tmp, "R", "03_atlas_build.R"), append = TRUE)
  r <- asdeq_rebuild(fake_source(), work_dir = new_work(), pipeline_dir = tmp)
  expect_false(all(r$scripts$md5_ok))
  expect_true(any(grepl("does not match its md5 list", r$problems)))
  w <- new_work()
  expect_error(asdeq_rebuild(file.path(tempfile("none"), "source"), work_dir = w, dry_run = FALSE), "cannot start")
  expect_false(dir.exists(w))
})

test_that("settings.R is written with the three paths and nothing else changed", {
  d <- tempfile("set"); dir.create(d); out <- file.path(d, "settings.R")
  tpl <- file.path(pipe_dir(), "settings.R")
  asdeq_write_settings(tpl, out, "/data/p1", "/data/p1/codework", "/data/p1/data/raw")
  a <- readLines(tpl); b <- readLines(out)
  expect_equal(length(a), length(b))
  expect_equal(sum(a != b), 3L)
  expect_true(any(grepl('^PAPER1_DIR\\s*<- ".*data/p1"', b)))
  expect_true(any(grepl('^CODEWORK_DIR\\s*<- ".*data/p1/codework"', b)))
  expect_true(any(grepl('^DATA_RAW\\s*<- ".*data/p1/data/raw"', b)))
  expect_true(any(grepl("^CW_RESULTS", b)))
  bad <- file.path(d, "bad.R"); writeLines(c("PAPER1_DIR <- 1", "DATA_RAW <- 2"), bad)
  expect_error(asdeq_write_settings(bad, out, "a", "b", "c"), "exactly one line")
})

test_that("the work folder gets the scripts, the input record and settings.R", {
  w <- new_work(); man <- asdeq_pipeline_manifest()
  asdeq_prepare_work_dir(w, pipe_dir(), man, "/p1", "/p1/codework", "/p1/data/raw")
  expect_true(all(file.exists(file.path(w, man$file[startsWith(man$file, "R/")]))))
  expect_true(file.exists(file.path(w, "results", "logs", "01_input_md5.csv")))
  expect_true(file.exists(file.path(w, "settings.R")))
  expect_equal(unname(as.character(tools::md5sum(file.path(w, "R", "20_set_functions.R")))), man$md5[man$file == "R/20_set_functions.R"])
})

test_that("the packages named in the scripts are found", {
  f <- tempfile(fileext = ".R")
  writeLines(c("library(DESeq2)  # library(notused)", "x <- limma::lmFit(1)", "suppressPackageStartupMessages({ library(Matrix) })",
               "y <- base::paste('a')", "if (requireNamespace(\"seqgendiff\", quietly = TRUE)) 1"), f)
  expect_setequal(asdeq_script_packages(f), c("DESeq2", "limma", "Matrix", "seqgendiff"))
  pk <- asdeq_package_state(asdeq_pipeline_manifest(), pipe_dir(), c("atlas", "reference", "labels", "files"))
  expect_true(all(c("DESeq2", "data.table", "metafor", "Matrix") %in% pk$package))
  expect_type(pk$installed, "logical")
  pk2 <- asdeq_package_state(asdeq_pipeline_manifest(), pipe_dir(), c("cohorts", "files"))
  expect_true(all(c("GEOquery", "BRETIGEA", "msigdbr", "limma", "fgsea") %in% pk2$package))
  expect_true(all(c("version_original_run", "version_installed") %in% names(pk2)))
  expect_equal(pk2$version_original_run[pk2$package == "DESeq2"], "1.52.0")
  expect_false("version_original_run" %in% names(pk))
})

# ---- the cohorts stage (chat T-5h) ----
test_that("the cohort copies match their md5 list, and the cohorts stage checks the name of the raw folder", {
  cdir <- asdeq_cohorts_dir(); cman <- asdeq_cohorts_manifest()
  p <- file.path(cdir, cman$file)
  expect_true(all(file.exists(p)))
  expect_equal(unname(as.character(tools::md5sum(p))), cman$md5)
  expect_equal(cman$md5, cman$md5_original)
  on_disk <- paste0("R/", list.files(file.path(cdir, "R"), pattern = "\\.R$"))
  expect_setequal(on_disk, cman$file[startsWith(cman$file, "R/")])
  expect_true(all(cman$role %in% c("setup", "run")))
  inp <- utils::read.csv(file.path(cdir, "cohorts_inputs.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(inp), 22L); expect_false(anyNA(inp$md5)); expect_true(all(nchar(inp$md5) == 32L))
  expect_true(all(paste0("codework/results/", names(ASDEQ_COHORT_COMPARE)) %in% inp$file))
  src <- fake_source()
  r <- asdeq_rebuild(src, work_dir = new_work(), raw_dir = file.path(src, "data", "rawdata"))
  expect_true(any(grepl("must be called 'raw'", r$problems)))
  r2 <- asdeq_rebuild(src, work_dir = new_work(), stages = "atlas", raw_dir = file.path(src, "data", "rawdata"))
  expect_false(any(grepl("must be called 'raw'", r2$problems)))
  expect_true(all(r$scripts$md5_ok)); expect_true(all(c("cohorts", "atlas") %in% r$scripts$stage))
})

test_that("the cohorts settings.R gets the data folder and nothing else changes; the work folder gets the copies", {
  d <- tempfile("cset"); dir.create(d); out <- file.path(d, "settings.R")
  tpl <- file.path(asdeq_cohorts_dir(), "settings.R")
  asdeq_write_cohort_settings(tpl, out, "/data/p1/data/raw")
  a <- readLines(tpl); b <- readLines(out)
  expect_equal(length(a), length(b)); expect_equal(sum(a != b), 1L)
  expect_true(any(grepl('^DATA_DIR <- ".*data/p1/data"', b)))
  bad <- file.path(d, "bad.R"); writeLines("x <- 1", bad)
  expect_error(asdeq_write_cohort_settings(bad, out, "a/raw"), "exactly one line")
  w <- new_work(); cman <- asdeq_cohorts_manifest()
  asdeq_prepare_cohorts_dir(file.path(w, "cohorts"), asdeq_cohorts_dir(), cman, "/p1/data/raw")
  expect_true(all(file.exists(file.path(w, "cohorts", cman$file))))
  expect_true(dir.exists(file.path(w, "cohorts", "results", "logs")))
})

test_that("the cohorts check compares part by part and marks the parts that the later stages read", {
  root <- tempfile("cmp"); nd <- file.path(root, "new"); od <- file.path(root, "old")
  for (d in c(nd, od)) dir.create(file.path(d, "processed"), recursive = TRUE)
  spec <- list("a.rds" = "used1", "processed/b.rds" = "", "c.rds" = "x")
  saveRDS(list(used1 = 1:3, other = "p"), file.path(nd, "a.rds")); saveRDS(list(used1 = 1:3, other = "q"), file.path(od, "a.rds"))
  saveRDS(matrix(c(1, 2), 1), file.path(nd, "processed", "b.rds")); saveRDS(matrix(c(1, 2 + 1e-12), 1), file.path(od, "processed", "b.rds"))
  saveRDS(list(x = 1), file.path(od, "c.rds"))
  ck <- asdeq_compare_cohorts(nd, od, spec)
  expect_equal(ck$result[ck$file == "a.rds" & ck$element == "used1"], "identical")
  expect_false(ck$used[ck$element == "other"]); expect_false(ck$same[ck$element == "other"])
  expect_true(ck$same[ck$file == "processed/b.rds"]); expect_match(ck$result[ck$file == "processed/b.rds"], "^equal")
  expect_equal(ck$result[ck$file == "c.rds"], "MISSING in the rerun"); expect_true(ck$used[ck$file == "c.rds"])
  saveRDS(list(used1 = 1:4), file.path(nd, "a.rds"))
  ck2 <- asdeq_compare_cohorts(nd, od, spec)
  expect_equal(ck2$result[ck2$element == "used1"], "DIFFERENT")
  expect_equal(ck2$result[ck2$element == "other"], "DIFFERENT")
  expect_equal(asdeq_same_object(NULL, NULL), "identical")
  expect_equal(names(ASDEQ_COHORT_COMPARE)[3], "GSE64018_all_results.rds")
})

test_that("the cohorts stage runs the scripts in their own folder, writes the check and stops on a difference", {
  skip_on_cran()
  cd <- tempfile("coh"); dir.create(file.path(cd, "R"), recursive = TRUE)
  writeLines(c("DATA_DIR <- 'x'", "dir.create('results', showWarnings = FALSE)"), file.path(cd, "settings.R"))
  writeLines(c("source('settings.R')", "saveRDS(list(a = 1, b = DATA_DIR), file.path('results', 'toy.rds'))"), file.path(cd, "R", "01_toy.R"))
  cman <- data.frame(file = c("settings.R", "R/01_toy.R"), order = 0:1, role = c("setup", "run"), md5 = "", stringsAsFactors = FALSE)
  src <- tempfile("src"); dir.create(file.path(src, "codework", "results"), recursive = TRUE)
  saveRDS(list(a = 1, b = "other"), file.path(src, "codework", "results", "toy.rds"))
  w <- new_work(); dir.create(w, recursive = TRUE)
  go <- function(spec) asdeq_run_cohorts(w, file.path(w, "results"), cd, cman, file.path(src, "codework"),
                                         file.path(src, "data", "raw"), spec = spec)
  ck <- go(list("toy.rds" = "a"))
  expect_true(all(ck$same[ck$used])); expect_false(ck$same[ck$element == "b"])
  expect_true(file.exists(file.path(w, "results", "cohorts", "cohorts_check.csv")))
  expect_true(any(grepl("set by asdeq_rebuild", readLines(file.path(w, "cohorts", "settings.R")))))
  expect_error(go(list("toy.rds" = "b")), "differ from the stored")
  writeLines("stop('boom')", file.path(cd, "R", "01_toy.R"))
  expect_error(go(list("toy.rds" = "a")), "cohorts stage stopped")
})

test_that("a script runs in its own R process; the stop marker and an error exit work", {
  skip_on_cran()
  w <- tempfile("child"); dir.create(file.path(w, "R"), recursive = TRUE)
  writeLines(c("writeLines(as.character(requireNamespace('data.table', quietly = TRUE)), 'part1.txt')",
               "# ======== Part 2 ========", "writeLines('x', 'part2.txt')"), file.path(w, "R", "toy.R"))
  expect_identical(asdeq_run_script(w, "R/toy.R", "# ======== Part 2"), 0L)
  expect_equal(readLines(file.path(w, "part1.txt")), "TRUE")
  expect_false(file.exists(file.path(w, "part2.txt")))
  expect_identical(asdeq_run_script(w, "R/toy.R", ""), 0L)
  expect_true(file.exists(file.path(w, "part2.txt")))
  writeLines("stop('boom')", file.path(w, "R", "bad.R"))
  expect_false(identical(asdeq_run_script(w, "R/bad.R", ""), 0L))
  expect_true(file.exists(file.path(w, "results", "logs", "console_errors_bad.txt")))
})

# ---- the files stage on made-up results ----
make_fake_results <- function() {
  root <- tempfile("fake"); res <- file.path(root, "results"); cw <- file.path(root, "cw")
  for (d in c(file.path(res, "atlas"), file.path(res, "validation"), file.path(cw, "processed"))) dir.create(d, recursive = TRUE)
  ids <- sprintf("ENSG%011d", 1:30); cohorts <- ASDEQ_SET$cohorts
  coh <- data.table(ensembl = rep(ids, 3), cohort = rep(cohorts, each = 30), b = seq(-0.3, 0.3, length.out = 90), se = 0.1, p = 0.5,
                    label_single = "Inconclusive", label_atlas = "Inconclusive",
                    label_single_BH = "Inconclusive", label_atlas_BH = "Inconclusive")
  pooled <- data.table(ensembl = ids, k = 3L, b_p = 0, se_p = 0.05, label_single = "Equivalent", label_atlas = "Equivalent",
                       label_single_BH = "Equivalent", label_atlas_BH = "Equivalent", smallest_fold = 2^(1.645 * 0.05))
  saveRDS(list(cohort = coh, pooled = pooled, meta = list(rule = "toy")), file.path(res, "atlas", "atlas_L1_labels_A8.rds"))
  A <- list(loo = data.table(ensembl = ids[1:5], omitted = "GSE64018", label_single = "Equivalent"),
            re = data.table(ensembl = ids[1:5], label_single = "Inconclusive"),
            genes = data.table(ensembl = ids, symbol = paste0("G", 1:30), gene_type = "protein_coding", chr = "chr1", extra = 1),
            universes = list(GSE64018 = ids, GSE28521 = ids, Velmeshev_tissue = ids), platform = list(slope = 0.3), meta = list(x = 1))
  saveRDS(A, file.path(res, "atlas", "atlas_core.rds"))
  bm <- seq(1, 300, length.out = 30)
  saveRDS(list(res = data.frame(ensembl = ids, baseMean = bm, stringsAsFactors = FALSE)),
          file.path(res, "atlas", "Velmeshev2019_tissue_PFC_indep_all_genes.rds"))
  set.seed(1); tags <- sprintf("REF_%d", 1001:1200)
  mk <- function() matrix(rnorm(30 * 200, sd = 0.1), 30, 200, dimnames = list(ids, tags))
  refs <- list(tags = tags, genes = stats::setNames(lapply(cohorts, function(x) ids), cohorts),
               B = stats::setNames(lapply(cohorts, function(x) mk()), cohorts), S = stats::setNames(lapply(cohorts, function(x) abs(mk()) + 0.05), cohorts))
  saveRDS(refs, file.path(res, "validation", "SET_ref_matrices.rds"))
  saveRDS(list(res_main = data.frame(baseMean = bm, row.names = ids)), file.path(cw, "GSE64018_all_results.rds"))
  saveRDS(data.frame(gene_id = ids, gene_name = paste0("G", 1:30), stringsAsFactors = FALSE), file.path(cw, "processed", "GENCODE_v40_genes.rds"))
  saveRDS(list(tt_B = data.frame(symbol = paste0("G", 1:30), AveExpr = seq(1, 30), stringsAsFactors = FALSE)),
          file.path(cw, "GSE28521_replication_results.rds"))
  list(root = root, res = res, cw = cw)
}

test_that("the files stage builds the data file, the shuffle files, the manifest and the deciles", {
  fk <- make_fake_results(); out <- file.path(tempfile("out"), "files")
  r <- asdeq_build_files(work_dir = fk$root, results_dir = fk$res, codework_results = fk$cw, out_dir = out,
                         data_version = "toy-1", shuffle_version = "toy-1", verbose = FALSE)
  shuf <- paste0("asdeq_shuffles_", ASDEQ_SET$cohorts, ".rds")
  expect_true(all(file.exists(file.path(out, c("asdeq_L1.rds", "asdeq_expr_deciles.rds", "release_manifest.csv", shuf)))))
  l1 <- readRDS(file.path(out, "asdeq_L1.rds"))
  expect_false(any(grepl("BH", unlist(lapply(l1[c("cohort", "pooled")], names)))))
  expect_equal(names(l1$genes), c("ensembl", "symbol", "gene_type", "chr"))
  expect_equal(l1$meta$data_version, "toy-1")
  expect_true(all(c("label_single_main", "b_p_resc", "q_tost_resc", "has_GSE28521") %in% names(l1$pooled)))
  expect_true(all(c("label_single_main", "lo_resc") %in% names(l1$loo)))
  expect_true(all(c("label_single_main", "lo_re_resc") %in% names(l1$re)))
  expect_equal(l1$meta$fallback$c0, 0.3)
  expect_true(all(l1$pooled$label_single %in% c("Equivalent", "Inconclusive")))
  expect_equal(nrow(l1$cohort), 90L); expect_equal(names(l1$universes), c("GSE64018", "GSE28521", "Velmeshev_tissue"))
  man <- read.csv(file.path(out, "release_manifest.csv"), stringsAsFactors = FALSE)
  expect_equal(man$file, shuf); expect_equal(man$cohort, ASDEQ_SET$cohorts)
  expect_equal(unname(as.character(tools::md5sum(file.path(out, man$file)))), man$md5)
  sh <- readRDS(file.path(out, man$file[1]))
  expect_equal(sh$cohort, "GSE64018"); expect_equal(sh$tags, sprintf("REF_%d", 1001:1200)); expect_equal(sh$data_version, "toy-1")
  dec <- readRDS(file.path(out, "asdeq_expr_deciles.rds"))
  expect_equal(names(dec), ASDEQ_SET$cohorts); expect_equal(length(dec$GSE64018), 30L); expect_true(all(dec$GSE64018 %in% 1:10))
  expect_equal(r$files$file, c("asdeq_L1.rds", "asdeq_expr_deciles.rds", shuf, "release_manifest.csv"))
  expect_equal(names(r$comparison), c("item", "same_as_installed")); expect_equal(nrow(r$comparison), 11L)
  expect_true(all(file.exists(file.path(out, c("rebuild_comparison.csv", "rebuild_files.csv")))))
})

test_that("the files stage stops on wrong reference runs, missing results and a missing reference cache", {
  fk <- make_fake_results(); f <- file.path(fk$res, "validation", "SET_ref_matrices.rds")
  refs <- readRDS(f); refs$tags[1] <- "X"; saveRDS(refs, f)
  expect_error(asdeq_build_files(fk$root, fk$res, fk$cw, tempfile("o"), verbose = FALSE), "REF_1001")
  unlink(f)
  expect_error(asdeq_build_files(tempfile("other_work"), fk$res, fk$cw, tempfile("o"), verbose = FALSE), "can only be made")
  unlink(file.path(fk$res, "atlas", "atlas_core.rds"))
  expect_error(asdeq_build_files(fk$root, fk$res, fk$cw, tempfile("o"), verbose = FALSE), "Missing result file")
})
