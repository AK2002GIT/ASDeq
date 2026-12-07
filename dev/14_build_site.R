# dev/14_build_site.R
# ASDeq package, chat T-5d (15 Nov 2026). Writes the data file of the static one-gene page, site/asdeq_data.js, from the L1 data
# file of the package (data version L1-2) and the fixed display texts; and a check file with the R results, which the page code
# is tested against (..\rebuild_check\T5d\site_check.json; not part of the page or the repository).
# Run by dev/15_batch_T5d.R, or alone from ASDeq_pkg:  source("dev/14_build_site.R")     Log: dev/logs/14_build_site_log.txt
# Prints sizes, counts and maximum differences only. Time: about 1 to 3 minutes. The last value is TRUE or FALSE.

if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first: the working directory must be the ASDeq_pkg folder.")
need <- c("devtools", "jsonlite")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install these packages first, then run again:\n  install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")
dir.create(file.path("dev", "logs"), recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path("dev", "logs", "14_build_site_log.txt"), open = "wt")
sink(log_con, split = TRUE)
ok14 <- tryCatch({
  cat("Section: 14_build_site | started", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string, "\n\n")
  devtools::load_all(quiet = TRUE)
  l1 <- asdeq_l1()
  if (!identical(l1$meta$data_version, "L1-2")) stop("The package L1 file is not L1-2. Run dev/13_T5d_fallback.R first.")
  co <- l1$cohort; pl <- l1$pooled; loo <- l1$loo; re <- l1$re; gn <- l1$genes; tx <- asdeq_texts()
  CN <- ASDEQ_L1_COHORTS

  # gene index: every GENCODE v40 gene, then the result IDs without a GENCODE v40 name
  ids <- unique(c(gn$ensembl, pl$ensembl, co$ensembl))
  sym <- gn$symbol[match(ids, gn$ensembl)]; sym[is.na(sym)] <- ""
  gi <- function(x) { m <- match(x, ids); if (anyNA(m)) stop("an ID is missing from the gene index"); m - 1L }
  uni <- l1$universes
  nt <- vapply(seq_along(CN), function(k) {
    tested <- ids %in% co$ensembl[co$cohort == CN[k]]
    inu <- ids %in% uni[[c("GSE64018", "GSE28521", "Velmeshev_tissue")[k]]]
    ifelse(tested, "T", ifelse(inu, "3", "1"))
  }, character(length(ids)))
  nt_str <- paste(apply(nt, 1, paste, collapse = ""), collapse = "")
  cat("gene index:", length(ids), "IDs |", sum(nzchar(sym)), "with a GENCODE v40 name\n")
  cat("cohort lo/hi against b -/+ 1.645 SE, max difference:", signif(max(abs(co$lo - (co$b - 1.645 * co$se)), abs(co$hi - (co$b + 1.645 * co$se))), 3), "\n")

  D <- list(
    meta = list(data_version = sub("^L1-", "", l1$meta$data_version),   # shown as "data version 2" (T-5g)
                data_built_on = l1$meta$built_on, page_built_on = format(Sys.time(), "%Y-%m-%d %H:%M"),
                bound = ASDEQ$bound, z90 = ASDEQ$z90, alpha = ASDEQ$alpha, c0 = asdeq_c0(l1$platform),
                platform_flag = isTRUE(l1$platform$flag), package_version = unname(read.dcf("DESCRIPTION")[1, "Version"])),
    cohorts = CN,
    texts = stats::setNames(as.list(tx$text), tx$id),
    ids = ids, sym = sym, nt = nt_str,
    co = list(g = gi(co$ensembl), c = match(co$cohort, CN) - 1L, b = co$b, se = co$se, lo = co$lo, hi = co$hi,
              p = signif(co$p, 4), ch = as.integer(co$changed_A8)),
    pl = list(g = gi(pl$ensembl), ch = as.integer(pl$changed_A8)),
    loo = list(g = gi(loo$ensembl), om = match(loo$omitted, CN) - 1L, ch = as.integer(loo$label_single_main == "Changed")),
    re = list(g = gi(re$ensembl), b = re$b_re, se = re$se_re, lo = re$lo_re, hi = re$hi_re, p = signif(re$p_re, 4),
              tau2 = signif(re$tau2, 4), ch = ifelse(is.na(re$label_single_main), -1L, as.integer(re$label_single_main == "Changed")),
              lo_r = re$lo_re_resc, hi_r = re$hi_re_resc))
  if (anyNA(D$co$c) || anyNA(D$loo$om) || anyNA(D$co$ch) || anyNA(D$pl$ch)) stop("an empty field in the page data")
  js <- paste0("// ASDeq one-gene page data, data version ", D$meta$data_version, ". Derived statistics only. Made by dev/14_build_site.R.\n",
               "window.ASDEQ_DATA = ", jsonlite::toJSON(D, digits = NA, auto_unbox = TRUE, na = "null"), ";\n")
  dir.create("site", showWarnings = FALSE)
  writeLines(js, file.path("site", "asdeq_data.js"), useBytes = TRUE)
  cat(sprintf("written: site/asdeq_data.js | %.2f MB\n", file.size(file.path("site", "asdeq_data.js")) / 1024^2))

  # check file: the stored results of every row, and asdeq_gene() at two user bounds for 300 genes
  set.seed(20261115)
  chg <- pl$ensembl[pl$label_single != pl$label_single_main | pl$label_atlas != pl$label_atlas_main]
  samp <- unique(c(sample(pl$ensembl, 200), sample(chg, 100), "ENSG00000160211"))
  one <- function(id, fold) {
    x <- asdeq_gene(id, bound = fold)
    list(id = id, fold = if (is.null(fold)) NULL else fold,
         co = list(s = x$cohorts$label_single, a = x$cohorts$label_atlas, sm = x$cohorts$label_single_main, am = x$cohorts$label_atlas_main,
                   f = x$cohorts$smallest_fold, q = x$cohorts$q_tost),
         pl = list(s = x$pooled$label_single, a = x$pooled$label_atlas, sm = x$pooled$label_single_main, am = x$pooled$label_atlas_main,
                   f = x$pooled$smallest_fold, fm = x$pooled$smallest_fold_main, q = x$pooled$q_tost, qr = x$pooled$q_tost_resc,
                   b = x$pooled$b_p, lo = x$pooled$lo, hi = x$pooled$hi, p = x$pooled$p, Qp = x$pooled$Qp, k = x$pooled$k),
         loo = list(s = x$loo$label_single, sm = x$loo$label_single_main), re = list(s = x$re$label_single, sm = x$re$label_single_main),
         texts = names(x$texts))
  }
  t0 <- Sys.time()
  look <- c(lapply(samp, one, fold = NULL), lapply(samp, one, fold = 1.1), lapply(samp, one, fold = 1.5))
  cat(sprintf("asdeq_gene() for %d genes at the default bound and at 1.1 and 1.5: %.1f min\n", length(samp),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  CHK <- list(stored = list(pl = list(g = gi(pl$ensembl), s = pl$label_single, a = pl$label_atlas, sm = pl$label_single_main,
                                      am = pl$label_atlas_main, f = pl$smallest_fold, b = pl$b_p, se = pl$se_p),
                            co = list(g = gi(co$ensembl), c = match(co$cohort, CN) - 1L, s = co$label_single, a = co$label_atlas),
                            loo = list(g = gi(loo$ensembl), om = match(loo$omitted, CN) - 1L, s = loo$label_single),
                            re = list(g = gi(re$ensembl), s = re$label_single)),
              lookups = look)
  dir.create(file.path("..", "rebuild_check", "T5d"), recursive = TRUE, showWarnings = FALSE)
  f_chk <- file.path("..", "rebuild_check", "T5d", "site_check.json")
  writeLines(jsonlite::toJSON(CHK, digits = NA, auto_unbox = TRUE, na = "null", null = "null"), f_chk, useBytes = TRUE)
  cat(sprintf("written: %s | %.2f MB\n", normalizePath(f_chk, winslash = "/"), file.size(f_chk) / 1024^2))
  cat("\n# ---- END OF SECTION 1 ----\n")
  TRUE
}, error = function(e) { cat("\nERROR in 14_build_site:", conditionMessage(e), "\n"); FALSE },
   finally = { sink(); close(log_con) })
ok14
