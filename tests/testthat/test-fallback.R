# T1b: the array-scale check (Amendment 12, A12.3; Amendment 13, A13.8 to A13.10) on made-up numbers. No data are read.
# The first example is self-check (a) of the research script R/25 (c0 = 0.25), whose labels were worked out by hand there.

toy_fb <- function() {
  co <- data.frame(ensembl = c("g1", "g1", "g2", "g2", "g3", "g4", "g5", "g5"),
                   cohort  = c("GSE64018", "GSE28521_B", "GSE64018", "GSE28521_B", "GSE64018", "GSE28521_B", "GSE64018", "GSE28521_B"),
                   b  = c(0.05, 0.02, 0.20, 0.05, 0.01, 0.02, 0.5, 0.15),
                   se = c(0.05, 0.02, 0.10, 0.03, 0.05, 0.03, 0.1, 0.05), stringsAsFactors = FALSE)
  co$lo <- co$b - ASDEQ$z90 * co$se; co$hi <- co$b + ASDEQ$z90 * co$se
  co$label_single <- "x"; co$label_atlas <- "x"
  pp <- asdeq_pool_by(co$ensembl, co$b, co$se)
  pl <- data.frame(ensembl = pp$ensembl, k = pp$k, b_p = pp$b, se_p = pp$se, lo = pp$lo, hi = pp$hi,
                   label_single = c("Equivalent", "Equivalent", "Equivalent", "Equivalent", "Changed"),
                   label_atlas  = c("Equivalent", "Equivalent", "Equivalent", "Equivalent", "Changed"), stringsAsFactors = FALSE)
  pl$smallest_fold <- 2^(abs(pl$b_p) + ASDEQ$z90 * pl$se_p)
  pl$`rules_out_1.2` <- abs(pl$b_p) + ASDEQ$z90 * pl$se_p < ASDEQ$bound
  list(cohort = co, pooled = pl,
       loo = data.frame(ensembl = character(), omitted = character(), label_single = character(), stringsAsFactors = FALSE),
       re = data.frame(ensembl = character(), label_single = character(), stringsAsFactors = FALSE),
       platform = list(slope = 0.25), meta = list())
}

test_that("the R/25 example gives the labels worked out by hand", {
  x <- asdeq_apply_fallback(toy_fb())
  p <- as.data.frame(x$pooled)
  want <- c("Equivalent", "Inconclusive", "Equivalent", "Inconclusive", "Changed")
  expect_equal(p$label_single, want)
  expect_equal(p$label_atlas, want)
  expect_equal(p$has_GSE28521, c(TRUE, TRUE, FALSE, TRUE, TRUE))
  expect_equal(p$b_p_resc[p$ensembl == "g2"], 0.2, tolerance = 1e-12)
  expect_equal(p$smallest_fold[p$ensembl == "g2"], 2^(0.2 + ASDEQ$z90 / sqrt(1 / 0.01 + 1 / 0.0144)), tolerance = 1e-12)
  expect_equal(p$smallest_fold[p$ensembl == "g3"], p$smallest_fold_main[p$ensembl == "g3"])
  expect_equal(p$label_single_main, toy_fb()$pooled$label_single)
  expect_true(all(p$smallest_fold >= p$smallest_fold_main))
  expect_equal(x$meta$fallback$c0, 0.25)
  expect_error(asdeq_apply_fallback(x), "already applied")
})

test_that("the GSE28521 cohort rows get the same check; other cohort rows are not touched", {
  x <- asdeq_apply_fallback(toy_fb())
  co <- as.data.frame(x$cohort)
  i28 <- co$cohort == "GSE28521_B"
  expect_equal(co$b_resc[i28], co$b[i28] / 0.25)
  expect_equal(co$se_resc[i28], co$se[i28] / 0.25)
  expect_true(all(is.na(co$b_resc[!i28])))
  expect_equal(co$q_tost_resc[i28], p.adjust(asdeq_tost(co$b[i28] / 0.25, co$se[i28] / 0.25), "BH"))
  expect_equal(co$label_single[!i28], co$label_single_main[!i28])
  p <- as.data.frame(x$pooled)                    # a k = 1 GSE28521 row takes the q of its cohort row
  expect_equal(p$q_tost_resc[p$ensembl == "g4"], co$q_tost_resc[co$ensembl == "g4"])
})

test_that("only Equivalent can change, and only into Inconclusive", {
  expect_equal(asdeq_fb_label(c("Changed", "Equivalent", "Inconclusive", "Not testable", NA), rep(FALSE, 5), rep(TRUE, 5)),
               c("Changed", "Inconclusive", "Inconclusive", "Not testable", NA))
  expect_equal(asdeq_fb_label("Equivalent", NA, TRUE), "Inconclusive")       # a failed rescaled fit is not inside
  expect_equal(asdeq_fb_label("Equivalent", FALSE, FALSE), "Equivalent")     # rows without GSE28521 are not touched
  expect_equal(asdeq_inside(c(-0.2, -0.263, NA), c(0.2, 0.2, 0.1), 0.263), c(TRUE, FALSE, FALSE))
  expect_equal(asdeq_fb_excl(0.1, 0.1, 0.4, 0.3, TRUE), 0.4 + ASDEQ$z90 * 0.3)
  expect_equal(asdeq_fb_excl(0.1, 0.1, NA, NA, TRUE), 0.1 + ASDEQ$z90 * 0.1)
  expect_error(asdeq_c0(list(slope = NA)), "platform slope")
})

test_that("leave-one-out and random effects: c0 = 1 changes nothing, and c0 = 0.25 rescales the array only", {
  set.seed(7)
  ids <- paste0("h", 1:6)
  co <- data.frame(ensembl = rep(ids, each = 3), cohort = rep(ASDEQ_L1_COHORTS, 6),
                   b = round(rnorm(18, 0, 0.08), 3), se = rep(c(0.08, 0.04, 0.12), 6), stringsAsFactors = FALSE)
  pp <- asdeq_pool_by(co$ensembl, co$b, co$se)
  pl <- data.frame(ensembl = pp$ensembl, k = pp$k, b_p = pp$b, se_p = pp$se)
  loo <- do.call(rbind, lapply(ASDEQ_L1_COHORTS, function(om) {
    k <- co$cohort != om; q <- asdeq_pool_by(co$ensembl[k], co$b[k], co$se[k])
    data.frame(ensembl = q$ensembl, omitted = om, b_p = q$b, se_p = q$se, lo = q$lo, hi = q$hi, stringsAsFactors = FALSE)
  }))
  re <- data.frame(ensembl = ids)
  r1 <- asdeq_fb_rescale(co, pl, loo, re, c0 = 1)
  keep <- loo$omitted != "GSE28521_B"
  expect_lt(max(abs(r1$loo$b_p_resc[keep] - loo$b_p[keep])), 1e-12)
  expect_true(all(is.na(r1$loo$b_p_resc[!keep])))
  fit <- metafor::rma(yi = co$b[1:3], sei = co$se[1:3], method = "REML", test = "knha", level = 90)
  expect_equal(r1$re$lo_re_resc[1], fit$ci.lb, tolerance = 1e-10)
  r4 <- asdeq_fb_rescale(co, pl, loo, re, c0 = 0.25)
  i <- which(loo$ensembl == "h1" & loo$omitted == "Velmeshev_tissue")
  b2 <- c(co$b[1], co$b[2] / 0.25); s2 <- c(co$se[1], co$se[2] / 0.25); w <- 1 / s2^2
  expect_equal(r4$loo$b_p_resc[i], sum(w * b2) / sum(w), tolerance = 1e-12)
  expect_equal(r4$loo$se_p_resc[i], sqrt(1 / sum(w)), tolerance = 1e-12)
  fit4 <- metafor::rma(yi = c(co$b[1], co$b[2] / 0.25, co$b[3]), sei = c(co$se[1], co$se[2] / 0.25, co$se[3]),
                       method = "REML", test = "knha", level = 90)
  expect_equal(r4$re$hi_re_resc[1], fit4$ci.ub, tolerance = 1e-10)
})
