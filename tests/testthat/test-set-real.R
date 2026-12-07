# T5: gene sets on the real atlas. The positive control (HALLMARK_OXIDATIVE_PHOSPHORYLATION) is not blind: its value in these
# cohorts was seen in an earlier analysis, before the plan was fixed.
# It is used here only to reproduce the research numbers (Amendment 11, A11.1). Gate S2 FAILED there (pooled label Equivalent, not
# Changed (screening)); this test checks that the package reproduces that failure exactly and does not hide it.
# These tests need the reference shuffle files and are skipped when they are not available.

ox  <- readLines(test_path("fixtures", "oxphos_ensembl.txt"))
fxd <- function(f) utils::read.csv(test_path("fixtures", f), stringsAsFactors = FALSE, check.names = FALSE)
same <- function(a, b, tol = 1e-8) expect_equal(as.numeric(a), as.numeric(b), tolerance = tol)

test_that("the oxidative phosphorylation set reproduces the research numbers (cohorts and pooled)", {
  skip_if_no_shuffles()
  x <- asdeq_set(ox, loo = TRUE, re = TRUE, rank = TRUE)
  expect_s3_class(x, "asdeq_set")
  expect_equal(x$input$n_input, length(ox)); expect_equal(x$input$n_not_matched, 1L)   # one of the 201 Hallmark IDs is not in GENCODE v40 or the results tables
  ref <- fxd("SET_control_results.csv")
  mine <- rbind(x$cohorts[, intersect(names(x$cohorts), names(x$pooled))], x$pooled[, intersect(names(x$cohorts), names(x$pooled))])
  expect_equal(sort(ref$reading), sort(mine$reading))
  for (rd in ref$reading) {
    a <- ref[ref$reading == rd, ]; b <- mine[mine$reading == rd, ]
    for (v in c("m", "M", "SE", "P", "lo", "hi", "tost", "smallest_fold", "P_mixed", "n_ref")) same(b[[v]], a[[v]])
    expect_equal(b$label, a$label)
  }
  pc <- x$pooled; ref_p <- ref[ref$reading == "pooled", ]
  expect_equal(pc$k, ref_p$k); same(pc$Qp, ref_p$Qp); expect_equal(pc$platform_flag, ref_p$platform_flag)
})

test_that("A11.1 printed numbers: genes, means, intervals, shuffle P and labels", {
  skip_if_no_shuffles()
  x <- asdeq_set(ox, loo = FALSE, re = FALSE, rank = FALSE)
  co <- x$cohorts; rd <- function(n) co[co$reading == n, ]
  expect_equal(c(rd("GSE64018")$m, rd("GSE28521_B")$m, rd("Velmeshev_tissue")$m), c(199L, 155L, 189L))
  expect_equal(round(c(rd("GSE64018")$M, rd("GSE28521_B")$M, rd("Velmeshev_tissue")$M), 4), c(-0.2577, -0.0535, 0.0108))
  expect_equal(round(c(rd("GSE64018")$lo, rd("GSE64018")$hi), 4), c(-0.4467, -0.0687))
  expect_equal(round(c(rd("GSE64018")$P, rd("GSE28521_B")$P, rd("Velmeshev_tissue")$P), 3), c(0.030, 0.567, 0.960))
  expect_equal(c(rd("GSE64018")$label, rd("GSE28521_B")$label, rd("Velmeshev_tissue")$label),
               c("Changed (screening)", "Equivalent", "Inconclusive"))
  p <- x$pooled
  expect_equal(p$k, 3L); expect_equal(p$m, 543L)
  expect_equal(round(c(p$M, p$lo, p$hi), 4), c(-0.1012, -0.2014, -0.0009))
  expect_equal(round(c(p$P, p$Qp), 3), c(0.109, 0.257))     # exact 22/201 = 0.1095 (4 digits in the log); Amendment 11 text says 0.110, rounded twice
  expect_equal(p$label, "Equivalent")                      # gate S2 failed: not Changed (screening); reported, not hidden
  expect_true(all(c("S1", "S2", "S3") %in% names(x$texts)))
})

test_that("leave-one-out, random effects and matched random sets equal the research tables", {
  skip_if_no_shuffles()
  x <- asdeq_set(ox)
  lo <- fxd("SET_control_loo.csv")
  for (om in lo$omitted) { a <- lo[lo$omitted == om, ]; b <- x$loo[x$loo$omitted == om, ]
    for (v in c("M", "SE", "lo", "hi", "P")) same(b[[v]], a[[v]]); expect_equal(b$label, a$label) }
  same(x$loo$M[x$loo$omitted == "GSE64018"], -0.040, 5e-2)
  re <- fxd("SET_control_re.csv")
  for (v in c("M_re", "SE_re", "lo_re", "hi_re", "p_re", "tau2")) same(x$re[[v]], re[[v]], 1e-6)
  mt <- fxd("SET_control_matched.csv")
  for (rd in mt$reading) { a <- mt[mt$reading == rd, ]; b <- x$matched[x$matched$reading == rd, ]
    for (v in c("matched_median", "matched_p05", "matched_p95", "share_matched_below_set")) same(b[[v]], a[[if (v == "share_matched_below_set") v else v]])
    same(b$M_set, a$M_set) }
})

test_that("a user bound keeps the shuffle P and Changed, and moves Equivalent and the smallest change rule", {
  skip_if_no_shuffles()
  d <- asdeq_set(ox, loo = FALSE, re = FALSE, rank = FALSE); u <- asdeq_set(ox, bound = 1.5, loo = FALSE, re = FALSE, rank = FALSE)
  same(d$cohorts$P, u$cohorts$P); same(d$pooled$smallest_fold, u$pooled$smallest_fold)
  expect_equal(d$cohorts$label == "Changed (screening)", u$cohorts$label == "Changed (screening)")
  expect_false(u$query$default)
})

test_that("several sets: BH columns, symbols, a set too small, a set with unknown genes", {
  skip_if_no_shuffles()
  l1 <- asdeq_l1(); ids <- unique(l1$cohort$ensembl[l1$cohort$cohort == "GSE64018"])
  tiny <- ids[1:3]                                       # chosen by position, not by value
  syms <- l1$genes$symbol[match(ox[1:30], l1$genes$ensembl)]
  x <- asdeq_set(list(control = ox, tiny = tiny, withsyms = c(syms[!is.na(syms)], "NOT_A_GENE_123", "ENSG00000000000")),
                 loo = FALSE, re = FALSE, rank = FALSE)
  expect_equal(x$input$set_id, c("control", "tiny", "withsyms"))
  expect_true(all(c("q_changed", "q_tost", "label_multi") %in% names(x$cohorts)))
  tn <- x$cohorts[x$cohorts$set_id == "tiny", ]
  expect_true(all(tn$label == "Not testable (NS1)"))
  expect_equal(x$pooled$label[x$pooled$set_id == "tiny"], "Not testable (NS3)")
  expect_true(all(c("S7_NS1", "S7_NS3", "S6") %in% names(x$texts)))
  expect_gte(x$input$n_not_matched[x$input$set_id == "withsyms"], 2L)
  expect_output(print(x), "Not testable")
})

test_that("asdeq_set does not change the random number stream of the caller", {
  skip_if_no_shuffles()
  set.seed(99); a <- runif(1); set.seed(99)
  invisible(asdeq_set(ox[1:60], loo = FALSE, re = FALSE, rank = TRUE))
  expect_equal(runif(1), a)
})

test_that("bad input to asdeq_set stops with a clear message", {
  expect_error(asdeq_set(list()), "empty")
  expect_error(asdeq_set(list(a = "x", a = "y")), "unique")
  expect_error(asdeq_set(list(a = 1:3)), "character vector")
})
