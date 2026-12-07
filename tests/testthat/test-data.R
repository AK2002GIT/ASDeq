# T3: the pooled bulk cortex data file inside the package. Failure messages show counts and maximum differences only, never gene values.

test_that("the data file has the expected shape and no forbidden content", {
  l1 <- asdeq_l1()
  expect_equal(names(l1), c("cohort", "pooled", "loo", "re", "genes", "universes", "platform", "meta"))
  expect_equal(c(nrow(l1$cohort), nrow(l1$pooled), nrow(l1$loo), nrow(l1$re), nrow(l1$genes)),
               c(51747L, 28002L, 18906L, 6302L, 61498L))
  expect_equal(sort(unique(l1$cohort$cohort)), c("GSE28521_B", "GSE64018", "Velmeshev_tissue"))
  nm <- unlist(lapply(l1[c("cohort", "pooled", "loo", "re", "genes")], names))
  expect_equal(sum(grepl("BH|gandal|sfari|brainspan|Individual|donor", nm, ignore.case = TRUE)), 0L)
})

test_that("the rule constants equal the ones used to build the atlas", {
  m <- asdeq_l1()$meta$core_meta
  expect_equal(m$bound_log2, ASDEQ$bound)
  expect_equal(m$z90, ASDEQ$z90)
})

test_that("every label field is filled; the one random-effects gap is the known one", {
  l1 <- asdeq_l1()
  filled <- c(sum(is.na(l1$cohort$label_single)), sum(is.na(l1$cohort$label_atlas)),
              sum(is.na(l1$pooled$label_single)), sum(is.na(l1$pooled$label_atlas)), sum(is.na(l1$loo$label_single)),
              sum(is.na(l1$cohort$label_single_main)), sum(is.na(l1$cohort$label_atlas_main)),
              sum(is.na(l1$pooled$label_single_main)), sum(is.na(l1$pooled$label_atlas_main)), sum(is.na(l1$loo$label_single_main)))
  expect_equal(filled, rep(0L, 10))
  expect_equal(sum(is.na(l1$re$label_single)), 1L)    # text G6
  expect_equal(sum(is.na(l1$re$label_single_main)), 1L)
  empty <- sum(c(l1$cohort$label_single, l1$cohort$label_atlas, l1$pooled$label_single, l1$pooled$label_atlas) == "")
  expect_equal(empty, 0L)
})

test_that("the pooled table can be recomputed from the cohort table", {
  l1 <- asdeq_l1(); co <- l1$cohort; pl <- l1$pooled
  set.seed(20261027)
  ids <- sample(pl$ensembl, 300)
  got <- t(vapply(ids, function(id) {
    x <- co[co$ensembl == id, ]
    r <- asdeq_pool(x$b, x$se)
    c(r$k, r$b_p, r$se_p, r$Q, r$lo, r$hi, r$p)
  }, numeric(7)))
  want <- as.matrix(pl[match(ids, pl$ensembl), c("k", "b_p", "se_p", "Q", "lo", "hi", "p")])
  dimnames(got) <- dimnames(want) <- NULL
  expect_lt(max(abs(got - want)), 1e-8)
})

test_that("interval, TOST and atlas-wide q of the pooled table recompute (genes with k >= 2)", {
  p2 <- asdeq_l1()$pooled
  p2 <- p2[p2$k >= 2L, ]
  ci <- asdeq_interval(p2$b_p, p2$se_p)
  expect_lt(max(abs(ci$lo - p2$lo)), 1e-10)
  expect_lt(max(abs(ci$hi - p2$hi)), 1e-10)
  expect_lt(max(abs(asdeq_tost(p2$b_p, p2$se_p) - p2$tost)), 1e-10)
  expect_lt(max(abs(asdeq_atlas_q(p2$b_p, p2$se_p) - p2$q_tost)), 1e-10)
  ex <- asdeq_excludable(p2$b_p, p2$se_p)
  expect_lt(max(abs(ex$fold - p2$smallest_fold_main)), 1e-10)
  e_fb <- asdeq_fb_excl(p2$b_p, p2$se_p, p2$b_p_resc, p2$se_p_resc, p2$has_GSE28521)
  expect_lt(max(abs(2^e_fb - p2$smallest_fold)), 1e-10)
  expect_equal(sum((e_fb < ASDEQ$bound) != p2$`rules_out_1.2`), 0L)
  expect_true(all(p2$smallest_fold >= p2$smallest_fold_main))
})

test_that("the label rules reproduce the stored main labels", {
  l1 <- asdeq_l1(); co <- l1$cohort; pl <- l1$pooled
  expect_equal(sum(asdeq_label(co$changed_A8, co$lo, co$hi, reading = "single") != co$label_single_main), 0L)
  expect_equal(sum(asdeq_label(co$changed_A8, q_tost = co$q_tost, reading = "atlas") != co$label_atlas_main), 0L)
  p2 <- pl[pl$k >= 2L, ]
  expect_equal(sum(asdeq_label(p2$changed_A8, p2$lo, p2$hi, reading = "single") != p2$label_single_main), 0L)
  expect_equal(sum(asdeq_label(p2$changed_A8, q_tost = p2$q_tost, reading = "atlas") != p2$label_atlas_main), 0L)
})

test_that("the array-scale check reproduces the stored labels (data version 2, stored as L1-2)", {
  l1 <- asdeq_l1(); co <- l1$cohort; pl <- l1$pooled; loo <- l1$loo; re <- l1$re; B <- ASDEQ$bound
  expect_equal(l1$meta$data_version, "L1-2")
  c0 <- asdeq_c0(l1$platform)
  expect_equal(l1$meta$fallback$c0, c0)
  expect_equal(round(c0, 6), 0.333846)
  rs <- asdeq_fb_rescale(co, pl, loo, re[0, ], c0, refit_re = FALSE)
  for (nm in names(rs$cohort)) expect_lt(max(abs(rs$cohort[[nm]] - co[[nm]]), na.rm = TRUE), 1e-12)
  for (nm in names(rs$loo)) expect_lt(max(abs(rs$loo[[nm]] - loo[[nm]]), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(rs$pooled$b_p_resc - pl$b_p_resc)), 1e-12)
  expect_identical(rs$pooled$has_GSE28521, pl$has_GSE28521)
  q <- asdeq_fb_q(co, pl, B)
  expect_lt(max(abs(q$cohort - co$q_tost_resc), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(q$pooled - pl$q_tost_resc), na.rm = TRUE), 1e-12)
  is28 <- co$cohort == "GSE28521_B"
  expect_equal(sum(asdeq_fb_label(co$label_single_main, asdeq_inside(co$lo_resc, co$hi_resc, B), is28) != co$label_single), 0L)
  expect_equal(sum(asdeq_fb_label(co$label_atlas_main, q$cohort < 0.05, is28) != co$label_atlas), 0L)
  expect_equal(sum(asdeq_fb_label(pl$label_single_main, asdeq_inside(pl$lo_resc, pl$hi_resc, B), pl$has_GSE28521) != pl$label_single), 0L)
  expect_equal(sum(asdeq_fb_label(pl$label_atlas_main, q$pooled < 0.05, pl$has_GSE28521) != pl$label_atlas), 0L)
  expect_equal(sum(asdeq_fb_label(loo$label_single_main, asdeq_inside(loo$lo_resc, loo$hi_resc, B), loo$omitted != "GSE28521_B")
                   != loo$label_single), 0L)
  set.seed(20261115)
  i <- sort(sample(nrow(re), 150))
  rr <- asdeq_fb_rescale(co, pl, loo[0, ], re[i, ], c0)$re
  for (nm in names(rr)) expect_lt(max(abs(rr[[nm]] - re[i, nm]), na.rm = TRUE), 1e-8)
})

test_that("the check only turns Equivalent into Inconclusive, and the U1 counts of Amendment 13 come back", {
  l1 <- asdeq_l1()
  for (tb in list(l1$cohort, l1$pooled, l1$loo, l1$re)) {
    d <- !is.na(tb$label_single) & tb$label_single != tb$label_single_main
    expect_true(all(tb$label_single_main[d] == "Equivalent" & tb$label_single[d] == "Inconclusive"))
  }
  for (tb in list(l1$cohort, l1$pooled)) {
    d <- tb$label_atlas != tb$label_atlas_main
    expect_true(all(tb$label_atlas_main[d] == "Equivalent" & tb$label_atlas[d] == "Inconclusive"))
  }
  p2 <- l1$pooled[l1$pooled$k >= 2L, ]
  expect_equal(nrow(p2), 17443L)
  expect_equal(c(sum(p2$label_atlas == "Equivalent"), sum(p2$label_single == "Equivalent"), sum(p2$label_single == "Changed")),
               c(1143L, 4607L, 3L))
  expect_equal(c(sum(p2$label_atlas_main == "Equivalent"), sum(p2$label_single_main == "Equivalent")), c(2742L, 5846L))
  p1 <- l1$pooled[l1$pooled$k == 1L, ]; co <- l1$cohort
  j <- match(p1$ensembl, co$ensembl)
  expect_identical(p1$label_single, co$label_single[j])
  expect_identical(p1$label_atlas, co$label_atlas[j])
})
