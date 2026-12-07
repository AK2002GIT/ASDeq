# T1: the rules on made-up numbers (worked by hand). No data are read.

test_that("the bound is 0.263 log2 by default and a user fold is converted", {
  expect_equal(asdeq_bound_log2(), 0.263)
  expect_equal(asdeq_bound_log2(1.5), log2(1.5))
  expect_error(asdeq_bound_log2(1))
  expect_error(asdeq_bound_log2("a"))
  expect_error(asdeq_bound_log2(c(1.2, 1.5)))
})

test_that("the 90% interval is b plus or minus 1.645 SE", {
  ci <- asdeq_interval(0.14, 0.1)
  expect_equal(ci$lo, 0.14 - 0.1645)
  expect_equal(ci$hi, 0.14 + 0.1645)
})

test_that("TOST P follows the normal form of rule 2.2", {
  expect_equal(asdeq_tost(0, 0.1), 0.004269, tolerance = 1e-3)   # pnorm(-2.63)
  expect_equal(asdeq_tost(0.263, 0.1), 0.5)                       # exactly at the bound
  expect_equal(asdeq_tost(0.1, 0.1), asdeq_tost(-0.1, 0.1))        # symmetric in b
  expect_gt(asdeq_tost(0.4, 0.1), 0.5)                            # outside the bound
})

test_that("the smallest excludable change is 2^(|b| + 1.645 SE)", {
  e <- asdeq_excludable(0, 0.1)
  expect_equal(e$log2, 0.1645)
  expect_equal(e$fold, 1.12078, tolerance = 1e-4)
  expect_true(e$rules_out)                                         # 0.1645 < 0.263
  e2 <- asdeq_excludable(0.14, sqrt(1 / 125))
  expect_equal(e2$fold, 1.22021, tolerance = 1e-4)
  expect_false(e2$rules_out)                                       # 0.2871 > 0.263
  expect_true(asdeq_excludable(0.14, sqrt(1 / 125), bound = log2(1.5))$rules_out)
  expect_equal(asdeq_excludable(-0.14, 0.1)$log2, asdeq_excludable(0.14, 0.1)$log2)  # sign does not matter
})

test_that("single-gene labels: Changed, Equivalent, Inconclusive and the strict edges", {
  lab <- asdeq_label(changed = c(TRUE, FALSE, FALSE, FALSE),
                     lo = c(-0.5, -0.2, -0.3, -0.263), hi = c(0.5, 0.2, 0.2, 0.2), reading = "single")
  expect_equal(lab, c("Changed", "Equivalent", "Inconclusive", "Inconclusive"))   # lo = -bound is not inside
  expect_equal(asdeq_label(FALSE, lo = -0.2, hi = 0.263, reading = "single"), "Inconclusive")   # hi = bound is not inside
})

test_that("atlas-wide labels use q < 0.05 and not-testable units are named as such", {
  lab <- asdeq_label(changed = rep(FALSE, 4), q_tost = c(0.001, 0.0499, 0.05, NA),
                     reading = "atlas", nt = c(NA, NA, NA, "NT5"))
  expect_equal(lab, c("Equivalent", "Equivalent", "Inconclusive", "Not testable"))
  expect_equal(asdeq_label(TRUE, q_tost = 0.001, reading = "atlas"), "Changed")   # Changed wins
})

test_that("a missing value needed for a label stops the function", {
  expect_error(asdeq_label(FALSE, lo = NA_real_, hi = 0.1, reading = "single"))
  expect_error(asdeq_label(NA, lo = -0.1, hi = 0.1, reading = "single"))
})

test_that("a user bound changes Equivalent but not Changed", {
  expect_equal(asdeq_label(FALSE, lo = -0.4, hi = 0.4, reading = "single"), "Inconclusive")
  expect_equal(asdeq_label(FALSE, lo = -0.4, hi = 0.4, reading = "single", bound = asdeq_bound_log2(1.5)), "Equivalent")
  expect_equal(asdeq_label(TRUE, lo = -0.4, hi = 0.4, reading = "single", bound = asdeq_bound_log2(1.5)), "Changed")
})

test_that("Changed is shown as Changed (screening) and nothing else changes", {
  x <- c("Changed", "Equivalent", "Inconclusive", "Not testable", NA)
  expect_equal(asdeq_display_label(x), c("Changed (screening)", "Equivalent", "Inconclusive", "Not testable", NA))
  expect_equal(asdeq_display_label("Changed (screening)"), "Changed (screening)")
})

test_that("fixed-effect pooling of two cohorts matches the hand calculation", {
  # b = 0.2 and -0.1, SE = 0.1 and 0.2: weights 100 and 25; pooled b = 0.14; SE = sqrt(1/125); Q = 0.36 + 1.44 = 1.8
  r <- asdeq_pool(c(0.2, -0.1), c(0.1, 0.2))
  expect_equal(r$k, 2L)
  expect_equal(r$b_p, 0.14)
  expect_equal(r$se_p, sqrt(1 / 125))
  expect_equal(r$Q, 1.8)
  expect_equal(r$lo, 0.14 - 1.645 * sqrt(1 / 125))
  expect_equal(r$hi, 0.14 + 1.645 * sqrt(1 / 125))
  expect_equal(r$p, 0.1175, tolerance = 2e-3)
  expect_equal(r$Qp, 0.1797, tolerance = 2e-3)
  expect_equal(asdeq_tost(r$b_p, r$se_p), 0.0846, tolerance = 2e-3)
})

test_that("one cohort pools to itself, and unusable cohorts are dropped", {
  r1 <- asdeq_pool(0.3, 0.05)
  expect_equal(c(r1$k, r1$b_p, r1$se_p, r1$Q), c(1, 0.3, 0.05, 0))
  expect_true(is.na(r1$Qp))
  r2 <- asdeq_pool(c(0.3, 0.2, 0.1), c(0.05, NA, 0))
  expect_equal(r2$k, 1L)
  expect_equal(asdeq_pool(c(NA_real_, NA_real_), c(0.1, 0.1))$k, 0L)
})
