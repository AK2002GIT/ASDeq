# T4: the reproduction check. asdeq_gene("G6PD") must give the numbers of the original per-cohort analysis code
# (reference values in fixtures/g6pd_original_analysis.csv,
# made by dev/07_make_g6pd_fixture.R). G6PD is the reproduction gene; no other gene is named in the tests.

fx <- read.csv(test_path("fixtures", "g6pd_original_analysis.csv"), stringsAsFactors = FALSE)
fxv <- function(kind, name = NULL) { v <- fx[fx$kind == kind & (is.null(name) | fx$name %in% name), ]; stats::setNames(v$value, v$name) }
g <- asdeq_gene("G6PD")
co <- g$cohorts; pl <- g$pooled
coh <- c("GSE64018", "GSE28521_B", "Velmeshev_tissue")

test_that("G6PD is found by symbol and by Ensembl ID, with one row per cohort", {
  expect_equal(g$query$ensembl, "ENSG00000160211")
  expect_equal(asdeq_gene("ENSG00000160211")$pooled, pl)
  expect_equal(co$cohort, coh)
  expect_true(all(co$tested))
})

test_that("cohort estimates equal the original analysis (1e-8; Velmeshev to the 6 typed decimals)", {
  b <- fxv("est_b", coh); se <- fxv("est_se", coh)
  expect_equal(unname(co$b[1:2]), unname(b[1:2]), tolerance = 1e-8)
  expect_equal(unname(co$se[1:2]), unname(se[1:2]), tolerance = 1e-8)
  expect_equal(round(co$b[3], 6), round(unname(b[3]), 6))
  expect_equal(round(co$se[3], 6), round(unname(se[3]), 6))
  expect_equal(round(co$b, 3), c(0.179, -0.010, 0.339))
  expect_equal(round(co$se, 3), c(0.212, 0.127, 0.276))
})

test_that("the pooled row has k = 3 and equals the original analysis within the rounding allowance", {
  expect_equal(pl$k, 3L)
  expect_equal(pl$cohorts, "GSE64018+GSE28521_B+Velmeshev_tissue")
  est_b <- unname(fxv("est_b", coh)); est_se <- unname(fxv("est_se", coh))
  nm5 <- c("pooled", "se", "ci90_low", "ci90_high", "het_p")
  pf <- function(b, s) { p <- asdeq_pool(b, s); c(p$b_p, p$se_p, p$lo, p$hi, p$Qp) }
  base <- pf(est_b, est_se)
  expect_equal(base, unname(fxv("pooled", nm5)), tolerance = 1e-10)   # the pooling formula on the paper inputs gives the paper pooled row
  corners <- expand.grid(db = c(-5e-7, 5e-7), ds = c(-5e-7, 5e-7))      # Amendment 4: the Velmeshev b and SE were typed to 6 decimals
  allow <- apply(sapply(seq_len(nrow(corners)), function(i)
    abs(pf(est_b + c(0, 0, corners$db[i]), est_se + c(0, 0, corners$ds[i])) - base)), 1, max) + 1e-12
  atl <- c(pl$b_p, pl$se_p, pl$lo, pl$hi, pl$Qp)
  expect_true(all(abs(atl - unname(fxv("pooled", nm5))) <= allow))
})

test_that("the printed values of the original analysis come out", {
  expect_equal(round(pl$b_p, 2), 0.08)
  expect_equal(round(100 * (2^c(pl$lo, pl$hi) - 1)), c(-6, 19))
  expect_equal(round(pl$Qp, 2), 0.45)
  expect_equal(round(pl$smallest_fold_main, 2), 1.19)
  p3 <- asdeq_pool(c(0.179, -0.010, 0.339), c(0.212, 0.127, 0.276))     # the same from the 3-decimal inputs
  expect_equal(round(2^(abs(p3$b_p) + ASDEQ$z90 * p3$se_p), 2), 1.19)
})

test_that("TOST P at the five bounds is within 5% of the printed values and gives the same decisions", {
  folds <- c(1.10, 1.15, 1.20, 1.25, 1.30)
  got <- vapply(folds, function(f) asdeq_gene("G6PD", bound = f)$pooled$tost, numeric(1))
  expect_true(all(abs(got / unname(fxv("tost_p")) - 1) <= 0.05))
  expect_identical(got < 0.05, unname(fxv("tost_equivalent")) == 1)
})

test_that("labels and warning texts of the pooled G6PD row: main reading as in the original analysis, result after the array-scale check", {
  expect_equal(pl$label_single_main, "Equivalent")       # the original analysis (V1)
  expect_equal(pl$label_atlas_main, "Inconclusive")
  expect_equal(pl$label_single, "Inconclusive")          # Amendment 13, A13.7 (from the T-6b log)
  expect_equal(pl$label_atlas, "Inconclusive")
  expect_equal(round(pl$b_p_resc, 4), 0.1948)
  expect_equal(round(pl$se_p_resc, 4), 0.1539)
  expect_equal(round(pl$smallest_fold, 3), 1.364)
  expect_equal(round(pl$smallest_fold_main, 3), 1.187)
  expect_true(isTRUE(pl$platform_flag)); expect_true(isTRUE(pl$has_GSE28521))
  expect_true(all(c("G3", "G4", "G5", "G8") %in% names(g$texts)))
  expect_false(any(c(co$label_single, pl$label_single) == "Changed"))
  expect_output(print(g), "Before the array-scale check")
})
