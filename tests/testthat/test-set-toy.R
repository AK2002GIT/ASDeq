# S1 (A10.12): the set engine on a made-up example with hand-worked answers. No real data and no shuffle files needed.
tt <- toy_set(); rt <- asdeq_set_prepare(tt$ref)
r  <- asdeq_set_score(tt$sets, tt$obs, rt, re = TRUE, loo = TRUE)
g  <- function(tab, s, rd) tab[set_id == s & reading == rd]

test_that("S1 in GSE64018: mean, SE, shuffle P, interval, TOST, smallest change, label, checks", {
  a <- g(r$cohort, "S1", "GSE64018")
  expect_equal(a$m, 5L); expect_equal(a$M, 0.3); expect_equal(a$SE, 0.2)
  expect_equal(a$P, 1/4); expect_equal(a$Tz, 11); expect_equal(a$P_mixed, 1/4)
  expect_equal(c(a$lo, a$hi), c(0.3 - 1.645 * 0.2, 0.3 + 1.645 * 0.2))
  expect_equal(a$tost, max(pnorm((0.3 - 0.263) / 0.2), 1 - pnorm((0.3 + 0.263) / 0.2)))
  expect_equal(a$smallest_fold, 2^(0.3 + 1.645 * 0.2)); expect_false(a$rules_out)
  expect_equal(a$label, "Inconclusive")
  expect_equal(a$vs_rest, 0.3 - 4.1 / 12)
  expect_true(a$large_set); expect_false(a$low_coverage)
})

test_that("S1 in the other cohorts and pooled", {
  b <- g(r$cohort, "S1", "GSE28521_B")
  expect_equal(c(b$M, b$SE, b$P, b$P_mixed), c(0.05, 0.1, 3/4, 3/4)); expect_equal(b$label, "Equivalent")
  expect_equal(g(r$cohort, "S1", "Velmeshev_tissue")$label, "Not testable (NS1)")
  p <- g(r$pooled, "S1", "pooled")
  expect_equal(p$k, 2); expect_equal(p$M, 0.1); expect_equal(p$SE, sqrt(1 / 125)); expect_equal(p$P, 3/4)
  expect_equal(p$Q, 1.25); expect_equal(p$Qp, pchisq(1.25, 1, lower.tail = FALSE)); expect_equal(p$Tz, 5.625)
  expect_equal(p$P_mixed, 1/4); expect_equal(p$label, "Equivalent")
  expect_true(p$platform_flag); expect_false(p$single_cohort)
})

test_that("S1 Not testable rules, low coverage, single cohort, three cohorts, leave-one-out, random effects", {
  expect_equal(g(r$cohort, "S3", "Velmeshev_tissue")$label, "Not testable (NS2)")
  expect_equal(g(r$cohort, "S3", "GSE64018")$label, "Not testable (NS1)")
  expect_equal(g(r$pooled, "S3", "pooled")$label, "Not testable (NS3)")
  expect_true(g(r$cohort, "S4", "GSE64018")$low_coverage)
  expect_equal(g(r$cohort, "S4", "GSE64018")$M, 0.3)
  p5 <- g(r$pooled, "S5", "pooled")
  expect_true(p5$single_cohort); expect_equal(c(p5$M, p5$SE, p5$P), c(0.5, 0.2, 1/4))
  expect_equal(g(r$pooled, "S6", "pooled")$k, 3)
  lo6 <- r$loo[set_id == "S6" & omitted == "Velmeshev_tissue"]
  expect_equal(lo6$M, (25 * 0.22 + 100 * 0.05) / 125); expect_equal(nrow(r$loo[set_id == "S6"]), 3L)
  expect_true(is.finite(r$re[set_id == "S6"]$M_re))
})

test_that("label rule, multiple sets and empty-text guard", {
  expect_equal(asdeq_set_label(0.3, 0.01, 0.01, NA_character_), "Changed (screening)")
  expect_equal(asdeq_set_label(0.0, 0.1, 0.5, NA_character_), "Equivalent")
  expect_equal(asdeq_set_label(0.0, 0.1, 0.5, NA_character_, bound = log2(1.05)), "Inconclusive")   # user bound
  ml <- asdeq_set_multi(r$cohort[reading == "GSE64018"])
  expect_equal(ml[is.na(nt)]$q_changed, p.adjust(ml[is.na(nt)]$P, "BH"))
  expect_true(asdeq_set_check_text(r$cohort))
  bad <- copy(r$cohort); bad$label[1] <- ""
  expect_error(asdeq_set_check_text(bad), "empty label")
})

test_that("S1 same input twice is identical, and gene order does not matter", {
  strip <- function(x) lapply(x, function(d) { d <- copy(d); setindex(d, NULL); as.data.frame(d) })
  r1 <- asdeq_set_score(tt$sets, tt$obs, rt, re = TRUE, loo = TRUE)
  expect_identical(strip(r), strip(r1))
  tp <- tt; set.seed(4242)
  for (cn in names(tp$obs)) {
    tp$obs[[cn]] <- tp$obs[[cn]][sample.int(nrow(tp$obs[[cn]]))]
    pp <- sample.int(length(tp$ref$genes[[cn]]))
    tp$ref$genes[[cn]] <- tp$ref$genes[[cn]][pp]
    tp$ref$B[[cn]] <- tp$ref$B[[cn]][pp, , drop = FALSE]; tp$ref$S[[cn]] <- tp$ref$S[[cn]][pp, , drop = FALSE]
  }
  r3 <- asdeq_set_score(tp$sets, tp$obs, asdeq_set_prepare(tp$ref), re = TRUE, loo = TRUE)
  srt <- function(x) x[order(set_id, reading)]
  expect_equal(c(srt(r3$cohort)$label, srt(r3$pooled)$label), c(srt(r$cohort)$label, srt(r$pooled)$label))
  expect_equal(c(srt(r3$cohort)$M, srt(r3$pooled)$SE), c(srt(r$cohort)$M, srt(r$pooled)$SE))
})

test_that("input matching: IDs with versions, unique symbols, duplicates, unknown genes", {
  gt <- data.frame(ensembl = c("ENSG00000000001", "ENSG00000000002", "ENSG00000000003", "ENSG00000000004"),
                   symbol = c("AAA", "BBB", "BBB", "CCC"), stringsAsFactors = FALSE)
  m <- asdeq_set_match(c("AAA", "ENSG00000000001.5", "BBB", "CCC", "ZZZ", "ENSG00000000099", "CCC"), gt)
  expect_equal(sort(m$ensembl), sort(c("ENSG00000000001", "ENSG00000000004")))
  expect_equal(sort(m$not_matched), sort(c("BBB", "ZZZ", "ENSG00000000099")))
  expect_equal(m$n_input, 7L)
  expect_equal(m$merged, 2L)      # AAA and ENSG...01 are one gene; the second CCC is a duplicate
})

test_that("matched random sets keep the expression deciles of the set and are reproducible", {
  set.seed(1); ids <- paste0("x", 1:200); dec <- asdeq_set_deciles(rexp(200), ids)
  sg <- ids[c(3, 40, 77, 120, 155, 190)]
  a <- asdeq_set_matched(sg, dec, 20, 20261024); b <- asdeq_set_matched(sg, dec, 20, 20261024)
  expect_identical(a, b)
  expect_true(all(vapply(a, function(s) identical(sort(unname(dec[s])), sort(unname(dec[sg]))), TRUE)))
  expect_true(all(lengths(a) == length(sg)))
})
