# T3/T4 support: asdeq_gene() on the packaged data. Failure messages show counts only, never gene values.
# Genes are chosen from the tables by structure (k, flags), never by looking at their results.

l1 <- asdeq_l1(); pl <- l1$pooled; co <- l1$cohort; gn <- l1$genes
sym_unique <- function(id) { s <- gn$symbol[match(id, gn$ensembl)]; !is.na(s) && nzchar(s) && sum(gn$symbol == s, na.rm = TRUE) == 1L }

test_that("a symbol, an Ensembl ID and an ID with a version give the same result", {
  ids3 <- pl$ensembl[pl$k == 3L][1:200]
  id <- ids3[vapply(ids3, sym_unique, logical(1))][1]
  sym <- gn$symbol[match(id, gn$ensembl)]
  a <- asdeq_gene(id); b <- asdeq_gene(sym); d <- asdeq_gene(paste0(id, ".7"))
  for (nm in c("cohorts", "pooled", "loo", "re", "texts")) {
    expect_equal(a[[nm]], b[[nm]])
    expect_equal(a[[nm]], d[[nm]])
  }
  expect_s3_class(a, "asdeq_gene")
})

test_that("the result has the expected parts", {
  id <- pl$ensembl[pl$k == 3L][1]
  x <- asdeq_gene(id)
  expect_equal(names(x), c("cohorts", "pooled", "loo", "re", "query", "texts"))
  expect_equal(x$cohorts$cohort, c("GSE64018", "GSE28521_B", "Velmeshev_tissue"))
  expect_equal(x$pooled$k, 3L)
  expect_equal(nrow(x$loo), 3L)
  expect_equal(nrow(x$re), 1L)
  expect_true(x$query$default)
  expect_true("G5" %in% names(x$texts))
})

test_that("with the default bound the stored labels and numbers come back", {
  set.seed(1)
  ids <- sample(pl$ensembl, 200)
  got <- lapply(ids, function(id) asdeq_gene(id)$pooled)
  g <- do.call(rbind, got)
  w <- pl[match(ids, pl$ensembl), ]
  expect_equal(sum(g$label_single != w$label_single), 0L)
  expect_equal(sum(g$k != w$k), 0L)
  expect_lt(max(abs(g$b_p - w$b_p)), 1e-12)
  expect_lt(max(abs(g$smallest_fold - w$smallest_fold)), 1e-10)
  k2 <- w$k >= 2L
  expect_equal(sum(g$label_atlas[k2] != w$label_atlas[k2]), 0L)
  expect_lt(max(abs(g$q_tost[k2] - w$q_tost[k2])), 1e-10)
})

test_that("recomputing at the default bound gives the stored labels (cohorts and pooled)", {
  set.seed(2)
  ch <- pl$ensembl[pl$label_single != pl$label_single_main | pl$label_atlas != pl$label_atlas_main]
  ids <- c(sample(pl$ensembl, 100), sample(ch, 50))     # also rows that the array-scale check changed
  bad <- 0L
  for (id in ids) {
    s <- asdeq_gene_core(id, ASDEQ$bound, use_stored = TRUE)
    r <- asdeq_gene_core(id, ASDEQ$bound, use_stored = FALSE)
    bad <- bad + sum(s$cohorts$label_single != r$cohorts$label_single) + sum(s$cohorts$label_atlas != r$cohorts$label_atlas) +
      sum(s$pooled$label_single != r$pooled$label_single) + sum(s$pooled$label_atlas != r$pooled$label_atlas) +
      sum(s$loo$label_single != r$loo$label_single) + sum(is.na(s$re$label_single) != is.na(r$re$label_single)) +
      sum(s$re$label_single != r$re$label_single, na.rm = TRUE) +
      sum(s$cohorts$label_single_main != r$cohorts$label_single_main) + sum(s$pooled$label_atlas_main != r$pooled$label_atlas_main) +
      sum(s$loo$label_single_main != r$loo$label_single_main) +
      sum(abs(s$pooled$smallest_fold - r$pooled$smallest_fold) > 1e-12, na.rm = TRUE)
  }
  expect_equal(bad, 0L)
})

test_that("a user bound keeps Changed and widens Equivalent", {
  set.seed(3)
  ids <- sample(pl$ensembl, 200)
  d <- lapply(ids, function(id) asdeq_gene(id)$pooled)
  u <- lapply(ids, function(id) asdeq_gene(id, bound = 1.5)$pooled)
  d <- do.call(rbind, d); u <- do.call(rbind, u)
  expect_equal(sum((d$label_single == "Changed") != (u$label_single == "Changed")), 0L)
  expect_equal(sum(d$label_single == "Equivalent" & u$label_single != "Equivalent"), 0L)
  expect_equal(sum(d$rules_out & !u$rules_out), 0L)
  expect_lt(max(abs(d$smallest_fold - u$smallest_fold)), 1e-12)
  expect_false(asdeq_gene(ids[1], bound = 1.5)$query$default)
})

test_that("a gene that no cohort measured is Not testable and still prints", {
  absent <- setdiff(gn$ensembl, unique(co$ensembl))[1]
  x <- asdeq_gene(absent)
  expect_true(all(x$cohorts$nt %in% c("NT1", "NT3")))
  expect_equal(x$pooled$nt, "NT8")
  expect_equal(x$pooled$label_single, "Not testable")
  expect_true("NT8" %in% names(x$texts))
  expect_output(print(x), "Not testable")
})

test_that("every Ensembl ID of the results tables can be looked up, also the ones with no GENCODE v40 name", {
  res_ids <- unique(c(pl$ensembl, co$ensembl))
  nameless <- setdiff(res_ids, gn$ensembl)
  expect_equal(length(nameless), 1146L)               # known: IDs of the cohort data that GENCODE v40 does not contain
  x <- asdeq_gene(nameless[1])
  expect_true(is.na(x$query$symbol))
  expect_equal(x$query$ensembl, nameless[1])
  expect_output(print(x), "no GENCODE v40 name")
  expect_true(all(vapply(sample(res_ids, 50), function(i) asdeq_gene(i)$query$ensembl == i, logical(1))))
})

test_that("bad input stops with a clear message", {
  expect_error(asdeq_gene("NOT_A_GENE_123"), "not found")
  expect_error(asdeq_gene("ENSG00000000000"), "not found")
  expect_error(asdeq_gene(c("a", "b")), "one gene")
  expect_error(asdeq_gene(NA_character_), "one gene")
  expect_error(asdeq_gene(5), "one gene")
  dup <- gn$symbol[duplicated(gn$symbol) & !is.na(gn$symbol) & nzchar(gn$symbol)][1]
  skip_if(is.na(dup))
  expect_error(asdeq_gene(dup), "not uniquely matched")
})

test_that("the display texts that apply are attached", {
  ch <- pl$ensembl[which(pl$k >= 2L & pl$label_single == "Changed")][1]
  expect_true("G1" %in% names(asdeq_gene(ch)$texts))
  out <- capture.output(print(asdeq_gene(ch)))
  expect_true(any(grepl("Changed (screening)", out, fixed = TRUE)))
  pf <- pl$ensembl[which(pl$platform_flag)][1]
  expect_true("G3" %in% names(asdeq_gene(pf)$texts))
  w8 <- pl$ensembl[which(pl$has_GSE28521)][1]
  expect_true("G8" %in% names(asdeq_gene(w8)$texts))
  n8 <- pl$ensembl[which(!pl$has_GSE28521)][1]
  expect_false("G8" %in% names(asdeq_gene(n8)$texts))
  sc <- pl$ensembl[which(pl$single_cohort)][1]
  tx <- names(asdeq_gene(sc)$texts)
  expect_true("G7" %in% tx)
  expect_false("G4" %in% tx)
  lg <- l1$loo$ensembl[which(l1$loo$label_single == "Changed")][1]
  expect_true("G2" %in% names(asdeq_gene(lg)$texts))
  reg <- l1$re$ensembl[which(is.na(l1$re$label_single))]
  expect_true("G6" %in% names(asdeq_gene(reg[1])$texts))
  expect_output(print(asdeq_gene(reg[1])), "not fitted")
})
