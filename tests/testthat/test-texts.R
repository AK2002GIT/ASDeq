# T2 (first part): the display texts file is complete and its fixed numbers have not drifted.

test_that("the display texts file has every id, no duplicate and no empty text", {
  tx <- asdeq_texts()
  expect_equal(names(tx), c("id", "shown_with", "text"))
  expect_false(anyDuplicated(tx$id) > 0)
  expect_true(all(nzchar(trimws(tx$text))))
  need <- c("G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "W1", "D1", paste0("NT", 1:8), paste0("S", 1:6), "S8",
            "S7_NS1", "S7_NS2", "S7_NS3", "S7_LOWCOV", "S7_LARGE", "S7_EXCL")
  expect_equal(setdiff(need, tx$id), character(0))
})

test_that("asdeq_text returns the text and refuses an unknown id", {
  expect_match(asdeq_text("G6"), "could not be fitted", fixed = TRUE)
  expect_error(asdeq_text("G99"), "Unknown display text id")
  expect_length(asdeq_text(c("G1", "G2")), 2L)
})

test_that("the fixed numbers of the approved texts are still there", {
  expect_match(asdeq_text("G1"), "2 of 50", fixed = TRUE)
  expect_match(asdeq_text("G1"), "about 13%", fixed = TRUE)
  expect_match(asdeq_text("G2"), "12 of 50", fixed = TRUE)
  expect_match(asdeq_text("G3"), "0.334", fixed = TRUE)
  expect_match(asdeq_text("G3"), "90.2%", fixed = TRUE)
  expect_match(asdeq_text("G5"), "0.263", fixed = TRUE)
  expect_match(asdeq_text("S1"), "2.5% to 4.9%", fixed = TRUE)
  expect_match(asdeq_text("S1"), "240 of 240", fixed = TRUE)
  expect_match(asdeq_text("S5"), "31% to 81%", fixed = TRUE)
  expect_match(asdeq_text("G8"), "0.334", fixed = TRUE)
  expect_match(asdeq_text("G8"), "9.2% to 21.5%", fixed = TRUE)
  expect_match(asdeq_text("G8"), "2.1% to 3.6%", fixed = TRUE)
  expect_match(asdeq_text("G5"), "G8", fixed = TRUE)
  expect_match(asdeq_text("S8"), "G8", fixed = TRUE)
})

test_that("no text uses the phrase the author does not want", {
  expect_false(any(grepl("rather than", asdeq_texts()$text, fixed = TRUE)))
  expect_false(any(grepl("[A-Za-z]:\\\\", asdeq_texts()$text)))     # no local folder path in a shipped text
})
