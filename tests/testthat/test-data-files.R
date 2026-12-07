# The data-file helper: setting -> cache -> download, with an md5 check. Uses small fake files and a file:// address.
fake_manifest <- function(path, url = "") {
  data.frame(file = basename(path), cohort = "GSE64018", bytes = file.size(path),
             md5 = unname(as.character(tools::md5sum(path))), url = url, data_version = "test", stringsAsFactors = FALSE)
}
with_cache <- function(code) {          # keep downloads out of the real cache folder
  old <- Sys.getenv("R_USER_CACHE_DIR", unset = NA); tmp <- tempfile("cache"); dir.create(tmp)
  Sys.setenv(R_USER_CACHE_DIR = tmp)
  on.exit(if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else Sys.setenv(R_USER_CACHE_DIR = old), add = TRUE)
  force(code)
}

test_that("the packaged manifest lists the three shuffle files with md5 and size", {
  m <- asdeq_manifest()
  expect_equal(sort(m$cohort), sort(ASDEQ_SET$cohorts))
  expect_true(all(nchar(m$md5) == 32L)); expect_true(all(m$bytes > 1e6))
  expect_true(all(grepl("^asdeq_shuffles_.*\\.rds$", m$file)))
})

test_that("a file in the setting folder is found and checked", {
  d <- tempfile("set"); dir.create(d); p <- file.path(d, "f.rds"); saveRDS(1:10, p)
  with_cache({
    expect_equal(asdeq_data_file("f.rds", fake_manifest(p), dir = d), p)
    writeBin(as.raw(1:5), p)                                                   # now the file is damaged
    expect_error(asdeq_data_file("f.rds", { m <- fake_manifest(p); m$md5 <- strrep("0", 32); m }, dir = d), "checksum")
  })
})

test_that("a missing file without an address stops with a clear message", {
  d <- tempfile("none"); dir.create(d); p <- tempfile(fileext = ".rds"); saveRDS(1, p)
  with_cache(expect_error(asdeq_data_file(basename(p), fake_manifest(p), dir = d), "not available for download"))
  with_cache(expect_error(asdeq_data_file(basename(p), fake_manifest(p), dir = d, download = FALSE), "was not found"))
  with_cache(expect_error(asdeq_data_file("nope.rds", fake_manifest(p), dir = d), "Unknown data file"))
})

test_that("a download goes to the cache, is checked, and is found next time; a wrong checksum removes it", {
  src <- file.path(tempfile("srcdir")); dir.create(src); p <- file.path(src, "asdeq_x.rds"); saveRDS(runif(1000), p)
  with_cache({
    m <- fake_manifest(p, url = file_url(p))
    got <- suppressMessages(asdeq_data_file("asdeq_x.rds", m, dir = tempfile("empty")))
    expect_true(file.exists(got)); expect_true(asdeq_md5_ok(got, m$md5))
    expect_equal(asdeq_data_file("asdeq_x.rds", m, dir = tempfile("empty2")), got)      # second time: from the cache, no download
    unlink(got)
    bad <- m; bad$md5 <- strrep("a", 32)
    expect_error(suppressMessages(asdeq_data_file("asdeq_x.rds", bad, dir = tempfile("empty3"))), "checksum")
    expect_false(file.exists(file.path(tools::R_user_dir("ASDeq", "cache"), "asdeq_x.rds")))
    expect_false(file.exists(file.path(tools::R_user_dir("ASDeq", "cache"), "asdeq_x.rds.part")))
  })
})

test_that("the data folder follows option, then environment variable, then the cache folder", {
  old_o <- options(asdeq.data_dir = NULL); on.exit(options(old_o), add = TRUE)
  old_e <- Sys.getenv("ASDEQ_DATA_DIR", unset = NA)
  on.exit(if (is.na(old_e)) Sys.unsetenv("ASDEQ_DATA_DIR") else Sys.setenv(ASDEQ_DATA_DIR = old_e), add = TRUE)
  Sys.unsetenv("ASDEQ_DATA_DIR")
  expect_equal(asdeq_data_dir(), tools::R_user_dir("ASDeq", "cache"))
  Sys.setenv(ASDEQ_DATA_DIR = "/from/env"); expect_equal(asdeq_data_dir(), "/from/env")
  options(asdeq.data_dir = "/from/option"); expect_equal(asdeq_data_dir(), "/from/option")
})
