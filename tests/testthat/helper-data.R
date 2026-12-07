# Test helpers. The large shuffle files are looked for in: ASDEQ_DATA_DIR, then ..\release_assets next to the package folder
# (my laptop layout). Tests that need them are skipped when they are not found (for example on a fresh machine).
local({
  cand <- c(Sys.getenv("ASDEQ_DATA_DIR", unset = ""),
            tryCatch(normalizePath(file.path(test_path(), "..", "..", "..", "release_assets"), mustWork = FALSE), error = function(e) ""))
  cand <- cand[nzchar(cand) & dir.exists(cand)]
  man <- tryCatch(asdeq_manifest(), error = function(e) NULL)       # absent while the build script runs load_all() for the first time
  if (!is.null(man) && length(cand)) {
    ok <- vapply(cand, function(d) all(file.exists(file.path(d, man$file))), TRUE)
    if (any(ok)) options(asdeq.data_dir = cand[ok][1])
  }
})
skip_if_no_shuffles <- function() {
  d <- getOption("asdeq.data_dir"); man <- tryCatch(asdeq_manifest(), error = function(e) NULL)
  if (is.null(d) || is.null(man) || !all(file.exists(file.path(d, man$file))))
    skip("The reference shuffle files are not available here (see asdeq_data_dir()).")
}
file_url <- function(p) { p <- normalizePath(p, winslash = "/"); if (grepl("^[A-Za-z]:", p)) paste0("file:///", p) else paste0("file://", p) }

# made-up example worked out by hand (research R/20 set_toy); GSE28521_B has 16 genes so that 5-gene sets are not NS2 there
toy_set <- function() {
  mk <- function(ids, b) data.table(ensembl = ids, b = b, se = 0.1)
  gA <- c(paste0("g", 1:11), "g20")
  gB <- c(paste0("g", 1:5), "g20", paste0("g", 30:39))
  gC <- c(paste0("g", 1:4), paste0("g", 20:29))
  cons <- function(g, v) matrix(rep(v, each = length(g)), length(g), length(v), dimnames = list(g, paste0("R", seq_along(v))))
  list(obs = list(GSE64018 = mk(gA, c(0.1, 0.2, 0.3, 0.4, 0.5, 0, rep(0.5, 5), 0.1)),
                  GSE28521_B = mk(gB, rep(0.05, length(gB))),
                  Velmeshev_tissue = mk(gC, rep(0, length(gC)))),
       ref = list(tags = paste0("R", 1:3), genes = list(GSE64018 = gA, GSE28521_B = gB, Velmeshev_tissue = gC),
                  B = list(GSE64018 = cons(gA, c(-0.2, 0, 0.2)), GSE28521_B = cons(gB, c(-0.1, 0, 0.1)),
                           Velmeshev_tissue = cons(gC, c(-0.3, 0, 0.3))),
                  S = list(GSE64018 = cons(gA, rep(0.1, 3)), GSE28521_B = cons(gB, rep(0.1, 3)),
                           Velmeshev_tissue = cons(gC, rep(0.1, 3)))),
       sets = list(S1 = paste0("g", 1:5), S3 = paste0("g", 20:27), S4 = c(paste0("g", 1:5), paste0("h", 1:7)),
                   S5 = paste0("g", 7:11), S6 = c(paste0("g", 1:4), "g20")))
}
