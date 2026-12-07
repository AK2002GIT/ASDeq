# Large data files (tier 3: the 200 reference shuffles, one file per cohort). Derived statistics only, never counts.
# Lookup order: the folder you set (option asdeq.data_dir or environment variable ASDEQ_DATA_DIR) -> the cache folder ->
# a one-time download (the address is in inst/extdata/release_manifest.csv). Every file is checked against its md5.

#' Folder where the large ASDeq data files are looked for
#'
#' The folder is, in this order, the option `asdeq.data_dir`, the environment variable `ASDEQ_DATA_DIR`, or the cache folder
#' of the package (`tools::R_user_dir("ASDeq", "cache")`). Downloaded files go to the cache folder.
#' @return A path (character).
#' @export
asdeq_data_dir <- function() {
  d <- getOption("asdeq.data_dir")
  if (is.null(d) || !nzchar(d)) d <- Sys.getenv("ASDEQ_DATA_DIR", unset = "")
  if (!nzchar(d)) d <- tools::R_user_dir("ASDeq", "cache")
  d
}

asdeq_manifest <- function() {
  f <- system.file("extdata", "release_manifest.csv", package = "ASDeq")
  if (!nzchar(f)) stop("release_manifest.csv is missing from the package.", call. = FALSE)
  utils::read.csv(f, stringsAsFactors = FALSE)
}

asdeq_md5_ok <- function(path, md5) file.exists(path) && identical(unname(as.character(tools::md5sum(path))), md5)

# local path of one large file: setting -> cache -> download. Stops with a clear message if none works.
asdeq_data_file <- function(file, manifest = asdeq_manifest(), dir = NULL, download = TRUE) {
  row <- manifest[manifest$file == file, , drop = FALSE]
  if (nrow(row) != 1L) stop("Unknown data file: ", file, call. = FALSE)
  setting <- if (!is.null(dir)) dir else {
    d <- getOption("asdeq.data_dir"); if (is.null(d) || !nzchar(d)) d <- Sys.getenv("ASDEQ_DATA_DIR", unset = ""); d }
  cache <- tools::R_user_dir("ASDeq", "cache")
  for (d in unique(c(setting, cache))) {
    if (is.null(d) || !nzchar(d)) next
    p <- file.path(d, file)
    if (file.exists(p)) {
      if (asdeq_md5_ok(p, row$md5)) return(p)
      stop("The file ", p, " does not match its checksum (damaged or from another data version). Delete it and try again.", call. = FALSE)
    }
  }
  if (!download) stop("The data file ", file, " was not found in ", paste(unique(c(setting, cache)[nzchar(c(setting, cache))]), collapse = " or "), call. = FALSE)
  if (is.na(row$url) || !nzchar(row$url))
    stop("The data file ", file, " (", format(structure(row$bytes, class = "object_size"), units = "MB"), ") is not available for download yet.\n",
         "Put it in ", cache, " (or in the folder named by the option asdeq.data_dir), then try again.", call. = FALSE)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(cache, file); tmp <- paste0(dest, ".part")
  old <- options(timeout = max(1800, getOption("timeout"))); on.exit(options(old), add = TRUE)
  tok <- Sys.getenv("GITHUB_PAT", unset = Sys.getenv("GITHUB_TOKEN", unset = ""))
  hdr <- if (nzchar(tok)) c(Authorization = paste("Bearer", tok), Accept = "application/octet-stream") else NULL
  message("Downloading ", file, " once (", format(structure(row$bytes, class = "object_size"), units = "MB"), ") to ", cache, " ...")
  ok <- tryCatch({ utils::download.file(row$url, tmp, mode = "wb", quiet = TRUE, method = "libcurl", headers = hdr); TRUE },
                 error = function(e) { message("Download failed: ", conditionMessage(e)); FALSE },
                 warning = function(w) { message("Download failed: ", conditionMessage(w)); FALSE })
  if (!ok || !file.exists(tmp)) { unlink(tmp); stop("Could not download ", file, ".", call. = FALSE) }
  if (!asdeq_md5_ok(tmp, row$md5)) { unlink(tmp); stop("The downloaded file ", file, " does not match its checksum; it was removed.", call. = FALSE) }
  file.rename(tmp, dest)
  dest
}

# the 200 reference shuffles of the three cohorts, prepared for set scoring; read once per session
asdeq_shuffles <- function(dir = NULL, manifest = asdeq_manifest()) {
  key <- paste0("ref:", if (is.null(dir)) "" else dir)
  if (!is.null(.asdeq_env[[key]])) return(.asdeq_env[[key]])
  files <- manifest[manifest$cohort %in% ASDEQ_SET$cohorts, , drop = FALSE]
  ref <- list(tags = NULL, genes = list(), B = list(), S = list())
  for (cn in ASDEQ_SET$cohorts) {
    f <- files$file[files$cohort == cn]
    if (length(f) != 1L) stop("The manifest has no shuffle file for ", cn, call. = FALSE)
    x <- readRDS(asdeq_data_file(f, manifest, dir))
    if (is.null(ref$tags)) ref$tags <- x$tags
    if (!identical(ref$tags, x$tags)) stop("The shuffle files of the cohorts do not share the same runs.", call. = FALSE)
    ref$genes[[cn]] <- x$genes; ref$B[[cn]] <- x$B; ref$S[[cn]] <- x$S
  }
  ref <- asdeq_set_prepare(ref)
  assign(key, ref, envir = .asdeq_env)
  ref
}
