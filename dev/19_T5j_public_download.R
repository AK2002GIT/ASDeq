# dev/19_T5j_public_download.R - one run for chat T-5j (7 Dec 2026): does ASDeq work for a stranger now that AK2002GIT/ASDeq is public?
# It acts like a visitor with no GitHub token: GITHUB_PAT and GITHUB_TOKEN are switched off for the run, a fresh empty cache
# folder is used (your real cache and its shuffle files are not touched), and a fresh temporary R library is used.
# (1) GitHub shows the repository to a visitor (public, not 404).
# (2) Release v1.0.1 downloads without a token (the same tarball address remotes::install_github uses) and installs.
# (3) The three shuffle files download without a token from release v1.0.0 into the empty cache and pass their md5 checks.
# (4) asdeq_set() on the positive control (oxidative phosphorylation) with the downloaded files gives the research numbers.
# Run from ASDeq_pkg (open ASDeq_pkg/ASDeq.Rproj first):  source("dev/19_T5j_public_download.R")
# Log: dev/logs/19_T5j_public_download_log.txt. Time: about 2 to 10 minutes, mostly the 150 MB download.
if (basename(getwd()) != "ASDeq_pkg") stop("Open ASDeq_pkg/ASDeq.Rproj first.")
close_sinks <- function() while (sink.number() > 0) sink()
status <- "not started"; t0 <- Sys.time(); summary_lines <- character()
note <- function(...) { s <- paste0(...); cat(s, "\n"); summary_lines <<- c(summary_lines, s) }
owner_repo <- "AK2002GIT/ASDeq"; tag <- "v1.0.1"
old_env <- Sys.getenv(c("GITHUB_PAT", "GITHUB_TOKEN", "R_USER_CACHE_DIR", "ASDEQ_DATA_DIR"), unset = NA)
old_opt <- options(asdeq.data_dir = NULL, timeout = max(1800, getOption("timeout")))
old_lib <- .libPaths()
work <- file.path(tempdir(), paste0("asdeq_T5j_", format(Sys.time(), "%H%M%S")))
lib <- file.path(work, "lib"); cache_root <- file.path(work, "cache"); src <- file.path(work, "src")
for (d in c(lib, cache_root, src)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
restore <- function() {
  for (k in names(old_env)) if (is.na(old_env[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, setNames(list(old_env[[k]]), k))
  options(old_opt); .libPaths(old_lib)
  if ("ASDeq" %in% loadedNamespaces()) try(unloadNamespace("ASDeq"), silent = TRUE)
}
tryCatch({
  status <- "visitor settings"
  Sys.unsetenv(c("GITHUB_PAT", "GITHUB_TOKEN", "ASDEQ_DATA_DIR")); Sys.setenv(R_USER_CACHE_DIR = cache_root)
  if (nzchar(Sys.getenv("GITHUB_PAT")) || nzchar(Sys.getenv("GITHUB_TOKEN"))) stop("A GitHub token is still set.")
  note("Token off: GITHUB_PAT and GITHUB_TOKEN empty | empty cache ", tools::R_user_dir("ASDeq", "cache"))

  status <- "1 repository visible to a visitor"
  j <- file.path(work, "repo.json")
  ok <- tryCatch({ utils::download.file(paste0("https://api.github.com/repos/", owner_repo), j, mode = "wb", quiet = TRUE, method = "libcurl"); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) stop("GitHub does not show ", owner_repo, " to a visitor (answer 404): the repository is still private.")
  txt <- paste(readLines(j, warn = FALSE), collapse = " ")
  if (!grepl('"private": *false', txt)) stop("GitHub answered, but the repository is not marked public.")
  note("1 repository public: yes (", owner_repo, ")")

  status <- "2 install release without a token"
  tgz <- file.path(work, paste0("ASDeq_", tag, ".tar.gz"))
  utils::download.file(paste0("https://api.github.com/repos/", owner_repo, "/tarball/", tag), tgz, mode = "wb", quiet = TRUE, method = "libcurl")
  utils::untar(tgz, exdir = src); pkg_dir <- list.dirs(src, recursive = FALSE)[1]
  if ("ASDeq" %in% loadedNamespaces()) unloadNamespace("ASDeq")
  .libPaths(c(lib, old_lib))
  utils::install.packages(pkg_dir, repos = NULL, type = "source", lib = lib, quiet = TRUE)
  library(ASDeq, lib.loc = lib)
  v <- as.character(utils::packageVersion("ASDeq", lib.loc = lib))
  if (v != "1.0.1") stop("The installed version is ", v, ", not 1.0.1.")
  if (!startsWith(normalizePath(find.package("ASDeq")), normalizePath(lib))) stop("ASDeq was not loaded from the fresh library.")
  note("2 release ", tag, " downloaded without a token and installed: version ", v, " (", round(file.size(tgz) / 1024), " KB tarball)")

  status <- "3 shuffle downloads without a token"
  man <- ASDeq:::asdeq_manifest()
  for (i in seq_len(nrow(man))) {
    t1 <- Sys.time(); p <- ASDeq:::asdeq_data_file(man$file[i])
    if (!startsWith(normalizePath(p), normalizePath(cache_root))) stop("File ", man$file[i], " was not taken from the fresh cache.")
    note(sprintf("3 %s | %.1f MB | md5 %s ok | %.0f s | from %s", man$file[i], file.size(p) / 1e6, man$md5[i],
                 as.numeric(difftime(Sys.time(), t1, units = "secs")), man$url[i]))
  }

  status <- "4 positive control with the downloaded files"
  ox <- readLines(file.path("tests", "testthat", "fixtures", "oxphos_ensembl.txt"))
  ref <- utils::read.csv(file.path("tests", "testthat", "fixtures", "SET_control_results.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  x <- ASDeq::asdeq_set(ox, loo = FALSE, re = FALSE, rank = FALSE)
  mine <- rbind(x$cohorts[, intersect(names(x$cohorts), names(x$pooled))], x$pooled[, intersect(names(x$cohorts), names(x$pooled))])
  bad <- 0L
  for (rd in ref$reading) {
    a <- ref[ref$reading == rd, ]; b <- mine[mine$reading == rd, ]
    if (nrow(b) != 1L) { bad <- bad + 1L; next }
    va <- as.numeric(unlist(a[c("m", "SE", "P", "lo", "hi")])); vb <- as.numeric(unlist(b[c("m", "SE", "P", "lo", "hi")]))
    d <- max(ifelse(is.na(va) & is.na(vb), 0, ifelse(is.na(va) | is.na(vb), Inf, abs(vb - va))))
    same_label <- identical(b$label, a$label); if (!same_label || !(d < 1e-8)) bad <- bad + 1L
    note(sprintf("4 %s | label %s | largest difference to research %.1e | %s", rd, b$label, d, if (same_label && d < 1e-8) "same" else "DIFFERENT"))
  }
  if (bad > 0L) stop(bad, " reading(s) differ from the research numbers.")
  note(sprintf("PUBLIC DOWNLOAD TEST PASSED in %.0f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  status <- "finished"
}, error = function(e) { close_sinks(); note("STOPPED at ", status, ": ", conditionMessage(e)) }, finally = restore())
writeLines(c(paste("19_T5j_public_download |", format(Sys.time(), "%Y-%m-%d %H:%M"), "|", R.version.string), summary_lines, paste("status:", status)),
           file.path("dev", "logs", "19_T5j_public_download_log.txt"))
cat("\nT-5j public download test:", status, "\n")
# ---- END OF SCRIPT ----
