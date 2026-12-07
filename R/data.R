# The pooled bulk cortex data file inside the package (asdeq_L1.rds) (derived statistics only). Read once and cached as plain data frames.

asdeq_l1 <- function() {
  if (is.null(.asdeq_env$l1)) {
    f <- system.file("extdata", "asdeq_L1.rds", package = "ASDeq")
    if (!nzchar(f)) stop("asdeq_L1.rds was not found in the package.", call. = FALSE)
    x <- readRDS(f)
    for (nm in c("cohort", "pooled", "loo", "re", "genes"))
      x[[nm]] <- as.data.frame(x[[nm]], stringsAsFactors = FALSE)
    .asdeq_env$l1 <- x
  }
  .asdeq_env$l1
}
