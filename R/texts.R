# Fixed display texts (inst/extdata/display_texts.csv). One source for the package and the web page.

asdeq_texts <- function() {
  if (is.null(.asdeq_env$texts)) {
    f <- system.file("extdata", "display_texts.csv", package = "ASDeq")
    if (!nzchar(f)) stop("display_texts.csv was not found in the package.", call. = FALSE)
    .asdeq_env$texts <- read.csv(f, stringsAsFactors = FALSE, encoding = "UTF-8")
  }
  .asdeq_env$texts
}

asdeq_text <- function(id) {
  tx <- asdeq_texts()
  i <- match(id, tx$id)
  if (anyNA(i)) stop("Unknown display text id: ", paste(id[is.na(i)], collapse = ", "), call. = FALSE)
  tx$text[i]
}
