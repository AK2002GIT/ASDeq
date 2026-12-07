# R/01_load_GSE64018.R
# Loads the bulk RNA-seq count matrix and sample information of GSE64018
# (ASD and control cortex, 12 + 12 samples) and saves them in matching order.
#
# Old project script: scripts/01_load_data.R (same steps; console checks kept as log lines).
# Reads:  raw/GSE64018_series_matrix.txt.gz            (GEO series matrix, sample information)
#         raw/GSE64018/GSE64018_countlevel_12asd_12ctl.txt.gz  (GEO supplementary count file)
#         Both are downloaded from GEO by this script if they are not already present.
# Writes: results/processed/counts_GSE64018.rds, results/processed/coldata_GSE64018.rds
# Time:   under 1 minute (plus download time on first run).

source("settings.R")
suppressPackageStartupMessages({
  library(GEOquery)
})

with_log("01_load_GSE64018", {

  # Sample information from the GEO series matrix (read from disk when already downloaded)
  sm_file <- raw_path("GSE64018_series_matrix.txt.gz")
  if (file.exists(sm_file)) {
    eset <- getGEO(filename = sm_file, GSEMatrix = TRUE, getGPL = FALSE)  # sample table only; no platform download
  } else {
    eset <- getGEO("GSE64018", GSEMatrix = TRUE, destdir = raw_path())[[1]]
  }
  meta <- pData(eset)

  key_cols <- c("diagnosis:ch1", "Sex:ch1", "age:ch1", "rin:ch1", "pmi:ch1",
                "brainbank:ch1", "brainid:ch1", "regionid:ch1",
                "primarycauseofdeath:ch1")
  meta_key <- meta[, key_cols]

  coldata <- data.frame(
    diagnosis = factor(meta_key$`diagnosis:ch1`, levels = c("CTL", "ASD")),
    sex       = factor(meta_key$`Sex:ch1`),
    age       = as.numeric(meta_key$`age:ch1`),
    rin       = as.numeric(meta_key$`rin:ch1`),
    pmi       = as.numeric(meta_key$`pmi:ch1`),
    brainbank = factor(meta_key$`brainbank:ch1`),
    brainid   = meta_key$`brainid:ch1`,
    death     = meta_key$`primarycauseofdeath:ch1`,
    row.names = rownames(meta_key)
  )
  str(coldata)

  # Count matrix from the GEO supplementary file
  cnt_file <- raw_path("GSE64018", "GSE64018_countlevel_12asd_12ctl.txt.gz")
  if (!file.exists(cnt_file)) {
    getGEOSuppFiles("GSE64018", baseDir = raw_path(), filter_regex = "countlevel")
  }
  m <- as.matrix(read.delim(cnt_file, check.names = FALSE))
  cat("Count matrix:", nrow(m), "genes x", ncol(m), "samples\n")

  # The counts must be whole, non-negative and complete
  stopifnot(all(m == round(m)), !any(m < 0), !any(is.na(m)))

  # Count columns are named "<brain id>_..."; they must follow the sample order of GEO
  count_ids <- sub("_.*", "", colnames(m))
  stopifnot(identical(count_ids, coldata$brainid))
  colnames(m) <- rownames(coldata)

  saveRDS(m,       proc_path("counts_GSE64018.rds"))
  saveRDS(coldata, proc_path("coldata_GSE64018.rds"))
  cat("Saved counts_GSE64018.rds and coldata_GSE64018.rds\n")
})
# ---- END OF SCRIPT 01 ----
