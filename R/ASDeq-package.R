#' ASDeq: equivalence labels and detection limits in autistic cortex
#'
#' @keywords internal
#' @import data.table
#' @importFrom Matrix sparseMatrix
#' @importFrom stats pnorm pchisq p.adjust
#' @importFrom utils read.csv
"_PACKAGE"

# names used inside data.table expressions
utils::globalVariables(c("b", "se", "p", "cohort", "ensembl", "nt", "M", "SE", "P", "Tz", "P_mixed", "lo", "hi", "tost", "excl_log2",
                         "label", "mixed_flag", "set_id", "reading", "k", "omitted", "q_changed", "q_tost", "label_multi", ".N", "mixed_shown", "n_given"))
