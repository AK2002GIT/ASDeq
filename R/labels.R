# Rules of ASDeq: prespecification 2.1 to 2.3 and 3.4 (single-gene and atlas-wide readings, smallest excludable change,
# fixed-effect pooling). Internal functions: no data are read here. The label "Changed" is the stored shuffle-calibrated
# (Amendment 8) or BH call; it does not depend on the bound. It is shown to users as "Changed (screening)".

# log2 bound: NULL gives the default 0.263; a number above 1 is a fold (1.5 gives log2(1.5)).
asdeq_bound_log2 <- function(fold = NULL) {
  if (is.null(fold)) return(ASDEQ$bound)
  if (!is.numeric(fold) || length(fold) != 1L || !is.finite(fold) || fold <= 1)
    stop("`fold` must be one number above 1 (for example 1.5).", call. = FALSE)
  log2(fold)
}

# 90% confidence interval
asdeq_interval <- function(b, se, z = ASDEQ$z90) list(lo = b - z * se, hi = b + z * se)

# TOST P value, normal form (rule 2.2)
asdeq_tost <- function(b, se, bound = ASDEQ$bound) pmax(pnorm((b - bound) / se), 1 - pnorm((b + bound) / se))

# atlas-wide TOST q: BH over the genes given (the caller passes the testable genes of one reading)
asdeq_atlas_q <- function(b, se, bound = ASDEQ$bound) p.adjust(asdeq_tost(b, se, bound), "BH")

# smallest excludable change (rule 2.3)
asdeq_excludable <- function(b, se, bound = ASDEQ$bound, z = ASDEQ$z90) {
  e <- abs(b) + z * se
  list(log2 = e, fold = 2^e, rules_out = e < bound)
}

# label of one or many units. `changed` is the stored call (TRUE or FALSE). reading "single": the 90% interval lies inside
# the bound; reading "atlas": q_tost < 0.05. `nt` is the not-testable code (NA when testable).
asdeq_label <- function(changed, lo, hi, q_tost, reading = c("single", "atlas"), bound = ASDEQ$bound, nt = NA_character_) {
  reading <- match.arg(reading)
  nt <- rep_len(nt, length(changed))
  eq <- if (reading == "single") (lo > -bound & hi < bound) else (q_tost < ASDEQ$alpha)
  out <- ifelse(changed, "Changed", ifelse(eq, "Equivalent", "Inconclusive"))
  out[!is.na(nt)] <- "Not testable"
  if (anyNA(out)) stop("A label is empty: a value needed for the rule is missing.", call. = FALSE)
  out
}

# the stored word "Changed" is shown as "Changed (screening)"
asdeq_display_label <- function(x) {
  x[!is.na(x) & x == "Changed"] <- "Changed (screening)"
  x
}

# fixed-effect inverse-variance pooling of the cohorts that measured one gene (rule 3.4)
asdeq_pool <- function(b, se) {
  ok <- is.finite(b) & is.finite(se) & se > 0
  b <- b[ok]; se <- se[ok]; k <- length(b)
  if (k == 0L) return(list(k = 0L, b_p = NA_real_, se_p = NA_real_, Q = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, Qp = NA_real_))
  w <- 1 / se^2; sw <- sum(w)
  bp <- sum(w * b) / sw; sep <- sqrt(1 / sw)
  Q <- sum(w * (b - bp)^2)
  list(k = k, b_p = bp, se_p = sep, Q = Q,
       lo = bp - ASDEQ$z90 * sep, hi = bp + ASDEQ$z90 * sep,
       p = 2 * pnorm(-abs(bp / sep)),
       Qp = if (k > 1L) pchisq(Q, df = max(k - 1L, 1L), lower.tail = FALSE) else NA_real_)
}
