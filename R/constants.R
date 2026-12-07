# Constants of the atlas build (R/03_atlas_build.R of the research record: BOUND and Z90) and a small cache.
# Internal; not exported.

ASDEQ <- list(
  bound = 0.263,   # log2 equivalence bound (1.2-fold), a default the user can change
  z90   = 1.645,   # multiplier of the 90% confidence interval
  alpha = 0.05
)

.asdeq_env <- new.env(parent = emptyenv())
