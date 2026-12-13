#!/usr/bin/env Rscript

# Exact gate for k's draw from a forest whose leaves are all 0. A state's k
# set to k0 (Inf, or so large that the sweep draws every leaf at 0 or within
# rounding of it) makes the next sweep draw every leaf of the forest so, and
# then k from its full conditional given those leaves, which under a finite
# prior scale s is the prior's with the leaves counted:
#   k^2 ~ Gamma((M + nu) / 2, rate 1 / (2 s^2)),
# M the leaves the draw counts: the occupied leaves of constant leaves, and
# every member of a gp leaf, zero-weight members included. So
# u = pgamma((k / s)^2 / 2, (M + nu) / 2) is uniform. Each rep sets k0, runs
# one sweep and reads k and M; the reps share one sampler, whose trees move
# from sweep to sweep, and since each u is uniform given everything before it
# the reps' u are independent and uniform.
#
# Arms: one gaussian forest from k0 = Inf, 1e300 and 1e150; 30 of 40 rows at
# weight 0; a probit forest; two forests sharing one k (M pooled over both,
# each sum of squares standardized by its own leaf scale); a gp leaf with
# weights of 0 and 1; and one forest under a scale of 1e200, where k^2 and
# s^2 pass the largest double and the draw is made in scaled form.
#
# What it checks: the count of leaves and the shape the draw takes, the
# prior's scale term, the shared total's pooling and the huge-scale form. A
# draw that miscounts the leaves by two where the sum of squares is 0 fails
# it; one skipping the draw leaves k at k0, which no u can come from.
#
# Verdict: each arm's u against the uniform by Kolmogorov-Smirnov, failing at
# p < 1e-4, about 1e-3 per run over its arms. Quick mode runs 4000 reps an
# arm, about 10 seconds; full mode 40000.
#
# Usage: Rscript k-draw-exact.R [quick]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

numReps <- if (quick) 4000L else 40000L
pBound <- 1e-4

set.seed(7L)
n <- 40L
df <- data.frame(x1 = runif(n), x2 = runif(n), x3 = runif(n))
df$y <- sin(3 * df$x1) + rnorm(n, 0, 0.3)
df$yb <- as.double(df$y > median(df$y))
nu <- 1.5

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 1L,
  n.burn = 0L,
  updateState = FALSE,
  keepTrees = FALSE,
  seed = 20261213L
)

occupiedLeaves <- function(sampler) {
  trees <- sampler$getTrees()
  sum(trees$var == -1L & trees$n > 0L)
}

# u for each of numReps reps of: k set to k0 in every forest, one sweep
arm <- function(label, sampler, k0, scale, members = NULL) {
  invisible(sampler$run(0L, 1L))
  sampler$storeState()
  state <- sampler$state
  for (f in seq_along(state[[1L]]$forests)) {
    state[[1L]]$forests[[f]]$k <- k0
  }
  u <- numeric(numReps)
  for (r in seq_len(numReps)) {
    if (!sampler$setState(state, forceUpdate = FALSE)) {
      stop(label, ": the state was not installed")
    }
    k <- as.vector(sampler$run(0L, 1L)$k)[1L]
    M <- if (is.null(members)) occupiedLeaves(sampler) else members
    u[r] <- pgamma((k / scale)^2 / 2, (M + nu) / 2)
    sampler$storeState()
    state <- sampler$state
    for (f in seq_along(state[[1L]]$forests)) {
      state[[1L]]$forests[[f]]$k <- k0
    }
  }
  p <- suppressWarnings(ks.test(u, "punif")$p.value)
  failed <- !(p >= pBound)
  cat(sprintf(
    "  %-36s k0 %-7g KS p %.4f  mean u %.4f%s\n",
    label,
    k0,
    p,
    mean(u),
    if (failed) "  FAIL" else ""
  ))
  failed
}

oneForest <- function(scale, ...) {
  dbarts(
    y ~ x1 + x2 + x3,
    df,
    n.trees = 5L,
    control = control,
    leaf.prior = normal(chi(nu, scale)),
    ...
  )
}

cat(
  "k-draw-exact:",
  if (quick) "quick" else "full",
  "mode,",
  numReps,
  "reps an arm\n"
)
failures <- c(
  arm("gaussian, one forest", oneForest(2), Inf, 2),
  arm("gaussian, one forest", oneForest(2), 1e300, 2),
  arm("gaussian, one forest", oneForest(2), 1e150, 2),
  arm(
    "gaussian, 30 of 40 rows at weight 0",
    oneForest(2, weights = c(rep(0, 30L), rep(1, 10L))),
    Inf,
    2
  ),
  arm(
    "probit, one forest",
    dbarts(
      yb ~ x1 + x2 + x3,
      df,
      n.trees = 5L,
      control = control,
      family = "probit",
      leaf.prior = normal(chi(nu, 2))
    ),
    Inf,
    2
  ),
  arm(
    "gaussian, two forests sharing k",
    dbarts(
      y ~ forest(x1) + forest(x2 + x3),
      df,
      control = control,
      leaf.prior = normal(chi(nu, 2))
    ),
    Inf,
    2
  ),
  arm(
    "gp leaf, weights 0 and 1",
    dbarts(
      y ~ x1 + x2 + x3,
      df,
      n.trees = 3L,
      control = control,
      weights = rep(c(0, 1, 1, 1), length.out = n),
      leaf.prior = gp("x1", k = chi(nu, 2))
    ),
    Inf,
    2,
    members = 3L * n
  ),
  arm("gaussian, scale 1e200", oneForest(1e200), Inf, 1e200)
)

if (any(failures)) {
  cat("\nFAIL: k's draw from an all-zero forest is not its conditional\n")
  quit(status = 1L)
}
cat("\nOK: k's draw from an all-zero forest is its conditional\n")
