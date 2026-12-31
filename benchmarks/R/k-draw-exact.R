#!/usr/bin/env Rscript

# Exact gate for k's draw. Under a chi prior it is read from a forest whose
# leaves are all 0. A state's k set to k0 (Inf, or so large that the sweep draws
# every leaf at 0 or within rounding of it) makes the next sweep draw every leaf
# of the forest so, and then k from its full conditional given those leaves,
# which under a finite prior scale s is the prior's with the leaves counted:
#   k^2 ~ Gamma((M + nu) / 2, rate 1 / (2 s^2)),
# M the occupied leaves. So u = pgamma((k / s)^2 / 2, (M + nu) / 2) is
# uniform. Each rep sets k0, runs one sweep and reads k and M; the reps share
# one sampler, whose trees move from sweep to sweep, and since each u is
# uniform given everything before it the reps' u are independent and uniform.
#
# Arms: one gaussian forest from k0 = Inf, 1e300 and 1e150; 30 of 40 rows at
# weight 0; a probit forest; two forests sharing one k (M pooled over both,
# each sum of squares standardized by its own leaf scale); and one forest
# under a scale of 1e200, where k^2 and s^2 pass the largest double and the
# draw is made in scaled form.
#
# Under a half-t prior on the sd, of nu degrees of freedom and scale s on k, the
# draw goes through a second variable, G ~ Gamma((nu + 1) / 2, 1), and reads the
# k it leaves, k0:
#   k^2 | G ~ Gamma((M + nu) / 2, rate R + G / (k0^2 + s^2 / nu)),
# R the leaves' sum of squares, each over twice its leaf scale's square. So u is
# pgamma's mean over G, an integral of one dimension. Two arms set k0 to 3, near
# the prior's scale of 2, where every term counts, and off it, where a draw that
# reads s in place of k0 shows, and read the leaves the sweep drew: halfcauchy()
# on k and halft(3, ) on the sd. At 1e150 s is lost beside k0, and a draw that
# forgets it passes. Two set k0 to Inf, where the draw takes k0^2
# as 0: one forest and two sharing k, both under halfcauchy().
#
# What it checks: the count of leaves and the shape the draw takes, the
# prior's scale term, the shared total's pooling and the huge-scale form. A
# draw that miscounts the leaves by two where the sum of squares is 0 fails
# it; one skipping the draw leaves k at k0, which no u can come from. Under a
# half-t prior, one that drops s^2, does not divide it by nu, reads s in place of
# k0, or draws G at shape nu / 2 fails.
#
# Verdict: each arm's u against the uniform by Kolmogorov-Smirnov, failing at
# p < 1e-4, about 1e-3 per run over its arms. Quick mode runs 4000 reps an
# arm, about 20 seconds; full mode 40000.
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

# the leaves k's draw counts, by forest and tree
occupiedLeaves <- function(sampler) {
  trees <- sampler$getTrees()
  trees[trees$var == -1L & trees$n > 0L, ]
}

# the distribution function of k's draw under chi(nu, scale), every leaf 0
underChi <- function(scale) {
  function(k, sampler, k0) {
    pgamma((k / scale)^2 / 2, (nrow(occupiedLeaves(sampler)) + nu) / 2)
  }
}

# and under a half-t prior of df degrees of freedom and scale 2 on k, at the
# leaves the sweep drew; k.scale is a forest's sd at k = 1 in the response's
# units, and getTrees() gives the leaves in the engine's
underHalfT <- function(df) {
  function(k, sampler, k0) {
    leaves <- occupiedLeaves(sampler)
    forest <- if (is.null(leaves$forest)) 1L else leaves$forest
    leafScale <- vapply(
      seq_len(max(forest)),
      function(f) {
        numTrees <- sampler$model@forests[[f]]@n.trees
        prior <- sampler$getLeafPrior(f)
        prior$k.scale / prior$response.scale / sqrt(numTrees)
      },
      0
    )
    rate <- sum((leaves$value / leafScale[forest])^2) / 2
    reach <- (if (is.finite(k0)) k0^2 else 0) + 2^2 / df
    integrate(
      function(p) {
        g <- qgamma(p, (df + 1) / 2)
        pgamma(k^2 * (rate + g / reach), (nrow(leaves) + df) / 2)
      },
      0,
      1,
      rel.tol = 1e-8
    )$value
  }
}

# u for each of numReps reps of: k set to k0 in every forest, one sweep
arm <- function(label, sampler, k0, distribution) {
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
    u[r] <- distribution(k, sampler, k0)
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

oneForest <- function(leaf.prior, ...) {
  dbarts(
    y ~ x1 + x2 + x3,
    df,
    n.trees = 5L,
    control = control,
    leaf.prior = leaf.prior,
    ...
  )
}
twoForests <- function(leaf.prior) {
  dbarts(
    y ~ forest(x1) + forest(x2 + x3),
    df,
    control = control,
    leaf.prior = leaf.prior
  )
}
chiPrior <- function(scale) {
  dbartsPriors$normal(dbartsPriors$chi(nu, scale))
}
halfCauchy <- dbartsPriors$normal(dbartsPriors$halfcauchy(2))
# the sd that is a scale of 2 on k
halfTSd <- oneForest(halfCauchy)$getLeafPrior()$k.scale / 2
halfT <- dbartsPriors$normal(sd = dbartsPriors$halft(3, halfTSd))

cat(
  "k-draw-exact:",
  if (quick) "quick" else "full",
  "mode,",
  numReps,
  "reps an arm\n"
)
failures <- c(
  arm("gaussian, one forest", oneForest(chiPrior(2)), Inf, underChi(2)),
  arm("gaussian, one forest", oneForest(chiPrior(2)), 1e300, underChi(2)),
  arm("gaussian, one forest", oneForest(chiPrior(2)), 1e150, underChi(2)),
  arm(
    "gaussian, 30 of 40 rows at weight 0",
    oneForest(chiPrior(2), weights = c(rep(0, 30L), rep(1, 10L))),
    Inf,
    underChi(2)
  ),
  arm(
    "probit, one forest",
    dbarts(
      yb ~ x1 + x2 + x3,
      df,
      n.trees = 5L,
      control = control,
      family = "probit",
      leaf.prior = chiPrior(2)
    ),
    Inf,
    underChi(2)
  ),
  arm(
    "gaussian, two forests sharing k",
    twoForests(chiPrior(2)),
    Inf,
    underChi(2)
  ),
  arm(
    "gaussian, scale 1e200",
    oneForest(chiPrior(1e200)),
    Inf,
    underChi(1e200)
  ),
  arm("half-Cauchy, one forest", oneForest(halfCauchy), 3, underHalfT(1)),
  arm("half-Cauchy, one forest", oneForest(halfCauchy), Inf, underHalfT(1)),
  arm(
    "half-Cauchy, two forests sharing k",
    twoForests(halfCauchy),
    Inf,
    underHalfT(1)
  ),
  arm("half-t, df 3, on the sd", oneForest(halfT), 3, underHalfT(3))
)

if (any(failures)) {
  cat("\nFAIL: k's draw is not its conditional\n")
  quit(status = 1L)
}
cat("\nOK: k's draw is its conditional\n")
