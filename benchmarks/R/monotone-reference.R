#!/usr/bin/env Rscript

# Exact-posterior gate for the monotone (mBART) constrained constant leaf
# (docs/design/monotone.md section 9). Two parts, each matched to a direct
# constrained quadrature to MC error; failure means the constrained draw, the
# B' structure-move marginal, the neighbor geometry, or the c-inflation is
# wrong. Both parts fit a single-tree, one-constrained-predictor gaussian model
# with fixed sigma, so the constrained integrals are 1-D/2-D (part a) or a 3-D
# monotone-cone integral over three ordered leaves (part b).
#
# Each part is also run on binomial rows that all take the gamma latents of rows
# of large totals, given which the draws of the trees are one block, kept or
# refused by a ratio; after a refusal a tree draws its leaves in the reverse
# order and only then makes its move. Their table of normals is made worse until 4
# to 9 blocks in 10 are refused (setGammaRowTestSettings), which leaves the
# distribution what it was.
#
# Usage: Rscript monotone-reference.R [quick]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
zBound <- 4.0

cScale <- sqrt(pi / (pi - 1.0)) # the c-inflation constant (design section 6)

logSumExp <- function(v) {
  m <- max(v)
  m + log(sum(exp(v - m)))
}
batchMeanSE <- function(v, nBatches = 200L) {
  len <- (length(v) %/% nBatches) * nBatches
  bm <- colMeans(matrix(v[seq_len(len)], ncol = nBatches))
  sd(bm) / sqrt(nBatches)
}

# ---- shared design helpers -------------------------------------------------

# The leaf counts and the fits at testX of one chain. excess, where given, has
# every row take gamma latents, by a table so much worse; growth is the prior on
# the tree.
runSampler <- function(
  y,
  x,
  testX,
  family,
  nBurn,
  nKept,
  batch,
  seed,
  excess = NULL,
  growth = list(base = base, power = power)
) {
  ctl <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    n.samples = batch,
    updateState = TRUE,
    seed = seed
  )
  directions <- c(1L)
  names(directions) <- colnames(x)
  sampler <- dbarts(
    x,
    y,
    test = testX,
    control = ctl,
    power = growth$power,
    base = growth$base,
    leaf.prior = normal(k),
    family = family,
    monotone = monotone(directions, prior = "leaf"),
    n.trees = 1L,
    n.cuts = length(unique(x)) - 1L
  )
  stopifnot(sampler$control@proposal.probs[["birth_death"]] == 1)
  stopifnot(is.null(sampler$data@offset))
  if (!is.null(excess)) {
    dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = excess)
  }

  nBatch <- as.integer(ceiling(nKept / batch))
  leaves <- integer(0L)
  fits <- NULL
  first <- TRUE
  for (b in seq_len(nBatch)) {
    r <- if (first) sampler$run(nBurn, batch) else sampler$run(0L, batch)
    first <- FALSE
    tr <- sampler$getTrees()
    leaves <- c(
      leaves,
      as.integer(tapply(tr$var, tr$sample, function(v) sum(v == -1L)))
    )
    fits <- cbind(fits, r$test)
  }
  if (!is.null(excess)) {
    blocks <- dbarts:::gammaBlockCounts(sampler)
    refused <- blocks[, "refused"] / blocks[, "blocks"]
    asMeant <- refused > 0.4 && refused < 0.9
    anyFailure <<- anyFailure || !asMeant
    cat(sprintf(
      "blocks refused: %.3f -> %s\n",
      refused,
      if (asMeant) "as required" else "FAIL: not what the arm is for"
    ))
  }
  list(leaves = leaves, fits = fits)
}
# several runs' results as one
pooled <- function(runs) {
  list(
    leaves = do.call(c, lapply(runs, `[[`, "leaves")),
    fits = do.call(cbind, lapply(runs, `[[`, "fits"))
  )
}

# A cell's log-likelihood on a grid of its leaf's value, less a constant: of
# gaussian rows on the engine's scale, and of binomial ones.
gaussianCell <- function(grid, sumZ, n, residVar) {
  v <- sumZ * grid / residVar - 0.5 * n * grid^2 / residVar
  v - max(v)
}
binomialCell <- function(grid, successes, trials) {
  v <- successes *
    plogis(grid, log.p = TRUE) +
    (trials - successes) * plogis(-grid, log.p = TRUE)
  v - max(v)
}

base <- 0.5
power <- 2
k <- 2
# the leaf scales at one tree, a leaf prior's sd being the scale over k
gaussianScale <- 0.5
logisticScale <- pi * sqrt(3)
# fixed() takes the residual VARIANCE on the original scale, so the engine's
# internal (range-scaled) residual variance is noiseSd^2 / yRange^2 =
# (noiseSd / yRange)^2, matching residVar in the quadrature
gaussianFamily <- function(noiseSd) {
  dbartsFamilies$gaussian(sigma = dbarts:::fixed(noiseSd^2))
}

anyFailure <- FALSE
report <- function(label, engineValue, exactValue, se) {
  z <- (engineValue - exactValue) / se
  failed <- abs(z) > zBound
  anyFailure <<- anyFailure || failed
  cat(sprintf(
    "%-28s engine %9.4f  exact %9.4f  MCse %7.4f  z %6.2f%s\n",
    label,
    engineValue,
    exactValue,
    se,
    z,
    if (failed) "  <- FAIL" else ""
  ))
}

# ---- part (a): one-cut enumerable gate (root vs single ordered split) -------

# holds pooled runs to the posterior whose two cells' log-likelihoods on the grid
# are 'cells', under a leaf prior of sd priorSd, before its inflation
checkOneCut <- function(grid, cells, priorSd, runs) {
  d <- grid[2L] - grid[1L]
  priorSdC <- cScale * priorSd

  # root: one unconstrained leaf over both cells
  f0 <- exp(cells[[1L]] + cells[[2L]]) * dnorm(grid, 0, priorSd)
  logMLroot <- log(sum(f0) * d)
  meanRoot <- sum(grid * f0) / sum(f0)

  # split: {mu_L <= mu_R}, both c-inflated; the constrained prior normalizer is
  # P(X <= Y) = 1/2 for X, Y iid N(0, priorSdC^2)
  fL <- exp(cells[[1L]]) * dnorm(grid, 0, priorSdC)
  fR <- exp(cells[[2L]]) * dnorm(grid, 0, priorSdC)
  cumL <- cumsum(fL)
  cumGL <- cumsum(grid * fL)
  coneZ <- sum(fR * cumL)
  logMLsplit <- log(2 * coneZ * d^2)
  meanL <- sum(fR * cumGL) / coneZ
  meanR <- sum(grid * fR * cumL) / coneZ

  # the CGM structure prior over {root, split}: with a single available cut the
  # two children admit no further split, so their depth-1 growth is forced to 0
  # (each a leaf w.p. 1) and the split's prior is just base
  priorRoot <- log(1 - base)
  priorSplit <- log(base)
  logW <- c(priorRoot + logMLroot, priorSplit + logMLsplit)
  w <- exp(logW - logSumExp(logW))
  fitExact <- c(
    w[1L] * meanRoot + w[2L] * meanL,
    w[1L] * meanRoot + w[2L] * meanR
  )

  isSplit <- as.double(runs$leaves == 2L)
  report("P(split)", mean(isSplit), w[2L], batchMeanSE(isSplit))
  for (b in 1:2) {
    fit <- runs$fits[b, ]
    report(sprintf("fit[bin %d]", b), mean(fit), fitExact[b], batchMeanSE(fit))
  }
}

cat("part (a): one-cut structure posterior and constrained fit\n")
{
  ndpost <- if (quick) 20000L else 120000L
  batch <- 2000L
  nBurn <- 2000L

  set.seed(207L)
  nPer <- 20L
  cell <- rep(1:2, each = nPer)
  x <- matrix(as.double(cell), ncol = 1L, dimnames = list(NULL, "x1"))
  # a mild increasing signal: the +1 constraint agrees with the data, so the
  # cone probability stays well-conditioned (away from the deep tail) and the
  # structure posterior spreads across root and split
  muCell <- c(0.12, 0.32)
  noiseSd <- 0.4
  y <- muCell[cell] + rnorm(length(cell), sd = noiseSd)

  yRange <- max(y) - min(y)
  z <- (y - min(y)) / yRange - 0.5
  residVar <- (noiseSd / yRange)^2
  sumZ <- tapply(z, cell, sum)
  nCell <- as.integer(table(cell))

  gLo <- -3
  gHi <- 3
  d <- if (quick) 0.001 else 0.0005
  grid <- seq(gLo, gHi, by = d)
  runs <- lapply(seq_len(if (quick) 1L else 2L), function(s) {
    runSampler(
      y,
      x,
      x[c(1L, nPer + 1L), , drop = FALSE],
      gaussianFamily(noiseSd),
      nBurn,
      ndpost,
      batch,
      300L + s
    )
  })
  runs <- pooled(runs)
  runs$fits <- (runs$fits - min(y)) / yRange - 0.5
  checkOneCut(
    grid,
    lapply(1:2, function(b) gaussianCell(grid, sumZ[[b]], nCell[b], residVar)),
    gaussianScale / k,
    runs
  )
}

cat("part (a), binomial rows of gamma latents\n")
{
  set.seed(208L)
  trials <- rep_len(c(1, 2, 3, 6), length(cell))
  successes <- rbinom(length(cell), trials, c(0.4, 0.55)[cell])
  runs <- lapply(seq_len(if (quick) 1L else 2L), function(s) {
    runSampler(
      cbind(successes, trials - successes),
      x,
      x[c(1L, nPer + 1L), , drop = FALSE],
      binomial,
      nBurn,
      ndpost,
      batch,
      310L + s,
      excess = 3
    )
  })
  grid <- seq(-14, 14, by = if (quick) 0.002 else 0.0005)
  checkOneCut(
    grid,
    lapply(1:2, function(b) {
      binomialCell(grid, sum(successes[cell == b]), sum(trials[cell == b]))
    }),
    logisticScale / k,
    pooled(runs)
  )
}

# ---- part (b): fixed 3-leaf double-bounded interior leaf posterior ----------

# holds pooled runs' sweeps of three leaves to the posterior whose three cells'
# log-likelihoods on the grid are 'cells', under a leaf prior of sd priorSd,
# before its inflation
checkThreeLeaves <- function(grid, cells, priorSd, runs) {
  # 3-D constrained posterior moments over {mu1 <= mu2 <= mu3} for independent
  # leaves, by cumulative sums (O(grid)): each leaf's unconstrained posterior
  # times the ordering indicator
  d <- grid[2L] - grid[1L]
  p <- lapply(cells, function(v) exp(v) * dnorm(grid, 0, cScale * priorSd))
  # E[mu1^a mu2^b mu3^c] over the cone {mu1<=mu2<=mu3} by nested cumulative sums:
  #   sum_k g_k^c p3_k * cumsum_j( g_j^b p2_j * cumsum_i(g_i^a p1_i) )_k
  coneMoment <- function(a, b, cc) {
    cA <- cumsum(grid^a * p[[1L]])
    Bk <- cumsum(grid^b * p[[2L]] * cA)
    sum(grid^cc * p[[3L]] * Bk) * d^3
  }
  Z <- coneMoment(0, 0, 0)
  m1 <- coneMoment(1, 0, 0) / Z
  m2 <- coneMoment(0, 1, 0) / Z
  m3 <- coneMoment(0, 0, 1) / Z
  m11 <- coneMoment(2, 0, 0) / Z
  m22 <- coneMoment(0, 2, 0) / Z
  m33 <- coneMoment(0, 0, 2) / Z
  m12 <- coneMoment(1, 1, 0) / Z
  m13 <- coneMoment(1, 0, 1) / Z
  m23 <- coneMoment(0, 1, 1) / Z
  meanExact <- c(m1, m2, m3)
  covExact <- c(
    m11 - m1^2,
    m22 - m2^2,
    m33 - m3^2,
    m12 - m1 * m2,
    m13 - m1 * m3,
    m23 - m2 * m3
  )

  leaves <- runs$leaves
  keep <- which(leaves == 3L)
  cat(sprintf(
    "3-leaf sweeps: %d of %d (%.1f%%)\n",
    length(keep),
    length(leaves),
    100 * length(keep) / length(leaves)
  ))
  mu <- runs$fits[, keep, drop = FALSE]

  report("E[mu1]", mean(mu[1L, ]), meanExact[1L], batchMeanSE(mu[1L, ]))
  report(
    "E[mu2] (interior)",
    mean(mu[2L, ]),
    meanExact[2L],
    batchMeanSE(mu[2L, ])
  )
  report("E[mu3]", mean(mu[3L, ]), meanExact[3L], batchMeanSE(mu[3L, ]))
  report(
    "Var[mu1]",
    var(mu[1L, ]),
    covExact[1L],
    batchMeanSE((mu[1L, ] - mean(mu[1L, ]))^2)
  )
  report(
    "Var[mu2]",
    var(mu[2L, ]),
    covExact[2L],
    batchMeanSE((mu[2L, ] - mean(mu[2L, ]))^2)
  )
  report(
    "Var[mu3]",
    var(mu[3L, ]),
    covExact[3L],
    batchMeanSE((mu[3L, ] - mean(mu[3L, ]))^2)
  )
  cp <- (mu[1L, ] - mean(mu[1L, ])) * (mu[2L, ] - mean(mu[2L, ]))
  report("Cov[mu1,mu2]", mean(cp), covExact[4L], batchMeanSE(cp))
  cp <- (mu[2L, ] - mean(mu[2L, ])) * (mu[3L, ] - mean(mu[3L, ]))
  report("Cov[mu2,mu3]", mean(cp), covExact[6L], batchMeanSE(cp))
}

cat("\npart (b): 3-leaf monotone-cone leaf posterior (means and covariances)\n")
{
  ndpost <- if (quick) 40000L else 200000L
  batch <- 2000L
  nBurn <- 4000L

  set.seed(913L)
  nPer <- 25L
  cell <- rep(1:3, each = nPer)
  x <- matrix(as.double(cell), ncol = 1L, dimnames = list(NULL, "x1"))
  # separated enough that 3 leaves carry substantial posterior mass, but with a
  # non-monotone middle so the interior leaf is genuinely double-bounded
  muCell <- c(0.25, 0.1, 0.6)
  noiseSd <- 0.35
  y <- muCell[cell] + rnorm(length(cell), sd = noiseSd)

  yRange <- max(y) - min(y)
  z <- (y - min(y)) / yRange - 0.5
  residVar <- (noiseSd / yRange)^2

  sumZ <- tapply(z, cell, sum)
  nCell <- as.integer(table(cell))

  # The cone's cumulative sums are off by O(d) at the interior mean, which must sit
  # well below the sampler MCse (~2e-4): at d = 0.0015 it biased E[mu2] by ~3e-4
  # and spuriously inflated its z to ~3.2; 1e-4 converges it (E[mu2] stable past
  # the fifth decimal), so the z reflects sampler-vs-truth agreement, not grid
  # error.
  d <- if (quick) 0.001 else 1e-04
  grid <- seq(-2, 2.5, by = d)

  runs <- lapply(seq_len(if (quick) 1L else 3L), function(s) {
    runSampler(
      y,
      x,
      x[c(1L, nPer + 1L, 2L * nPer + 1L), , drop = FALSE],
      gaussianFamily(noiseSd),
      nBurn,
      ndpost,
      batch,
      900L + s
    )
  })
  runs <- pooled(runs)
  runs$fits <- (runs$fits - min(y)) / yRange - 0.5
  checkThreeLeaves(
    grid,
    lapply(1:3, function(b) gaussianCell(grid, sumZ[[b]], nCell[b], residVar)),
    gaussianScale / k,
    runs
  )
}

cat("\npart (b), binomial rows of gamma latents\n")
{
  set.seed(914L)
  trials <- rep_len(c(1, 2, 3, 6), length(cell))
  successes <- rbinom(length(cell), trials, c(0.4, 0.35, 0.7)[cell])
  # A chain keeps the cut its tree's root has, there being no way to the other but
  # by one leaf, which these rows rule out; under both cuts the three leaves are
  # the three cells. Three chains, in quick mode too, have both.
  runs <- lapply(1:3, function(s) {
    runSampler(
      cbind(successes, trials - successes),
      x,
      x[c(1L, nPer + 1L, 2L * nPer + 1L), , drop = FALSE],
      binomial,
      nBurn,
      if (quick) 400000L else 1000000L,
      batch,
      910L + s,
      excess = 1,
      # The leaves are read where there are three, whatever the prior on that, so
      # one that favors them. Under an order of theirs that does not turn the
      # middle one is off by 0.03, 10 of quick mode's errors.
      growth = list(base = 0.95, power = 0.1)
    )
  })
  grid <- seq(-14, 14, by = if (quick) 0.002 else 0.0005)
  checkThreeLeaves(
    grid,
    lapply(1:3, function(b) {
      binomialCell(grid, sum(successes[cell == b]), sum(trials[cell == b]))
    }),
    logisticScale / k,
    pooled(runs)
  )
}

if (anyFailure) {
  quit(status = 1L)
}
cat("\nOK: monotone sampler matches the constrained posterior (both parts)\n")
