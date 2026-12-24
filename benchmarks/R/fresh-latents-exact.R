#!/usr/bin/env Rscript

# Calibration gate for control@freshLatentsAfterChange: a larger sampler whose
# own update reads the Polya-Gamma latents and so decides which rows it
# changes. The update is a membership draw: each row of a 12-row logistic fit
# at weight 4 is in with prior probability 1/2, its odds given every row's
# latent those of a pseudo-prior extension in which a row out of the fit
# carries a latent from PG(4, 0) (the row's odds 2^-4 exp(kappa psi - omega
# psi^2 / 2)), and the new mask goes in through $setActiveRows. The rows that
# stay in are thus a selection on their own latents. The step is forced on
# every row and made lazy (the test-only stepKeep, the chance a step keeps the
# row's value outright) so that the bias of stepping them shows in a short
# run.
#
# Three chains, each its own seed: the reference, which calls $setOffset with
# an unchanged offset every iteration, so that every row is marked and drawn
# fresh at every sweep, the latent step then the full conditional draw and the
# chain exact by the proof's Theorem setters (a); the setting on, which after
# the first change draws every row fresh by itself and must agree with the
# reference; and the setting off, which draws fresh only the rows the mask
# change reached and steps the rest, and must not: its failure to agree is the
# gate's check that it has the power to see the bias.
#
# Compared: each row's long-run membership probability, Rao-Blackwellized (the
# mean of the probability its membership is drawn from), and their mean, by
# batch-means z between the chain and the reference. Measured on this design,
# the setting off misses the mean by 0.037 (0.258 against 0.221), z 10.8, in
# quick mode, 20 seconds on an arm64 core, and by 0.037 (0.260 against 0.223),
# z 20.9, in full mode, 78 seconds; the setting on stays within |z| 1.2 and
# 1.9. The bound on the setting on is |z| <= 4.5 on each of the 13
# statistics, the setting off required past 4.5 on the mean. Quick mode keeps
# 40,000 iterations after 1,000 of burn-in, in 40 batches; full mode 160,000
# in 80. The seeds are fixed, so a given build either passes or does not.
#
# A second part covers a forest weight other than 1 (setForestWeights), with
# the setting off. A row at weight 0 in the second of two forests has its
# log-odds moved there without its latent being read, after which no row's
# latent is a draw from its conditional, so no row may step. A chain with the
# step forced and lazy is compared with one of another seed that never steps, by
# the means and variances of a weighted row's and a control row's log-odds, to
# the same bound. In the longer runs that sized it a build stepping only the
# rows of weight 1 missed the control rows' variance, 0.761, by 0.031 and their
# mean, 1.513, by 0.025, each |z| near 9 at 1,000,000 sweeps, the length here in
# either mode, a few seconds.
#
# Usage: Rscript fresh-latents-exact.R [quick | smoke]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
smoke <- "smoke" %in% args
numIterations <- if (smoke) {
  2000L
} else if (quick) {
  40000L
} else {
  160000L
}
numBatches <- if (smoke) {
  10L
} else if (quick) {
  40L
} else {
  80L
}
burnIn <- if (smoke) 100L else 1000L
bound <- 4.5

n <- 12L
x <- matrix(rep(1:4, each = 3L), n, 1L)
y <- rep(c(0, 1, 1, 1, 0, 0), 2L)
b <- 4
w <- rep(b, n)
offset <- rep(0, n)

runChain <- function(arm, seed) {
  set.seed(seed)
  sampler <- dbarts(
    x,
    y,
    weights = w,
    offset = offset,
    family = "logistic",
    n.trees = 3L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = seed,
      freshLatentsAfterChange = arm != "off"
    )
  )
  dbarts:::setLatentMethod(sampler, "step")
  dbarts:::setLatentTestSettings(sampler, stepKeep = 0.9)
  invisible(sampler$run(200L, 1L))
  stepsBefore <- sampler$getLatentStepCounts()[1L, "steps"]
  batchSize <- numIterations %/% numBatches
  batchMeans <- matrix(0, numBatches, n)
  for (it in seq_len(burnIn + numIterations)) {
    if (arm == "reference") {
      sampler$setOffset(offset)
    }
    invisible(sampler$run(0L, 1L))
    psi <- sampler$getFitsWithoutOffset()[, 1L] + offset
    omega <- sampler$getLatents()
    p <- plogis(-b * log(2) + b * (y - 0.5) * psi - omega * psi^2 / 2)
    if (it > burnIn) {
      k <- (it - burnIn - 1L) %/% batchSize + 1L
      batchMeans[k, ] <- batchMeans[k, ] + p / batchSize
    }
    sampler$setActiveRows(as.double(runif(n) < p))
  }
  list(
    batchMeans = cbind(batchMeans, rowMeans(batchMeans)),
    steps = sampler$getLatentStepCounts()[1L, "steps"] - stepsBefore
  )
}

summarize <- function(batchMeans) {
  list(
    mean = colMeans(batchMeans),
    se = apply(batchMeans, 2L, sd) / sqrt(nrow(batchMeans))
  )
}

# six rows of four trials: two of weight 0 in the second forest and two of
# weight 1 there, both treated, and two controls
runWeighted <- function(lazy, seed) {
  numSweeps <- if (smoke) 2000L else 1000000L
  treated <- rep(c(1, 1, 0), each = 2L)
  successes <- rep(c(3, 1, 2), each = 2L)
  xOne <- matrix(0.5, 6L, 1L)
  sampler <- dbarts(
    cbind(successes, 4 - successes) ~ xOne,
    family = "logistic",
    forests = list(
      forest(amplitude = fixed()),
      forest(basis = ~ factor(treated), n.trees = 1L, amplitude = fixed())
    ),
    n.trees = 1L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      rescaleTrees = FALSE,
      seed = seed,
      freshLatentsAfterChange = FALSE
    )
  )
  sampler$setForestWeights(2L, rep(c(0, 1), c(2L, 4L)))
  if (lazy) {
    dbarts:::setLatentMethod(sampler, "step")
    dbarts:::setLatentTestSettings(sampler, stepKeep = 0.9)
  }
  psi <- t(sampler$run(500L, numSweeps)$train[c(1L, 6L), ])
  values <- cbind(psi, psi^2)
  batch <- rep(seq_len(numBatches), each = numSweeps %/% numBatches)
  means <- rowsum(values, batch) / (numSweeps %/% numBatches)
  centers <- colMeans(psi)
  # the variances' batches: E (psi - m)^2 about the chain's own mean
  for (j in 1:2) {
    means[, 2L + j] <- means[, 2L + j] -
      2 * centers[j] * means[, j] +
      centers[j]^2
  }
  means
}

arms <- c(reference = 20261218L, on = 20261219L, off = 20261220L)
results <- lapply(names(arms), function(arm) runChain(arm, arms[[arm]]))
names(results) <- names(arms)
stats <- lapply(results, function(r) summarize(r$batchMeans))

cat(sprintf(
  "fresh latents after a change, %d iterations, %d batches\n",
  numIterations,
  numBatches
))
for (arm in names(arms)) {
  cat(sprintf(
    "  %-9s mean P(in) %.4f (se %.4f), latents stepped in the loop %.0f\n",
    arm,
    stats[[arm]]$mean[n + 1L],
    stats[[arm]]$se[n + 1L],
    results[[arm]]$steps
  ))
}
zAgainstReference <- function(arm) {
  (stats[[arm]]$mean - stats$reference$mean) /
    sqrt(stats[[arm]]$se^2 + stats$reference$se^2)
}
zOn <- zAgainstReference("on")
zOff <- zAgainstReference("off")
cat(sprintf(
  "  on against the reference: largest |z| %.1f over %d statistics\n",
  max(abs(zOn)),
  length(zOn)
))
cat(sprintf(
  "  off against the reference: mean's z %+.1f\n",
  zOff[n + 1L]
))
weighted <- lapply(
  list(reference = c(0, 20261224), lazy = c(1, 20261225)),
  function(run) summarize(runWeighted(run[1L] == 1, as.integer(run[2L])))
)
zWeighted <- (weighted$lazy$mean - weighted$reference$mean) /
  sqrt(weighted$lazy$se^2 + weighted$reference$se^2)
cat(
  sprintf(
    "forest weights, %s: mean %.4f, %.4f, variance %.4f, %.4f\n",
    names(weighted),
    vapply(weighted, function(s) s$mean[1L], 0),
    vapply(weighted, function(s) s$mean[2L], 0),
    vapply(weighted, function(s) s$mean[3L], 0),
    vapply(weighted, function(s) s$mean[4L], 0)
  ),
  sep = ""
)
cat(sprintf("  largest |z| %.1f over 4 statistics\n", max(abs(zWeighted))))
weightedPasses <- all(abs(zWeighted) <= bound)

onPasses <- all(abs(zOn) <= bound)
offDetected <- abs(zOff[n + 1L]) > bound
if (smoke) {
  cat("smoke: the script runs; the verdict is meaningless at this size\n")
} else if (onPasses && offDetected && weightedPasses) {
  cat(
    "OK: the setting on matches the reference, off is told apart, and no",
    "forest weight leaves a step that shows\n"
  )
} else {
  if (!onPasses) {
    cat("FAIL: the setting on deviates from the reference\n")
  }
  if (!offDetected) {
    cat("FAIL: the setting off is not told apart: the gate has no power\n")
  }
  if (!weightedPasses) {
    cat("FAIL: rows step where a forest weight is not 1\n")
  }
  quit(status = 1L)
}
