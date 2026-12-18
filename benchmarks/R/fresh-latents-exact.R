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
onPasses <- all(abs(zOn) <= bound)
offDetected <- abs(zOff[n + 1L]) > bound
if (smoke) {
  cat("smoke: the script runs; the verdict is meaningless at this size\n")
} else if (onPasses && offDetected) {
  cat("OK: the setting on matches the reference, and off is told apart\n")
} else {
  if (!onPasses) {
    cat("FAIL: the setting on deviates from the reference\n")
  }
  if (!offDetected) {
    cat("FAIL: the setting off is not told apart: the gate has no power\n")
  }
  quit(status = 1L)
}
