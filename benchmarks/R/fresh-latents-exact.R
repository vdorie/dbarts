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
# A third part covers dart(), where a latent that is kept is right only if the
# split weights' update is: the sweep's updates must share one joint distribution.
# One logistic tree over three 0/1 columns, 4 trials in each of their 8 cells,
# alpha held at 3 so that the weights' prior is flat. Its trees are few enough for
# an exact answer: the leaves by a sum over a grid, the weights in closed form.
# Two runs, one drawing every latent afresh and one with the step forced and lazy,
# are each held to it by the means of the log-odds and of their squares in each
# cell and of the weights, to the same bound, the standard errors the spread of
# 250 chains. A build that draws the weights as if every column could split at
# every node misses the weights by a largest |z| of 86 and 95 in quick mode, 1,000
# sweeps a chain and 15 seconds (8,000 in full mode).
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

# One tree over three 0/1 columns under dart(), alpha held at 3 kappa
dartDesign <- list(
  cells = as.matrix(expand.grid(x1 = 0:1, x2 = 0:1, x3 = 0:1)),
  successes = c(0, 3, 1, 4, 1, 2, 0, 4),
  trials = 4,
  kappa = 1,
  base = 0.95,
  power = 0.5,
  k = 1.5
)

# The exact means of the log-odds and of their squares in each cell and of the
# weights. A set of trees below a node is summed up as its prior times its
# likelihood, then that times the log-odds, and their squares, in each cell, 0 in
# the cells of other nodes
exactDart <- function(d) {
  leafSd <- pi * sqrt(3) / d$k
  growth <- function(depth) d$base / (1 + depth)^d$power
  psi <- seq(-12, 12, length.out = 4001L) * leafSd
  prior <- dnorm(psi, 0, leafSd) * (psi[2L] - psi[1L])
  likelihood <- vapply(
    d$successes,
    function(count) dbinom(count, d$trials, plogis(psi)),
    psi
  )
  leaf <- function(cells) {
    density <- prior * apply(likelihood[, cells, drop = FALSE], 1L, prod)
    c(sum(density), sum(density * psi) * cells, sum(density * psi^2) * cells)
  }
  join <- function(a, b) c(a[1L] * b[1L], a[-1L] * b[1L] + a[1L] * b[-1L])
  split <- function(cells, column, below) {
    right <- d$cells[, column] == 1
    join(below(cells & !right), below(cells & right))
  }
  # below two splits one column is left, taken whatever its weight
  belowTwo <- function(last) {
    function(cells) {
      (1 - growth(2)) * leaf(cells) + growth(2) * split(cells, last, leaf)
    }
  }
  everyCell <- rep(TRUE, nrow(d$cells))
  alone <- (1 - growth(0)) * leaf(everyCell)
  total <- c(alone, alone[1L] * rep(1 / 3, 3L))
  for (root in 1:3) {
    others <- setdiff(1:3, root)
    # a side of the root is a leaf or splits on one or the other column left
    side <- function(right) {
      cells <- d$cells[, root] == right
      list(
        (1 - growth(1)) * leaf(cells),
        growth(1) * split(cells, others[1L], belowTwo(others[2L])),
        growth(1) * split(cells, others[2L], belowTwo(others[1L]))
      )
    }
    left <- side(0)
    right <- side(1)
    for (i in 1:3) {
      for (j in 1:3) {
        # The root's column is taken with its weight, of mean 1 / 3, and a side
        # splits by the others' weights over their sum, which are independent of
        # the root's and Beta(kappa, kappa)
        counts <- c((i == 2L) + (j == 2L), (i == 3L) + (j == 3L))
        shape <- d$kappa + counts
        chance <- beta(shape[1L], shape[2L]) / beta(d$kappa, d$kappa) / 3
        weights <- numeric(3L)
        weights[root] <- (d$kappa + 1) / (3 * d$kappa + 1)
        weights[others] <- (1 - weights[root]) * shape / sum(shape)
        trees <- growth(0) * chance * join(left[[i]], right[[j]])
        total <- total + c(trees, trees[1L] * weights)
      }
    }
  }
  total[-1L] / total[1L]
}

# the same means over each of 250 chains, a row a chain
runDart <- function(d, lazy, seed) {
  numSweeps <- if (smoke) {
    10L
  } else if (quick) {
    1000L
  } else {
    8000L
  }
  sampler <- dbarts(
    cbind(d$successes, d$trials - d$successes) ~ d$cells,
    family = "logistic",
    n.trees = 1L,
    power = d$power,
    base = d$base,
    split.probs = dart(
      alpha = 3 * d$kappa,
      update.alpha = FALSE,
      update.delay = 0L
    ),
    leaf.prior = normal(d$k),
    control = dbartsControl(
      n.chains = 250L,
      n.threads = 1L,
      n.burn = 0L,
      updateState = FALSE,
      # swap, without which one tree seldom changes its root's column
      proposal.probs = c(
        birth_death = 0.4,
        swap = 0.2,
        change = 0.4,
        birth = 0.5
      ),
      seed = seed
    )
  )
  if (lazy) {
    dbarts:::setLatentMethod(sampler, "step")
    dbarts:::setLatentTestSettings(sampler, stepKeep = 0.9)
  }
  run <- sampler$run(500L, numSweeps)
  # else this would be a second run on fresh latents
  if (lazy && any(sampler$getLatentStepCounts()[, "steps"] == 0)) {
    stop("a chain of the lazy run stepped no latent")
  }
  chainMeans <- function(x) t(apply(x, c(1L, 3L), mean))
  cbind(
    chainMeans(run$train),
    chainMeans(run$train^2),
    chainMeans(run$varprobs)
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

dartAnswer <- exactDart(dartDesign)
zDart <- vapply(
  c(fresh = FALSE, lazy = TRUE),
  function(lazy) {
    found <- summarize(runDart(dartDesign, lazy, 20261229L + lazy))
    (found$mean - dartAnswer) / found$se
  },
  dartAnswer
)
isWeight <- seq_along(dartAnswer) > 2L * nrow(dartDesign$cells)
cat(
  sprintf(
    "dart(), %s latents against the exact answer: largest |z| %.1f over the log-odds, %.1f over the weights\n",
    colnames(zDart),
    apply(abs(zDart[!isWeight, ]), 2L, max),
    apply(abs(zDart[isWeight, ]), 2L, max)
  ),
  sep = ""
)
dartPasses <- all(abs(zDart) <= bound)

onPasses <- all(abs(zOn) <= bound)
offDetected <- abs(zOff[n + 1L]) > bound
if (smoke) {
  cat("smoke: the script runs; the verdict is meaningless at this size\n")
} else if (onPasses && offDetected && weightedPasses && dartPasses) {
  cat(
    "OK: the setting on matches the reference, off is told apart, no forest",
    "weight leaves a step that shows, and dart() matches the exact answer\n"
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
  if (!dartPasses) {
    cat("FAIL: dart() deviates from the exact answer\n")
  }
  quit(status = 1L)
}
