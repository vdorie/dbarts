#!/usr/bin/env Rscript

# Validation of the bartcore binary samplers against the exact posterior,
# plus an informational comparison to the BART package.
#
# Part 1 (the gate): single-tree BART on one predictor with 3 cut points
# admits brute-force enumeration of the tree space and 1-D quadrature for
# the leaf marginals, so the posterior predictive is computable exactly.
# Both binary families are checked; failure means the sampler's stationary
# distribution is wrong. Data are a fixed grid with 25 observations per
# inter-cut cell so every realizable leaf is well occupied.
#
# The logistic family's Polya-Gamma latents are drawn by a per-row rule, and
# six more arms hold its parts to the same exact posterior, the likelihood a
# cell's successes and trials summed over its rows: whole count weights w (a
# row's log-likelihood w times a 0/1 row's) and binomial rows, each with the
# method forced to the accept-or-keep step (setLatentMethod); binomial rows
# under the automatic rule with the step region scaled by 40
# (setLatentTestSettings), so the rows' trials straddle its floor; and three
# about |psi| 2.25, from which the rule draws a row of shape over 1 by rejection
# in pieces: binomial rows of 5 to 50 trials, their per-cell offsets on both
# sides of it, so that as the tree moves rows switch between the pieces and the
# sum of units; 0/1 rows of fractional weights over 1, which switch between the
# pieces and the split; and binomial rows of 40 and 90 trials past it, the step
# region scaled by 40, which switch between the pieces and the step, taken where
# a row's pieces are too many. Those three put predicted probabilities near 0
# and 1, so they are gated on the posterior mean of the leaf value (the link
# without the offset) instead. Each arm's latent counts are reported and must
# show the draws it is there for.
#
# Two more arms check that fractional weights reach the fit at their scale,
# the same exact posterior with a cell's successes and trials its rows'
# weighted sums: the 100 rows written out 10 times at weight 0.01 (1,000
# rows, total weight 10) and 2,000 times at weight 1e-5 (200,000 rows, total
# weight 2), every shape below 1 and drawn by one exact rejection draw. They
# catch a draw that is frozen or read at the wrong scale, not a wrong
# distribution, which tests/cpp's quantile tests check: at 1e-5 a row's
# precision is about 2.5e-6.
#
# Two more arms are for rows of large totals. Such a row takes gamma latents and
# the draws of the trees given them are one block, kept or refused by a ratio; at
# a refusal the order of the trees turns round. Here binomial rows of any size
# take them, by a table of normals made worse until 4 to 9 blocks in 10 are
# refused (setGammaRowTestSettings), which leaves the distribution what it was.
# Both are fits to a few rows of each cell. One is of one tree with all five kinds
# of move on. The other is of three trees that stay one leaf each: their sum has a
# posterior that is an integral in one dimension, and only an order that turns
# keeps it. Both are judged by the means of the leaf values' sums, by z against
# batch means, failing above 4.
#
# Part 2 (requires the BART package): posterior mean test probabilities
# against BART::lbart / BART::pbart at ensemble scale (n.trees = 50/200),
# under exactly matched priors (leaf sd qlogis(0.975) / (k sqrt(ntree)) for
# logistic - lbart's tau.interval = 0.95 convention - and 3 / (k sqrt(ntree))
# for probit, k fixed at 2, tree prior 0.95 / (1 + depth)^2, 100 uniform
# cuts, fixed centering offsets). This is the only comparison on this path
# against an independent implementation at ensemble scale, so it gates too:
# on the part-1 problem lbart itself deviates from the exact posterior by
# ~0.03 in the anti-shrinkage direction (bartcore matches to MC error), and
# that bias reappears here as a ~0.02 mean probability difference against
# bartcore; pbart agrees to ~0.005. referenceTolerance below is set with
# margin above those known biases, so a breach means bartcore's
# ensemble-scale posterior moved, not that BART disagrees by its usual
# amount. Skipped loudly (::warning:: plus a job-summary line, not
# silently) when the BART package is not installed.
#
#
# The single-tree fits below run swap at 0.1 rather than the shipped zero:
# swap is the only proposal that rotates a child's rule up the tree, and with
# one tree the change move cannot re-root once the splits beneath the root
# depend on the root's own variable, so nothing else crosses between
# rootings. The kernel's correctness at the shipped mixture is the balance
# gates' job, not this one's.
#
# Usage: Rscript logistic-reference.R [quick | smoke] [exact] [latent]
#   [fractional] [large] [bart]
# exact runs part 1's logistic and probit arms, latent its six arms of the
# Polya-Gamma rule, fractional its two arms at fractional weights, large its two
# of large totals and bart part 2; with none named, exact and bart, so the others
# run where they are named (exact-gates.yaml's job for the latent ones). smoke
# runs a few hundred draws a fit to check the script runs, its verdict
# meaningless.

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
smoke <- "smoke" %in% args
parts <- intersect(c("exact", "latent", "fractional", "large", "bart"), args)
if (length(parts) == 0L) {
  parts <- c("exact", "bart")
}

# ---- part 1: exact single-tree posteriors ----

exactNdpost <- if (smoke) {
  200L
} else if (quick) {
  10000L
} else {
  50000L
}
exactBurn <- if (smoke) 100L else 5000L
exactSeeds <- if (quick || smoke) 1L else 3L
exactTolerance <- if (quick) 0.01 else 0.005 # vs single-chain MC error
# the arms on the leaf value: a chain of 5e4 draws gives a mean
# within a standard deviation of about 0.011, so its 4 (quick) or 8 chains of 5e4
# or 1e5 draws give a standard error near 0.0055 or 0.0028, its tolerance about
# 4.5 of them
regionNdpost <- if (quick) 50000L else 100000L
regionSeeds <- if (quick) 4L else 8L
exactLinkTolerance <- if (quick) 0.025 else 0.0125

set.seed(999L)
nPerCell <- 25L
cellCenters <- c(0.125, 0.375, 0.625, 0.875)
x1 <- matrix(
  rep(cellCenters, each = nPerCell) +
    runif(4L * nPerCell, -0.1, 0.1),
  ncol = 1L
)
cell <- rep(1:4, each = nPerCell)
y1 <- rbinom(length(cell), 1L, c(0.2, 0.4, 0.6, 0.8)[cell])
x1.test <- matrix(cellCenters, ncol = 1L)

# dbarts' uniform cut rule with n.cuts = 3; each cut separates two cells
cuts <- min(x1) + (1:3) * (max(x1) - min(x1)) / 4
stopifnot(identical(cell, findInterval(x1[, 1L], cuts) + 1L))

base <- 0.5
power <- 2
k <- 2

successesByCell <- as.vector(tapply(y1, cell, sum))
countsByCell <- as.vector(table(cell))

# CGM prior over trees on cut interval [loCut, hiCut]: leaf w.p.
# 1 - base / (1 + depth)^power (forced once the interval empties), else a
# uniformly drawn cut splits the cell range. Leaves are contiguous cell
# ranges.
enumerate <- function(loCell, hiCell, loCut, hiCut, depth) {
  growth <- if (hiCut >= loCut) base / (1 + depth)^power else 0
  result <- list(list(
    leaves = list(c(loCell, hiCell)),
    logPrior = log(1 - growth)
  ))
  if (hiCut < loCut) {
    return(result)
  }
  for (j in loCut:hiCut) {
    lefts <- enumerate(loCell, j, loCut, j - 1L, depth + 1L)
    rights <- enumerate(j + 1L, hiCell, j + 1L, hiCut, depth + 1L)
    for (left in lefts) {
      for (right in rights) {
        result[[length(result) + 1L]] <- list(
          leaves = c(left$leaves, right$leaves),
          logPrior = log(growth) -
            log(hiCut - loCut + 1) +
            left$logPrior +
            right$logPrior
        )
      }
    }
  }
  result
}
trees <- enumerate(1L, 4L, 1L, 3L, 0L)

# The exact posterior means of each cell's probability and of its leaf value
# (the link less the offset), cell c holding successes[c] in trials[c] at
# offset offsets[c]; weights over the leaf grid are formed from their logs, as
# binomial rows' likelihoods underflow.
exactPosterior <- function(
  linkLogProbability,
  linkProbability,
  offsets,
  tau,
  successes = successesByCell,
  trials = countsByCell
) {
  muGrid <- seq(-10, 10, by = 0.005)
  logDensity <- dnorm(muGrid, 0, tau, log = TRUE)
  leafQuantities <- function(cells) {
    logW <- logDensity
    for (c in cells) {
      logW <- logW +
        successes[c] * linkLogProbability(muGrid + offsets[c]) +
        (trials[c] - successes[c]) * linkLogProbability(-(muGrid + offsets[c]))
    }
    top <- max(logW)
    w <- exp(logW - top)
    list(
      logMarginal = top + log(sum(w) * 0.005),
      meanProbability = vapply(
        cells,
        function(c) sum(linkProbability(muGrid + offsets[c]) * w) / sum(w),
        numeric(1L)
      ),
      meanLink = sum(muGrid * w) / sum(w)
    )
  }
  logWeights <- numeric(length(trees))
  probabilities <- matrix(0, length(trees), 4L)
  links <- matrix(0, length(trees), 4L)
  for (t in seq_along(trees)) {
    logWeight <- trees[[t]]$logPrior
    for (leaf in trees[[t]]$leaves) {
      cells <- leaf[1L]:leaf[2L]
      q <- leafQuantities(cells)
      logWeight <- logWeight + q$logMarginal
      probabilities[t, cells] <- q$meanProbability
      links[t, cells] <- q$meanLink
    }
    logWeights[t] <- logWeight
  }
  weights <- exp(logWeights - max(logWeights))
  list(
    probability = colSums(weights * probabilities) / sum(weights),
    link = colSums(weights * links) / sum(weights)
  )
}

# One single-tree fit; offsets are per cell, method and regionScale the latent
# draws' settings (NULL and 1 leave the automatic rule as fits run it).
fitSingleTree <- function(
  seed,
  family,
  nodeScale,
  offsets,
  linkinv,
  response = y1,
  weights = NULL,
  method = NULL,
  regionScale = 1,
  ndpost = exactNdpost,
  x = x1,
  rowCell = cell
) {
  set.seed(seed)
  control <- dbartsControl(
    keepTrainingFits = FALSE, # rows x draws outgrows memory in the weight-1e-5 arm
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    proposal.probs = c(
      birth_death = 0.5,
      swap = 0.1,
      change = 0.4,
      birth = 0.5
    )
  )
  rowOffsets <- offsets[rowCell]
  sampler <- dbarts(
    x,
    response,
    test = x1.test,
    offset = rowOffsets,
    offset.test = offsets,
    weights = weights,
    family = family,
    control = control,
    leaf.prior = normal(sd = nodeScale / k),
    power = power,
    base = base,
    n.trees = 1L,
    n.cuts = 3L
  )
  if (!is.null(method)) {
    dbarts:::setLatentMethod(sampler, method)
  }
  dbarts:::setLatentTestSettings(sampler, regionScale = regionScale)
  sampler$setTestOffset(NULL) # engine fits exclude the offset
  r <- sampler$run(exactBurn, ndpost)
  list(
    probability = colMeans(linkinv(t(r$test) + offsets)),
    link = colMeans(t(r$test)),
    counts = sampler$getLatentStepCounts()
  )
}

# The arm's gap against the exact posterior, on the probability scale or, for
# 'scale = "link"', the leaf value's; with 'require', a predicate on the summed
# latent counts the arm must meet.
checkExact <- function(
  name,
  family,
  nodeScale,
  offsets,
  linkLogProbability,
  linkinv,
  response = y1,
  weights = NULL,
  successes = successesByCell,
  trials = countsByCell,
  method = NULL,
  regionScale = 1,
  scale = "probability",
  tolerance = exactTolerance,
  require = NULL,
  seeds = exactSeeds,
  ndpost = exactNdpost,
  x = x1,
  rowCell = cell
) {
  exact <- exactPosterior(
    linkLogProbability,
    linkinv,
    offsets,
    nodeScale / k,
    successes,
    trials
  )[[scale]]
  fits <- lapply(
    seq_len(seeds),
    fitSingleTree,
    family = family,
    nodeScale = nodeScale,
    offsets = offsets,
    linkinv = linkinv,
    response = response,
    weights = weights,
    method = method,
    regionScale = regionScale,
    ndpost = ndpost,
    x = x,
    rowCell = rowCell
  )
  fit <- colMeans(do.call(rbind, lapply(fits, `[[`, scale)))
  gap <- max(abs(fit - exact))
  cat(sprintf(
    "%-22s exact %s | sampler %s | max gap %.4f%s\n",
    name,
    paste(sprintf("%.4f", exact), collapse = " "),
    paste(sprintf("%.4f", fit), collapse = " "),
    gap,
    if (gap > tolerance) " <- FAIL" else ""
  ))
  failed <- gap > tolerance
  if (!is.null(require)) {
    counts <- Reduce(`+`, lapply(fits, `[[`, "counts"))
    met <- require(counts)
    # %.0f: the weight-1e-5 arm's rejections pass the largest integer
    cat(sprintf(
      "%-22s latent draws: steps %.0f, rejections %.0f, splits %.0f, close calls %.0f -> %s\n",
      "",
      counts[1L, "steps"],
      counts[1L, "rejections"],
      counts[1L, "rejection.splits"],
      counts[1L, "close.calls"],
      if (met) "as required" else "FAIL: not the draws the arm is for"
    ))
    failed <- failed || !met
  }
  failed
}

cat("part 1: single-tree posteriors vs exact enumeration\n")
logisticLogProbability <- function(q) plogis(q, log.p = TRUE)
anyFailure <- FALSE
if ("exact" %in% parts) {
  anyFailure <- checkExact(
    "logistic",
    "logistic",
    qlogis(0.975),
    rep(qlogis(mean(y1)), 4L),
    logisticLogProbability,
    plogis
  )
  anyFailure <- checkExact(
    "probit",
    "probit",
    3.0,
    rep(qnorm(mean(y1)), 4L),
    function(q) pnorm(q, log.p = TRUE),
    pnorm
  ) ||
    anyFailure
}

# the per-row rule's arms (see the header), on data of their own stream
if ("latent" %in% parts) {
  set.seed(4242L)
  countWeights <- rep_len(c(1, 2, 3, 4), length(cell))
  binomialTrials <- rep_len(c(2, 6, 15, 40, 90), length(cell))
  binomialSuccesses <- rbinom(
    length(cell),
    binomialTrials,
    c(0.2, 0.4, 0.6, 0.8)[cell]
  )
  regionOffsets <- c(-4.6, -2.25, 1.5, 2.6)
  regionTrials <- rep_len(c(5, 8, 25, 50), length(cell))
  regionSuccesses <- rbinom(
    length(cell),
    regionTrials,
    plogis(regionOffsets[cell])
  )
  overWeights <- rep_len(c(1.3, 2.2, 2.7, 3.7), length(cell))
  overOffsets <- c(-3, -1.5, 1.5, 3)
  overY <- rbinom(length(cell), 1L, plogis(overOffsets[cell]))
  # Four rows a cell, a step costing about 1,000 units: the two lowest and two
  # highest of each, so the cuts are the other arms'. At a region scale of 40
  # the rule reads their shapes as 1,600 and 3,600, both past the step's floor.
  few <- which(
    ave(x1[, 1L], cell, FUN = function(v) rank(v) %in% c(1, 2, 24, 25)) == 1
  )
  fewCell <- cell[few]
  stopifnot(identical(range(x1[few]), range(x1)))
  sumByFewCell <- function(v) as.vector(tapply(v, fewCell, sum))
  pastOffsets <- c(-3.6, -2.8, 2.5, 3.2)
  pastTrials <- rep_len(c(40, 90), length(few))
  pastSuccesses <- rbinom(
    length(few),
    pastTrials,
    plogis(pastOffsets[fewCell])
  )
  sumByCell <- function(v) as.vector(tapply(v, cell, sum))
  stepped <- function(counts) counts[1L, "steps"] > 0
  anyFailure <- checkExact(
    "logistic counts, step",
    "logistic",
    qlogis(0.975),
    rep(qlogis(mean(y1)), 4L),
    logisticLogProbability,
    plogis,
    weights = countWeights,
    successes = sumByCell(countWeights * y1),
    trials = sumByCell(countWeights),
    method = "step",
    require = stepped
  ) ||
    anyFailure
  binomialOffset <- qlogis(sum(binomialSuccesses) / sum(binomialTrials))
  anyFailure <- checkExact(
    "binomial, step",
    binomial,
    qlogis(0.975),
    rep(binomialOffset, 4L),
    logisticLogProbability,
    plogis,
    response = cbind(binomialSuccesses, binomialTrials - binomialSuccesses),
    successes = sumByCell(binomialSuccesses),
    trials = sumByCell(binomialTrials),
    method = "step",
    require = stepped
  ) ||
    anyFailure
  anyFailure <- checkExact(
    "binomial, rule scaled",
    binomial,
    qlogis(0.975),
    rep(binomialOffset, 4L),
    logisticLogProbability,
    plogis,
    response = cbind(binomialSuccesses, binomialTrials - binomialSuccesses),
    successes = sumByCell(binomialSuccesses),
    trials = sumByCell(binomialTrials),
    regionScale = 40,
    require = function(counts) {
      # some rows step and some take the units: fewer steps than row draws
      counts[1L, "steps"] > 0 &&
        counts[1L, "steps"] <
          exactSeeds * (exactBurn + exactNdpost) * length(cell)
    }
  ) ||
    anyFailure
  anyFailure <- checkExact(
    "binomial, rejection",
    binomial,
    qlogis(0.975),
    regionOffsets,
    logisticLogProbability,
    plogis,
    response = cbind(regionSuccesses, regionTrials - regionSuccesses),
    successes = sumByCell(regionSuccesses),
    trials = sumByCell(regionTrials),
    scale = "link",
    tolerance = exactLinkTolerance,
    require = function(counts) {
      # some rows take it and some the units
      share <- counts[1L, "rejections"] /
        (regionSeeds * (exactBurn + regionNdpost) * length(cell))
      share > 0.1 && share < 0.9
    },
    seeds = regionSeeds,
    ndpost = regionNdpost
  ) ||
    anyFailure

  anyFailure <- checkExact(
    "logistic, weight over 1",
    "logistic",
    qlogis(0.975),
    overOffsets,
    logisticLogProbability,
    plogis,
    response = overY,
    weights = overWeights,
    successes = sumByCell(overWeights * overY),
    trials = sumByCell(overWeights),
    scale = "link",
    tolerance = exactLinkTolerance,
    require = function(counts) {
      share <- counts[1L, "rejections"] /
        (regionSeeds * (exactBurn + regionNdpost) * length(cell))
      share > 0.2 &&
        share < 0.8 &&
        counts[1L, "rejection.splits"] > 0 &&
        counts[1L, "steps"] == 0
    },
    seeds = regionSeeds,
    ndpost = regionNdpost
  ) ||
    anyFailure

  anyFailure <- checkExact(
    "binomial, step limit",
    binomial,
    qlogis(0.975),
    pastOffsets,
    logisticLogProbability,
    plogis,
    response = cbind(pastSuccesses, pastTrials - pastSuccesses),
    successes = sumByFewCell(pastSuccesses),
    trials = sumByFewCell(pastTrials),
    regionScale = 40,
    scale = "link",
    tolerance = exactLinkTolerance,
    require = function(counts) {
      # some rows step and some take the pieces
      share <- counts[1L, "steps"] /
        (regionSeeds * (exactBurn + regionNdpost) * length(few))
      share > 0.2 && share < 0.8 && counts[1L, "rejections"] > 0
    },
    seeds = regionSeeds,
    ndpost = regionNdpost,
    x = x1[few, , drop = FALSE],
    rowCell = fewCell
  ) ||
    anyFailure
}

# the fractional arms (see the header): every row drawn afresh, by one
# rejection draw, its shape being below 1, none stepped
if ("fractional" %in% parts) {
  for (arm in list(
    list(name = "logistic, weight 0.01", copies = 10L, weight = 0.01),
    list(name = "logistic, weight 1e-5", copies = 2000L, weight = 1e-5)
  )) {
    copies <- rep(seq_along(cell), arm$copies)
    rowWeights <- rep(arm$weight, length(copies))
    sumByCell <- function(v) as.vector(tapply(v, cell[copies], sum))
    anyFailure <- checkExact(
      arm$name,
      "logistic",
      qlogis(0.975),
      rep(qlogis(mean(y1)), 4L),
      logisticLogProbability,
      plogis,
      response = y1[copies],
      weights = rowWeights,
      successes = sumByCell(rowWeights * y1[copies]),
      trials = sumByCell(rowWeights),
      require = function(counts) {
        counts[1L, "steps"] == 0 &&
          counts[1L, "rejections"] + counts[1L, "rejection.splits"] ==
            # in doubles: the weight-1e-5 arm's count passes 2^31
            as.double(exactSeeds) * (exactBurn + exactNdpost) * length(copies)
      },
      x = x1[copies, , drop = FALSE],
      rowCell = cell[copies]
    ) ||
      anyFailure
  }
}

# the arms of large totals (see the header)
if ("large" %in% parts) {
  largeNdpost <- if (smoke) {
    2000L
  } else if (quick) {
    2000000L
  } else {
    4000000L
  }
  batchMeanSE <- function(v, numBatches = 100L) {
    sd(colMeans(matrix(v, ncol = numBatches))) / sqrt(numBatches)
  }
  # holds the mean of the trees' sum in each cell, in a fit to 'rows' of x1 whose
  # rows all take gamma latents and an offset of 'level', to 'exact', which is of
  # the first cells or all
  checkLarge <- function(name, exact, response, rows, level, excess, ...) {
    set.seed(1L)
    sampler <- dbarts(
      x1[rows, , drop = FALSE],
      response,
      test = x1.test,
      offset = rep(level, length(rows)),
      offset.test = rep(level, 4L),
      family = binomial,
      leaf.prior = normal(sd = qlogis(0.975) / k),
      power = power,
      n.cuts = 3L,
      ...
    )
    dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = excess)
    sampler$setTestOffset(NULL) # engine fits exclude the offset
    draws <- t(sampler$run(exactBurn, largeNdpost)$test)[,
      seq_along(exact),
      drop = FALSE
    ]
    se <- apply(draws, 2L, batchMeanSE)
    z <- (colMeans(draws) - exact) / se
    counts <- dbarts:::gammaBlockCounts(sampler)
    refused <- counts[, "refused"] / counts[, "blocks"]
    asMeant <- refused > 0.4 && refused < 0.9
    fails <- !all(abs(z) <= 4)
    cat(sprintf(
      "%-22s exact %s | sampler %s | se %.4f (%.3f sd) | z %s%s\n",
      name,
      paste(sprintf("%.4f", exact), collapse = " "),
      paste(sprintf("%.4f", colMeans(draws)), collapse = " "),
      max(se),
      max(se / apply(draws, 2L, sd)),
      paste(sprintf("%+.1f", z), collapse = " "),
      if (fails) " <- FAIL" else ""
    ))
    cat(sprintf(
      "%-22s blocks refused: %.3f -> %s\n",
      "",
      refused,
      if (asMeant) "as required" else "FAIL: not what the arm is for"
    ))
    fails || !asMeant
  }
  singleChain <- function(...) {
    dbartsControl(
      keepTrainingFits = FALSE,
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      ...
    )
  }

  # A few rows of each cell, its lowest and its highest, so that the cuts are the
  # other arms' and a tree changes often: over all of them a run would have to
  # be many times as long.
  few <- order(x1)[c(1L, 2L, 24L, 25L) + rep(nPerCell * (0:3), each = 4L)]
  fewCell <- cell[few]
  stopifnot(identical(fewCell, findInterval(x1[few, 1L], cuts) + 1L))
  set.seed(4243L)
  fewTrials <- rep_len(c(1, 2, 3, 6), length(few))
  fewSuccesses <- rbinom(
    length(few),
    fewTrials,
    c(0.2, 0.4, 0.6, 0.8)[fewCell]
  )
  fewResponse <- cbind(fewSuccesses, fewTrials - fewSuccesses)
  fewOffset <- qlogis(sum(fewSuccesses) / sum(fewTrials))
  anyFailure <- checkLarge(
    "large, every move",
    exactPosterior(
      logisticLogProbability,
      plogis,
      rep(fewOffset, 4L),
      qlogis(0.975) / k,
      as.vector(tapply(fewSuccesses, fewCell, sum)),
      as.vector(tapply(fewTrials, fewCell, sum))
    )$link,
    fewResponse,
    few,
    fewOffset,
    excess = 2,
    n.trees = 1L,
    base = base,
    control = singleChain(
      proposal.probs = c(
        birth_death = 0.3,
        swap = 0.1,
        change = 0.2,
        perturb = 0.2,
        rule_gibbs = 0.2,
        birth = 0.5
      )
    )
  ) ||
    anyFailure

  # Three trees, a second leaf's prior probability 1e-12: a leaf's draw is as
  # much the prior's as the rows'.
  sumGrid <- seq(-12, 12, by = 0.001)
  logMass <- dnorm(sumGrid, 0, qlogis(0.975) / k, log = TRUE) +
    sum(fewSuccesses) * plogis(sumGrid - 1, log.p = TRUE) +
    sum(fewTrials - fewSuccesses) * plogis(1 - sumGrid, log.p = TRUE)
  mass <- exp(logMass - max(logMass))
  anyFailure <- checkLarge(
    "large, three leaves",
    sum(sumGrid * mass) / sum(mass),
    fewResponse,
    few,
    -1,
    excess = 4,
    n.trees = 3L,
    base = 1e-12,
    control = singleChain()
  ) ||
    anyFailure
}

# ---- part 2: BART package comparison (informational) ----

if ("bart" %in% parts && requireNamespace("BART", quietly = TRUE)) {
  n.seeds <- if (quick) 3L else 20L
  ndpost <- if (quick) 250L else 1000L
  nskip <- if (quick) 100L else 500L
  ntree <- if (quick) 50L else 200L
  n.test <- 25L
  # margin above the known lbart/pbart biases documented above; quick's
  # smaller ntree and fewer seeds carry more MC noise than full's.
  referenceTolerance <- if (quick) 0.05 else 0.035

  set.seed(5109L)
  n <- 500L
  p <- 5L
  x <- matrix(runif(n * p), n)
  x.test <- matrix(runif(n.test * p), n.test)
  linearPredictor <-
    (10 *
      sin(pi * x[, 1L] * x[, 2L]) +
      20 * (x[, 3L] - 0.5)^2 +
      10 * x[, 4L] +
      5 * x[, 5L] -
      14) /
    4
  y <- rbinom(n, 1L, plogis(linearPredictor))

  fitBartcore <- function(seed, family, nodeScale, offset, linkinv) {
    set.seed(seed)
    control <- dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE
    )
    sampler <- dbarts(
      x,
      y,
      test = x.test,
      offset = offset,
      family = family,
      control = control,
      leaf.prior = normal(sd = nodeScale / k),
      n.trees = ntree
    )
    sampler$setTestOffset(NULL)
    r <- sampler$run(nskip, ndpost)
    colMeans(linkinv(t(r$test) + offset))
  }

  fitBART <- function(seed, fitter, offset) {
    set.seed(seed)
    log <- capture.output(
      r <- fitter(
        x,
        y,
        x.test = x.test,
        k = k,
        ntree = ntree,
        numcut = 100L,
        ndpost = ndpost,
        nskip = nskip,
        binaryOffset = offset
      )
    )
    colMeans(r$prob.test)
  }

  report <- function(name, a, b) {
    meanDiff <- mean(abs(colMeans(a) - colMeans(b)))
    cat(sprintf(
      "%-24s mean |prob difference| = %.4f, max = %.4f (base rate %.2f)%s\n",
      name,
      meanDiff,
      max(abs(colMeans(a) - colMeans(b))),
      mean(y),
      if (meanDiff > referenceTolerance) " <- FAIL" else ""
    ))
    meanDiff > referenceTolerance
  }

  cat("\npart 2: BART package comparison, ensemble scale (see header)\n")
  offset <- qlogis(mean(y))
  a <- do.call(
    rbind,
    lapply(
      seq_len(n.seeds),
      fitBartcore,
      family = "logistic",
      nodeScale = qlogis(0.975),
      offset = offset,
      linkinv = plogis
    )
  )
  b <- do.call(
    rbind,
    lapply(seq_len(n.seeds), fitBART, fitter = BART::lbart, offset = offset)
  )
  anyFailure <- report("logistic vs BART::lbart", a, b) || anyFailure

  offset <- qnorm(mean(y))
  a <- do.call(
    rbind,
    lapply(
      seq_len(n.seeds),
      fitBartcore,
      family = "probit",
      nodeScale = 3.0,
      offset = offset,
      linkinv = pnorm
    )
  )
  b <- do.call(
    rbind,
    lapply(seq_len(n.seeds), fitBART, fitter = BART::pbart, offset = offset)
  )
  anyFailure <- report("probit vs BART::pbart", a, b) || anyFailure
} else if ("bart" %in% parts) {
  msg <- "part 2 (ensemble-scale comparison against BART::lbart/pbart) skipped: BART package not installed"
  cat("\n", msg, "\n", sep = "")
  cat("::warning::", msg, "\n", sep = "")
  summary <- Sys.getenv("GITHUB_STEP_SUMMARY")
  if (nzchar(summary)) {
    cat("- ", msg, "\n", file = summary, append = TRUE, sep = "")
  }
}

if (anyFailure) {
  quit(status = 1L)
}
cat("\nOK: samplers match the exact posterior\n")
