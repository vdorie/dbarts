#!/usr/bin/env Rscript

# Exact-posterior gate for the moves that rescale a binary forest against its
# drawn k: the probit rescaling step (docs/design/probit-k-scale-move.md),
# which multiplies the probit latents and the leaves by one factor and divides
# k by it, the factor drawn from its exact conditional, and the logistic
# collapsed rescaling move, which draws the factor with the latents integrated
# out ahead of the sweep's draw of the latents. Each must leave the posterior
# of (k, leaves) exactly where it was while moving along the direction k
# mixes slowest in. Negative binomial counts take the collapsed move too, ahead
# of the draws of the shape and the latents: its arms are the last section here.
#
# THE CONFIGURATION, per link. One tree whose structure is frozen (every
# structural proposal probability zero), drawn once from the prior at a fixed
# seed to hold three or four leaves; probit or logistic; k ~ chi(1.5, 2),
# but in the half-t arms; n = 150. Given the tree the leaves are independent given k, so the posterior
# of k is exact by one one-dimensional integral a leaf,
#
#     p(k | y) propto p(k) prod_l int prod_{i in l} F(s_i (o_i + mu))^w_i
#                                        N(mu; 0, (c / k)^2) dmu,
#
# F the link's distribution function (Phi or the logistic), s_i = 2 y_i - 1
# over the active rows, w_i the row's count (1 but in the counts arm), c the
# leaf scale, read from the sampler (3 for one probit tree), and
# E[mu_l | y] by the same integrals. A leaf holding one class has no finite
# likelihood mode and is integrated by adaptive quadrature on z = k mu / c; a
# leaf holding both is summed on a fine grid in mu. The posterior of log k is then
# integrated by the trapezoid rule: counting whole grid cells biased every
# arm's quantile probabilities by 0.001 to 0.003, which put correct samplers
# at z -3 to -5.
#
# The arms of one forest, each exercising one term of a move's conditional:
#   pure    every leaf separated: the small-k mass the moves exist to reach;
#   mixed   no leaf separated;
#   offset  mixed, o = 0.4 on every row: the offset's term;
#   mask    mixed, a fifth of the rows inactive: the rows in the likelihood
#           and the latents left alone;
#   counts  logistic only: mixed, counts 1 to 3 as weights;
#   pure-half-cauchy, mixed-half-cauchy  k ~ half-Cauchy(2), so the k prior's
#           factor in the conditional is the half-t's. Its density at 0 is not
#           zero and its tail is long, so the exact posterior is integrated
#           from a smaller k to a larger;
#   mixed-half-t  the forest's sd under a half-t of 3 degrees of freedom whose
#           scale is half the leaf scale, so (k / 2)^2 ~ F(3, 1).
#
# With `large` named, the logistic pure, mixed, offset, mask, counts,
# mixed-half-cauchy and shared arms run with every row taking the gamma latents
# of rows of large totals, given which the draw of a forest's leaves is one
# block, kept or refused by a ratio: the sums k is drawn from must be those of
# the leaves that stand, whichever prior k has and in each forest that shares
# it, and a row out of the likelihood is no part of the ratio. Their table of
# normals is made worse until 4 to 9 blocks in 10 are refused
# (setGammaRowTestSettings), which leaves the posterior what it was. The pure
# arm keeps the table of every fit: its rows go with k to where the other kind
# is not expected at all, past the table's end, and it fails where more than 1
# block in 10 is refused there. No mixing bound is on it: that is the collapsed
# move's, read under the other latents.
#
# STATISTICS. P(k < q_j) at the exact deciles q_j, j = 0.1, 0.25, 0.5, 0.75,
# 0.9, and E[mu_l] on each unseparated leaf, each a z against a 50-batch
# batch-means error, failing above 4.5. And one mixing bound per link: the
# pure arm's largest batch-means error of P(k < q_j), so a move that silently
# declines fails here rather than passing more loosely. The half-t arms have
# none.
#
# Under probit, with the step that error is 0.0039 at 4e6 sweeps and without
# it 0.0194. Full mode bounds it at 0.01; quick mode at 0.014, set between the
# two sides' quick values at the landing: with the step 0.0064 on arm64 and
# 0.0099 on x86-64, whose chain takes another path; without it 0.0190
# (measured while the step had a switch; it has none now).
#
# Under logistic, over three generator seeds on arm64, with the collapsed move
# that error is 0.0025 to 0.0029 at 1e6 sweeps and 0.0011 to 0.0014 at 4e6;
# without it 0.0159 to 0.0190 and 0.0083 to 0.0180. Each bound is the
# geometric mean of the largest with the move and the smallest without: 0.0068
# quick and 0.0034 full. Read on arm64 alone; the x86-64 chain takes another
# path, and the bounds hold for it only once its two sides are read too.
#
# Under negative binomial counts it is the arm `few` that is bounded: over seven
# generator seeds on x86-64 its error is 0.0015 to 0.0022 at 1e6 sweeps with the
# move and 0.0081 to 0.0147 without it, 0.0007 to 0.0010 and 0.0043 to 0.0101 at
# 4e6. The bounds are by the same rule 0.0042 and 0.0021. The pure arm's two sides
# lie too near each other there, 0.0072 and 0.0088.
#
# The gate cannot see k left unscaled after the latents and leaves are scaled
# correctly: that mutant passes quick mode at a worst |z| of 4.3. The engine's
# mapping tests (tests/cpp, runForestRescaleTests and runCollapsedRescaleTests)
# are what catch it.
#
# Arms of forests that share one total follow. Two frozen single-tree forests
# with no basis share one drawn k, the first holding three or four leaves and
# the second a stump, each with leaf scale c / sqrt(2): the stump is integrated
# in an outer quadrature on the standardized w = k mu / c', and given it each
# leaf of the first tree by a grid in the leaf's fit. The second arm adds a
# frozen stump of a factor forest held at sd 0.5 whose second level is the rows
# of one leaf, so that leaf's fit carries an N(0, 0.25) a move must read as
# offset and leave unscaled. The third is the first with o = 0.4 on every row,
# the user's offset beside the sharers' fit. Their statistics are P(k < q_j)
# and E of each leaf's fit. Neither move has a switch, so each is on in all of
# them. Under logistic the first two run, shared and shared-factor; under
# probit every one below too.
#
# Two arms follow of a sharer leaving by $setForest(f, sd = 0.7) before the run.
# In the first the stump's forest leaves, so the first tree keeps c / sqrt(2)
# under the drawn k and the stump is N(0, 0.49) whatever k is, read by the step
# as offset; the outer quadrature takes it at that sd. In the second three
# forests share, the first tree, a forest of two stumps and a stump, and the
# last leaves: the two left keep their thirds, the first tree at c / sqrt(3)
# and the two stumps' sum at the same sd, both under k, beside the leaver's
# N(0, 0.49).
#
# lone-factor-released is lone-factor with its forest with no basis released
# to normal() by $setForest after 50 sweeps, which takes it off the k path, and
# held again after 50 more, which puts it back on it, its k starting at the
# spread in force; it reads lone-factor's oracle.
#
# NEGATIVE BINOMIAL. The same frozen tree on counts, a leaf's value the log mean
# less the center c and the offset. Given the shape r and k the leaves are
# independent, so the posterior of (k, r) is one integral a leaf at each pair,
# the counts' probabilities R's own, over a grid of log k and cells of log r that
# take their mass under r's prior. The statistics are those above, E[mu_l] on each
# leaf with a positive count, and P(r < q_j) where r is drawn. The arms:
#   pure    r held at 5; every other leaf all zeros, which bounds its log mean on
#           one side alone;
#   mixed, offset, mask, mixed-half-cauchy  r drawn. The offset takes two values,
#           and the mask leaves out all rows of one leaf besides a fifth of the
#           others: that leaf is scaled with the rest and brings no likelihood;
#   counts  r held at 5; weights 1 to 3;
#   few     r held at 5; four rows a leaf in, all zeros, offsets 1 and 1.5.
# mixed, offset, counts and mixed-half-cauchy keep 8 rows a leaf, since all 150
# leave the move little room. At 8 offset fails at a |z| of 12 where the offset is
# multiplied with the leaves, and mixed at 7 and mixed-half-cauchy at 5 where the
# power of the factor is wrong by one; at 150 all of them pass. offset and counts
# pass with that power at 8 too, which pure, mask and few see. few is there for
# one more fault: latents not drawn afresh after the move. Under a drawn r such
# latents are wrong with no move at all, the draw of r integrating them out as
# well; with many rows in a leaf, or few rows of positive counts, the move is short
# and the fault hides in the errors. large runs mask and few.
#
# Usage: Rscript probit-k-scale-exact.R [quick] [large] [probit] [logistic]
#   [nbinom] [pure] [mixed] [offset] [mask] [counts] [shared] [shared-factor]
#   [shared-offset] [lone-factor] [lone-factor-released]
#   [shared-leave] [shared-leave-counts] [pure-half-cauchy]
#   [mixed-half-cauchy] [mixed-half-t] [few]
# With no link named all three run; with no arm named, every arm of each link.
# large runs its seven logistic and two negative binomial arms, or those of them
# named.

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
large <- "large" %in% args
halfTArms <- c("pure-half-cauchy", "mixed-half-cauchy", "mixed-half-t")
singleArms <- c("pure", "mixed", "offset", "mask", "counts", halfTArms, "few")
sharedArms <- c(
  "shared",
  "shared-factor",
  "shared-offset",
  "lone-factor",
  "shared-leave",
  "shared-leave-counts",
  # last, as each arm's seed is its position
  "lone-factor-released"
)
# a shared arm's seed is its position here, and a single forest's arm's its
# position in singleArms
allArms <- c(singleArms[1:4], sharedArms, "counts", halfTArms, "few")
armsOf <- list(
  probit = c(singleArms[1:4], sharedArms, halfTArms),
  logistic = c(singleArms[1:4], "counts", halfTArms, "shared", "shared-factor"),
  nbinom = c(singleArms[1:4], "counts", "mixed-half-cauchy", "few")
)
if (large) {
  armsOf <- list(
    logistic = c(singleArms[1:4], "counts", "mixed-half-cauchy", "shared"),
    nbinom = c("mask", "few")
  )
}
armNames <- intersect(allArms, args)
if (length(armNames) == 0L) {
  armNames <- allArms
}
links <- intersect(names(armsOf), args)
if (length(links) == 0L) {
  links <- names(armsOf)
}

n <- 150L
thin <- 10L
numSweeps <- if (quick) 1e6 else 4e6
numBatches <- 50L
zBound <- 4.5
MIXING_BOUNDS <- list(
  probit = c(quick = 0.014, full = 0.01),
  logistic = c(quick = 0.0068, full = 0.0034),
  nbinom = c(quick = 0.0042, full = 0.0021)
)
deciles <- c(0.1, 0.25, 0.5, 0.75, 0.9)
kPrior <- list(df = 1.5, scale = 2, half.t = FALSE)
halfTPrior <- function(arm) {
  list(df = if (arm == "mixed-half-t") 3 else 1, scale = 2, half.t = TRUE)
}

set.seed(401L)
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, paste0("x", 1:3)))
drawnK <- dbartsPriors$normal(dbartsPriors$chi(
  kPrior[["df"]],
  kPrior[["scale"]]
))
frozen <- c(birth_death = 0, swap = 0, change = 0, perturb = 0, rule_gibbs = 0)
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = as.integer(numSweeps / thin),
  n.thin = thin,
  updateState = FALSE,
  verbose = FALSE,
  seed = 20261008L,
  proposal.probs = c(frozen, birth = 0.5)
)

# ---- the exact posterior ----

# a half-t's k has a tail of 1 / k^2 above as well as mass near 0: stopping at
# 50 left 0.002 of the logistic mixed-half-cauchy arm's posterior out
logKGrid <- function(prior) {
  ends <- if (prior$half.t) c(1e-6, 1e5) else c(1e-3, 50)
  seq(log(ends[1L]), log(ends[2L]), length.out = 4001L)
}
muStep <- 0.004
muGrid <- seq(-80, 80, by = muStep)

logSumExp <- function(v) {
  m <- max(v)
  m + log(sum(exp(v - m)))
}

# log p(k) + log k, the density of k on the log-k scale: k / scale chi of df
# degrees of freedom, or under a half-t of that df on the sd, its square F of
# df and 1
logKPrior <- function(k, prior) {
  u <- k / prior$scale
  df <- prior$df
  (df - 1) *
    log(u) -
    (if (prior$half.t) 0.5 * (df + 1) * log1p(df * u^2) else 0.5 * u^2) +
    log(k)
}

# the exact deciles of a variable whose density on a grid of its log is given
quantilesOnGrid <- function(logValues, density) {
  cumulative <- c(0, cumsum((density[-1L] + density[-length(density)]) / 2))
  cumulative <- cumulative / cumulative[length(cumulative)]
  # the tails underflow to flat runs of 0 and 1, which the inverse skips
  rising <- !duplicated(cumulative)
  exp(approx(cumulative[rising], logValues[rising], xout = deciles)$y)
}

# tree is the frozen tree as list(leaf, numLeaves, leafScale); logCdf the
# link's log distribution function; w the counts; prior k's
exactPosterior <- function(tree, logCdf, y, o, active, w, prior) {
  leafScale <- tree$leafScale
  logK <- logKGrid(prior)
  perLeaf <- lapply(seq_len(tree$numLeaves), function(l) {
    rows <- active > 0 & tree$leaf == l
    s <- 2 * y[rows] - 1
    offsets <- o[rows]
    counts <- w[rows]
    if (length(unique(s)) == 1L && all(offsets == 0)) {
      # separated: the likelihood tends to one, so integrate on z = k mu / c
      count <- sum(counts)
      logIntegral <- vapply(
        exp(logK),
        function(k) {
          log(
            integrate(
              function(z) {
                exp(count * logCdf(leafScale * z / k)) * dnorm(z)
              },
              -Inf,
              Inf,
              rel.tol = 1e-12,
              subdivisions = 2000L
            )$value
          )
        },
        0
      )
      return(list(
        logIntegral = logIntegral,
        mean = rep(NA_real_, length(logK))
      ))
    }
    logLik <- numeric(length(muGrid))
    for (key in unique(paste(s, offsets))) {
      group <- paste(s, offsets) == key
      j <- which(group)[1L]
      logLik <- logLik +
        sum(counts[group]) * logCdf(s[j] * (offsets[j] + muGrid))
    }
    byK <- vapply(
      exp(logK),
      function(k) {
        # an sd under the grid's step is held at it, the likelihood being flat
        # over either
        sd <- max(leafScale / k, muStep)
        logWeight <- logLik + dnorm(muGrid, 0, sd, log = TRUE)
        weight <- exp(logWeight - max(logWeight))
        c(
          logSumExp(logWeight) + log(muStep),
          sum(weight * muGrid) / sum(weight)
        )
      },
      c(0, 0)
    )
    list(logIntegral = byK[1L, ], mean = byK[2L, ])
  })
  logPosterior <- logKPrior(exp(logK), prior) +
    Reduce(`+`, lapply(perLeaf, `[[`, "logIntegral"))
  density <- exp(logPosterior - max(logPosterior))
  weight <- density / sum(density)
  list(
    quantiles = quantilesOnGrid(logK, density),
    leafMean = vapply(perLeaf, function(p) sum(weight * p$mean), 0)
  )
}

# Negative binomial counts of shape r, or r drawn under the engine's prior where
# r is NULL: inverse gamma(0.4, 0.3), cut at 1e15. shift is the center c. A leaf's
# value is on a grid fine near 0 and reaching past the leaf prior at the smallest
# k; a leaf prior narrower than its step is held to a mass of 1.
countPosterior <- function(tree, y, o, active, w, prior, r, shift) {
  logK <- logKGrid(prior)[seq(1L, 4001L, by = 4L)]
  z <- seq(-18, 18, by = 0.02)
  mu <- 0.1 * sinh(z)
  leafPrior <- outer(mu, tree$leafScale / exp(logK), function(m, sd) {
    dnorm(m, 0, sd)
  }) *
    cosh(z)
  leafPrior <- leafPrior / rep(colSums(leafPrior), each = length(mu))
  # cells fine enough that a share read inside one is right to 1e-4
  edges <- exp(c(seq(log(1e-3), log(1e3), by = 0.02), seq(7, log(1e15), 0.1)))
  shapes <- if (is.null(r)) sqrt(edges[-1L] * edges[-length(edges)]) else r
  shapeMass <- if (is.null(r)) {
    diff(pgamma(0.3 / edges, 0.4, lower.tail = FALSE))
  } else {
    1
  }
  logPosterior <- outer(logKPrior(exp(logK), prior), log(shapeMass), `+`)
  leafMeans <- lapply(seq_len(tree$numLeaves), function(l) {
    rows <- which(active > 0 & tree$leaf == l)
    alike <- interaction(y[rows], o[rows], drop = TRUE)
    logLik <- matrix(0, length(mu), length(shapes))
    for (group in split(rows, alike)) {
      i <- group[1L]
      mean <- pmin(exp(mu + o[i] + shift), 1e300)
      logLik <- logLik +
        sum(w[group]) *
          vapply(
            shapes,
            function(size) dnbinom(y[i], size = size, mu = mean, log = TRUE),
            mean
          )
    }
    largest <- apply(logLik, 2L, max)
    likelihood <- exp(logLik - rep(largest, each = length(mu)))
    integral <- crossprod(leafPrior, likelihood)
    logPosterior <<- logPosterior +
      log(integral) +
      rep(largest, each = length(logK))
    crossprod(leafPrior, mu * likelihood) / integral
  })
  posterior <- exp(logPosterior - max(logPosterior))
  byShape <- colSums(posterior)
  list(
    quantiles = quantilesOnGrid(logK, rowSums(posterior)),
    shapeQuantiles = if (is.null(r)) {
      cumulative <- c(0, cumsum(byShape) / sum(byShape))
      rising <- !duplicated(cumulative)
      exp(approx(cumulative[rising], log(edges)[rising], xout = deciles)$y)
    },
    # NA in a leaf of no positive count, whose variance is infinite
    leafMean = vapply(
      seq_len(tree$numLeaves),
      function(l) {
        if (any(y[active > 0 & tree$leaf == l] > 0)) {
          sum(posterior * leafMeans[[l]]) / sum(posterior)
        } else {
          NA_real_
        }
      },
      0
    )
  )
}

# The first tree's leaves have sd firstScale / k; the stumps beside it sum to
# an sd of stumpScale / k from forests sharing the total and heldSd from
# forests that left it. With neither, one frozen forest with no basis takes
# the whole total, with no stump to integrate over, beside the same held
# factor.
sharedPosterior <- function(
  logCdf,
  y,
  leaf,
  numLeaves,
  extra,
  shift,
  firstScale,
  stumpScale,
  heldSd
) {
  lone <- stumpScale == 0 && heldSd == 0
  fitStep <- 0.01
  fitGrid <- seq(-8, 8, by = fitStep)
  wStep <- 0.05
  w <- if (lone) 0 else seq(-8, 8, by = wStep)
  wWeight <- if (lone) 1 else dnorm(w) * wStep
  logK <- seq(log(0.02), log(20), length.out = 801L)
  logMax <- numeric(numLeaves)
  likelihood <- matrix(0, numLeaves, length(fitGrid))
  for (l in seq_len(numLeaves)) {
    s <- 2 * y[leaf == l] - 1
    logLik <- sum(s > 0) *
      logCdf(shift + fitGrid) +
      sum(s < 0) * logCdf(-(shift + fitGrid))
    logMax[l] <- max(logLik)
    likelihood[l, ] <- exp(logLik - logMax[l])
  }
  moment <- likelihood * rep(fitGrid, each = numLeaves)
  logMarginal <- numeric(length(logK))
  means <- matrix(0, length(logK), numLeaves)
  for (j in seq_along(logK)) {
    scale <- firstScale / exp(logK[j])
    stump <- sqrt((stumpScale / exp(logK[j]))^2 + heldSd^2) * w
    product <- wWeight
    expected <- matrix(0, numLeaves, length(w))
    for (l in seq_len(numLeaves)) {
      kernel <- dnorm(
        outer(fitGrid, stump, "-"),
        0,
        sqrt(scale^2 + extra[l])
      ) *
        fitStep
      integral <- as.vector(likelihood[l, ] %*% kernel)
      # a stump far out in the tails can leave a leaf no mass on the grid,
      # where its weight is 0 too
      expected[l, ] <- ifelse(
        integral > 0,
        as.vector(moment[l, ] %*% kernel) / integral,
        0
      )
      product <- product * integral
    }
    logMarginal[j] <- log(sum(product))
    means[j, ] <- if (sum(product) > 0) {
      as.vector(expected %*% product) / sum(product)
    } else {
      0
    }
  }
  logPosterior <- logKPrior(exp(logK), kPrior) + logMarginal
  density <- exp(logPosterior - max(logPosterior))
  list(
    quantiles = quantilesOnGrid(logK, density),
    leafMean = as.vector(crossprod(density / sum(density), means))
  )
}

batchMeansError <- function(v) {
  batches <- colMeans(matrix(
    v[seq_len(numBatches * (length(v) %/% numBatches))],
    ncol = numBatches
  ))
  sd(batches) / sqrt(numBatches)
}

# ---- the arms, per link ----

# the share of an arm's blocks that were refused, where its rows take gamma
# latents
blockCheck <- function(sampler, arm, before) {
  counts <- dbarts:::gammaBlockCounts(sampler) - before
  refused <- counts[, "refused"] / counts[, "blocks"]
  met <- if (arm == "pure") refused < 0.1 else refused > 0.4 && refused < 0.9
  cat(sprintf(
    "         blocks refused: %.3f%s\n",
    refused,
    if (met) "" else " <- FAIL: not what the arm is for"
  ))
  !met
}

# a sampler of one tree, drawn from the prior to hold three or four leaves and
# frozen there
frozenFit <- function(family) {
  sampler <- dbarts(
    x,
    as.double(rep_len(0:1, n)),
    leaf.prior = drawnK,
    control = control,
    family = family,
    n.trees = 1L
  )
  repeat {
    sampler$sampleTreesFromPrior()
    sampler$setLeafPrior(dbartsPriors$normal(k = 1))
    sampler$sampleLeafParametersFromPrior()
    fits <- as.numeric(sampler$predict(x))
    numLeaves <- length(unique(fits))
    if (numLeaves >= 3L && numLeaves <= 4L) break
  }
  tree <- list(
    leaf = match(fits, unique(fits)),
    numLeaves = numLeaves,
    # the family's own scale for the one tree, not a constant written here
    leafScale = sampler$getLeafPrior()$k.scale
  )
  list(sampler = sampler, tree = tree)
}

# z of the shares of draws below the exact deciles, and the shares' errors
shareCheck <- function(draws, quantiles) {
  indicator <- lapply(quantiles, function(q) as.numeric(draws < q))
  error <- vapply(indicator, batchMeansError, 0)
  list(z = (vapply(indicator, mean, 0) - deciles) / error, error = error)
}

formatZ <- function(z) paste(sprintf("%+.1f", z), collapse = " ")

anyFailure <- FALSE
heldSd <- 0.7
for (link in links) {
  logCdf <- if (link == "probit") {
    function(q) pnorm(q, log.p = TRUE)
  } else {
    function(q) plogis(q, log.p = TRUE)
  }
  cdf <- if (link == "probit") pnorm else plogis
  isCount <- link == "nbinom"
  mixingBound <- MIXING_BOUNDS[[link]][[if (quick) "quick" else "full"]]
  linkArms <- intersect(armNames, armsOf[[link]])

  # ---- one forest ----

  fit <- if (link != "nbinom") frozenFit(link)
  leafScale <- fit$tree$leafScale

  for (arm in intersect(linkArms, singleArms)) {
    set.seed(match(arm, singleArms) + 500L)
    shape <- if (arm %in% c("pure", "counts", "few")) 5
    if (isCount) {
      fit <- frozenFit(dbartsFamilies$nbinom(shape = shape))
    }
    sampler <- fit$sampler
    tree <- fit$tree
    leaf <- tree$leaf
    numLeaves <- tree$numLeaves
    leafScale <- tree$leafScale
    o <- if (arm == "few") {
      rep_len(c(1, 1.5), n)
    } else if (arm != "offset") {
      rep(0, n)
    } else if (isCount) {
      rep_len(c(0.9, -0.2), n)
    } else {
      rep(0.4, n)
    }
    active <- if (arm == "mask") {
      as.double(seq_len(n) %% 5L != 0L)
    } else if (isCount && arm != "pure") {
      mostRows <- if (arm == "few") 4L else 8L
      as.double(ave(seq_len(n), leaf, FUN = seq_along) <= mostRows)
    } else {
      rep(1, n)
    }
    if (isCount && arm == "mask") {
      active[leaf == 1L] <- 0
    }
    w <- switch(
      arm,
      counts = as.double(rep_len(1:3, n)),
      rep(1, n)
    )
    prior <- if (arm %in% halfTArms) halfTPrior(arm) else kPrior
    y <- if (isCount) {
      logMean <- switch(
        arm,
        pure = c(-Inf, 1.2, -Inf, 0.4),
        few = rep(-Inf, 4L),
        c(1.2, -0.3, 0.6, -1)
      )
      rnbinom(
        n,
        size = if (is.null(shape)) 2 else shape,
        mu = exp(o + logMean[leaf])
      )
    } else if (startsWith(arm, "pure")) {
      rbinom(n, 1L, c(1, 0, 1, 0)[leaf])
    } else {
      rbinom(n, 1L, cdf(o + c(0.8, -0.5, 0.3, -1.2)[leaf]))
    }
    y <- as.double(y)

    sampler$setOffset(if (any(o != 0)) o else NULL)
    sampler$setLeafPrior(dbartsPriors$normal(k = 2))
    sampler$sampleLeafParametersFromPrior()
    sampler$setLeafPrior(switch(
      arm,
      `pure-half-cauchy` = ,
      `mixed-half-cauchy` = dbartsPriors$normal(dbartsPriors$halfcauchy(2)),
      `mixed-half-t` = dbartsPriors$normal(
        sd = dbartsPriors$halft(3, leafScale / 2)
      ),
      drawnK
    ))
    sampler$setResponse(y)
    if (link != "probit") {
      sampler$setWeights(w)
    }
    sampler$setActiveRows(if (any(active == 0)) active else NULL)
    shift <- if (isCount) sampler$getLeafPrior()$response.shift else 0
    exact <- if (isCount) {
      countPosterior(tree, y, o, active, w, prior, shape, shift)
    } else {
      exactPosterior(tree, logCdf, y, o, active, w, prior)
    }
    if (large) {
      dbarts:::setGammaRowTestSettings(
        sampler,
        leastTotal = 1,
        excess = switch(arm, pure = 0, few = 16, if (isCount) 0.7 else 4)
      )
    }
    blocksBefore <- dbarts:::gammaBlockCounts(sampler)
    started <- proc.time()[[3L]]
    run <- sampler$run(2000L, as.integer(numSweeps / thin))
    elapsed <- proc.time()[[3L]] - started

    k <- as.numeric(run$k)
    leafDraws <- vapply(
      seq_len(numLeaves),
      function(l) {
        colMeans(run$train[leaf == l, , drop = FALSE]) -
          mean(o[leaf == l]) -
          shift
      },
      numeric(ncol(run$train))
    )
    ofK <- shareCheck(k, exact$quantiles)
    ofShape <- if (!is.null(exact$shapeQuantiles)) {
      shareCheck(as.numeric(run$shape), exact$shapeQuantiles)
    }
    unseparated <- which(!is.na(exact$leafMean))
    zMu <- vapply(
      unseparated,
      function(l) {
        (mean(leafDraws[, l]) - exact$leafMean[l]) /
          batchMeansError(leafDraws[, l])
      },
      0
    )
    z <- c(ofK$z, ofShape$z, zMu)
    failed <- anyNA(z) || any(abs(z) > zBound)
    mixingFailed <- arm == (if (isCount) "few" else "pure") &&
      !large &&
      !(max(ofK$error) < mixingBound)
    cat(sprintf(
      "%-8s %-20s %d leaves, %.0e sweeps in %.0f s | z(P(k < q)) %s | %sz(E mu) %s | max se(P) %.4f%s%s\n",
      link,
      arm,
      numLeaves,
      numSweeps,
      elapsed,
      formatZ(ofK$z),
      if (is.null(ofShape)) {
        ""
      } else {
        sprintf("z(P(r < q)) %s | ", formatZ(ofShape$z))
      },
      if (length(zMu) > 0L) formatZ(zMu) else "-",
      max(ofK$error),
      if (failed) " <- FAIL" else "",
      if (mixingFailed) {
        sprintf(" <- FAIL mixing (bound %.4f)", mixingBound)
      } else {
        ""
      }
    ))
    anyFailure <- anyFailure || failed || mixingFailed
    if (large) {
      anyFailure <- blockCheck(sampler, arm, blocksBefore) || anyFailure
    }
  }

  # ---- forests that share one total ----

  for (arm in intersect(linkArms, sharedArms)) {
    released <- arm == "lone-factor-released"
    lone <- arm == "lone-factor" || released
    withFactor <- arm %in% c("shared-factor", "lone-factor") || released
    shift <- if (arm == "shared-offset") 0.4 else 0
    counts <- arm == "shared-leave-counts"
    forests <- list(dbartsForests$forest(n.trees = 1L))
    if (!lone) {
      forests[[2L]] <- dbartsForests$forest(
        n.trees = if (counts) 2L else 1L,
        base = 1e-9
      )
    }
    if (counts) {
      forests[[3L]] <- dbartsForests$forest(n.trees = 1L, base = 1e-9)
    }
    numSharers <- length(forests)
    factorForest <- length(forests) + 1L
    if (withFactor) {
      forests[[factorForest]] <- dbartsForests$forest(
        n.trees = 1L,
        base = 1e-9,
        basis = factor(rep_len(0:1, n), levels = 0:1),
        sd = 0.5,
        amplitude = dbartsPriors$fixed()
      )
    }
    shared <- dbarts(
      x,
      as.double(rep_len(0:1, n)),
      leaf.prior = drawnK,
      forests = forests,
      control = control,
      family = link
    )
    firstScale <- leafScale / sqrt(numSharers)
    stopifnot(abs(shared$getLeafPrior(1L)$k.scale - firstScale) < 1e-12)
    leaver <- switch(arm, `shared-leave` = 2L, `shared-leave-counts` = 3L, NULL)
    if (!is.null(leaver)) {
      shared$setForest(leaver, sd = heldSd)
      stopifnot(abs(shared$getLeafPrior(1L)$k.scale - firstScale) < 1e-12)
    }
    repeat {
      shared$sampleTreesFromPrior()
      shared$sampleLeafParametersFromPrior()
      forestFits <- shared$getForestFits()[,, 1L]
      first <- forestFits[, 1L]
      numShared <- length(unique(first))
      stumps <- apply(forestFits[, -1L, drop = FALSE], 2L, function(v) {
        length(unique(v))
      })
      if (numShared >= 3L && numShared <= 4L && all(stumps == 1L)) break
    }
    sharedLeaf <- match(first, unique(first))
    extra <- rep(0, numShared)
    if (withFactor) {
      shared$setForestBasis(
        factorForest,
        factor(as.integer(sharedLeaf == 1L), levels = 0:1)
      )
      extra[1L] <- 0.5^2
    }
    set.seed(match(arm, allArms) + 500L)
    y <- as.double(rbinom(
      n,
      1L,
      cdf(shift + c(0.8, -0.5, 0.3, -1.2)[sharedLeaf])
    ))
    exact <- sharedPosterior(
      logCdf,
      y,
      sharedLeaf,
      numShared,
      extra,
      shift,
      firstScale = firstScale,
      stumpScale = if (lone || arm == "shared-leave") 0 else firstScale,
      heldSd = if (is.null(leaver)) 0 else heldSd
    )
    if (shift != 0) {
      shared$setOffset(rep(shift, n))
    }

    shared$setResponse(y)
    if (released) {
      # off the k path, k pinned at 1 and the coefficient drawn, then back on
      # it at the spread in force
      invisible(shared$run(50L, 1L))
      shared$setForest(1L, amplitude = dbartsPriors$normal())
      stopifnot(all(shared$getK(1L) == 1))
      invisible(shared$run(50L, 1L))
      shared$setForest(1L, amplitude = dbartsPriors$fixed())
      stopifnot(abs(shared$getLeafPrior(1L)$k.scale - firstScale) < 1e-12)
    }
    if (large) {
      dbarts:::setGammaRowTestSettings(shared, leastTotal = 1, excess = 4)
    }
    blocksBefore <- dbarts:::gammaBlockCounts(shared)
    started <- proc.time()[[3L]]
    run <- shared$run(2000L, as.integer(numSweeps / thin))
    elapsed <- proc.time()[[3L]] - started
    k <- as.numeric(run$k)
    leafDraws <- vapply(
      seq_len(numShared),
      function(l) colMeans(run$train[sharedLeaf == l, , drop = FALSE]),
      numeric(ncol(run$train))
    ) -
      shift
    zP <- shareCheck(k, exact$quantiles)$z
    zMu <- vapply(
      seq_len(numShared),
      function(l) {
        (mean(leafDraws[, l]) - exact$leafMean[l]) /
          batchMeansError(leafDraws[, l])
      },
      0
    )
    failed <- anyNA(c(zP, zMu)) || any(abs(c(zP, zMu)) > zBound)
    cat(sprintf(
      "%-8s %-20s %d leaves, %.0e sweeps in %.0f s | z(P(k < q)) %s | z(E fit) %s%s\n",
      link,
      arm,
      numShared,
      numSweeps,
      elapsed,
      formatZ(zP),
      formatZ(zMu),
      if (failed) " <- FAIL" else ""
    ))
    anyFailure <- anyFailure || failed
    if (large) {
      anyFailure <- blockCheck(shared, arm, blocksBefore) || anyFailure
    }
  }
}

if (anyFailure) {
  cat(
    "\nFAIL: a k chain deviates from the exact posterior or mixes too slowly\n"
  )
  quit(status = 1L)
}
cat("\nOK: the k chains match the exact posterior\n")
