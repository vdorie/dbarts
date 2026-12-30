#!/usr/bin/env Rscript

# Exact-posterior gate for bartcore's factor splits, in two arms over one
# single-tree, one-factor-predictor (4 levels) probit problem whose tree
# space admits brute-force enumeration, with 1-D quadrature for the leaf
# marginals.
#
# Typed CATEGORICAL, the rules are direction assignments over the categories
# reachable at each node, uniform over the 2^R - 2 assignments that leave
# neither side empty, both orientations counted. Failure means the
# categorical rule prior, draw, or partition logic is wrong.
#
# Typed ORDERED FACTOR, the rules are thresholds on the level order, uniform
# over the boundaries the ancestors leave available, so a node holding levels
# [low, high] splits the interval and its children inherit the two halves.
# The enumeration is over TREES, not over the partitions they induce: the
# reachable leaf partitions are the contiguous ones (the subsets of the K - 1
# interior boundaries) and several trees realize the same one, so each tree
# carries its own CGM mass and the marginalization is the sum over trees. The
# arm runs twice, at a cut cap above and below the level count, and both must
# match the same posterior - the grid follows the level table, so the cap does
# not apply. Failure means the ordered-factor grid, its cap treatment, or the
# ordinal rule prior is wrong. It then runs with the four levels among twelve,
# the others in no row: no rule parts levels past the outermost ones a node
# holds, and a boundary between two is as likely as the declared levels it
# spans are many. Failure of that run alone means an unused level costs splits
# or a gap is weighed wrongly.
#
# Both arms always run and report; the script exits non-zero if either failed.
#
# The single-tree fits below run swap at 0.1 rather than the shipped zero:
# swap is the only proposal that rotates a child's rule up the tree, and with
# one tree the change move cannot re-root once the splits beneath the root
# depend on the root's own variable, so nothing else crosses between
# rootings. The kernel's correctness at the shipped mixture is the balance
# gates' job, not this one's.
#
# Usage: Rscript categorical-exact.R [quick]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
# The tolerance is at least 5 standard deviations of every estimate. Over 2,000
# seeds of 10,000 draws the largest of a run's estimate, at any level, was
# 0.0059 with unused levels and 0.0039 in the other arms, so 0.0019 for the
# 100,000 draws of a quick run and 0.0009 for the 400,000 of a full one.
ndpost <- 100000L
n.seeds <- if (quick) 1L else 4L
tolerance <- if (quick) 0.01 else 0.005

set.seed(1001L)
numCategories <- 4L
nPerCategory <- 30L
category <- rep(0:(numCategories - 1L), each = nPerCategory)
x <- matrix(as.double(category), ncol = 1L)
categoryProbability <- c(0.25, 0.7, 0.45, 0.6)
y <- rbinom(length(category), 1L, categoryProbability[category + 1L])
n <- length(y)
offset <- qnorm(mean(y))
x.test <- matrix(as.double(0:(numCategories - 1L)), ncol = 1L)
# the code column as a factor (ordered = TRUE for the ordered arm), levels the
# codes themselves, so the stored codes are the matrix's
asFactorFrame <- function(codes, ordered, levels = 0:(numCategories - 1L)) {
  data.frame(x1 = factor(codes, levels = levels, ordered = ordered))
}

base <- 0.5
power <- 2
k <- 2
tau <- 3.0 / k # dbarts binary node scale over a single tree

successesByCategory <- as.vector(tapply(y, category, sum))
countsByCategory <- as.vector(table(category))

popcount <- function(mask) sum(as.integer(intToBits(mask)))

# trees over a reachable-category mask: leaf w.p. 1 - base / (1 + d)^power
# (forced when fewer than two categories reach the node), else an assignment
# sending a proper nonempty subset right, uniform over the 2^R - 2 of them
enumerate <- function(mask, depth) {
  numReachable <- popcount(mask)
  growth <- if (numReachable >= 2L) base / (1 + depth)^power else 0
  result <- list(list(leaves = list(mask), logPrior = log(1 - growth)))
  if (numReachable < 2L) {
    return(result)
  }

  subsets <- Filter(
    function(d) d != 0L && d != mask && bitwAnd(d, bitwNot(mask)) == 0L,
    seq_len(15L)
  )
  for (directions in subsets) {
    lefts <- enumerate(bitwAnd(mask, bitwNot(directions)), depth + 1L)
    rights <- enumerate(directions, depth + 1L)
    for (left in lefts) {
      for (right in rights) {
        result[[length(result) + 1L]] <- list(
          leaves = c(left$leaves, right$leaves),
          logPrior = log(growth) -
            log(2^numReachable - 2) +
            left$logPrior +
            right$logPrior
        )
      }
    }
  }
  result
}

trees <- enumerate(bitwShiftL(1L, numCategories) - 1L, 0L)
cat(sprintf("enumerated %d trees\n", length(trees)))

muGrid <- seq(-10, 10, by = 0.005)
muDensity <- dnorm(muGrid, 0, tau)
leafQuantities <- function(s, m) {
  w <- muDensity *
    exp(
      s *
        pnorm(muGrid + offset, log.p = TRUE) +
        (m - s) * pnorm(-(muGrid + offset), log.p = TRUE)
    )
  list(
    logMarginal = log(sum(w) * 0.005),
    meanProbability = sum(pnorm(muGrid + offset) * w) / sum(w)
  )
}

logWeights <- numeric(length(trees))
predictions <- matrix(0, length(trees), numCategories)
for (t in seq_along(trees)) {
  logWeight <- trees[[t]]$logPrior
  for (leafMask in trees[[t]]$leaves) {
    inLeaf <- which(
      bitwAnd(bitwShiftL(1L, 0:(numCategories - 1L)), leafMask) != 0L
    )
    q <- leafQuantities(
      sum(successesByCategory[inLeaf]),
      sum(countsByCategory[inLeaf])
    )
    logWeight <- logWeight + q$logMarginal
    predictions[t, inLeaf] <- q$meanProbability
  }
  logWeights[t] <- logWeight
}
weights <- exp(logWeights - max(logWeights))
exact <- colSums(weights * predictions) / sum(weights)

fitBartcore <- function(seed) {
  set.seed(seed)
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
  sampler <- dbarts(
    asFactorFrame(x[, 1L], FALSE),
    y,
    test = asFactorFrame(x.test[, 1L], FALSE),
    offset = offset,
    control = control,
    proposal.probs = c(
      birth_death = 0.5,
      swap = 0.1,
      change = 0.4,
      birth = 0.5
    ),
    leaf.prior = normal(k),
    power = power,
    base = base,
    n.trees = 1L
  )
  sampler$setTestOffset(NULL)
  r <- sampler$run(5000L, ndpost)
  colMeans(pnorm(t(r$test) + offset))
}

fit <- colMeans(do.call(rbind, lapply(seq_len(n.seeds), fitBartcore)))

cat(sprintf("%9s %s\n", "exact", paste(sprintf("%.4f", exact), collapse = " ")))
cat(sprintf("%9s %s\n", "sampler", paste(sprintf("%.4f", fit), collapse = " ")))
gap <- max(abs(fit - exact))
cat(sprintf("max gap %.4f%s\n", gap, if (gap > tolerance) " <- FAIL" else ""))

failures <- character()
if (gap > tolerance) {
  failures <- c(failures, "categorical")
} else {
  cat("OK: categorical sampler matches the exact posterior\n")
}

# ------------------------------------------------------------------------
# Ordered-factor arm. The same design typed as an ORDERED factor, whose grid
# is the K - 1 midpoints between consecutive declared level codes, so its
# rules are thresholds on the level order rather than direction assignments
# over the levels. A node holding levels [low, high] draws uniformly over the
# high - low interior boundaries the ancestors leave available, which
# enumerates exactly as the categorical space above: over TREES, each with its
# own CGM mass. Several trees induce the same contiguous leaf partition and
# the leaf marginals depend only on that partition, so summing per tree is
# what marginalizes correctly - the partitions are NOT equally likely, and a
# singleton child's empty cut interval (a forced leaf) is why. Both n.cuts
# arms below must match the SAME exact posterior: the grid follows the level
# table, so n.cuts does not apply to the column, including when it sits
# under K - 1. 'places' holds the four levels' places among those declared.

enumerateOrdered <- function(low, high, depth, places) {
  numAvailable <- high - low
  growth <- if (numAvailable >= 1L) base / (1 + depth)^power else 0
  result <- list(list(leaves = list(low:high), logPrior = log(1 - growth)))
  if (numAvailable < 1L) {
    return(result)
  }

  for (cut in low:(high - 1L)) {
    share <- (places[cut + 2L] - places[cut + 1L]) /
      (places[high + 1L] - places[low + 1L])
    lefts <- enumerateOrdered(low, cut, depth + 1L, places)
    rights <- enumerateOrdered(cut + 1L, high, depth + 1L, places)
    for (left in lefts) {
      for (right in rights) {
        result[[length(result) + 1L]] <- list(
          leaves = c(left$leaves, right$leaves),
          logPrior = log(growth) +
            log(share) +
            left$logPrior +
            right$logPrior
        )
      }
    }
  }
  result
}

orderedPosterior <- function(places) {
  orderedTrees <- enumerateOrdered(0L, numCategories - 1L, 0L, places)
  cat(sprintf("enumerated %d ordered-factor trees\n", length(orderedTrees)))

  logWeights <- numeric(length(orderedTrees))
  predictions <- matrix(0, length(orderedTrees), numCategories)
  for (t in seq_along(orderedTrees)) {
    logWeight <- orderedTrees[[t]]$logPrior
    for (levelSet in orderedTrees[[t]]$leaves) {
      inLeaf <- levelSet + 1L
      q <- leafQuantities(
        sum(successesByCategory[inLeaf]),
        sum(countsByCategory[inLeaf])
      )
      logWeight <- logWeight + q$logMarginal
      predictions[t, inLeaf] <- q$meanProbability
    }
    logWeights[t] <- logWeight
  }
  weights <- exp(logWeights - max(logWeights))
  colSums(weights * predictions) / sum(weights)
}

fitOrdered <- function(seed, n.cuts, places, levels) {
  set.seed(seed)
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
  sampler <- dbarts(
    asFactorFrame(places[x[, 1L] + 1L], TRUE, levels),
    y,
    test = asFactorFrame(places[x.test[, 1L] + 1L], TRUE, levels),
    offset = offset,
    control = control,
    proposal.probs = c(
      birth_death = 0.5,
      swap = 0.1,
      change = 0.4,
      birth = 0.5
    ),
    leaf.prior = normal(k),
    power = power,
    base = base,
    n.trees = 1L,
    n.cuts = n.cuts
  )
  sampler$setTestOffset(NULL)
  r <- sampler$run(5000L, ndpost)
  colMeans(pnorm(t(r$test) + offset))
}

orderedArms <- list(
  "ordered factor" = list(
    n.cuts = c(100L, 2L),
    places = 0:(numCategories - 1L),
    levels = 0:(numCategories - 1L)
  ),
  "ordered factor with unused levels" = list(
    n.cuts = 100L,
    places = c(2L, 3L, 9L, 10L),
    levels = 0:11
  )
)
for (name in names(orderedArms)) {
  arm <- orderedArms[[name]]
  orderedExact <- orderedPosterior(arm$places)
  cat(sprintf(
    "%9s %s\n",
    "exact",
    paste(sprintf("%.4f", orderedExact), collapse = " ")
  ))
  orderedGap <- 0
  for (numCuts in arm$n.cuts) {
    orderedFit <- colMeans(do.call(
      rbind,
      lapply(
        seq_len(n.seeds),
        fitOrdered,
        n.cuts = numCuts,
        places = arm$places,
        levels = arm$levels
      )
    ))
    gap <- max(abs(orderedFit - orderedExact))
    orderedGap <- max(orderedGap, gap)
    cat(sprintf(
      "%9s %s  (n.cuts %3d, max gap %.4f%s)\n",
      "sampler",
      paste(sprintf("%.4f", orderedFit), collapse = " "),
      numCuts,
      gap,
      if (gap > tolerance) " <- FAIL" else ""
    ))
  }
  if (orderedGap > tolerance) {
    failures <- c(failures, name)
  } else {
    cat(sprintf("OK: %s sampler matches the exact posterior\n", name))
  }
}

if (length(failures) > 0L) {
  cat(sprintf(
    "FAIL: %s arm(s) miss the exact posterior\n",
    paste(failures, collapse = ", ")
  ))
  quit(status = 1L)
}
