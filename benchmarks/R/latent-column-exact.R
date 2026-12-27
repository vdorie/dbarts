#!/usr/bin/env Rscript

# Exact-posterior gate for a forced change of one predictor column inside a
# user's Gibbs loop. x1 is unknown for four rows; after every sweep the loop
# draws it for them given the fit and hands the column back with
# $setPredictor(x1, 1L, forceUpdate = TRUE). Both predictors are binary and the
# rows whose x1 is known hold every cell, so no change empties a leaf and the
# forced change is a plain Gibbs step.
#
# A tree has no split, one, or one more on either side of it: 9 trees. Five of
# them make the forest, so the joint posterior of the trees and the 16 values of
# the unknown rows is enumerated with the leaves integrated out. A change
# reaches the trees that split on x1, which are none to all five of a sweep's:
# where they are fewer than half the engine takes their fits out of the
# forest's total and puts the new ones in, and otherwise sums the total anew. An
# error in either stays in the total and so in every later draw.
#
# Two arms, plain and with observation weights. Compared, per arm, by
# batch-means z: P(x1 = 1 | y) of each unknown row (Rao-Blackwellized: the mean
# of the conditional it is drawn from) and the mean of the fit at each of the
# four cells.
#
# Sizes and what they detect. In quick mode, 300,000 sweeps an arm and about 20
# seconds each, a total that keeps the old fits of the trees reached misses by
# up to 51 standard errors, and leaving the last tree reached as it was by up to
# 67. The bound is |z| <= 4.5 on each of 16 statistics, their standard errors
# from 60 batch means: a correct sampler fails a fresh seed once in 1900 runs.
# The seed is fixed, so a given build either passes or does not. Full mode keeps
# 3,000,000 sweeps.
#
# Usage: Rscript latent-column-exact.R [quick] [plain] [weighted]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
armNames <- intersect(c("plain", "weighted"), args)
if (length(armNames) == 0L) {
  armNames <- c("plain", "weighted")
}

numBatches <- 60L
batchSize <- if (quick) 5000L else 50000L
zLimit <- 4.5

numTrees <- 5L
base <- 0.9
power <- 1
k <- 1
sigma <- 0.9

# three rows known in each cell, four with x1 unknown
x2 <- c(rep(c(0, 0, 1, 1), 3L), 0, 1, 0, 1)
x1Known <- c(rep(c(0, 1, 0, 1), 3L), rep(NA, 4L))
n <- length(x2)
unknown <- which(is.na(x1Known))
x1AtStart <- replace(x1Known, unknown, c(0, 1, 1, 0))
probabilityOfOne <- c(0.5, 0.4, 0.6, 0.5) # of each unknown x1, a priori
set.seed(41L)
y <- 1.6 *
  ifelse(is.na(x1Known), 0.5, x1Known) *
  (0.4 + x2) +
  0.5 * x2 +
  rnorm(n, 0, 0.7)
caseWeights <- c(rep(c(0.5, 2, 1, 1.5), 3L), 2, 1, 0.5, 1.5)

# the cell of a row, 1 to 4, and the two predictors at each
cellOf <- function(x1, x2) 1 + x1 + 2 * x2
cells <- cbind(x1 = c(0, 1, 0, 1), x2 = c(0, 0, 1, 1))

# The trees, each as whether two cells share a leaf (4 x 4) and its prior
# probability. A side of the first split is a leaf or splits on the other
# predictor, which leaves nothing to split.
enumerateTrees <- function() {
  growRoot <- base
  growChild <- base * 2^-power
  tree <- function(leafOfCell, probability) {
    list(
      together = outer(leafOfCell, leafOfCell, "==") * 1,
      probability = probability
    )
  }
  trees <- list(tree(rep(1, 4L), 1 - growRoot))
  for (first in 1:2) {
    for (leftSplits in 0:1) {
      for (rightSplits in 0:1) {
        side <- cells[, first]
        other <- cells[, 3L - first]
        leaf <- 2 * side + ifelse(side == 0, leftSplits, rightSplits) * other
        probability <- growRoot /
          2 *
          (if (leftSplits) growChild else 1 - growChild) *
          (if (rightSplits) growChild else 1 - growChild)
        trees <- c(trees, list(tree(leaf, probability)))
      }
    }
  }
  stopifnot(isTRUE(all.equal(
    sum(vapply(trees, function(t) t$probability, 0)),
    1
  )))
  trees
}

# The prior of a forest's covariance at the cells, in units of the leaf
# variance: the distinct sums of numTrees trees' matrices, a tree at a time.
enumerateForests <- function(trees) {
  forests <- list(list(together = matrix(0, 4L, 4L), probability = 1))
  for (t in seq_len(numTrees)) {
    grown <- list()
    for (forest in forests) {
      for (tree in trees) {
        together <- forest$together + tree$together
        probability <- forest$probability * tree$probability
        key <- paste(together, collapse = " ")
        if (!is.null(grown[[key]])) {
          probability <- probability + grown[[key]]$probability
        }
        grown[[key]] <- list(together = together, probability = probability)
      }
    }
    forests <- grown
  }
  forests
}

# P(x1 = 1 | y) of the unknown rows and the posterior mean of the fit at each
# cell, over every forest and every value of the unknown rows. Given both the
# fits at the cells are normal.
exactPosterior <- function(forests, weights, leafSd, center) {
  values <- as.matrix(expand.grid(rep(list(0:1), length(unknown))))
  terms <- vector("list", nrow(values) * length(forests))
  for (v in seq_len(nrow(values))) {
    x1 <- replace(x1Known, unknown, values[v, ])
    design <- diag(4L)[cellOf(x1, x2), ]
    precision <- crossprod(design, weights * design) / sigma^2
    projection <- crossprod(design, weights * (y - center)) / sigma^2
    logPrior <- sum(log(ifelse(
      values[v, ] == 1,
      probabilityOfOne,
      1 - probabilityOfOne
    )))
    for (f in seq_along(forests)) {
      covariance <- leafSd^2 * forests[[f]]$together
      system <- diag(4L) + covariance %*% precision
      fit <- solve(system, covariance %*% projection)
      logWeight <- logPrior +
        log(forests[[f]]$probability) +
        0.5 * sum(projection * fit) -
        0.5 * as.vector(determinant(system)$modulus)
      terms[[(v - 1L) * length(forests) + f]] <-
        c(logWeight, values[v, ], fit + center)
    }
  }
  terms <- do.call(rbind, terms)
  weight <- exp(terms[, 1L] - max(terms[, 1L]))
  colSums(weight * terms[, -1L]) / sum(weight)
}

# One row a batch: the means of the unknown rows' conditional probabilities and
# of the fit at the cells.
runLoop <- function(sampler, weights) {
  rowOfCell <- match(1:4, cellOf(x1Known, x2))
  logPriorOdds <- qlogis(probabilityOfOne)
  x1 <- x1AtStart
  means <- matrix(0, numBatches, length(unknown) + 4L)
  sampler$run(1000L, 1L)
  for (b in seq_len(numBatches)) {
    for (i in seq_len(batchSize)) {
      fit <- sampler$run(0L, 1L)$train[rowOfCell]
      ifZero <- y[unknown] - fit[cellOf(0, x2[unknown])]
      ifOne <- y[unknown] - fit[cellOf(1, x2[unknown])]
      probability <- plogis(
        logPriorOdds +
          weights[unknown] * (ifZero^2 - ifOne^2) / (2 * sigma^2)
      )
      means[b, ] <- means[b, ] + c(probability, fit) / batchSize
      x1[unknown] <- as.double(runif(length(unknown)) < probability)
      sampler$setPredictor(x1, 1L, forceUpdate = TRUE)
    }
  }
  means
}

forests <- enumerateForests(enumerateTrees())
anyFailure <- FALSE
for (arm in armNames) {
  started <- proc.time()[[3L]]
  isWeighted <- arm == "weighted"
  weights <- if (isWeighted) caseWeights else rep(1, n)
  sampler <- dbarts(
    cbind(x1 = x1AtStart, x2),
    y,
    weights = if (isWeighted) weights,
    n.trees = numTrees,
    n.cuts = 1L,
    base = base,
    power = power,
    family = gaussian(sigma = fixed(sigma^2)),
    leaf.prior = normal(k = k),
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = if (isWeighted) 102L else 101L
    )
  )
  prior <- sampler$getLeafPrior()
  exact <- exactPosterior(
    forests,
    weights,
    leafSd = prior$k.scale / (k * sqrt(numTrees)),
    center = prior$response.shift
  )
  means <- runLoop(sampler, weights)
  engine <- colMeans(means)
  z <- (engine - exact) / (apply(means, 2L, sd) / sqrt(numBatches))
  cat(sprintf(
    "\n%s arm: %d distinct forests x %d values of the unknown rows; %d x %d sweeps in %.0f s\n",
    arm,
    length(forests),
    2L^length(unknown),
    numBatches,
    batchSize,
    proc.time()[[3L]] - started
  ))
  table <- cbind(exact = exact, engine = engine, z = z)
  rownames(table) <- c(
    paste0("P(x1 = 1), row ", unknown),
    paste0("fit at (", cells[, 1L], ", ", cells[, 2L], ")")
  )
  print(round(table, 4L))
  anyFailure <- anyFailure || any(!is.finite(z) | abs(z) > zLimit)
}

if (anyFailure) {
  cat("\nFAIL: the loop deviates from the exact joint posterior\n")
  quit(status = 1L)
}
cat("\nOK: the loop matches the exact joint posterior\n")
