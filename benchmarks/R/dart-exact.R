#!/usr/bin/env Rscript

# Exact gate for dart() (docs/design/dart-split-weights.md): a split takes its
# column from those that can still split at the node, by weights s that are drawn
# with the trees, as is their concentration alpha. The prior:
# lambda = alpha / (alpha + rho) ~ Beta(a, b) and
# s ~ Dirichlet(alpha / q, ..., alpha / q) over the forest's q columns; a node
# where some column can split does so with probability base / (1 + depth)^power, on
# column v with probability s_v over the sum of s over the columns that can; and
# all of it, alpha and s too, is drawn again where a leaf of any tree holds no
# row. A column that sends every row the same way can split nowhere and is still
# one of the q.
#
# The answer is worked out here, never read from the package. Every tree over two
# 0/1 columns and a factor of three levels, with rows in 7 of their 12 cells, is
# listed with the powers of s it brings; the leaves integrate in closed form, the
# residual sd being held, and s and alpha by Gauss-Jacobi quadrature, to within
# 1e-7. The arms:
#   rule        one tree; two; and two beside a constant number and a factor of two
#               levels of which one occurs, with rho given;
#   constraint  two trees under interactions(max.order = 2); under max.order = 1,
#               where below a root no split has a choice of columns; and one tree in
#               each of two blocks, one of three columns, the other of two and a
#               constant one;
#   prior       the sampler's own draw of the prior, the one
#               $samplePriorPredictive makes, for five trees. Seven in eight
#               forests drawn have an empty leaf;
#   large       one tree over binomial rows, their leaves integrated on a grid. The
#               rows take the gamma latents of rows of large totals, given which
#               the draw of the tree is one block, kept or refused by a ratio, so
#               the weights must be drawn from the splits that stand. The table of
#               normals is made worse until 4 to 9 blocks in 10 are refused
#               (setGammaRowTestSettings), which leaves the answer what it was;
#   latents     the design of large at the shipped settings, where rows of so few
#               trials take Polya-Gamma latents and every draw stands.
# Compared: how often each column is used and its splits, the means of its weight,
# of lambda and of the fit in each cell. For the weight w of a constant column, and
# for the sum w of a block's weights, the mean of lambda w^2 as well: the trees say
# nothing of either given alpha, so only a read of the two together sees them
# drawn at another alpha than the one they end the sweep with. (The mean of
# lambda w does not see it: w has the same mean at every alpha.)
#
# The prior arm takes a = 0.25, which puts a sixth of the prior on lambda below
# 1e-3, and reads the sum of the squared weights: it holds alpha's grid to the
# prior's tail. The others take a = 1, where a grid of 1,000 points even in lambda
# is off by under 4e-5 on every read of the first design, so that what they miss by
# is the rule.
#
# From a poor start alpha takes long to settle, and the batch means of one long
# chain understate its error. So each chain is short and starts at its own exact
# draw of alpha, weights, trees and leaves, where a right sampler keeps it, and the
# standard errors are the spread of the chains' means.
#
# Quick mode runs 1,000 chains of 1,000 sweeps a design, about 15 seconds each on
# an arm64 core, and 50,000 prior draws, 10 seconds; full mode four times as many, with
# `check`. The bound is |z| <= 4.5 on 150 reads, which a right sampler fails on
# about one fresh seed in 1,000. The seeds are fixed, so a given build passes or
# does not. A sampler that draws s from Dirichlet(alpha / q + splits), as if every
# column could split at every node, that splits on constant columns and refuses
# those splits, and whose grid for alpha is the 1,000 points above misses, in quick
# mode, by a largest |z| of 146, 171 and 512 on the designs of `rule`, 136, 12 and
# 300 on those of `constraint` and 37 on `prior`.
#
# `check` first holds each exact answer to a finer quadrature and to weighted draws
# of the prior, made from the root down without the listing, about half a minute a
# design.
#
# Usage: Rscript dart-exact.R [quick] [check] [rule] [constraint] [prior] [large]
#   [latents]; all five arms when none is named

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
check <- "check" %in% args || !quick
allArms <- c("rule", "constraint", "prior", "large", "latents")
armNames <- intersect(allArms, args)
if (length(armNames) == 0L) {
  armNames <- allArms
}
numChains <- if (quick) 1000L else 4000L
# lambda is read once a round, and the reads of lambda w^2 need many
numRounds <- 100L
sweepsPerRound <- 10L
numPriorDraws <- if (quick) 50000L else 200000L
numCheckDraws <- 100000L
engineSeed <- 20261229L
zBound <- 4.5

# ---- the designs ----

base <- 0.95
power <- 1
kLeaf <- 2
sigma <- 0.5

# the levels of the columns that vary, the cells in use and the mean response in
# each: a column of two levels is a 0/1 number, f is a factor
threeColumns <- list(
  levels = c(x1 = 2L, x2 = 2L, f = 3L),
  cells = cbind(
    x1 = c(0, 1, 0, 1, 0, 1, 1),
    x2 = c(0, 0, 1, 1, 0, 1, 0),
    f = c(0, 0, 0, 1, 1, 2, 2)
  ),
  means = c(0, 0.9, 0.7, 1.9, 0.3, 1.2, 0.6)
)
fiveColumns <- list(
  levels = c(threeColumns$levels, x3 = 2L, x4 = 2L),
  cells = cbind(
    threeColumns$cells,
    x3 = c(0, 1, 1, 0, 1, 0, 1),
    x4 = c(1, 0, 1, 1, 0, 0, 0)
  ),
  means = threeColumns$means
)

# 'constants' are the constant columns, "number" and "level"; 'classes' are the
# columns that vary, block by block. The rows are binomial where 'trials' has each
# cell's two of them, with successes near what plogis(means) expects; 'gamma' says
# that they take gamma latents
makeDesign <- function(
  data,
  n.trees,
  a = 1,
  rho = NULL,
  constants = character(),
  max.order = Inf,
  blocks = NULL,
  trials = NULL,
  gamma = FALSE
) {
  columns <- c(names(data$levels), constants)
  cellOfRow <- rep(seq_along(data$means), each = 2L)
  y <- if (is.null(trials)) {
    data$means[cellOfRow] + c(-0.1, 0.1)
  } else {
    successes <- round(trials * plogis(2 * data$means[cellOfRow] - 2))
    cbind(successes, trials - successes)
  }
  list(
    levels = data$levels,
    cells = data$cells,
    cellOfRow = cellOfRow,
    y = y,
    gamma = gamma,
    n.trees = n.trees,
    a = a,
    b = 1,
    statedRho = rho,
    rho = if (is.null(rho)) length(columns) else rho,
    columns = columns,
    constants = constants,
    max.order = max.order,
    blocks = blocks,
    classes = if (is.null(blocks)) {
      list(names(data$levels))
    } else {
      lapply(blocks, setdiff, constants)
    }
  )
}
designs <- list(
  rule = list(
    "one tree" = makeDesign(threeColumns, 1L),
    "two trees" = makeDesign(threeColumns, 2L),
    "two trees, two constant columns, rho = 1" = makeDesign(
      threeColumns,
      2L,
      rho = 1,
      constants = c("number", "level")
    )
  ),
  constraint = list(
    "interactions(max.order = 2)" = makeDesign(threeColumns, 2L, max.order = 2),
    "interactions(max.order = 1)" = makeDesign(threeColumns, 2L, max.order = 1),
    "two blocks, one with a constant column" = makeDesign(
      fiveColumns,
      2L,
      constants = "number",
      blocks = list(c("x1", "x2", "f"), c("x3", "x4", "number"))
    )
  ),
  prior = list(
    "five trees" = makeDesign(threeColumns, 5L, a = 0.25)
  ),
  large = list(
    "one tree" = makeDesign(
      threeColumns,
      1L,
      trials = rep(c(3, 7), 7L),
      gamma = TRUE
    )
  ),
  latents = list(
    "one tree" = makeDesign(threeColumns, 1L, trials = rep(c(3, 7), 7L))
  )
)

# ---- the exact answer: the trees ----

# whether a set of levels, numbered by the sum of 2^level, holds a level
goesRight <- function(set, level) set %/% 2^level %% 2 == 1

# Every tree that leaves no leaf without a row, over columns with these levels in
# these cells: for each its prior but for the choice of columns ('logPrior'), its
# splits by column, the powers of the weights' sums that the choice brings
# ('powers', a column for each set of columns, numbered by the sum of 2^(j - 1)
# over its members j), each cell's leaf, named by the leaf's first cell, and its
# rules in pre-order: "." is a leaf, "3:5" a split on column 3 that sends levels 0
# and 2 right. Trees that share their leaves, splits and powers are one of the
# 'groups', and trees that share their leaves one of the 'partitions'.
enumerateTrees <- function(levels, cells, max.order) {
  numSets <- 2^length(levels) - 1
  node <- function(reaching, onPath, inNode, depth) {
    if (!any(inNode)) {
      return(NULL)
    }
    canSplit <- lengths(reaching) > 1L & (onPath | sum(onPath) < max.order)
    grows <- if (any(canSplit)) base / (1 + depth)^power else 0
    result <- list(list(
      logPrior = log(1 - grows),
      splits = matrix(0, 1L, length(levels)),
      powers = matrix(0, 1L, numSets),
      leaf = matrix(ifelse(inNode, which(inNode)[1L], 0), 1L),
      rules = "."
    ))
    availableSet <- sum(2^(which(canSplit) - 1))
    for (v in which(canSplit)) {
      # the sets of levels that go right: neither none nor all, and of a number,
      # which has one cut, the upper
      sets <- if (levels[v] == 2L) 2 else seq_len(2^levels[v] - 1)
      sets <- Filter(
        function(set) {
          right <- goesRight(set, 0:(levels[v] - 1))
          all((which(right) - 1) %in% reaching[[v]]) &&
            sum(right) < length(reaching[[v]])
        },
        sets
      )
      for (set in sets) {
        isRight <- goesRight(set, reaching[[v]])
        side <- function(levelsThere) {
          reaching[[v]] <- levelsThere
          onPath[v] <- TRUE
          node(
            reaching,
            onPath,
            inNode & cells[, v] %in% levelsThere,
            depth + 1
          )
        }
        left <- side(reaching[[v]][!isRight])
        right <- side(reaching[[v]][isRight])
        if (is.null(left) || is.null(right)) {
          next
        }
        i <- rep(seq_along(left$rules), length(right$rules))
        j <- rep(seq_along(right$rules), each = length(left$rules))
        both <- function(what) {
          left[[what]][i, , drop = FALSE] + right[[what]][j, , drop = FALSE]
        }
        splits <- both("splits")
        splits[, v] <- splits[, v] + 1
        # the column's weight over the sum of those available
        powers <- both("powers")
        powers[, 2^(v - 1)] <- powers[, 2^(v - 1)] + 1
        powers[, availableSet] <- powers[, availableSet] - 1
        result[[length(result) + 1L]] <- list(
          logPrior = log(grows / length(sets)) +
            left$logPrior[i] +
            right$logPrior[j],
          splits = splits,
          powers = powers,
          leaf = both("leaf"),
          rules = paste0(v, ":", set, " ", left$rules[i], " ", right$rules[j])
        )
      }
    }
    collect <- function(what, how) do.call(how, lapply(result, `[[`, what))
    list(
      logPrior = collect("logPrior", c),
      splits = collect("splits", rbind),
      powers = collect("powers", rbind),
      leaf = collect("leaf", rbind),
      rules = collect("rules", c)
    )
  }
  trees <- node(
    lapply(levels, function(k) seq_len(k) - 1),
    rep(FALSE, length(levels)),
    rep(TRUE, nrow(cells)),
    0
  )
  keyOf <- function(x) do.call(paste, as.data.frame(x))
  trees$part <- match(keyOf(trees$leaf), unique(keyOf(trees$leaf)))
  key <- keyOf(cbind(trees$leaf, trees$splits, trees$powers))
  first <- which(!duplicated(key))
  trees$group <- match(key, key[first])
  trees$groups <- list(
    prior = as.vector(rowsum(exp(trees$logPrior), trees$group)),
    splits = trees$splits[first, , drop = FALSE],
    powers = trees$powers[first, , drop = FALSE],
    part = trees$part[first]
  )
  trees$partitions <- unique(trees$leaf)
  trees
}

# ---- the exact answer: the weights ----

# Nodes and weights of Gauss' rule on [0, 1] for (1 - x)^(b - 1) x^(a - 1), by
# the eigenvalues of the Jacobi polynomials' recurrence; the weights sum to 1
gaussJacobi <- function(n, a, b) {
  k <- seq_len(n) - 1
  c0 <- 2 * k + a + b
  diagonal <- (a^2 - b^2 + 2 * (b - a)) / ((c0 - 2) * c0)
  diagonal[1L] <- (a - b) / (a + b)
  k <- seq_len(n - 1L)
  c1 <- 2 * k + a + b - 2
  below <- 4 *
    k *
    (k + a - 1) *
    (k + b - 1) *
    (k + a + b - 2) /
    (c1^2 * (c1 + 1) * (c1 - 1))
  below[1L] <- 4 * a * b / ((a + b)^2 * (a + b + 1))
  jacobi <- diag(diagonal)
  jacobi[cbind(k, k + 1L)] <- jacobi[cbind(k + 1L, k)] <- sqrt(below)
  e <- eigen(jacobi, symmetric = TRUE)
  list(x = (1 + e$values) / 2, w = e$vectors[1L, ]^2)
}

# The Dirichlet(kappa, ..., kappa) distribution on u weights as points and
# their masses. Ordered from the largest, the weights are the largest times
# running products of the ratios of neighbors, each in [0, 1]; the density is a
# power of each ratio, kappa times the number of weights from there down, less
# 1, times the largest weight to the power u kappa, and a sum of weights over a
# larger one is smooth in the ratios. So the rule takes the part of each power
# that is not smooth, and is run over the u! orders. Returns the log of the sum
# of the weights in each set of columns, numbered as in enumerateTrees().
dirichletPoints <- function(u, kappa, numNodes) {
  ratios <- matrix(1, 1L, 1L)
  logMass <- 0
  for (i in seq_len(u)[-1L]) {
    shape <- (u - i + 1) * kappa
    whole <- max(round(shape) - 1, 0)
    rule <- gaussJacobi(numNodes, shape - whole, 1)
    at <- rep(seq_along(logMass), numNodes)
    node <- rep(seq_len(numNodes), each = length(logMass))
    logMass <- logMass[at] + log(rule$w[node]) + whole * log(rule$x[node])
    ratios <- cbind(ratios[at, , drop = FALSE], rule$x[node])
  }
  logOrdered <- t(apply(log(ratios), 1L, cumsum))
  dim(logOrdered) <- dim(ratios)
  logTotal <- log(rowSums(exp(logOrdered)))
  logMass <- logMass - u * kappa * logTotal
  mass <- exp(logMass - max(logMass))
  orders <- permutations(u)
  logWeights <- do.call(
    rbind,
    lapply(seq_len(nrow(orders)), function(o) {
      (logOrdered - logTotal)[, orders[o, ], drop = FALSE]
    })
  )
  list(
    logSums = logSumsOfSets(logWeights),
    weights = exp(logWeights),
    mass = rep(mass, nrow(orders)) / (sum(mass) * nrow(orders))
  )
}
permutations <- function(u) {
  if (u == 1L) {
    return(matrix(1L))
  }
  smaller <- permutations(u - 1L)
  do.call(
    rbind,
    lapply(seq_len(u), function(first) {
      cbind(first, matrix((seq_len(u)[-first])[smaller], nrow(smaller)))
    })
  )
}
logSumsOfSets <- function(logWeights) {
  u <- ncol(logWeights)
  vapply(
    seq_len(2^u - 1),
    function(set) {
      members <- which(set %/% 2^(seq_len(u) - 1) %% 2 == 1)
      largest <- do.call(pmax, lapply(members, function(j) logWeights[, j]))
      largest +
        log(rowSums(exp(logWeights[, members, drop = FALSE] - largest)))
    },
    numeric(nrow(logWeights))
  )
}

# prior mass of each group of trees (a column) at each point of the weights (a
# row), given the logs of the sums of the weights in each set of columns
groupMass <- function(trees, logSums) {
  mass <- exp(tcrossprod(logSums, trees$groups$powers))
  t(t(mass) * trees$groups$prior)
}
# the same of each partition, a group's trees counted 'times' over
partitionMass <- function(trees, logSums, times = 1) {
  mass <- t(groupMass(trees, logSums)) * times
  t(rowsum(mass, trees$groups$part))
}

# ---- the exact answer: the response ----

# The cells' mean responses about the middle of the response's range, and the
# leaves' sd as the package calibrates it: a tree's leaves have the variance
# (range / 2 / k)^2 over the number of trees, and with one tree a block, each
# block taking an equal part, that is so there too. Of binomial rows, the cells'
# successes and failures and the log-odds' leaf sd
responseOf <- function(d) {
  y <- d$y
  if (is.matrix(y)) {
    return(list(
      range = 1,
      shift = 0,
      counts = rowsum(y, d$cellOfRow),
      leafSd = pi * sqrt(3) / kLeaf / sqrt(d$n.trees)
    ))
  }
  shift <- (min(y) + max(y)) / 2
  list(
    range = max(y) - min(y),
    shift = shift,
    centered = as.vector(tapply(y, d$cellOfRow, mean)) - shift,
    noiseVariance = sigma^2 / as.vector(table(d$cellOfRow)),
    leafSd = (max(y) - min(y)) / 2 / kLeaf / sqrt(d$n.trees)
  )
}
sharesLeaf <- function(leaf) outer(leaf, leaf, `==`)

# a leaf's log likelihood and prior over a grid of its value, for binomial rows
leafGrid <- function(response, inLeaf) {
  value <- seq(-7, 7, by = 0.01) * response$leafSd
  counts <- colSums(response$counts[inLeaf, , drop = FALSE])
  list(
    value = value,
    logMass = counts[1L] *
      plogis(value, log.p = TRUE) +
      counts[2L] * plogis(-value, log.p = TRUE) +
      dnorm(value / response$leafSd, log = TRUE) +
      log(0.01)
  )
}

# log likelihood of the cells' means, up to a constant, and the posterior mean of
# the fit, given the leaves of each tree
givenLeaves <- function(response, leaves) {
  if (!is.null(response$counts)) {
    stopifnot(length(leaves) == 1L)
    logLikelihood <- 0
    fit <- numeric(nrow(response$counts))
    for (leaf in unique(leaves[[1L]])) {
      grid <- leafGrid(response, leaves[[1L]] == leaf)
      mass <- exp(grid$logMass - max(grid$logMass))
      logLikelihood <- logLikelihood + max(grid$logMass) + log(sum(mass))
      fit[leaves[[1L]] == leaf] <- sum(mass * grid$value) / sum(mass)
    }
    return(list(logLikelihood = logLikelihood, fit = fit))
  }
  prior <- response$leafSd^2 * Reduce(`+`, lapply(leaves, sharesLeaf))
  root <- chol(prior + diag(response$noiseVariance))
  z <- backsolve(root, response$centered, transpose = TRUE)
  list(
    logLikelihood = -sum(log(diag(root))) - sum(z^2) / 2,
    fit = response$shift + as.vector(prior %*% backsolve(root, z))
  )
}

# ---- the exact answer: the reads ----

# the reads' names, in the order the drawn ones are put together
weightName <- function(column) sprintf("weight of %s", column)
squareName <- function(what) sprintf("lambda x (%s)^2", what)
blockName <- function(k) sprintf("block %d's share", k)
fitName <- function(cell) sprintf("fit in cell %d", cell)
differenceName <- function(cell) sprintf("(fit in cell 1 - in cell %d)^2", cell)
readNames <- function(d, isPrior) {
  cells <- seq_len(nrow(d$cells))
  # a constant column has weights and nothing else to read
  counted <- if (isPrior) d$columns else names(d$levels)
  c(
    paste("uses", counted),
    paste("splits on", counted),
    weightName(d$columns),
    if (isPrior) "sum of squared weights",
    "lambda",
    if (isPrior) {
      differenceName(cells[-1L])
    } else {
      c(
        squareName(weightName(d$constants)),
        squareName(blockName(seq_along(d$blocks))),
        fitName(cells)
      )
    }
  )
}

listTrees <- function(d) {
  lapply(d$classes, function(columns) {
    enumerateTrees(
      d$levels[columns],
      d$cells[, columns, drop = FALSE],
      d$max.order
    )
  })
}
# the class each tree of a design splits on
classOfTree <- function(d) {
  if (length(d$classes) == 1L) rep(1L, d$n.trees) else seq_along(d$classes)
}

# The posterior means under one or two trees. Given alpha, the weights of a class
# over their sum are independent of the classes' sums and of the constant columns'
# weights, and the trees read nothing else; so those keep their prior given alpha.
exactPosterior <- function(d, numLambda, numRatio) {
  response <- responseOf(d)
  classOf <- classOfTree(d)
  trees <- listTrees(d)
  # the pairs of the two trees' partitions; one tree is paired with nothing
  partitions <- lapply(classOf, function(k) trees[[k]]$partitions)
  numParts <- c(vapply(partitions, nrow, 0L), 1L)[1:2]
  given <- lapply(seq_len(prod(numParts)), function(p) {
    at <- arrayInd(p, numParts)
    givenLeaves(
      response,
      lapply(seq_along(partitions), function(i) partitions[[i]][at[i], ])
    )
  })
  logLikelihood <- vapply(given, `[[`, 0, "logLikelihood")
  likelihood <- matrix(exp(logLikelihood - max(logLikelihood)), numParts[1L])

  # The pairs' prior masses at one alpha: 'masses' holds each tree's at the
  # points of its class, over which each class's weights are integrated
  pairMass <- function(masses, points) {
    if (d$n.trees == 1L) {
      matrix(colSums(points[[1L]]$mass * masses[[1L]]))
    } else if (length(d$classes) == 1L) {
      crossprod(points[[1L]]$mass * masses[[1L]], masses[[2L]])
    } else {
      outer(
        colSums(points[[1L]]$mass * masses[[1L]]),
        colSums(points[[2L]]$mass * masses[[2L]])
      )
    }
  }

  q <- length(d$columns)
  rule <- gaussJacobi(numLambda, d$a, d$b)
  sums <- 0
  posterior <- 0
  for (l in seq_len(numLambda)) {
    lambda <- rule$x[l]
    alpha <- d$rho * lambda / (1 - lambda)
    kappa <- alpha / q
    points <- lapply(d$classes, function(columns) {
      dirichletPoints(length(columns), kappa, numRatio)
    })
    byClass <- lapply(seq_along(trees), function(k) {
      partitionMass(trees[[k]], points[[k]]$logSums)
    })
    masses <- byClass[classOf]
    total <- function(masses, points) {
      rule$w[l] * sum(pairMass(masses, points) * likelihood)
    }
    pairs <- rule$w[l] * pairMass(masses, points) * likelihood
    posterior <- posterior + pairs
    all <- sum(pairs)

    reads <- numeric()
    for (k in seq_along(d$classes)) {
      inClass <- which(classOf == k)
      for (j in seq_along(d$classes[[k]])) {
        column <- d$classes[[k]][j]
        splits <- trees[[k]]$groups$splits[, j]
        logSums <- points[[k]]$logSums
        without <- masses
        without[inClass] <- list(
          partitionMass(trees[[k]], logSums, splits == 0)
        )
        reads[paste("uses", column)] <- all - total(without, points)
        counted <- partitionMass(trees[[k]], logSums, splits)
        reads[paste("splits on", column)] <- sum(vapply(
          inClass,
          function(i) total(replace(masses, i, list(counted)), points),
          0
        ))
        tilted <- points
        tilted[[k]]$mass <- points[[k]]$mass * points[[k]]$weights[, j]
        # the class's share of the q weights has mean u / q at every alpha
        reads[weightName(column)] <- length(d$classes[[k]]) /
          q *
          total(masses, tilted)
      }
    }
    reads["lambda"] <- lambda * all
    # the mean square of the sum of 'size' of the weights, given alpha
    squareOfSum <- function(size) {
      size * kappa * (size * kappa + 1) / (alpha * (alpha + 1))
    }
    for (constant in d$constants) {
      reads[weightName(constant)] <- all / q
      reads[squareName(weightName(constant))] <- lambda * squareOfSum(1) * all
    }
    for (k in seq_along(d$blocks)) {
      size <- length(d$classes[[k]])
      reads[squareName(blockName(k))] <- lambda * squareOfSum(size) * all
    }
    sums <- sums + reads
  }
  fits <- vapply(given, `[[`, numeric(nrow(d$cells)), "fit")
  fit <- as.vector(fits %*% as.vector(posterior))
  names(fit) <- fitName(seq_along(fit))
  list(
    value = c(sums, fit) / sum(posterior),
    trees = trees,
    likelihood = likelihood
  )
}

# The prior means under any number of trees on one class: given the weights the
# trees are independent, and all are held with the chance one is to that power
exactPrior <- function(d, numLambda, numRatio) {
  trees <- listTrees(d)[[1L]]
  columns <- d$classes[[1L]]
  m <- d$n.trees
  rule <- gaussJacobi(numLambda, d$a, d$b)
  sums <- 0
  for (l in seq_len(numLambda)) {
    lambda <- rule$x[l]
    alpha <- d$rho * lambda / (1 - lambda)
    points <- dirichletPoints(
      length(columns),
      alpha / length(d$columns),
      numRatio
    )
    held <- function(times = 1) {
      rowSums(partitionMass(trees, points$logSums, times))
    }
    one <- held()
    all <- one^m
    reads <- numeric()
    for (j in seq_along(columns)) {
      splits <- trees$groups$splits[, j]
      reads[paste("uses", columns[j])] <- sum(
        points$mass * (all - held(splits == 0)^m)
      )
      reads[paste("splits on", columns[j])] <- sum(
        points$mass * m * one^(m - 1) * held(splits)
      )
      reads[weightName(columns[j])] <- sum(
        points$mass * all * points$weights[, j]
      )
    }
    reads["sum of squared weights"] <- sum(
      points$mass * all * rowSums(points$weights^2)
    )
    reads["lambda"] <- lambda * sum(points$mass * all)
    # two cells in different leaves of a tree differ by a normal of twice the
    # leaves' variance
    leaf <- trees$partitions[trees$groups$part, ]
    for (cell in seq_len(nrow(d$cells))[-1L]) {
      reads[differenceName(cell)] <- 2 *
        responseOf(d)$leafSd^2 *
        sum(points$mass * m * one^(m - 1) * held(leaf[, 1L] != leaf[, cell]))
    }
    sums <- sums + rule$w[l] * c(all = sum(points$mass * all), reads)
  }
  list(value = sums[-1L] / sums[["all"]])
}

# ---- draws of the exact posterior ----

# n draws of lambda, alpha and the weights from their stated prior, the weights
# by their logs, which a small alpha takes far below the least double
drawWeights <- function(d, n) {
  lambda <- rbeta(n, d$a, d$b)
  alpha <- d$rho * lambda / (1 - lambda)
  kappa <- alpha / length(d$columns)
  # a gamma draw of shape kappa is one of shape kappa + 1 times U^(1 / kappa)
  logGamma <- vapply(
    d$columns,
    function(column) log(rgamma(n, kappa + 1)) + log(runif(n)) / kappa,
    numeric(n)
  )
  dim(logGamma) <- c(n, length(d$columns))
  colnames(logGamma) <- d$columns
  logTotal <- logSumsOfSets(logGamma)[, 2^length(d$columns) - 1]
  list(lambda = lambda, alpha = alpha, logWeights = logGamma - logTotal)
}

# n independent draws of the posterior: alpha and the weights from their prior,
# kept with the chance of the response, and of no empty leaf, given them; then
# the trees given both and the leaves given the trees
drawExact <- function(d, exact, n) {
  classOf <- classOfTree(d)
  # each tree's prior masses by partition at each row of the weights
  massesAt <- function(logWeights) {
    lapply(classOf, function(k) {
      columns <- d$classes[[k]]
      partitionMass(
        exact$trees[[k]],
        logSumsOfSets(logWeights[, columns, drop = FALSE])
      )
    })
  }
  alpha <- numeric()
  logWeights <- NULL
  while (length(alpha) < n) {
    drawn <- drawWeights(d, 5000L)
    masses <- massesAt(drawn$logWeights)
    second <- if (d$n.trees == 1L) 1 else masses[[2L]]
    # at most 1, as the likelihood is
    chance <- rowSums((masses[[1L]] %*% exact$likelihood) * second)
    keep <- runif(length(chance)) < chance
    alpha <- c(alpha, drawn$alpha[keep])
    logWeights <- rbind(logWeights, drawn$logWeights[keep, , drop = FALSE])
  }
  masses <- massesAt(logWeights)
  pick <- function(x, mass) x[sample.int(length(x), 1L, prob = mass)]
  lapply(seq_len(n), function(r) {
    joint <- exact$likelihood * masses[[1L]][r, ]
    if (d$n.trees == 2L) {
      joint <- t(t(joint) * masses[[2L]][r, ])
    }
    parts <- arrayInd(pick(seq_along(joint), joint), dim(joint))
    chosen <- vapply(
      seq_along(classOf),
      function(i) {
        trees <- exact$trees[[classOf[i]]]
        columns <- d$classes[[classOf[i]]]
        mass <- groupMass(
          trees,
          logSumsOfSets(logWeights[r, columns, drop = FALSE])
        )
        ofPart <- which(trees$groups$part == parts[i])
        members <- which(trees$group == pick(ofPart, mass[ofPart]))
        pick(members, exp(trees$logPrior[members]))
      },
      0L
    )
    leaves <- lapply(seq_along(classOf), function(i) {
      exact$trees[[classOf[i]]]$leaf[chosen[i], ]
    })
    list(
      alpha = alpha[r],
      logWeights = logWeights[r, ],
      rules = vapply(
        seq_along(classOf),
        function(i) exact$trees[[classOf[i]]]$rules[chosen[i]],
        ""
      ),
      fits = drawFits(responseOf(d), leaves)
    )
  })
}

# each tree's fit in each cell, a column a tree, given the trees' leaves: a draw
# of the prior, moved by what the response says of its error
drawFits <- function(response, leaves) {
  if (!is.null(response$counts)) {
    fit <- numeric(nrow(response$counts))
    for (leaf in unique(leaves[[1L]])) {
      grid <- leafGrid(response, leaves[[1L]] == leaf)
      mass <- exp(grid$logMass - max(grid$logMass))
      fit[leaves[[1L]] == leaf] <- sample(grid$value, 1L, prob = mass)
    }
    return(matrix(fit))
  }
  numCells <- length(response$centered)
  fits <- vapply(
    leaves,
    function(leaf) rnorm(numCells, 0, response$leafSd)[leaf],
    numeric(numCells)
  )
  shared <- lapply(leaves, function(leaf) response$leafSd^2 * sharesLeaf(leaf))
  error <- response$centered -
    rowSums(fits) -
    rnorm(numCells, 0, sqrt(response$noiseVariance))
  pull <- solve(Reduce(`+`, shared) + diag(response$noiseVariance), error)
  fits + vapply(shared, function(s) as.vector(s %*% pull), numeric(numCells))
}

# ---- the sampler ----

makeSampler <- function(d, n.chains, seed) {
  x <- as.data.frame(d$cells[d$cellOfRow, ])
  x$f <- factor(x$f, levels = 0:2)
  x$number <- 0.5
  x$level <- factor("a", levels = c("a", "b"))
  isBinomial <- is.matrix(d$y)
  sampler <- dbarts(
    x[d$columns],
    d$y,
    n.trees = d$n.trees,
    power = power,
    base = base,
    split.probs = dart(a = d$a, b = d$b, rho = d$statedRho, update.delay = 0L),
    leaf.prior = normal(kLeaf),
    family = if (isBinomial) binomial else gaussian(sigma = fixed(sigma^2)),
    interactions = if (is.finite(d$max.order)) {
      dbartsForests$interactions(max.order = d$max.order)
    },
    blocks = if (!is.null(d$blocks)) dbartsForests$blocks(groups = d$blocks),
    control = dbartsControl(
      n.chains = n.chains,
      n.threads = 1L,
      n.burn = 0L,
      updateState = FALSE,
      # every move of the trees
      proposal.probs = c(
        birth_death = 0.4,
        swap = 0.15,
        change = 0.2,
        perturb = 0.05,
        rule_gibbs = 0.2,
        birth = 0.5
      ),
      seed = seed
    )
  )
  if (d$gamma) {
    dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 1)
  }
  sampler
}

# A tree as a state holds it, in pre-order: the column of a split or -1 for a
# leaf; its threshold, the levels that go right as the bits of a double, or the
# leaf's value; and the kind of split, 2 for a threshold and 4 for levels
storedTree <- function(d, columns, rules, fit) {
  rules <- strsplit(rules, " ", fixed = TRUE)[[1L]]
  vars <- rep(-1L, length(rules))
  flags <- integer(length(rules))
  values <- numeric(length(rules))
  at <- 0L
  walk <- function(inNode) {
    at <<- at + 1L
    here <- at
    if (rules[here] == ".") {
      values[here] <<- fit[inNode][1L]
      return(invisible())
    }
    rule <- as.integer(strsplit(rules[here], ":", fixed = TRUE)[[1L]])
    column <- columns[rule[1L]]
    isNumber <- d$levels[column] == 2L
    vars[here] <<- match(column, d$columns)
    flags[here] <<- if (isNumber) 2L else 4L
    values[here] <<- if (isNumber) 0.5 else rule[2L] * 2^-1074
    right <- goesRight(rule[2L], d$cells[, column])
    walk(inNode & !right)
    walk(inNode & right)
  }
  walk(rep(TRUE, nrow(d$cells)))
  list(vars = vars, flags = flags, values = values)
}

# puts each chain of the sampler at a draw
startAt <- function(sampler, d, draws) {
  sampler$storeState()
  state <- sampler$state
  response <- responseOf(d)
  classOf <- classOfTree(d)
  # a chain's weights, or their logs: its one dart entry of a number a column
  isWeights <- startsWith(names(state[[1L]]), "dart.") &
    lengths(state[[1L]]) == length(d$columns)
  weights <- names(state[[1L]])[isWeights]
  stopifnot(length(weights) == 1L)
  holdsLogs <- all(state[[1L]][[weights]] < 0)
  for (r in seq_along(draws)) {
    draw <- draws[[r]]
    trees <- lapply(seq_along(classOf), function(i) {
      storedTree(
        d,
        d$classes[[classOf[i]]],
        draw$rules[i],
        draw$fits[, i] / response$range
      )
    })
    all <- function(what) unlist(lapply(trees, `[[`, what))
    state[[r]]$forests[[1L]][
      c("tree.vars", "tree.values", "tree.flags", "tree.sizes")
    ] <- list(
      all("vars"),
      writeBin(all("values"), raw()),
      as.raw(all("flags")),
      lengths(lapply(trees, `[[`, "vars"))
    )
    state[[r]]$dart.alpha <- draw$alpha
    # a state of weights refuses a 0
    state[[r]][[weights]] <- unname(
      if (holdsLogs) draw$logWeights else pmax(exp(draw$logWeights), 1e-300)
    )
  }
  stopifnot(isTRUE(sampler$setState(state)))
  expected <- vapply(
    draws,
    function(draw) response$shift + rowSums(draw$fits)[d$cellOfRow],
    numeric(length(d$cellOfRow))
  )
  stopifnot(isTRUE(all.equal(
    as.vector(sampler$getFitsWithoutOffset()),
    as.vector(expected)
  )))
}

# the reads of exactPosterior(), each chain's means over its sweeps: a row a
# chain. alpha is in the state alone, so lambda and what stands beside it are read
# once a round
runChains <- function(d, exact, seed) {
  sampler <- makeSampler(d, numChains, seed)
  set.seed(seed)
  startAt(sampler, d, drawExact(d, exact, numChains))
  firstRow <- match(seq_len(nrow(d$cells)), d$cellOfRow)
  varying <- match(names(d$levels), d$columns)
  sums <- 0
  for (round in seq_len(numRounds)) {
    run <- sampler$run(0L, sweepsPerRound)
    chainMeans <- function(x) t(apply(x, c(1L, 3L), mean))
    counts <- run$varcount[varying, , ]
    weights <- t(run$varprobs[, sweepsPerRound, ])
    colnames(weights) <- d$columns
    shares <- vapply(
      d$classes[seq_along(d$blocks)],
      function(columns) rowSums(weights[, columns]),
      numeric(numChains)
    )
    sampler$storeState()
    alpha <- vapply(sampler$state, `[[`, 0, "dart.alpha")
    lambda <- alpha / (alpha + d$rho)
    sums <- sums +
      cbind(
        chainMeans(counts > 0),
        chainMeans(counts),
        chainMeans(run$varprobs),
        lambda,
        lambda * cbind(weights[, d$constants, drop = FALSE], shares)^2,
        chainMeans(run$train[firstRow, , ])
      )
  }
  colnames(sums) <- readNames(d, FALSE)
  if (d$gamma) {
    blocks <- colSums(dbarts:::gammaBlockCounts(sampler))
    refused <- blocks[["refused"]] / blocks[["blocks"]]
    cat(sprintf("  blocks refused: %.3f\n", refused))
    if (!(refused > 0.4 && refused < 0.9)) {
      stop("the share of the blocks refused is not what the arm is for")
    }
  }
  sums / numRounds
}

# The reads of exactPrior(), a row a draw. The weights and trees come from the
# entry that $samplePriorPredictive draws them by, since that method returns the
# fits alone; the fits come from the method.
drawPrior <- function(d, seed) {
  sampler <- makeSampler(d, 1L, seed)
  pointer <- sampler$getPointer()
  numColumns <- length(d$columns)
  draws <- vapply(
    seq_len(numPriorDraws),
    function(r) {
      drawn <- .Call(
        dbarts:::C_dbarts_bartcore_sampleHyperparametersFromPrior,
        pointer,
        1000000L
      )
      stopifnot(drawn$forests.drawn)
      sampler$storeState()
      state <- sampler$state[[1L]]
      vars <- state$forests[[1L]]$tree.vars
      splits <- tabulate(vars[vars > 0L], numColumns)
      weights <- drawn$split.probabilities
      c(
        splits > 0L,
        splits,
        weights,
        sum(weights^2),
        state$dart.alpha / (state$dart.alpha + d$rho)
      )
    },
    numeric(3L * numColumns + 2L)
  )
  firstRow <- match(seq_len(nrow(d$cells)), d$cellOfRow)
  fits <- sampler$samplePriorPredictive(n.samples = numPriorDraws)[, firstRow]
  reads <- cbind(t(draws), (fits[, 1L] - fits[, -1L])^2)
  colnames(reads) <- readNames(d, TRUE)
  reads
}

# ---- the check of the exact answer ----

# The reads from draws of the prior, each weighted by the likelihood, for the
# prior arm by 1: alpha, the weights of all columns and the trees are drawn, the
# trees from the root down, and thrown away whole when a leaf holds no row
weightedDraws <- function(d, isPrior) {
  response <- responseOf(d)
  numCells <- nrow(d$cells)
  varying <- names(d$levels)
  growTree <- function(columns, logWeights) {
    leaf <- integer(numCells)
    splits <- setNames(numeric(length(varying)), varying)
    grow <- function(reaching, path, inNode) {
      if (!any(inNode)) {
        return(FALSE)
      }
      open <- names(reaching)[lengths(reaching) > 1L]
      if (length(unique(path)) >= d$max.order) {
        open <- intersect(open, path)
      }
      if (length(open) == 0L || runif(1L) >= base / (1 + length(path))^power) {
        leaf[inNode] <<- max(leaf) + 1L
        return(TRUE)
      }
      # the largest of the log weights plus Gumbel draws is a draw by weight
      column <- open[which.max(logWeights[open] - log(rexp(length(open))))]
      splits[column] <<- splits[column] + 1
      here <- reaching[[column]]
      if (d$levels[column] == 2L) {
        right <- 1
      } else {
        repeat {
          right <- here[runif(length(here)) < 0.5]
          if (length(right) > 0L && length(right) < length(here)) {
            break
          }
        }
      }
      isRight <- d$cells[, column] %in% right
      path <- c(path, column)
      grow(
        replace(reaching, column, list(setdiff(here, right))),
        path,
        inNode & !isRight
      ) &&
        grow(replace(reaching, column, list(right)), path, inNode & isRight)
    }
    held <- grow(
      lapply(d$levels[columns], function(k) seq_len(k) - 1),
      character(),
      rep(TRUE, numCells)
    )
    if (held) list(leaf = leaf, splits = splits)
  }
  stated <- drawWeights(d, numCheckDraws)
  classOf <- classOfTree(d)
  reads <- lapply(seq_len(numCheckDraws), function(r) {
    logWeights <- stated$logWeights[r, ]
    trees <- list()
    for (k in classOf) {
      tree <- growTree(d$classes[[k]], logWeights)
      if (is.null(tree)) {
        return(NULL)
      }
      trees[[length(trees) + 1L]] <- tree
    }
    leaves <- lapply(trees, `[[`, "leaf")
    splits <- Reduce(`+`, lapply(trees, `[[`, "splits"))
    weights <- exp(logWeights)
    lambda <- stated$lambda[r]
    common <- c(splits > 0, splits, weights)
    if (isPrior) {
      apart <- Reduce(`+`, lapply(leaves, function(leaf) leaf[-1L] != leaf[1L]))
      c(0, common, sum(weights^2), lambda, 2 * response$leafSd^2 * apart)
    } else {
      given <- givenLeaves(response, leaves)
      squared <- c(
        weights[d$constants],
        vapply(
          d$classes[seq_along(d$blocks)],
          function(columns) sum(weights[columns]),
          0
        )
      )
      c(given$logLikelihood, common, lambda, lambda * squared^2, given$fit)
    }
  })
  reads <- do.call(rbind, reads)
  colnames(reads) <- c("log likelihood", readNames(d, isPrior))
  weight <- exp(reads[, 1L] - max(reads[, 1L]))
  weight <- weight / sum(weight)
  value <- colSums(weight * reads[, -1L])
  deviation <- t(t(reads[, -1L]) - value)
  list(value = value, se = sqrt(colSums((weight * deviation)^2)))
}

# ---- verdict ----

# prints the reads and returns the largest |z|, infinite where a z is missing
compare <- function(label, exact, value, se) {
  value <- value[names(exact)]
  se <- se[names(exact)]
  z <- (value - exact) / se
  cat(sprintf(
    "  %-35s %9s %9s %9s %7s\n",
    label,
    "exact",
    "drawn",
    "MCse",
    "z"
  ))
  failed <- is.na(z) | abs(z) > zBound
  cat(
    sprintf(
      "  %-35s %9.5f %9.5f %9.5f %+7.1f%s\n",
      names(exact),
      exact,
      value,
      se,
      z,
      ifelse(failed, " <- FAIL", "")
    ),
    sep = ""
  )
  if (anyNA(z)) Inf else max(abs(z))
}
meansOf <- function(reads) {
  list(
    value = colMeans(reads),
    se = apply(reads, 2L, sd) / sqrt(nrow(reads))
  )
}

anyFailure <- FALSE
seed <- engineSeed
for (arm in names(designs)) {
  isPrior <- arm == "prior"
  for (name in names(designs[[arm]])) {
    # a design's seed is its place's, whichever arms are asked for
    seed <- seed + 1L
    if (!(arm %in% armNames)) {
      next
    }
    d <- designs[[arm]][[name]]
    exactAnswer <- if (isPrior) exactPrior else exactPosterior
    numNodes <- if (isPrior) c(30L, 24L) else c(16L, 16L)
    exact <- exactAnswer(d, numNodes[1L], numNodes[2L])
    cat(sprintf("\n%s, %s\n", arm, name))
    if (check) {
      finer <- exactAnswer(d, numNodes[1L] + 10L, numNodes[2L] + 8L)
      gap <- max(abs(finer$value - exact$value))
      set.seed(seed)
      weighted <- weightedDraws(d, isPrior)
      largest <- compare(
        "weighted draws of the prior",
        exact$value,
        weighted$value,
        weighted$se
      )
      cat(sprintf(
        "  the finer quadrature differs by %.1g at most%s\n",
        gap,
        if (gap > 1e-7) " <- FAIL" else ""
      ))
      anyFailure <- anyFailure || largest > zBound || gap > 1e-7
    }
    started <- proc.time()[[3L]]
    drawn <- if (isPrior) drawPrior(d, seed) else runChains(d, exact, seed)
    drawn <- meansOf(drawn)
    largest <- compare("the sampler", exact$value, drawn$value, drawn$se)
    cat(sprintf(
      "  largest |z| %.1f; %s in %.0f s\n",
      largest,
      if (isPrior) {
        sprintf("%d prior draws", numPriorDraws)
      } else {
        sprintf(
          "%d chains of %d sweeps",
          numChains,
          numRounds * sweepsPerRound
        )
      },
      proc.time()[[3L]] - started
    ))
    anyFailure <- anyFailure || largest > zBound
  }
}

if (anyFailure) {
  cat("\nFAIL: dart() deviates from the exact answer\n")
  quit(status = 1L)
}
cat("\nOK: dart() matches the exact answer\n")
