#!/usr/bin/env Rscript

# Exact-posterior gate for the bartcore BCF two-forest sampler
# (docs/design/bcf.md). One ordinal predictor over a handful of distinct
# values, a fixed 0/1 treatment balanced within each cell, and a gaussian
# response admit brute-force enumeration of each single-tree forest's tree
# space; the joint space is the product. Conditional on the glue (a, b0, b1)
# and sigma the leaf parameters integrate in closed form (a Gaussian block
# marginal), leaving a low-dimensional quadrature over the glue and a 1-D
# quadrature over sigma against the sampler's actual prior on the range-scaled
# response. The gate reproduces dbarts's range scaling, the chisq sigma
# calibration, and the leaf-scale map, so it validates the map and the
# two-forest backfit end to end. Failure means the backfit, the glue draw, or
# the calibration map is wrong.
#
# Modes: (1) glue fixed a = 1, b0 = 0, b1 = 1 - match E[mu], E[tau];
# (2a) a free (Cauchy(0, aPriorScale)), b fixed - match E[a mu], E[tau];
# (2b) b0/b1 free (N(0, 1/2)), a fixed - match E[mu], E[tau] with tau's sign
# reversed in draws where b1 < b0, E[(b1-b0) tau], the two arms' means
# E[mu + b0 tau] and E[mu + b1 tau], and E[b0^2 + b1^2].
#
# Modes 1 and 2a mix well and average long chains, to a tolerance. In mode 2b
# the data fix the two arms' means and leave mu, and the size of b, to the
# priors: a chain forgets where its b0 / (b1 - b0), and with it mu, started only
# over some 100,000 sweeps. So no chain is asked to find the posterior. Each
# starts at an independent draw of it, trees, leaves, glue and sigma, and its
# last draw is then one too, however slowly it moves, if the sampler is right.
# The mean over the chains is held to |z| 4.5 on 16 values, the standard errors
# from the exact posterior: a false failure once in 8,000 fresh seeds. Starts
# from the posterior hide a draw that never happens, since what stays put stays
# in the posterior, so b0 and b1 must each have moved in every chain. A wrong
# prior shows in the sizes of b and tau, which move in 1,000 to 3,000 sweeps,
# long before mu does. The gate fails, quick or full, with the prior variance of
# b doubled or its 0.674 left out, with the sd of tau's trees off by 0.674 or by
# 2 either way, and with the prior precision or the design's square left out of
# the draw of b. The arms' means hardly read the priors: they hold the backfit,
# and E[mu] holds that nothing carries mu off. The sd of mu's trees off by 2 is
# not seen in any mode; bcf-exact-weak.R holds it, and the sampler suite of
# tests/cpp (testForestMapStatements).
#
# A held forest's leaf prior sd is its sd exactly; a drawn treatment forest's
# is its sd over the half-normal median 0.674, and a drawn prognostic
# forest's is s, its sd being the median of a's half-Cauchy prior. These are
# the units of the product of coefficient and trees, the model; the engine
# runs the trees at the forest's sd under a coefficient of prior median 1, a
# difference of levels' through 0.674, and the same product.
#
# Usage: Rscript bcf-exact.R [quick]

suppressPackageStartupMessages(library(dbarts))
source(system.file("common", "withTree.R", package = "dbarts"))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

aN <- if (quick) 121L else 201L
nburn <- if (quick) 1000L else 3000L
nSeeds <- if (quick) 1L else 3L
tolerance <- if (quick) 0.05 else 0.015
ndLight <- if (quick) 1200L else 2500L
thinLight <- if (quick) 6L else 15L
# mode 2b: independent chains, and the sweeps from each one's start to its draw
nChains2b <- if (quick) 600L else 1200L
nSweeps2b <- if (quick) 2000L else 4000L
zLimit <- 4.5

# ---- fixed design ----

set.seed(20260707L)
K <- 3L # distinct predictor cells
nPerCell <- 50L # even, so z is balanced within each cell
cell <- rep(seq_len(K), each = nPerCell)
x <- matrix(as.double(cell), ncol = 1L)
z <- as.double(rep(rep(c(0, 1), nPerCell / 2L), K))
# controls carry a treatment-scaled signal too (b0True != 0), so both b
# coefficients are identifiable
muTrue <- c(-2.0, 0.0, 2.0)
tauFun <- c(0.8, 1.0, 1.2)
b0True <- 0.5
b1True <- 1.5
noiseSd <- 0.2
y <- muTrue[cell] +
  (b0True + (b1True - b0True) * z) * tauFun[cell] +
  rnorm(K * nPerCell, sd = noiseSd)
n <- length(y)

sigEst <- 0.3 # the sigma estimate anchoring the chisq prior
sigDf <- 3
sigQuant <- 0.9

muBase <- 0.8
muPower <- 2
tauBase <- 0.25
tauPower <- 3
sdControl <- 2
sdModerate <- 1
bVar <- 0.5 # the coefficients' prior variance, which the engine fixes

# uniform cuts separate the cells exactly (dbarts n.cuts = K - 1)
cuts <- min(x) + seq_len(K - 1L) * (max(x) - min(x)) / K
stopifnot(identical(findInterval(x[, 1L], cuts) + 1L, cell))

# ---- range scaling and the calibration map, reproduced ----

yRange <- max(y) - min(y)
yScaled <- (y - min(y)) / yRange - 0.5
s <- sd(yScaled)
# a forest's sd is stated in the response's units, so the sd multiples above
# are multiples of the response's standard deviation (s on the range scale,
# s * yRange here)
sdY <- sd(y)
# the leaf prior sds, by whether each forest's coefficients are held: a held
# forest's sd is its own, exactly; a drawn mu's sd is a's half-Cauchy median
# and its own is s; a drawn tau's is its sd over the half-normal median
leafScales <- function(heldA, heldB) {
  scaleMu <- if (heldA) sdControl * s else s
  scaleTau <- if (heldB) sdModerate * s else sdModerate * s / 0.674
  priorPrecMu <<- 1 / scaleMu^2
  priorPrecTau <<- 1 / scaleTau^2
}
aPriorScale <- sdControl

# chisq sigma prior on the internal scale (ChiSquaredScalePrior): sigma^2 ~
# df * lambda / chisq(df), i.e. InvGamma(df/2, df*lambda/2)
initialSigma <- sigEst / yRange
sigmaRawScale <- qchisq(1 - sigQuant, sigDf) / sigDf
lambda <- initialSigma^2 * sigmaRawScale

# ---- tree enumeration (ordinal contiguous-cell leaves) ----

enumerate <- function(loCell, hiCell, loCut, hiCut, depth, base, power) {
  growth <- if (hiCut >= loCut) base / (1 + depth)^power else 0
  result <- list(list(
    leaves = list(c(loCell, hiCell)),
    splits = 0L, # in pre-order: the cut a node splits at, 0 for a leaf
    logPrior = log(1 - growth)
  ))
  if (hiCut < loCut) {
    return(result)
  }
  for (j in loCut:hiCut) {
    lefts <- enumerate(loCell, j, loCut, j - 1L, depth + 1L, base, power)
    rights <- enumerate(j + 1L, hiCell, j + 1L, hiCut, depth + 1L, base, power)
    for (left in lefts) {
      for (right in rights) {
        result[[length(result) + 1L]] <- list(
          leaves = c(left$leaves, right$leaves),
          splits = c(j, left$splits, right$splits),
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

leafAssignment <- function(tree) {
  leafOf <- integer(K)
  for (li in seq_along(tree$leaves)) {
    rng <- tree$leaves[[li]]
    leafOf[rng[1L]:rng[2L]] <- li
  }
  leafOf
}

muTrees <- enumerate(1L, K, 1L, K - 1L, 0L, muBase, muPower)
tauTrees <- enumerate(1L, K, 1L, K - 1L, 0L, tauBase, tauPower)
muAssign <- lapply(muTrees, leafAssignment)
tauAssign <- lapply(tauTrees, leafAssignment)
muP <- vapply(muTrees, function(t) length(t$leaves), integer(1L))
tauP <- vapply(tauTrees, function(t) length(t$leaves), integer(1L))
cat(sprintf(
  "enumerated %d mu-trees, %d tau-trees\n",
  length(muTrees),
  length(tauTrees)
))

# ---- cell sufficient statistics ----

nCz <- matrix(0, K, 2L)
syCz <- matrix(0, K, 2L)
for (i in seq_len(n)) {
  zg <- if (z[i] != 0) 2L else 1L
  nCz[cell[i], zg] <- nCz[cell[i], zg] + 1
  syCz[cell[i], zg] <- syCz[cell[i], zg] + yScaled[i]
}
syy <- sum(yScaled^2)

# ---- sigma quadrature grid and its log prior density ----

# the posterior of sigma lies within these multiples of s in every mode, and the
# step is under one of its standard deviations, where the midpoint rule is exact
# to rounding
nSigma <- 30L
sigmaGrid <- s * (0.06 + (seq_len(nSigma) - 0.5) * 0.14 / nSigma)
logSigmaPrior <- -(sigDf / 2 + 1) *
  log(sigmaGrid^2) -
  sigDf * lambda / (2 * sigmaGrid^2) +
  log(2 * sigmaGrid)

# ---- exact posterior over the enumerated joint space ----

# One pair of trees at many nodes at once: glue holds the columns a, b0 and b1,
# and sigma is a number or has one value a row of glue. Given a node the leaves
# are jointly Gaussian; returned are the log of their marginal likelihood times
# the trees' prior, up to a constant, and each cell's mu and tau, a column a
# cell: their conditional means, or with draw a draw of the leaves.
leafBlock <- function(muTree, tauTree, glue, sigma, draw = FALSE) {
  pmu <- muP[muTree]
  k <- pmu + tauP[tauTree]
  muLeaf <- muAssign[[muTree]]
  tauLeaf <- pmu + tauAssign[[tauTree]]
  priorPrec <- rep(c(priorPrecMu, priorPrecTau), c(pmu, k - pmu))
  # the lower triangle of the precision and its Cholesky factor, over the nodes
  at <- matrix(seq_len(k * k), k)
  chol <- lapply(as.vector(diag(priorPrec, k)), rep, nrow(glue))
  z <- rep(list(numeric(nrow(glue))), k)
  for (c in seq_len(K)) {
    l <- muLeaf[c]
    m <- tauLeaf[c]
    for (zg in 1:2) {
      b <- glue[, 1L + zg]
      w <- nCz[c, zg] / sigma^2
      sy <- syCz[c, zg] / sigma^2
      chol[[at[l, l]]] <- chol[[at[l, l]]] + glue[, 1L]^2 * w
      chol[[at[m, m]]] <- chol[[at[m, m]]] + b^2 * w
      chol[[at[m, l]]] <- chol[[at[m, l]]] + glue[, 1L] * b * w
      z[[l]] <- z[[l]] + glue[, 1L] * sy
      z[[m]] <- z[[m]] + b * sy
    }
  }
  logWeight <- muTrees[[muTree]]$logPrior +
    tauTrees[[tauTree]]$logPrior +
    0.5 * sum(log(priorPrec)) -
    0.5 * syy / sigma^2 -
    n * log(sigma)
  for (j in seq_len(k)) {
    for (q in seq_len(j - 1L)) {
      for (i in j:k) {
        chol[[at[i, j]]] <- chol[[at[i, j]]] -
          chol[[at[i, q]]] * chol[[at[j, q]]]
      }
      z[[j]] <- z[[j]] - chol[[at[j, q]]] * z[[q]]
    }
    chol[[at[j, j]]] <- sqrt(chol[[at[j, j]]])
    for (i in j + seq_len(k - j)) {
      chol[[at[i, j]]] <- chol[[at[i, j]]] / chol[[at[j, j]]]
    }
    z[[j]] <- z[[j]] / chol[[at[j, j]]]
    logWeight <- logWeight - log(chol[[at[j, j]]]) + 0.5 * z[[j]]^2
  }
  for (j in rev(seq_len(k))) {
    if (draw) {
      z[[j]] <- z[[j]] + rnorm(nrow(glue))
    }
    for (q in j + seq_len(k - j)) {
      z[[j]] <- z[[j]] - chol[[at[q, j]]] * z[[q]]
    }
    z[[j]] <- z[[j]] / chol[[at[j, j]]]
  }
  leaves <- matrix(unlist(z), ncol = k)
  list(
    logWeight = logWeight,
    mu = leaves[, muLeaf, drop = FALSE],
    tau = leaves[, tauLeaf, drop = FALSE]
  )
}

# glueGrid columns: a, b0, b1, logPrior. The posterior means of what the modes
# compare, and the weight of every glue row at every sigma.
exactBCF <- function(glueGrid) {
  glue <- glueGrid[, 1:3, drop = FALSE]
  top <- -Inf
  weights <- matrix(0, nrow(glue), nSigma)
  total <- 0
  for (si in seq_len(nSigma)) {
    for (mt in seq_along(muTrees)) {
      for (tt in seq_along(tauTrees)) {
        block <- leafBlock(mt, tt, glue, sigmaGrid[si])
        logW <- block$logWeight + glueGrid[, 4L] + logSigmaPrior[si]
        # a weight is held relative to the largest yet seen
        if (max(logW) > top) {
          weights <- weights * exp(top - max(logW))
          total <- total * exp(top - max(logW))
          top <- max(logW)
        }
        w <- exp(logW - top)
        weights[, si] <- weights[, si] + w
        total <- total +
          colSums(w * statistics(glue, block$mu, block$tau))
      }
    }
  }
  list(means = total / sum(weights), weights = weights)
}

# What the modes compare, from the glue and each cell's mu and tau, a row a node
# or a draw: a column a cell for each quantity, and one for the last. Given the
# glue each is linear in the leaves, so their conditional means may stand for
# them. (b, tau) and (-b, -tau) are one model, so tau is read where b1 > b0.
quantities <- c(
  "mu",
  "sign(b1-b0) tau",
  "a mu",
  "(b1-b0) tau",
  "a mu + b0 tau",
  "a mu + b1 tau",
  "b0^2 + b1^2"
)
quantityOf <- rep(quantities, c(rep(K, 6L), 1L))
statistics <- function(glue, mu, tau) {
  aMu <- glue[, 1L] * mu
  difference <- glue[, 3L] - glue[, 2L]
  cbind(
    mu,
    sign(difference) * tau,
    aMu,
    difference * tau,
    aMu + glue[, 2L] * tau,
    aMu + glue[, 3L] * tau,
    glue[, 2L]^2 + glue[, 3L]^2
  )
}

# ---- sampler collection ----

repObs <- vapply(seq_len(K), function(c) which(cell == c)[1L], integer(1L))

createSampler <- function(updateA, updateB, ...) {
  dbarts(
    x,
    y,
    control = dbartsControl(n.threads = 1L, updateState = FALSE, ...),
    sigest = sigEst,
    power = muPower,
    base = muBase,
    forests = list(
      forest(
        sd = sdControl * sdY,
        amplitude = if (updateA) student(1) else fixed()
      ),
      forest(
        basis = ~ factor(z),
        n.trees = 1L,
        base = tauBase,
        power = tauPower,
        sd = sdModerate * sdY,
        amplitude = if (updateB) NULL else fixed()
      )
    ),
    n.trees = 1L,
    n.cuts = K - 1L
  )
}

# The quantities at a sampler's last draw, a row a chain. The engine holds a
# drawn b over 0.674 and its trees times 0.674; bScale takes both back
readStatistics <- function(sampler, bScale = 1) {
  fits <- lapply(1:2, function(f) {
    t(sampler$getForestFits(f)[repObs, , drop = FALSE])
  })
  glue <- t(sampler$getForestAmplitudes())
  glue[, 2:3] <- glue[, 2:3] * bScale
  statistics(glue, fits[[1L]], fits[[2L]] / bScale)
}

samplerFit <- function(seed, updateA) {
  set.seed(seed)
  sampler <- createSampler(updateA, FALSE, n.chains = 1L)
  sampler$run(nburn, 1L)
  total <- 0
  for (d in seq_len(ndLight)) {
    sampler$run(0L, thinLight)
    total <- total + readStatistics(sampler)
  }
  total / ndLight
}

# ---- run the three modes ----

# prints each quantity's exact and sampled values, a value a cell, and the
# largest gap between them; TRUE where a gap is over the limit
reportMode <- function(name, compared, exact, sampled, gap, limit, unit) {
  cat(sprintf("mode %s\n", name))
  for (quantity in compared) {
    columns <- quantityOf == quantity
    cat(sprintf(
      "  E[%s]: exact %s | sampler %s (%s %.4f)\n",
      quantity,
      paste(sprintf("%+.4f", exact[columns]), collapse = " "),
      paste(sprintf("%+.4f", sampled[columns]), collapse = " "),
      unit,
      max(gap[columns])
    ))
  }
  failed <- !all(gap[quantityOf %in% compared] <= limit)
  if (failed) {
    cat("  <- FAIL\n")
  }
  failed
}

# modes 1 and 2a: averages over long chains, held to a tolerance
checkByAverage <- function(name, compared, updateA, glueGrid) {
  leafScales(heldA = !updateA, heldB = TRUE)
  exact <- exactBCF(glueGrid)$means
  fits <- vapply(
    seq_len(nSeeds),
    function(seed) samplerFit(seed, updateA)[1L, ],
    exact
  )
  sampled <- rowMeans(fits)
  reportMode(
    name,
    compared,
    exact,
    sampled,
    abs(sampled - exact),
    tolerance,
    "gap"
  )
}

anyFailure <- FALSE

# mode 1: glue fixed at (1, 0, 1)
anyFailure <- checkByAverage(
  "1 (fixed glue)",
  c("mu", "sign(b1-b0) tau"),
  FALSE,
  cbind(1, 0, 1, 0)
) ||
  anyFailure

# mode 2a: a free ~ Cauchy(0, aPriorScale); b fixed at (0, 1)
aGrid <- seq(-6, 6, length.out = aN)
anyFailure <- checkByAverage(
  "2a (a free)",
  c("a mu", "sign(b1-b0) tau"),
  TRUE,
  cbind(aGrid, 0, 1, dcauchy(aGrid, 0, aPriorScale, log = TRUE))
) ||
  anyFailure

# mode 2b: b0/b1 free ~ N(0, bVar); a fixed at 1. The grid is polar, over half a
# turn: (b0, b1, tau) and (-b0, -b1, -tau) have one posterior density and one
# value of every quantity.
nAngles <- 140L
nRadii <- 60L
polar <- expand.grid(
  angle = (seq_len(nAngles) - 0.5) * pi / nAngles,
  radius = (seq_len(nRadii) - 0.5) * 5 / nRadii
)
glue2b <- cbind(
  1,
  polar$radius * cos(polar$angle),
  polar$radius * sin(polar$angle),
  log(polar$radius) - polar$radius^2 / (2 * bVar)
)

# Independent draws of the exact posterior: a node by its weight, given it a
# pair of trees by theirs, and given both the leaves.
drawExact <- function(numDraws, exact, glueGrid) {
  node <- arrayInd(
    sample.int(length(exact$weights), numDraws, TRUE, exact$weights),
    dim(exact$weights)
  )
  draws <- list(
    glue = glueGrid[node[, 1L], 1:3, drop = FALSE],
    sigma = sigmaGrid[node[, 2L]],
    mu = matrix(0, numDraws, K),
    tau = matrix(0, numDraws, K)
  )
  pairs <- expand.grid(mu = seq_along(muTrees), tau = seq_along(tauTrees))
  logWeight <- mapply(
    function(mt, tt) leafBlock(mt, tt, draws$glue, draws$sigma)$logWeight,
    pairs$mu,
    pairs$tau
  )
  # the largest of the log weights plus Gumbel draws is a draw by weight
  pair <- max.col(
    logWeight - log(-log(runif(length(logWeight)))),
    ties.method = "first"
  )
  draws$muTree <- pairs$mu[pair]
  draws$tauTree <- pairs$tau[pair]
  for (p in unique(pair)) {
    at <- which(pair == p)
    block <- leafBlock(
      pairs$mu[p],
      pairs$tau[p],
      draws$glue[at, , drop = FALSE],
      draws$sigma[at],
      draw = TRUE
    )
    draws$mu[at, ] <- block$mu
    draws$tau[at, ] <- block$tau
  }
  draws
}

# A sampler whose chains each stand at one of the draws
samplerAt <- function(draws, bScale, ...) {
  numChains <- length(draws$sigma)
  sampler <- createSampler(FALSE, TRUE, n.chains = numChains, ...)
  sampler$storeState()
  state <- sampler$state
  installTree <- function(state, chain, forest, tree, cellValues) {
    isLeaf <- tree$splits == 0L
    values <- numeric(length(isLeaf))
    values[!isLeaf] <- cuts[tree$splits]
    values[isLeaf] <- cellValues[vapply(tree$leaves, `[`, 0L, 1L)]
    withTree(
      state,
      ifelse(isLeaf, -1L, 1L),
      values,
      chain = chain,
      forest = forest
    )
  }
  for (c in seq_len(numChains)) {
    state <- installTree(
      state,
      c,
      1L,
      muTrees[[draws$muTree[c]]],
      draws$mu[c, ]
    )
    state <- installTree(
      state,
      c,
      2L,
      tauTrees[[draws$tauTree[c]]],
      draws$tau[c, ] * bScale
    )
    state[[c]]$sigma <- draws$sigma[c]
    state[[c]]$glue[5:6] <- draws$glue[c, 2:3] / bScale
  }
  sampler$setState(state)
  # the fits and coefficients are as drawn; sigma is not checked
  stopifnot(isTRUE(all.equal(
    readStatistics(sampler, bScale),
    statistics(draws$glue, draws$mu, draws$tau),
    tolerance = 1e-10,
    check.attributes = FALSE
  )))
  sampler
}

bScale <- 0.674
leafScales(heldA = TRUE, heldB = FALSE)
exact2b <- exactBCF(glue2b)
set.seed(1L)
starts2b <- drawExact(nChains2b, exact2b, glue2b)
sampler2b <- samplerAt(starts2b, bScale, n.thin = nSweeps2b)
invisible(sampler2b$run(0L, 1L))
means2b <- colMeans(readStatistics(sampler2b, bScale))
# a coefficient that is never drawn keeps its start, and with it every mean
ends2b <- t(sampler2b$getForestAmplitudes())[, 2:3] * bScale
if (any(abs(ends2b - starts2b$glue[, 2:3]) < 1e-10)) {
  cat("mode 2b: a coefficient did not move from its start  <- FAIL\n")
  anyFailure <- TRUE
}
# The standard deviations are the posterior's, not the chains' own: where a
# coefficient runs off, the chains' spread would grow with the gap and hide it
pool2b <- drawExact(50000L, exact2b, glue2b)
sd2b <- apply(statistics(pool2b$glue, pool2b$mu, pool2b$tau), 2L, sd)
anyFailure <- reportMode(
  "2b (b free)",
  setdiff(quantities, "a mu"), # a is 1
  exact2b$means,
  means2b,
  abs(means2b - exact2b$means) / (sd2b / sqrt(nChains2b)),
  zLimit,
  "largest |z|"
) ||
  anyFailure

if (anyFailure) {
  quit(status = 1L)
}
cat("OK: BCF sampler matches the exact posterior\n")
