#!/usr/bin/env Rscript

# Exact-posterior gate for the bartcore negative-binomial sampler
# (docs/design/negative-binomial.md section 6). Single tree, small n over one
# binary categorical predictor (two cells): the tree space is exactly two
# structures - a shared root leaf, or a split into one leaf per cell - so the
# posterior is a closed-form quadrature.
#
# The forest models the log mean: a cell's log mean (offset aside) is
# m = leaf + c, with c = log(max(sum w y, 1/2) / sum w exp(o)) the data
# transform, so m ~ N(c, tau^2) a priori, tau = A / (k sqrt(numTrees)). The
# negative-binomial likelihood is CLOSED FORM in (m, r) - the Polya-Gamma
# augmentation omega integrates out: over rows of count w_i,
#   sum w_i [sum_{j < y_i} log(1 + j / r) - lgamma(y_i + 1) + y_i (m + o_i)
#     - (y_i + r) log(1 + exp(m + o_i) / r)],
# so the reference is omega-FREE. It integrates over m on a grid centered on
# c and, where r is drawn, over 800 log-spaced values of r. Agreement therefore
# validates the PG mean augmentation, the r step given the means, AND their
# composition into the sweep (an invalid scan shifts the stationary
# distribution, which this gate can see).
#
# Two details keep the target the sampler's ACTUAL posterior:
#   - r's prior is the shipped one (NBShapePrior), inverse gamma(0.4, 0.3) cut at
#     1e15;
#   - each structure's posterior weight is its tree prior TIMES its computed
#     marginal, renormalized over the two structures. The two cells share r, so
#     under the split they are conditionally independent given r: a per-r sum
#     nesting an inner per-cell m quadrature.
#
# The arms, each gated on the mean counts exp(m) and, where r is drawn, on r's
# distribution function:
#   - r drawn, on counts of size 5 and on counts of size 0.4, whose posterior
#     lies below 1, under a two-level exposure offset (o in {0, log 2} within
#     each cell, so the anchor's offset, c and log r terms are all exercised);
#   - r drawn, rows standing for 1 to 3 rows each (whole-number weights);
#   - r drawn, on Poisson counts, whose posterior runs up the prior's tail;
#   - r held, at 5 and at 0.6;
#   - r held, rows left out by 0/1 weights at creation: 4 rows in of 25 a cell,
#     the rows out 30 higher. The likelihood is over the rows in and so is the
#     center c, the count fit's analog of a range, so the exact reference takes
#     both from them; the same reference with c over every row is another
#     distribution, and the arm requires the fit to miss it.
# The engine's c is read from the sampler and checked against the formula first.
# r is read from the engine's state after each sweep, so the run is driven one
# kept sample at a time; the gated mean is exp(train - offset) at one row of
# each cell.
#
# Tolerances bound sampler MC plus quadrature error; never widen one to pass.
#
# The large arms. A row whose y + r reaches a least total takes gamma latents, and
# the draws of the trees given them are one block, kept or refused by a ratio. A
# refusal is rare at the shipped settings, so these arms have every row take them
# by a table of normals made worse until 4 to 9 blocks in 10 are refused
# (setGammaRowTestSettings), which leaves the distribution what it was:
#   - the seven arms above, their r and counts the smallest such rows can have;
#   - r drawn, on counts of size 5 and a mean near 500, and r held at 1e6, on
#     counts of a mean near 20: the latents' centers far from the counts, and rows
#     with next to no failures' worth of information. Both by the shipped table
#     too;
#   - r held at 1e18 and at 1e300, on the same counts: the reference is the
#     Poisson's to the last digits, and the counts are far below r's rounding;
#   - r drawn, the least total amid the rows' y + r, so that r carries rows to and
#     from Polya-Gamma latents.
# They are judged by the mean of each cell's log mean m, and where r is drawn by
# its distribution function at its exact 10, 50 and 90 percent points, each a z
# against batch means, failing above 4: a mean count's tolerance is too wide at
# counts of 1.5 and out of reach at 500. The held arm at 0.6 runs until its error
# is 0.004 posterior sds, since a latent whose side (up or down) is chosen by the
# direction of the sweep moves m there by 0.09 to 0.20 of them, and one chosen by
# the last refusal by 0.02 to 0.06.
#
# The single-tree fits below run swap at 0.1 rather than the shipped zero:
# swap is the only proposal that rotates a child's rule up the tree, and with
# one tree the change move cannot re-root once the splits beneath the root
# depend on the root's own variable, so nothing else crosses between
# rootings. The kernel's correctness at the shipped mixture is the balance
# gates' job, not this one's.
#
# Usage: Rscript negbin-exact.R [quick] [large]
# large runs the large arms in place of the seven.

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args
large <- "large" %in% args

ndpost <- if (quick) 12000L else 30000L
nburn <- 4000L
nSeeds <- 2L
tolMean <- if (quick) 0.12 else 0.07 # mean counts exp(m) per cell
tolShape <- if (quick) 0.045 else 0.025 # r's distribution function
largeDraws <- if (quick) 200000L else 1000000L # the large arms' kept draws
zBound <- 4

# ---- shipped constants (docs/design/negative-binomial.md sections 1, 3) ----

k <- 2
numTrees <- 1L
nodeScale <- 3 # nbinom's log-mean anchor
tau <- nodeScale / (k * sqrt(numTrees)) # leaf-prior sd
power <- 2.0
base <- 0.95
shapeConcentration <- 0.4 # NBShapePrior
shapeScale <- 0.3
largestShape <- 1e15

# the values of r the reference sums over: cells even in log r, each taking the
# prior's mass between its edges, that of 1 / r under a gamma; the
# prior holds next to nothing under 1e-3
numShapes <- if (large) 3200L else 800L
shapeEdges <- exp(seq(
  log(1e-3),
  log(largestShape),
  length.out = numShapes + 1L
))
shapes <- sqrt(shapeEdges[-1L] * shapeEdges[-(numShapes + 1L)])
shapeMass <- diff(pgamma(
  shapeScale / shapeEdges,
  shapeConcentration,
  lower.tail = FALSE
))

# ---- fixed data: two cells, deliberately different means, small counts ----

set.seed(20260718L)
nPerCell <- 25L
cell <- rep(0:1, each = nPerCell)
drawCounts <- function(size) {
  as.double(c(
    rnbinom(nPerCell, size = size, mu = 1.5),
    rnbinom(nPerCell, size = size, mu = 4.0)
  ))
}
y <- drawCounts(5)
yLow <- drawCounts(0.4)
yPoisson <- drawCounts(Inf)
n <- length(y)
# an exposure alternating 1 and 2 within each cell
exposure <- rep(c(0, log(2)), length.out = n)
# the masked arm: rows in are the first nIn of each cell, the others 30 higher
nIn <- 4L
rowsIn <- rep(seq_len(nPerCell) <= nIn, 2L)

# leastTotal and excess are setGammaRowTestSettings()', of a large arm alone
arm <- function(
  name,
  y,
  shape = NULL,
  offset = rep(0, n),
  weights = rep(1, n),
  leastTotal = 1,
  excess = 0.4,
  draws = largeDraws
) {
  list(
    name = name,
    y = y,
    shape = shape,
    offset = offset,
    weights = weights,
    leastTotal = leastTotal,
    excess = excess,
    draws = draws
  )
}
arms <- list(
  arm("r drawn, counts of size 5, exposure offset", y, offset = exposure),
  arm(
    "r drawn, counts of size 0.4, exposure offset",
    yLow,
    offset = exposure,
    excess = 1
  ),
  arm(
    "r drawn, rows of count 1 to 3",
    yLow,
    weights = rep(c(1, 2, 3, 1, 2), length.out = n),
    excess = 0.7
  ),
  arm("r drawn, Poisson counts", yPoisson),
  arm("r held at 5", y, shape = 5),
  arm("r held at 0.6", yLow, shape = 0.6, excess = 0.7),
  arm(
    "r held at 5, rows out by weights at creation",
    ifelse(rowsIn, y, y + 30),
    shape = 5,
    weights = as.double(rowsIn),
    excess = 0.8
  )
)

if (large) {
  arms[[6L]]$draws <- 5L * largeDraws
  manyCounts <- as.double(c(
    rnbinom(nPerCell, size = 5, mu = 400),
    rnbinom(nPerCell, size = 5, mu = 600)
  ))
  someCounts <- as.double(c(rpois(nPerCell, 18), rpois(nPerCell, 22)))
  arms <- c(
    arms,
    list(
      arm("r drawn, counts of size 5 and mean 500", manyCounts, excess = 0.3),
      arm(
        "r drawn, counts of size 5 and mean 500, shipped table",
        manyCounts,
        excess = 0
      ),
      arm(
        "r held at 1e6, counts of mean 20",
        someCounts,
        shape = 1e6,
        excess = 0.3
      ),
      arm(
        "r held at 1e6, counts of mean 20, shipped table",
        someCounts,
        shape = 1e6,
        excess = 0
      ),
      arm(
        "r held at 1e18, counts of mean 20",
        someCounts,
        shape = 1e18,
        excess = 0.3
      ),
      arm(
        "r held at 1e300, counts of mean 20",
        someCounts,
        shape = 1e300,
        excess = 0.3
      ),
      arm("r drawn, the least total amid the rows'", y, leastTotal = 8)
    )
  )
}

shiftOf <- function(arm, weights = arm$weights) {
  log(max(sum(weights * arm$y), 0.5) / sum(weights * exp(arm$offset)))
}

# ---- exact posterior by structure enumeration + nested quadrature ----

# tree prior: a single binary predictor exhausts its one cut, so a split's
# children are forced leaves - root has prior 1 - base, split has prior base
priorRoot <- 1 - base
priorSplit <- base

# An arm's exact mean counts and mean log means of the two cells and, where r is
# drawn, its distribution function at the upper edges of the cells of r; under the
# center shift.
exactArm <- function(arm, shift = shiftOf(arm)) {
  mGrid <- shift + seq(-10, 10, by = 0.01)
  wM <- dnorm(mGrid, shift, tau) * (mGrid[2L] - mGrid[1L])
  # a part of each row's log-likelihood free of m and r, left out of it to keep
  # large counts from underflow
  levels <- dnbinom(arm$y, size = 5, mu = pmax(arm$y, 0.5), log = TRUE)
  # over the rows of a leaf: the marginal likelihood at r, and that times the
  # posterior means of exp(m) and of m
  leafIntegral <- function(rows, r) {
    loglik <- numeric(length(mGrid))
    for (i in rows) {
      eta <- mGrid + arm$offset[i]
      loglik <- loglik +
        arm$weights[i] *
          (sum(log1p((seq_len(arm$y[i]) - 1) / r)) -
            lgamma(arm$y[i] + 1) +
            arm$y[i] * eta -
            (arm$y[i] + r) * log1p(exp(eta) / r) -
            levels[i])
    }
    mass <- wM * exp(loglik)
    c(sum(mass), sum(mass * exp(mGrid)), sum(mass * mGrid))
  }
  isIn <- arm$weights > 0
  rowsA <- which(cell == 0L & isIn)
  rowsB <- which(cell == 1L & isIn)
  held <- !is.null(arm$shape)
  # per value of r: the mass, and the masses times the two mean counts and the
  # two mean log means
  terms <- vapply(
    if (held) arm$shape else shapes,
    function(r) {
      root <- leafIntegral(c(rowsA, rowsB), r)
      a <- leafIntegral(rowsA, r)
      b <- leafIntegral(rowsB, r)
      priorRoot *
        root[c(1L, 2L, 2L, 3L, 3L)] +
        priorSplit *
          c(
            a[1L] * b[1L],
            a[2L] * b[1L],
            a[1L] * b[2L],
            a[3L] * b[1L],
            a[1L] * b[3L]
          )
    },
    numeric(5L)
  )
  if (!held) {
    terms <- terms * rep(shapeMass, each = 5L)
  }
  total <- sum(terms[1L, ])
  list(
    means = rowSums(terms[2:3, , drop = FALSE]) / total,
    logMeans = rowSums(terms[4:5, , drop = FALSE]) / total,
    shapeCdf = if (!held) cumsum(terms[1L, ]) / total
  )
}

# ---- sampler fits: single tree, per-draw r and mean counts from the state ----

makeSampler <- function(arm) {
  control <- dbartsControl(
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
  sampler <- dbarts(
    data.frame(x1 = factor(cell)), # the cell predictor, categorical
    arm$y,
    offset = arm$offset,
    weights = if (any(arm$weights != 1)) arm$weights,
    family = nbinom(shape = arm$shape),
    control = control,
    power = power,
    base = base,
    leaf.prior = normal(k),
    verbose = FALSE,
    n.trees = numTrees
  )
  shiftGap <- abs(sampler$getLeafPrior()$response.shift - shiftOf(arm))
  if (!(shiftGap <= 1e-12)) {
    cat(sprintf(
      "engine log-mean shift off the formula by %g <- FAIL\n",
      shiftGap
    ))
    quit(status = 1L)
  }
  sampler
}
# a row of each cell
rowsOf <- function(arm) {
  isIn <- arm$weights > 0
  c(which(cell == 0L & isIn)[1L], which(cell == 1L & isIn)[1L])
}

fitArm <- function(arm, seed) {
  set.seed(seed)
  sampler <- makeSampler(arm)
  rows <- rowsOf(arm)
  means <- c(0, 0)
  drawn <- numeric(ndpost)
  for (s in seq_len(ndpost)) {
    r <- sampler$run(if (s == 1L) nburn else 0L, 1L)
    drawn[s] <- sampler$getShape()
    means <- means + exp(r$train[rows, 1L] - arm$offset[rows])
  }
  list(
    means = means / ndpost,
    shapeCdf = if (is.null(arm$shape)) ecdf(drawn)(shapeEdges[-1L])
  )
}

# ---- the large arms ----

batchMeanSE <- function(v, numBatches = 100L) {
  batches <- colMeans(matrix(v, ncol = numBatches))
  sd(batches) / sqrt(numBatches)
}

# prints an arm's z against its exact posterior and returns whether it failed
checkLarge <- function(arm) {
  set.seed(1L)
  sampler <- makeSampler(arm)
  dbarts:::setGammaRowTestSettings(
    sampler,
    leastTotal = arm$leastTotal,
    excess = arm$excess
  )
  rows <- rowsOf(arm)
  invisible(sampler$run(nburn, 1L))
  numPerRun <- 20000L
  blocks <- lapply(seq_len(arm$draws / numPerRun), function(b) {
    run <- sampler$run(0L, numPerRun)
    list(
      logMeans = run$train[rows, ] - arm$offset[rows],
      shape = as.vector(run$shape)
    )
  })
  logMeans <- do.call(cbind, lapply(blocks, `[[`, "logMeans"))
  exact <- exactArm(arm)

  names <- sprintf("log mean, cell %s", c("A", "B"))
  value <- rowMeans(logMeans)
  wanted <- exact$logMeans
  se <- apply(logMeans, 1L, batchMeanSE)
  sds <- apply(logMeans, 1L, sd)
  if (is.null(arm$shape)) {
    shape <- unlist(lapply(blocks, `[[`, "shape"))
    at <- vapply(
      c(0.1, 0.5, 0.9),
      function(p) which.max(exact$shapeCdf >= p),
      0L
    )
    below <- outer(shape, shapeEdges[-1L][at], `<=`)
    names <- c(names, sprintf("P(r <= %.3g)", shapeEdges[-1L][at]))
    value <- c(value, colMeans(below))
    wanted <- c(wanted, exact$shapeCdf[at])
    se <- c(se, apply(below, 2L, batchMeanSE))
    sds <- c(sds, sqrt(wanted[-(1:2)] * (1 - wanted[-(1:2)])))
  }
  z <- (value - wanted) / se
  isOff <- !(abs(z) <= zBound)

  counts <- dbarts:::gammaBlockCounts(sampler)
  refused <- counts[, "refused"] / counts[, "blocks"]
  # the shipped table's are too few to ask for
  isFew <- arm$excess > 0 && !(refused > 0.4 && refused < 0.9)
  cat(sprintf(
    "--- %s: %.0e draws, %.3f of the blocks refused%s ---\n",
    arm$name,
    arm$draws,
    refused,
    if (isFew) " <- FAIL: not what the arm is for" else ""
  ))
  cat(
    sprintf(
      "  %-20s exact %9.5f  sampler %9.5f  se %.5f (%.3f sd)  z %+.1f%s\n",
      names,
      wanted,
      value,
      se,
      se / sds,
      z,
      ifelse(isOff, "  <- FAIL", "")
    ),
    sep = ""
  )
  isFew || any(isOff)
}

if (large) {
  cat("Negative-binomial exact-posterior gate, rows of large totals:\n")
  if (any(vapply(arms, checkLarge, NA))) {
    quit(status = 1L)
  }
  cat("\nOK: negative-binomial sampler matches the exact posterior\n")
  quit(status = 0L)
}

# ---- the comparison ----

failed <- FALSE
report <- function(what, gap, tolerance) {
  isOver <- !(gap <= tolerance)
  cat(sprintf(
    "  max %s gap %.4f (tol %.3f)%s\n",
    what,
    gap,
    tolerance,
    if (isOver) "  <- FAIL" else ""
  ))
  failed <<- failed || isOver
}

cat("Negative-binomial exact-posterior gate (single tree, two cells):\n")
for (arm in arms) {
  exact <- exactArm(arm)
  fits <- lapply(seq_len(nSeeds), function(seed) fitArm(arm, seed))
  fitted <- lapply(c(means = "means", shapeCdf = "shapeCdf"), function(part) {
    Reduce(`+`, lapply(fits, `[[`, part)) / nSeeds
  })
  cat(sprintf("--- %s ---\n", arm$name))
  cat(
    sprintf(
      "  mean count %s  exact %.4f  sampler %.4f\n",
      c("A", "B"),
      exact$means,
      fitted$means
    ),
    sep = ""
  )
  report("mean-count", max(abs(fitted$means - exact$means)), tolMean)
  if (is.null(arm$shape)) {
    tenths <- vapply(
      c(0.1, 0.5, 0.9),
      function(p) shapeEdges[-1L][which.max(exact$shapeCdf >= p)],
      0
    )
    cat(sprintf(
      "  r's exact 10, 50 and 90 percent points %s\n",
      paste(sprintf("%.3g", tenths), collapse = ", ")
    ))
    report(
      "distribution-of-r",
      max(abs(fitted$shapeCdf - exact$shapeCdf)),
      tolShape
    )
  }
  if (any(arm$weights == 0)) {
    everyRow <- exactArm(arm, shiftOf(arm, rep(1, n)))
    gap <- max(abs(fitted$means - everyRow$means))
    isClose <- !(gap > tolMean)
    cat(sprintf(
      "  gap to the reference centered on every row %.4f, which must exceed tol %.3f%s\n",
      gap,
      tolMean,
      if (isClose) "  <- FAIL" else ""
    ))
    failed <- failed || isClose
  }
}

if (failed) {
  quit(status = 1L)
}
cat("\nOK: negative-binomial sampler matches the exact posterior\n")
