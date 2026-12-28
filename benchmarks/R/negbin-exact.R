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
#   sum w_i [lgamma(y_i + r) - lgamma(r) - lgamma(y_i + 1) + y_i (m + o_i)
#     + r log r - (y_i + r) log(r + exp(m + o_i))],
# so the reference is omega-FREE. It integrates over m on a grid centered on
# c and, where r is drawn, over 400 log-spaced values of r. Agreement therefore
# validates the PG mean augmentation, the r step given the means, AND their
# composition into the sweep (an invalid scan shifts the stationary
# distribution, which this gate can see).
#
# Two details keep the target the sampler's ACTUAL posterior:
#   - r's prior is the shipped one (NBShapePrior), inverse gamma(0.4, 0.3) cut at
#     a million;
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
#   - r drawn, on Poisson counts, whose posterior runs up the prior's tail to
#     where it is cut;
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
# The single-tree fits below run swap at 0.1 rather than the shipped zero:
# swap is the only proposal that rotates a child's rule up the tree, and with
# one tree the change move cannot re-root once the splits beneath the root
# depend on the root's own variable, so nothing else crosses between
# rootings. The kernel's correctness at the shipped mixture is the balance
# gates' job, not this one's.
#
# Usage: Rscript negbin-exact.R [quick]

suppressPackageStartupMessages(library(dbarts))

args <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

ndpost <- if (quick) 12000L else 30000L
nburn <- 4000L
nSeeds <- 2L
tolMean <- if (quick) 0.12 else 0.07 # mean counts exp(m) per cell
tolShape <- if (quick) 0.045 else 0.025 # r's distribution function

# ---- shipped constants (docs/design/negative-binomial.md sections 1, 3) ----

k <- 2
numTrees <- 1L
nodeScale <- 3 # nbinom's log-mean anchor
tau <- nodeScale / (k * sqrt(numTrees)) # leaf-prior sd
power <- 2.0
base <- 0.95
shapeConcentration <- 0.4 # NBShapePrior
shapeScale <- 0.3
largestShape <- 1e6

# the values of r the reference sums over: cells even in log r, each taking the
# prior's mass between its edges, that of 1 / r under a gamma; the
# prior holds next to nothing under 1e-3
numShapes <- 400L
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

arm <- function(
  name,
  y,
  shape = NULL,
  offset = rep(0, n),
  weights = rep(1, n)
) {
  list(name = name, y = y, shape = shape, offset = offset, weights = weights)
}
arms <- list(
  arm("r drawn, counts of size 5, exposure offset", y, offset = exposure),
  arm("r drawn, counts of size 0.4, exposure offset", yLow, offset = exposure),
  arm(
    "r drawn, rows of count 1 to 3",
    yLow,
    weights = rep(c(1, 2, 3, 1, 2), length.out = n)
  ),
  arm("r drawn, Poisson counts", yPoisson),
  arm("r held at 5", y, shape = 5),
  arm("r held at 0.6", yLow, shape = 0.6),
  arm(
    "r held at 5, rows out by weights at creation",
    ifelse(rowsIn, y, y + 30),
    shape = 5,
    weights = as.double(rowsIn)
  )
)

shiftOf <- function(arm, weights = arm$weights) {
  log(max(sum(weights * arm$y), 0.5) / sum(weights * exp(arm$offset)))
}

# ---- exact posterior by structure enumeration + nested quadrature ----

# tree prior: a single binary predictor exhausts its one cut, so a split's
# children are forced leaves - root has prior 1 - base, split has prior base
priorRoot <- 1 - base
priorSplit <- base

# An arm's exact mean counts of the two cells and, where r is drawn, its
# distribution function at the upper edges of the cells of r; under the center
# shift.
exactArm <- function(arm, shift = shiftOf(arm)) {
  mGrid <- shift + seq(-10, 10, by = 0.01)
  wM <- dnorm(mGrid, shift, tau) * (mGrid[2L] - mGrid[1L])
  # over the rows of a leaf: the marginal likelihood at r, and that times the
  # posterior mean of exp(m)
  leafIntegral <- function(rows, r) {
    loglik <- numeric(length(mGrid))
    for (i in rows) {
      eta <- mGrid + arm$offset[i]
      loglik <- loglik +
        arm$weights[i] *
          (lgamma(arm$y[i] + r) -
            lgamma(r) -
            lgamma(arm$y[i] + 1) +
            arm$y[i] * eta +
            r * log(r) -
            (arm$y[i] + r) * log(r + exp(eta)))
    }
    mass <- wM * exp(loglik)
    c(sum(mass), sum(mass * exp(mGrid)))
  }
  isIn <- arm$weights > 0
  rowsA <- which(cell == 0L & isIn)
  rowsB <- which(cell == 1L & isIn)
  held <- !is.null(arm$shape)
  # per value of r: the mass, and the masses times the two mean counts
  terms <- vapply(
    if (held) arm$shape else shapes,
    function(r) {
      root <- leafIntegral(c(rowsA, rowsB), r)
      a <- leafIntegral(rowsA, r)
      b <- leafIntegral(rowsB, r)
      priorRoot *
        root[c(1L, 2L, 2L)] +
        priorSplit * c(a[1L] * b[1L], a[2L] * b[1L], a[1L] * b[2L])
    },
    numeric(3L)
  )
  if (!held) {
    terms <- terms * rep(shapeMass, each = 3L)
  }
  total <- sum(terms[1L, ])
  list(
    means = rowSums(terms[-1L, , drop = FALSE]) / total,
    shapeCdf = if (!held) cumsum(terms[1L, ]) / total
  )
}

# ---- sampler fits: single tree, per-draw r and mean counts from the state ----

fitArm <- function(arm, seed) {
  set.seed(seed)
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

  isIn <- arm$weights > 0
  rows <- c(which(cell == 0L & isIn)[1L], which(cell == 1L & isIn)[1L])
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
