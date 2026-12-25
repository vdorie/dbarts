# A draw the sampler has kept is the function that was drawn, and stays so:
# predict returns the same values before and after setData and before and
# after the response range is re-derived. A forest seeded from another fit
# takes its coefficients as stored, whatever standardization the donor
# records, which is not read, and the seeded sampler keeps its own. Every
# identity is read from the engine - predictions at new rows and at the
# training rows, live fits, a freshly stored state - on samplers of several
# trees and two chains.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261007L)
n <- 120L
x <- cbind(x1 = runif(n), x2 = rnorm(n))
y <- 2 * x[, 2L] + sin(4 * x[, 1L]) + rnorm(n, 0, 0.2)
x.new <- cbind(x1 = runif(40L, -0.2, 1.2), x2 = rnorm(40L, 0, 2))
# the same rows read on another scale of the leaf covariate
x.stretched <- x
x.stretched[, 2L] <- 3 * x[, 2L] + 5

control <- function(
  n.chains = 2L,
  keepTrees = TRUE,
  seed = 7L,
  n.samples = 5L,
  n.burn = 30L
) {
  dbartsControl(
    n.chains = n.chains,
    n.threads = 1L,
    n.samples = n.samples,
    n.burn = n.burn,
    keepTrees = keepTrees,
    updateState = FALSE,
    seed = seed
  )
}
# kept draws at rows the sampler never saw and at the ones it was fit to
keptDraws <- function(sampler) {
  drawn <- lapply(list(x.new, x), sampler$predict)
  if (is.list(drawn[[1L]])) {
    drawn <- unlist(drawn, recursive = FALSE)
  }
  drawn
}
worstGap <- function(a, b) {
  max(abs(unlist(a) - unlist(b)) / pmax(1, abs(unlist(a))))
}
liveFits <- function(sampler) {
  as.vector(sampler$getFitsWithoutOffset())
}
standardization <- function(sampler) {
  sampler$storeState()
  lapply(sampler$state, function(chain) {
    chain$forests[[1L]][c(
      "leaf.covariate.center",
      "leaf.covariate.scale",
      "leaf.lengthscales"
    )]
  })
}
liveTrees <- function(sampler) {
  sampler$storeState()
  lapply(sampler$state, function(chain) {
    chain$forests[[1L]][c("tree.vars", "tree.values", "tree.params")]
  })
}
# each chain's live leaf coefficients, as liveTrees records them
leafCoefficients <- function(trees) {
  lapply(trees, function(tree) {
    values <- readBin(tree$tree.values, "double", length(tree$tree.vars))
    list(intercepts = values[tree$tree.vars < 0L], slopes = tree$tree.params)
  })
}
# the same converted by the formula, from each chain's standardization to the
# next: slope s' / s, and the intercept gaining slope (m' - m) / s, a scale
# without spread (NA) read as the placeholder 1 it is divided by
byFormula <- function(trees, from, to) {
  Map(
    function(coefficients, f, t) {
      s <- if (is.na(f$leaf.covariate.scale)) 1 else f$leaf.covariate.scale
      s.to <- if (is.na(t$leaf.covariate.scale)) 1 else t$leaf.covariate.scale
      shift <- t$leaf.covariate.center - f$leaf.covariate.center
      list(
        intercepts = coefficients$intercepts + coefficients$slopes * shift / s,
        slopes = coefficients$slopes * s.to / s
      )
    },
    leafCoefficients(trees),
    from,
    to
  )
}
cutGrid <- function(sampler) {
  sampler$storeState()
  attr(sampler$state, "cutPoints")
}
# a data object on rows whose leaf column x2 holds one value, carrying a
# record that centers it there with no scale: a derivation over one value is
# refused, so such a column's numbers are a record's
onRecord <- function(rows, response = y) {
  data <- dbartsData(rows, response)
  data@standardization <- list(list(
    center = c(x2 = rows[[1L, 2L]]),
    scale = c(x2 = NA_real_)
  ))
  data
}

## --- 1. a leaf covariate without spread ------------------------------------
## Its scale is stored as NA beside a finite center (it was written as the
## placeholder 1 the engine divides by), and such a sampler restores, copies
## and reloads.
x.flat <- cbind(x1 = x[, 1L], x2 = 1000)
x.flat.new <- cbind(x1 = runif(20L), x2 = 1000 + rnorm(20L))
flat <- dbarts(
  onRecord(x.flat),
  control = control(),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
invisible(flat$run())
for (chain in standardization(flat)) {
  expect_identical(chain$leaf.covariate.center, 1000)
  expect_identical(chain$leaf.covariate.scale, NA_real_)
}
flat.kept <- flat$predict(x.flat.new)
expect_true(all(is.finite(flat.kept)))
# the covariate is divided by 1: moving it by one moves a draw by the sum of
# the slopes its rows reach, so two steps move it by twice one step
flat.step <- function(by) {
  shifted <- x.flat.new
  shifted[, 2L] <- shifted[, 2L] + by
  flat$predict(shifted) - flat.kept
}
expect_true(max(abs(flat.step(1))) > 1e-3)
expect_true(max(abs(flat.step(2) - 2 * flat.step(1))) < 1e-10)

flat.twin <- dbarts(
  onRecord(x.flat),
  control = control(seed = 8L),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
flat$storeState()
expect_true(flat.twin$setState(flat$state))
expect_identical(flat.twin$predict(x.flat.new), flat.kept)
expect_identical(standardization(flat.twin), standardization(flat))

flat.reloaded <- reloadOf(flat)
flat.copied <- flat$copy()
for (route in list(flat.copied, flat.reloaded)) {
  expect_identical(route$predict(x.flat.new), flat.kept)
  expect_identical(standardization(route), standardization(flat))
}
expect_equal(
  flat.copied$run(0L, 2L)$train,
  flat$run(0L, 2L)$train,
  tolerance = 1e-10
)
# the mark is the one value that is not a number a scale may hold
flat$storeState()
bad <- flat$state
bad[[2L]]$forests[[1L]]$leaf.covariate.scale <- 0
expect_error(flat$setState(bad), "not consistent with this sampler")
bad[[2L]]$forests[[1L]]$leaf.covariate.scale <- -1
expect_error(flat$setState(bad), "not consistent with this sampler")
bad[[2L]]$forests[[1L]]$leaf.covariate.scale <- Inf
expect_error(flat$setState(bad), "not consistent with this sampler")

# setData onto a covariate with spread: the live slopes and intercepts take
# the formula over the placeholder 1, so each leaf is the function of the raw
# covariate it was, now read where the rows spread; the kept draws are only
# replayed, and stay the functions they were
x.varying <- cbind(x1 = x[, 1L], x2 = rnorm(n, 1000, 300))
slopes <- function(sampler) {
  unlist(lapply(liveTrees(sampler), `[[`, "tree.params"))
}
flat.kept <- flat$predict(x.flat.new)
flat.function <- flat$predict(x.varying)[, 5L, ]
flat.trees <- liveTrees(flat)
flat.standardization <- standardization(flat)
flat.donor <- flat$copy()
expect_true(max(abs(slopes(flat))) > 1e-3)
flat$setData(dbartsData(x.varying, y))
for (chain in standardization(flat)) {
  expect_true(chain$leaf.covariate.scale > 100)
}
expect_true(
  worstGap(
    byFormula(flat.trees, flat.standardization, standardization(flat)),
    leafCoefficients(liveTrees(flat))
  ) <
    1e-10
)
expect_true(worstGap(flat.function, liveFits(flat)) < 1e-10)
expect_true(max(abs(flat$predict(x.flat.new) - flat.kept)) < 1e-10)
# and a warm start from such a donor into a sampler whose covariate varies:
# the coefficients go in as stored under the sampler's own standardization,
# which reads the covariate where the donor's did not, so the seeded fit is
# not the donor's function
varied <- dbarts(
  x.varying,
  y,
  control = control(keepTrees = FALSE, seed = 9L),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
varied.standardization <- standardization(varied)
varied$installTrees(flat.donor, samples = c(5L, 10L))
expect_identical(
  leafCoefficients(liveTrees(varied)),
  leafCoefficients(flat.trees)
)
expect_identical(standardization(varied), varied.standardization)
expect_true(worstGap(flat.function, liveFits(varied)) > 1e-3)

## --- 2. kept draws across setData -------------------------------------------
## The same raw points, replayed before and after a setData whose leaf
## covariate is 3 x + 5: a linear leaf's kept draws came back off by about 8.
for (n.chains in 1:2) {
  linear.fit <- dbarts(
    x,
    y,
    control = control(n.chains = n.chains),
    n.trees = 8L,
    leaf.prior = linear(columns = 2L)
  )
  invisible(linear.fit$run())
  before <- keptDraws(linear.fit)
  centers <- standardization(linear.fit)
  linear.fit$setData(dbartsData(x.stretched, y))
  expect_true(
    abs(
      standardization(linear.fit)[[n.chains]]$leaf.covariate.center -
        centers[[n.chains]]$leaf.covariate.center
    ) >
      4,
    info = n.chains
  )
  expect_true(diff(range(before[[1L]])) > 1, info = n.chains)
  expect_true(worstGap(before, keptDraws(linear.fit)) < 1e-12, info = n.chains)
  expect_true(all(is.finite(linear.fit$run(0L, 2L)$train)), info = n.chains)

  # a constant leaf beside it holds no coefficient to restate
  constant.fit <- dbarts(
    x,
    y,
    control = control(n.chains = n.chains),
    n.trees = 8L
  )
  invisible(constant.fit$run())
  before <- keptDraws(constant.fit)
  constant.fit$setData(dbartsData(x.stretched, y))
  expect_identical(keptDraws(constant.fit), before, info = n.chains)
}

# rows appended inside every column's range leave the cut grid alone, so the
# live fit on the rows that stayed is what it was (it moved by about 1)
x.more <- rbind(
  x,
  cbind(
    x1 = runif(40L, min(x[, 1L]), max(x[, 1L])),
    x2 = runif(40L, 1.2, max(x[, 2L]))
  )
)
y.more <- c(y, runif(40L, min(y), max(y)))
appended <- dbarts(
  x,
  y,
  control = control(keepTrees = FALSE),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
invisible(appended$run())
grid <- cutGrid(appended)
before <- matrix(liveFits(appended), n)
centers <- standardization(appended)
appended$setData(dbartsData(x.more, y.more))
expect_identical(cutGrid(appended), grid)
expect_true(
  abs(
    standardization(appended)[[2L]]$leaf.covariate.center -
      centers[[2L]]$leaf.covariate.center
  ) >
    0.2
)
after <- matrix(liveFits(appended), n + 40L)[seq_len(n), ]
expect_true(max(abs(after - before)) < 1e-12)

## --- 3. kept draws across a re-anchor ---------------------------------------
## setResponse, setOffset and setData with updateScale = TRUE return every
## kept draw in the new units: 3 f + 10 for a response of 3 y + 10.
y.moved <- 3 * y + 10
reanchored <- list(
  constant = function() dbarts(x, y, control = control(), n.trees = 8L),
  student = function() {
    dbarts(x, y, family = "student", control = control(), n.trees = 8L)
  },
  monotone = function() {
    dbarts(x, y, monotone = c(x2 = 1), control = control(), n.trees = 8L)
  },
  linear = function() {
    dbarts(
      x,
      y,
      leaf.prior = linear(columns = 2L),
      control = control(),
      n.trees = 8L
    )
  },
  variance = function() {
    dbarts(x, y, variance = ~x1, control = control(), n.trees = 8L)
  }
)
for (kind in names(reanchored)) {
  calls <- list(
    setResponse = function(sampler) {
      sampler$setResponse(y.moved, updateScale = TRUE)
    },
    setOffset = function(sampler) {
      sampler$setOffset(-5 + x[, 1L], updateScale = TRUE)
    },
    setData = function(sampler) {
      sampler$setData(dbartsData(x, y.moved), updateScale = TRUE)
    }
  )
  for (call in names(calls)) {
    info <- paste(kind, call)
    sampler <- reanchored[[kind]]()
    invisible(sampler$run())
    before <- keptDraws(sampler)
    live <- liveFits(sampler)
    calls[[call]](sampler)
    expect_true(worstGap(before, keptDraws(sampler)) < 1e-12, info = info)
    if (call != "setOffset") {
      # the live chain sits at the same internal values, as it always did
      expect_true(max(abs(liveFits(sampler) - (3 * live + 10))) < 1e-10, info)
    }
    expect_true(all(is.finite(sampler$run(0L, 2L)$train)), info = info)
  }
  # holding the range rewrites nothing, and a fresh data object holds it
  sampler <- reanchored[[kind]]()
  invisible(sampler$run())
  before <- keptDraws(sampler)
  sampler$setResponse(y.moved, updateScale = FALSE)
  expect_identical(keptDraws(sampler), before, info = kind)
  sampler$setData(dbartsData(x, y.moved))
  expect_identical(keptDraws(sampler), before, info = kind)
}

# a variance forest returns both channels, each held to the identity above
variance.fit <- reanchored$variance()
invisible(variance.fit$run())
expect_identical(names(variance.fit$predict(x.new)), c("mean", "variance"))
expect_identical(length(keptDraws(variance.fit)), 4L)

# aft: the range is that of the log times
time <- exp(y / 3)
status <- rbinom(n, 1L, 0.8)
aft.fit <- dbarts(
  x,
  cbind(time, status),
  family = "aft",
  control = control(),
  n.trees = 8L
)
invisible(aft.fit$run())
before <- keptDraws(aft.fit)
aft.fit$setResponse(
  dbarts:::dataResponse(aft.fit$data) + 0.5,
  updateScale = TRUE
)
expect_true(worstGap(before, keptDraws(aft.fit)) < 1e-12)

# nbinom: the shift is the log of the mean count
counts <- rpois(n, exp(0.5 * sin(4 * x[, 1L]) + 0.5 * x[, 2L] + 1))
count.fit <- dbarts(
  x,
  counts,
  family = "nbinom",
  control = control(),
  n.trees = 8L
)
invisible(count.fit$run())
before <- keptDraws(count.fit)
count.fit$setResponse(3L * counts, updateScale = TRUE)
expect_true(worstGap(before, keptDraws(count.fit)) < 1e-12)

# a store the runs have part filled: the draws a later run adds are the new
# range's, and the earlier ones are still what they were
partial <- dbarts(x, y, control = control(n.samples = 6L), n.trees = 8L)
invisible(partial$run(30L, 2L))
before <- keptDraws(partial)
partial$setResponse(y.moved, updateScale = TRUE)
invisible(partial$run(0L, 2L))
after <- partial$predict(x.new)
expect_identical(dim(after), c(40L, 4L, 2L))
expect_true(max(abs(after[, 1:2, ] - before[[1L]])) < 1e-12)
expect_true(abs(mean(after[, 3:4, ]) - mean(3 * before[[1L]] + 10)) < 2)

## --- 4. a warm start between standardizations ------------------------------
## A recipient made on the stretched covariate and then given the donor's
## rows keeps the standardization it was made with, and the donor's
## coefficients go in as stored, numbers per unit of the recipient's own
## scaled covariate (dec-B457): its seeded fit is off the donor's by about 6,
## the next draws moving it, and the donor's record is not read. They were
## restated, the seeded fit the donor's.
warm.control <- function(...) control(keepTrees = FALSE, n.burn = 60L, ...)
donor <- dbarts(
  x,
  y,
  control = control(n.burn = 60L, n.samples = 4L),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
invisible(donor$run())
donor.grid <- cutGrid(donor)
donor.fits <- matrix(liveFits(donor), n)
offStandard <- function(seed, grid = donor.grid) {
  recipient <- dbarts(
    x.stretched,
    y,
    control = warm.control(seed = seed),
    n.trees = 8L,
    leaf.prior = linear(columns = 2L)
  )
  invisible(recipient$setPredictor(x, forceUpdate = TRUE))
  recipient$setCutPoints(grid)
  recipient
}

# the donor's grid, another standardization; the donor's live trees are its
# newest kept draw, so the last of the pool seeds both chains, clean and as
# stored
recipient <- offStandard(21L)
own <- standardization(recipient)
expect_identical(cutGrid(recipient), donor.grid)
expect_true(abs(own[[2L]]$leaf.covariate.center - 5) < 1)
donor.kept <- donor$predict(x)
expect_true(recipient$installTrees(donor, samples = c(4L, 8L)))
expect_identical(liveTrees(recipient), liveTrees(donor))
expect_true(max(abs(matrix(liveFits(recipient), n) - donor.fits)) > 1)
expect_identical(standardization(recipient), own)
expect_true(all(is.finite(recipient$run(0L, 2L)$train)))

# a kept draw as the seed: each chain takes the draw it was given as stored,
# the coefficients a twin on the donor's standardization takes, which there
# is the draw's function
twin <- dbarts(
  x,
  y,
  control = warm.control(seed = 22L),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
twin$installTrees(donor, samples = c(6L, 1L))
seeded <- matrix(liveFits(twin), n)
expect_true(max(abs(seeded[, 1L] - donor.kept[, 2L, 2L])) < 1e-12)
expect_true(max(abs(seeded[, 2L] - donor.kept[, 1L, 1L])) < 1e-12)
recipient <- offStandard(22L)
recipient$installTrees(donor, samples = c(6L, 1L))
expect_identical(liveTrees(recipient), liveTrees(twin))
expect_identical(standardization(recipient), own)

# a grid that holds every donor split point and more
finer <- lapply(donor.grid, function(points) {
  sort(c(points, points[-1L] - diff(points) / 2))
})
recipient <- offStandard(23L, finer)
own <- standardization(recipient)
expect_false(identical(cutGrid(recipient), donor.grid))
recipient$installTrees(donor, samples = c(4L, 8L))
expect_identical(liveTrees(recipient), liveTrees(donor))
expect_identical(standardization(recipient), own)

# equal standardizations: the donor's coefficients arrive as they are
twin <- dbarts(
  x,
  y,
  control = warm.control(seed = 24L),
  n.trees = 8L,
  leaf.prior = linear(columns = 2L)
)
expect_identical(standardization(twin), standardization(donor))
twin$installTrees(donor, samples = c(4L, 8L))
expect_identical(liveTrees(twin), liveTrees(donor))

# the donor's record is not read: one a hand has broken installs as stored
recipient <- offStandard(25L)
own <- standardization(recipient)
donor$storeState()
broken <- donor$state
broken[[2L]]$forests[[1L]]$leaf.covariate.scale <- 0
expect_true(recipient$installTrees(broken, samples = c(4L, 8L)))
expect_identical(liveTrees(recipient), liveTrees(donor))
expect_identical(standardization(recipient), own)

# through bart: one donor forest whose record alone is moved seeds the same
# draws, and the same forest with its coefficients restated by the rule
# (slope s' / s, and the intercept gaining slope (m' - m) / s) seeds others
restated <- function(state, shift, stretch, coefficients = TRUE) {
  for (chain in seq_along(state)) {
    forest <- state[[chain]]$forests[[1L]]
    if (coefficients) {
      values <- readBin(forest$tree.values, "double", length(forest$tree.vars))
      leaves <- forest$tree.vars < 0L
      values[leaves] <- values[leaves] +
        forest$tree.params * shift / forest$leaf.covariate.scale
      forest$tree.values <- writeBin(values, raw())
      forest$tree.params <- forest$tree.params * stretch
    }
    forest$leaf.covariate.center <- forest$leaf.covariate.center + shift
    forest$leaf.covariate.scale <- forest$leaf.covariate.scale * stretch
    state[[chain]]$forests[[1L]] <- forest
  }
  state
}
donor.fit <- bart(
  x,
  y,
  leaf.prior = linear(columns = 2L),
  n.trees = 8L,
  n.samples = 4L,
  n.burn = 60L,
  n.chains = 1L,
  n.threads = 1L,
  keepSampler = TRUE,
  verbose = FALSE,
  seed = 1L
)
donor.fit$fit$storeState()
recorded <- donor.fit$fit$state
moved <- restated(recorded, shift = 0.7, stretch = 2.5)
relabeled <- restated(recorded, 0.7, 2.5, coefficients = FALSE)
warmed <- function(state) {
  bart(
    x.more,
    y.more,
    leaf.prior = linear(columns = 2L),
    n.trees = 8L,
    n.samples = 2L,
    n.burn = 0L,
    n.chains = 2L,
    n.threads = 1L,
    warm.start = state,
    verbose = FALSE,
    seed = 2L
  )$yhat.train
}
from.recorded <- warmed(recorded)
expect_true(diff(range(from.recorded)) > 1)
expect_identical(warmed(relabeled), from.recorded)
expect_true(max(abs(warmed(moved) - from.recorded)) > 1e-3)
# and before any sweep, through installTrees
recipient <- offStandard(26L)
recipient$installTrees(recorded)
before <- liveFits(recipient)
recipient <- offStandard(26L)
recipient$installTrees(relabeled)
expect_identical(liveFits(recipient), before)

## --- 5. gp leaves at a warm start -------------------------------------------
## Per-row fits hold no kernel: copied on the donor's grid, zero on another,
## and the recipient's center, scale and lengthscale its own on both.
gp.donor <- dbarts(
  x,
  y,
  control = warm.control(),
  n.trees = 8L,
  leaf.prior = gp(columns = 2L)
)
invisible(gp.donor$run())
gpOffStandard <- function(seed, grid) {
  recipient <- dbarts(
    x.stretched,
    y,
    control = warm.control(seed = seed),
    n.trees = 8L,
    leaf.prior = gp(columns = 2L)
  )
  invisible(recipient$setPredictor(x, forceUpdate = TRUE))
  recipient$setCutPoints(grid)
  recipient
}
recipient <- gpOffStandard(31L, cutGrid(gp.donor))
own <- standardization(recipient)
expect_false(identical(own, standardization(gp.donor)))
expect_true(recipient$installTrees(gp.donor))
expect_true(max(abs(liveFits(recipient) - liveFits(gp.donor))) < 1e-12)
expect_identical(standardization(recipient), own)

# fits that would start at zero are a change to the donor: declined unforced
recipient <- gpOffStandard(32L, finer)
own <- standardization(recipient)
expect_identical(recipient$installTrees(gp.donor), FALSE)
expect_null(recipient$installTrees(gp.donor, forceUpdate = TRUE))
expect_identical(standardization(recipient), own)
expect_true(diff(range(liveFits(recipient))) == 0)

## --- 6. live coefficients across a covariate without spread ----------------
## A constant leaf covariate is centered at its one value and divided by 1, so
## a leaf reads zero for it on every training row and the intercept alone is
## the fit: between two constants a live leaf does not move; off a constant
## or onto one its coefficients take the formula over that 1, so it is the
## function it was, read onto a constant at the constant. Whether
## a covariate is such a column is read from the values and the center and
## scale in force, so one given values, moved or made constant after creation
## converts as what it then is. Each case reads the fitted function at the
## training rows and at appended or fresh ones before and after, to 1e-10
## relative to max(1, |value|), and requires the next draws to stay in the
## range of a copy taken before the call, widened by twice its width either
## way. A constant is made, and replaced, through a carried record
## (onRecord), a derivation over one value being refused.
tolerance <- 1e-10
newest <- c(5L, 10L) # each chain's last kept draw, which is its live forest
withLeafColumn <- function(rows, value) cbind(x1 = rows[, 1L], x2 = value)
madeOn <- function(rows, seed = 7L, response = y, ...) {
  if (length(unique(rows[, 2L])) == 1L) {
    return(dbarts(
      onRecord(rows, response),
      control = control(n.burn = 60L, seed = seed, ...),
      n.trees = 8L,
      leaf.prior = linear(columns = 2L)
    ))
  }
  dbarts(
    rows,
    response,
    control = control(n.burn = 60L, seed = seed, ...),
    n.trees = 8L,
    leaf.prior = linear(columns = 2L)
  )
}
liveFunction <- function(sampler, rows) sampler$predict(rows)[, 5L, ]
liveMatrix <- function(sampler) matrix(liveFits(sampler), ncol = 2L)
nextDrawsWithin <- function(sampler, bounds) {
  drawn <- range(sampler$run(0L, 3L)$train)
  all(is.finite(drawn)) &&
    drawn[1L] >= bounds[1L] - 2 * diff(bounds) &&
    drawn[2L] <= bounds[2L] + 2 * diff(bounds)
}
drawsLikeTwin <- function(sampler, twin) {
  nextDrawsWithin(sampler, range(twin$run(0L, 3L)$train))
}
old.rows <- seq_len(n)
added <- x.more[-old.rows, ]

# neither side has spread: one constant replaced by another, at a value whose
# mean is exact and at one whose mean rounds. The live fit ran to thousands.
for (constant in c(1000, 0.1)) {
  x.constant <- withLeafColumn(x, constant)
  x.fresh <- withLeafColumn(x.new, constant + x.new[, 2L])
  constant.fit <- madeOn(x.constant)
  invisible(constant.fit$run())
  for (chain in standardization(constant.fit)) {
    expect_identical(chain$leaf.covariate.center, constant, info = constant)
    expect_identical(chain$leaf.covariate.scale, NA_real_, info = constant)
  }
  expect_true(max(abs(slopes(constant.fit))) > 1e-3, info = constant)
  twin <- constant.fit$copy()
  donor <- constant.fit$copy()
  live <- liveMatrix(constant.fit)
  trees <- liveTrees(constant.fit)
  kept <- constant.fit$predict(x.fresh)
  constant.fit$setData(onRecord(withLeafColumn(x.more, 2 * constant), y.more))
  for (chain in standardization(constant.fit)) {
    expect_identical(chain$leaf.covariate.center, 2 * constant, info = constant)
    expect_identical(chain$leaf.covariate.scale, NA_real_, info = constant)
  }
  expect_true(
    worstGap(live, liveMatrix(constant.fit)[old.rows, ]) < tolerance,
    info = constant
  )
  expect_identical(liveTrees(constant.fit), trees, info = constant)
  expect_true(
    worstGap(kept, constant.fit$predict(x.fresh)) < tolerance,
    info = constant
  )
  expect_true(drawsLikeTwin(constant.fit, twin), info = constant)

  # the same pair through a warm start, and through bart, which runs a sweep
  # before anything can be read and is held to the donor's range. The slopes
  # arrive as stored, each side reading the column at its own center, so the
  # start is clean and the seeded fit the donor's on the training rows
  recipient <- madeOn(withLeafColumn(x, 2 * constant), 41L, keepTrees = FALSE)
  expect_identical(
    recipient$installTrees(donor, samples = newest),
    TRUE,
    info = constant
  )
  expect_identical(liveTrees(recipient), trees, info = constant)
  expect_true(
    worstGap(live, liveMatrix(recipient)) < tolerance,
    info = constant
  )
  donor$storeState()
  seeded <- bart(
    onRecord(withLeafColumn(x, 2 * constant)),
    leaf.prior = linear(columns = 2L),
    n.trees = 8L,
    n.samples = 3L,
    n.burn = 0L,
    n.chains = 2L,
    n.threads = 1L,
    warm.start = donor$state,
    verbose = FALSE,
    seed = 2L
  )$yhat.train
  expect_true(drawsLikeTwin(recipient, donor), info = constant)
  theirs <- range(live)
  expect_true(
    min(seeded) >= theirs[1L] - 2 * diff(theirs) &&
      max(seeded) <= theirs[2L] + 2 * diff(theirs),
    info = constant
  )
}

# a placeholder of zeros given values after creation: its slopes are informed
# from then on and convert by the formula. They were all set to zero, and the
# live fit on the old rows moved by about 6.
placeholder <- function(seed = 8L, ...) {
  sampler <- madeOn(withLeafColumn(x, 0), seed, ...)
  expect_true(sampler$setPredictor(x[, 2L], 2L))
  invisible(sampler$run())
  sampler
}
given <- placeholder()
for (chain in standardization(given)) {
  expect_identical(chain$leaf.covariate.center, 0)
  expect_identical(chain$leaf.covariate.scale, 1)
}
expect_true(max(abs(slopes(given))) > 0.1)
twin <- given$copy()
donor <- given$copy()
copied <- given$copy()
live <- liveMatrix(given)
before <- liveFunction(given, x.more)
expect_true(worstGap(live, before[old.rows, ]) < tolerance)
kept <- keptDraws(given)
given$setData(dbartsData(x.more, y.more))
expect_true(standardization(given)[[2L]]$leaf.covariate.scale != 1)
expect_true(max(abs(slopes(given))) > 0.1)
# the old rows and the appended ones
expect_true(worstGap(before, liveMatrix(given)) < tolerance)
expect_true(worstGap(kept, keptDraws(given)) < tolerance)
expect_true(drawsLikeTwin(given, twin))
# a copy holds what the sampler does, so it converts the same way
copied$setData(dbartsData(x.more, y.more))
expect_true(worstGap(before, liveMatrix(copied)) < tolerance)
# as a donor into a sampler made on the values, whose cut points on the
# column are other ones, so the donor's splits there move: forced, and under
# the sampler's own center and scale, which the slopes go in to as stored,
# the seeded fit is not the donor's
splitsOnCovariate <- function(sampler) {
  any(unlist(lapply(liveTrees(sampler), `[[`, "tree.vars")) == 2L)
}
for (attempt in seq_len(50L)) {
  if (splitsOnCovariate(donor)) {
    break
  }
  invisible(donor$run(0L, 5L))
}
expect_true(splitsOnCovariate(donor))
live <- liveMatrix(donor)
recipient <- madeOn(x, 42L, keepTrees = FALSE)
own <- standardization(recipient)
expect_identical(recipient$installTrees(donor, samples = newest), FALSE)
recipient$installTrees(donor, samples = newest, forceUpdate = TRUE)
expect_identical(standardization(recipient), own)
expect_true(worstGap(live, liveMatrix(recipient)) > 1e-3)
expect_true(max(abs(slopes(recipient))) > 0.1)
expect_true(drawsLikeTwin(recipient, donor))
# and through bart: the donor's record is not read, so a record moved alone
# seeds the same draws
given <- placeholder(43L, keepTrees = FALSE)
given$storeState()
from.recorded <- warmed(given$state)
expect_true(diff(range(from.recorded)) > 1)
expect_identical(
  warmed(restated(given$state, 0.7, 2.5, coefficients = FALSE)),
  from.recorded
)

# made on one constant and moved to another: every row reads the same value
# off the center, so the function is kept where the next data spreads the
# covariate about the new constant. The slope's term was dropped: off by 7.
moved <- madeOn(withLeafColumn(x, 1000))
expect_true(moved$setPredictor(rep(2000, n), 2L))
invisible(moved$run())
for (chain in standardization(moved)) {
  expect_identical(chain$leaf.covariate.center, 1000)
  expect_identical(chain$leaf.covariate.scale, 1)
}
x.spread <- withLeafColumn(x.more, 2000 + x.more[, 2L])
before <- liveFunction(moved, x.spread)
moved$setData(dbartsData(x.spread, y.more))
expect_true(worstGap(before, liveMatrix(moved)) < tolerance)

# values made constant after creation keep the center and scale they were
# given until a replacement brings others; onto the constant, centered there
# with no scale by the replacement's record, the coefficients take the
# formula, the scale going to the placeholder 1, and each leaf takes its
# function's value there
held <- madeOn(x)
own <- standardization(held)
expect_true(held$setPredictor(rep(0.25, n), 2L))
invisible(held$run())
expect_identical(standardization(held), own)
expect_false(own[[2L]]$leaf.covariate.scale %in% c(1, NA))
x.held <- withLeafColumn(x.more, 0.25)
before <- liveFunction(held, x.held)
trees <- liveTrees(held)
held$setData(onRecord(x.held, y.more))
for (chain in standardization(held)) {
  expect_identical(chain$leaf.covariate.center, 0.25)
  expect_identical(chain$leaf.covariate.scale, NA_real_)
}
expect_true(max(abs(slopes(held))) > 1e-3)
expect_true(
  worstGap(
    byFormula(trees, own, standardization(held)),
    leafCoefficients(liveTrees(held))
  ) <
    tolerance
)
expect_true(worstGap(before, liveMatrix(held)) < tolerance)
# held at its center exactly, the covariate reads zero under a real scale,
# which is not the placeholder: the scale stays in the state, so a copy
# predicts off the center what the sampler does, and the coefficients convert
# by the formula
centered <- madeOn(x, 44L)
expect_true(centered$setPredictor(rep(own[[2L]]$leaf.covariate.center, n), 2L))
invisible(centered$run())
expect_identical(standardization(centered), own)
expect_identical(centered$copy()$predict(x.new), centered$predict(x.new))
before <- liveFunction(centered, x.more)
centered$setData(dbartsData(x.more, y.more))
expect_true(worstGap(before, liveMatrix(centered)) < tolerance)

# rows appended that give a constant covariate spread, at a constant whose
# mean rounds: the coefficients take the formula over the placeholder 1, so
# each leaf is the function it was, on the old rows (at the constant) and on
# the appended ones. The live fit ran to 1e16. The appended rows bring the
# covariate a copy never saw, so the next draws are held to the response's
# range instead of a copy's.
grown <- madeOn(withLeafColumn(x, 0.1))
invisible(grown$run())
live <- liveMatrix(grown)
x.grown <- rbind(
  withLeafColumn(x, 0.1),
  withLeafColumn(added, 0.1 + added[, 2L])
)
before <- liveFunction(grown, x.grown)
expect_true(worstGap(live, before[old.rows, ]) < tolerance)
x.fresh <- withLeafColumn(x.new, 0.1 + x.new[, 2L])
kept <- grown$predict(x.fresh)
trees <- liveTrees(grown)
from <- standardization(grown)
grown$setData(dbartsData(x.grown, y.more))
expect_true(standardization(grown)[[2L]]$leaf.covariate.scale > 0.1)
expect_true(max(abs(slopes(grown))) > 1e-3)
expect_true(
  worstGap(
    byFormula(trees, from, standardization(grown)),
    leafCoefficients(liveTrees(grown))
  ) <
    tolerance
)
expect_true(worstGap(before, liveMatrix(grown)) < tolerance)
expect_true(worstGap(kept, grown$predict(x.fresh)) < tolerance)
expect_true(nextDrawsWithin(grown, range(y.more)))

## --- 7. gp leaves that hold kept draws --------------------------------------
## A kept gp draw replays only under the center, scale, lengthscale and
## response range it was drawn with, and nothing can rewrite it. A gp sampler
## that holds one refuses a setData that derives the standardization or the
## range, as one of a fresh data object does, and, where its family has a
## response scale, setResponse and setOffset with updateScale = TRUE, whatever
## the new values are; a setData that keeps both is served. All were accepted: a
## response of 3 y + 10 returned the kept draws as 3 f + 10, and one of twice
## the spread about the same midpoint doubled them about it. A probit, logistic
## or ordinal sampler has no scale to re-derive, so its setResponse and
## setOffset take updateScale = TRUE (dec-B481, test-gp-updatescale-families.R)
## and its fresh data object is refused for the standardization alone.
gpControl <- function(...) control(n.burn = 20L, n.samples = 3L, ...)
gpSampler <- function(response = y, ..., keepTrees = TRUE) {
  dbarts(
    x,
    response,
    ...,
    control = gpControl(keepTrees = keepTrees),
    n.trees = 8L,
    leaf.prior = gp(columns = 2L)
  )
}
# everything a refused call could have touched: the engine's state, the data
# object, the model with its recorded range, the control, the kept draws
held <- function(sampler) {
  sampler$storeState()
  list(
    state = sampler$state,
    data = sampler$data,
    model = sampler$model,
    control = sampler$control,
    kept = keptDraws(sampler)
  )
}
refusedData <- paste0(
  "$setData: 'newData' cannot change the covariate standardization or the ",
  "response range of a sampler with gp leaves that holds saved draws: a ",
  "saved gp draw replays only under the ones it was drawn with. Pass ",
  "updateStandardization = FALSE and updateScale = FALSE to keep the ",
  "sampler's, or make a new sampler"
)
refusedScale <- function(caller) {
  paste0(
    caller,
    ": 'updateScale' cannot be TRUE for a sampler with gp leaves that holds ",
    "saved draws: re-derive the scale during burn-in, before draws are saved ",
    "(burn-in sweeps, or keepTrees off until the scale is fixed), or make a ",
    "new sampler"
  )
}
midpoint <- mean(range(y))
y.binary <- as.double(y > median(y))
offsets <- list(
  "another range" = -5 + x[, 1L],
  "a constant" = rep(2, n),
  "zero" = numeric(n),
  "none" = NULL
)
refusing <- list(
  gaussian = list(
    make = function() gpSampler(),
    responses = list(
      "another range" = y.moved,
      "the same midpoint, twice the spread" = midpoint + 2 * (y - midpoint),
      "the response in force" = y
    ),
    offsets = offsets,
    data = list(dbartsData(x.stretched, y), dbartsData(x, y))
  ),
  probit = list(
    make = function() gpSampler(y.binary, family = "probit"),
    responses = list(),
    offsets = list(),
    data = list(dbartsData(x, y.binary))
  )
)
for (kind in names(refusing)) {
  sampler <- refusing[[kind]]$make()
  invisible(sampler$run())
  before <- held(sampler)
  for (data in refusing[[kind]]$data) {
    expect_error(sampler$setData(data), refusedData, fixed = TRUE, info = kind)
    expect_identical(held(sampler), before, info = kind)
  }
  responses <- refusing[[kind]]$responses
  for (onto in names(responses)) {
    info <- paste(kind, "setResponse onto", onto)
    expect_error(
      sampler$setResponse(responses[[onto]], updateScale = TRUE),
      refusedScale("$setResponse"),
      fixed = TRUE,
      info = info
    )
    expect_identical(held(sampler), before, info = info)
  }
  for (onto in names(refusing[[kind]]$offsets)) {
    info <- paste(kind, "setOffset onto", onto)
    expect_error(
      sampler$setOffset(refusing[[kind]]$offsets[[onto]], updateScale = TRUE),
      refusedScale("$setOffset"),
      fixed = TRUE,
      info = info
    )
    expect_identical(held(sampler), before, info = info)
  }
  # and the sampler runs on from where it was
  expect_true(all(is.finite(sampler$run(0L, 2L)$train)), info = kind)
  # its own data object, which records both, is served, the kept draws as
  # they were
  kept <- keptDraws(sampler)
  expect_silent(sampler$setData(sampler$data), info = kind)
  expect_identical(keptDraws(sampler), kept, info = kind)
}

# holding the range is served as before, the kept draws untouched
sampler <- gpSampler()
invisible(sampler$run())
before <- keptDraws(sampler)
expect_silent(sampler$setResponse(y + 1))
expect_identical(keptDraws(sampler), before)
expect_silent(sampler$setResponse(y + 2, updateScale = FALSE))
expect_identical(keptDraws(sampler), before)
expect_silent(sampler$setOffset(rep(1, n)))
expect_identical(keptDraws(sampler), before)
expect_silent(sampler$setOffset(NULL, updateScale = FALSE))
expect_identical(keptDraws(sampler), before)
# and so are the predictor calls, which name what they change
expect_null(sampler$setPredictor(x[, 1L] / 2, 1L, forceUpdate = TRUE))
expect_silent(sampler$setCutPoints(seq(0.1, 0.4, by = 0.1), 1L))
expect_identical(dim(sampler$predict(x.new)), c(40L, 3L, 2L))
expect_true(all(is.finite(sampler$run(0L, 2L)$train)))

# sweeps run as burn-in keep no draw, so a sampler that keeps trees takes a
# re-derived range between them; once a sweep is run as a kept sample it stops
sampler <- gpSampler()
for (sweep in 1:3) {
  expect_silent(sampler$setOffset(rep(sweep, n), updateScale = TRUE))
  invisible(sampler$run(1L, 0L))
}
invisible(sampler$run(0L, 1L))
expect_error(
  sampler$setOffset(rep(4, n), updateScale = TRUE),
  refusedScale("$setOffset"),
  fixed = TRUE
)

# with nothing kept every one of the calls is served: trees not kept, trees
# kept and nothing run, kept draws dropped by a warm start
gp.seed <- gpSampler()
invisible(gp.seed$run())
unkept <- list(
  "trees not kept" = function() {
    sampler <- gpSampler(keepTrees = FALSE)
    invisible(sampler$run())
    sampler
  },
  "nothing run" = function() gpSampler(),
  "dropped by a warm start" = function() {
    sampler <- gpSampler()
    invisible(sampler$run())
    sampler$installTrees(gp.seed)
    sampler
  }
)
for (kind in names(unkept)) {
  sampler <- unkept[[kind]]()
  live <- liveFits(sampler)
  expect_silent(sampler$setResponse(y.moved, updateScale = TRUE), info = kind)
  # the live fit follows the new range, as it always did
  expect_true(max(abs(liveFits(sampler) - (3 * live + 10))) < 1e-10, kind)
  expect_true(all(is.finite(sampler$run(0L, 2L)$train)), info = kind)

  sampler <- unkept[[kind]]()
  live <- liveFits(sampler)
  expect_silent(sampler$setOffset(rep(-5, n), updateScale = TRUE), info = kind)
  expect_true(max(abs(liveFits(sampler) - (live + 5))) < 1e-10, info = kind)

  sampler <- unkept[[kind]]()
  expect_silent(sampler$setData(dbartsData(x.stretched, y.moved)), info = kind)
  expect_true(all(is.finite(sampler$run(0L, 2L)$train)), info = kind)
}

# a linear leaf's kept draws are rewritten (sections 2 and 3), so a linear
# sampler holding them takes all three calls
sampler <- dbarts(
  x,
  y,
  leaf.prior = linear(columns = 2L),
  control = gpControl(),
  n.trees = 8L
)
invisible(sampler$run())
before <- keptDraws(sampler)
expect_silent(sampler$setResponse(y.moved, updateScale = TRUE))
expect_silent(sampler$setOffset(rep(-5, n), updateScale = TRUE))
expect_silent(sampler$setData(dbartsData(x.stretched, y.moved)))
expect_true(worstGap(before, keptDraws(sampler)) < 1e-12)
