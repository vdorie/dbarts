# A heteroscedastic sampler's variance forest lives outside the forest vector
# the mutation helpers loop, so a predictor or cut-grid change used to leave
# s^2(x) routing observations by the predictors the forest was built with.
# The forced predictor paths and setCutPoints now re-route it.

source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(29, sample.kind = "Rejection")

n <- 200L
x <- cbind(x1 = runif(n), x2 = runif(n), x3 = runif(n))
y <- 2 * x[, 1L] + ifelse(x[, 2L] < 0.5, 0.3, 1.5) * rnorm(n)
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.burn = 0L,
  verbose = FALSE
)
buildVarianceSampler <- function(predictors, response) {
  dbarts::dbarts(
    predictors,
    response,
    control = control,
    variance = varianceForest(n.trees = 10L),
    n.trees = 25L
  )
}

# a fractional varianceForest(vars=) entry is refused, naming the argument,
# rather than silently truncated (coerceOrError's integer branch); a
# whole-number double entry is accepted the same as an integer index
expect_error(
  dbarts::dbarts(
    x,
    y,
    control = control,
    variance = varianceForest(vars = 2.9, n.trees = 10L),
    n.trees = 25L
  ),
  "'vars' must be a whole number; got '2.9'",
  fixed = TRUE
)
expect_silent(dbarts::dbarts(
  x,
  y,
  control = control,
  variance = varianceForest(vars = 2, n.trees = 10L),
  n.trees = 25L
))

# distinct reported values, quantized well below any routing difference: the
# reported channels carry per-observation rounding of order 1e-16, which is not
# what these bounds are counting
numDistinct <- function(values) length(unique(signif(as.vector(values), 8)))

# ---- forced predictor swap: an all-identical design admits one value ----
# every row carries the same predictors, so every tree of either forest routes
# every row to the same leaf and both surfaces are constant. The bound is 1
# because the design has one distinct row, not because of any tolerance.
sampler <- buildVarianceSampler(x, y)
invisible(sampler$run(50L, 0L))
identicalRows <- matrix(rep(c(0.4, 0.55, 0.7), each = n), n, 3L)
sampler$setPredictor(identicalRows, forceUpdate = TRUE)
swapped <- sampler$run(0L, 1L)
expect_equal(numDistinct(swapped$variance), 1L)
# non-vacuity: the mean channel, which has always been re-routed, reaches the
# same bound on the same mutated sampler
expect_equal(numDistinct(swapped$train), 1L)
# and the bound is achievable, not merely small: a fresh fit on the
# post-mutation design reports one value too
fresh <- buildVarianceSampler(identicalRows, y)
expect_equal(numDistinct(fresh$run(50L, 1L)$variance), 1L)

# ---- setCutPoints: a coarsened grid caps the surface combinatorially ----
# 2 cuts on each of 3 columns quantizes the design into at most 3^3 = 27 cells,
# and s^2(x_i) is a function of row i's cell alone. A stale partition reports a
# value per training row.
coarse <- buildVarianceSampler(x, y)
invisible(coarse$run(50L, 0L))
coarse$setCutPoints(rep(list(c(1 / 3, 2 / 3)), 3L), 1:3)
quantized <- coarse$run(0L, 1L)
expect_true(numDistinct(quantized$variance) <= 27L)
expect_true(numDistinct(quantized$train) <= 27L)

# every serialized variance threshold must be a member of the new grid: the
# rebuild matches each flattened cut value against the current cut points
# exactly, so a state carrying a stale threshold cannot restore
coarse$storeState()
expect_silent(status <- coarse$setState(coarse$state))
expect_true(status)
expect_true(numDistinct(coarse$run(0L, 1L)$variance) <= 27L)

# ---- statistical agreement with a from-scratch fit: a repair that re-routes
# ---- but scatters the wrong factors fails here
set.seed(37, sample.kind = "Rejection")
nAgree <- 300L
xOld <- cbind(runif(nAgree), runif(nAgree))
xNew <- cbind(runif(nAgree), runif(nAgree))
yAgree <- 2 * xNew[, 1L] + ifelse(xNew[, 2L] < 0.5, 0.4, 1.6) * rnorm(nAgree)
mutated <- buildVarianceSampler(xOld, yAgree)
invisible(mutated$run(50L, 0L))
mutated$setPredictor(xNew, forceUpdate = TRUE)
sMutated <- sqrt(apply(mutated$run(100L, 100L)$variance, 1L, mean))
scratch <- buildVarianceSampler(xNew, yAgree)
sScratch <- sqrt(apply(scratch$run(150L, 100L)$variance, 1L, mean))
expect_true(cor(sMutated, sScratch) > 0.9)
expect_true(abs(mean(sMutated) / mean(sScratch) - 1) < 0.15)

# ---- setData: a replacement data set, observation count included ----
# The variance forest's arrays by observation, and the mean weights formed from
# it, are sized when the sampler is made, so a changed count used to overrun
# them. setData itself returned cleanly; the fault landed on the FOLLOWING run,
# which segfaulted in 4 tries out of 5 and reported a non-finite variance in the
# fifth. Assert the run completes and every reported value is finite.
set.seed(41, sample.kind = "Rejection")
nSmall <- 200L
nLarge <- 5000L
xSmall <- cbind(runif(nSmall), runif(nSmall))
ySmall <- 2 *
  xSmall[, 1L] +
  ifelse(xSmall[, 2L] < 0.5, 0.3, 1.5) * rnorm(nSmall)
xLarge <- cbind(runif(nLarge), runif(nLarge))
yLarge <- 2 *
  xLarge[, 1L] +
  ifelse(xLarge[, 2L] < 0.5, 0.3, 1.5) * rnorm(nLarge)
resized <- buildVarianceSampler(xSmall, ySmall)
invisible(resized$run(50L, 0L))
resized$setData(dbarts::dbartsData(xLarge, yLarge))
grownRun <- resized$run(0L, 5L)
expect_equal(nrow(grownRun$variance), nLarge)
expect_true(all(is.finite(grownRun$variance)))
expect_true(all(grownRun$variance > 0))
resized$setData(dbarts::dbartsData(xSmall, ySmall))
shrunkRun <- resized$run(0L, 5L)
expect_equal(nrow(shrunkRun$variance), nSmall)
expect_true(all(is.finite(shrunkRun$variance)))
expect_true(all(shrunkRun$variance > 0))

# the routing half, isolated at a FIXED count so no buffer moves: replacing the
# design with an all-identical one admits exactly one reported value
identicalDesign <- matrix(rep(c(0.35, 0.65), each = nSmall), nSmall, 2L)
replaced <- buildVarianceSampler(xSmall, ySmall)
invisible(replaced$run(50L, 0L))
replaced$setData(dbarts::dbartsData(identicalDesign, ySmall))
replacedRun <- replaced$run(0L, 1L)
expect_equal(numDistinct(replacedRun$variance), 1L)
expect_equal(numDistinct(replacedRun$train), 1L)

# ---- statistical agreement with a from-scratch fit on the replacement data
set.seed(43, sample.kind = "Rejection")
nDataOld <- 200L
nDataNew <- 400L
xDataOld <- cbind(runif(nDataOld), runif(nDataOld))
yDataOld <- 2 *
  xDataOld[, 1L] +
  ifelse(xDataOld[, 2L] < 0.5, 0.4, 1.6) * rnorm(nDataOld)
xDataNew <- cbind(runif(nDataNew), runif(nDataNew))
yDataNew <- 2 *
  xDataNew[, 1L] +
  ifelse(xDataNew[, 2L] < 0.5, 0.4, 1.6) * rnorm(nDataNew)
swappedData <- buildVarianceSampler(xDataOld, yDataOld)
invisible(swappedData$run(50L, 0L))
swappedData$setData(dbarts::dbartsData(xDataNew, yDataNew))
sSwapped <- sqrt(apply(swappedData$run(100L, 100L)$variance, 1L, mean))
scratchData <- buildVarianceSampler(xDataNew, yDataNew)
sScratchData <- sqrt(apply(scratchData$run(150L, 100L)$variance, 1L, mean))
expect_true(cor(sSwapped, sScratchData) > 0.9)
expect_true(abs(mean(sSwapped) / mean(sScratchData) - 1) < 0.15)

# A copy and a reload form s^2(x) from the leaf values they are given, so they
# draw what their original does only if its s^2(x) is that same product: before
# a sweep has formed it, and after a response moved the scale
expect_copies_draw_the_same <- function(sampler) {
  sampler$storeState()
  copied <- sampler$copy()
  reloaded <- reloadOf(sampler)
  drawn <- sampler$run(0L, 5L)
  expect_identical(copied$run(0L, 5L), drawn)
  expect_identical(reloaded$run(0L, 5L), drawn)
}
buildUnswept <- function() {
  dbarts::dbarts(
    x,
    y,
    control = dbarts::dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      verbose = FALSE
    ),
    variance = varianceForest(n.trees = 30L),
    n.trees = 25L,
    seed = 11L
  )
}
expect_copies_draw_the_same(buildUnswept())
unswept <- buildUnswept()
expect_true(all(unswept$setPredictor(x^2)))
expect_copies_draw_the_same(unswept)
unswept <- buildUnswept()
unswept$setResponse(3 * y, updateScale = TRUE)
expect_copies_draw_the_same(unswept)
rm(expect_copies_draw_the_same, buildUnswept, unswept)

# ---- the transactional predictor surface, one entry at a time: the two-phase
# revalidation and the per-observation session's cell guard now reach the
# variance forest, so a transactional change either re-routes every variance
# tree with the mean ones or is refused - the whole transaction rolling back,
# or the row declining - and never installs a partition s^2(x) would misroute.
# The forced entries and setCutPoints reach it as before (the sections above
# measure that they do). Its own sampler, at the end of the file, so no
# assertion above sees a different rng stream.
set.seed(47, sample.kind = "Rejection")
nPin <- 200L
xPin <- cbind(x1 = runif(nPin), x2 = runif(nPin), x3 = runif(nPin))
yPin <- 2 * xPin[, 1L] + ifelse(xPin[, 2L] < 0.5, 0.3, 1.5) * rnorm(nPin)
pinned <- buildVarianceSampler(xPin, yPin)
invisible(pinned$run(50L, 0L))
# a jitter small enough that at most sweeps no leaf of any tree - mean or
# variance - empties, and taken at one where none does, so the ACCEPT arm is
# what runs
xPinJitter <- pmin(
  pmax(xPin + matrix(rnorm(nPin * 3L, 0, 0.005), nPin), 0),
  1
)
# the joint entry resolves its column by NAME; runs before the whole-matrix
# replacement below, which now keeps data@x's dimnames, so both orderings
# would resolve - this one is simplest to seed
expect_true(runUntil(pinned, function() {
  probe <- pinned$copy()
  dbarts::updatePredictorPerObservationJointly(probe, xPinJitter[, 3L], "x3")
  probe$setPredictor(xPinJitter[, 2L], 2L, forceUpdate = "partial")
  isTRUE(probe$setPredictor(xPinJitter[, 1L], 1L)) &&
    isTRUE(probe$setPredictor(xPinJitter, forceUpdate = FALSE))
}))
installedJointly <- dbarts::updatePredictorPerObservationJointly(
  pinned,
  xPinJitter[, 3L],
  "x3"
)
expect_true(is.logical(installedJointly) && length(installedJointly) == nPin)
expect_true(any(installedJointly))
installed <- pinned$setPredictor(
  xPinJitter[, 2L],
  column = 2L,
  forceUpdate = "partial"
)
expect_true(is.logical(installed) && length(installed) == nPin)
expect_true(any(installed))
expect_true(pinned$setPredictor(
  xPinJitter[, 1L],
  column = 1L,
  forceUpdate = FALSE,
  updateCutPoints = "none"
))
expect_true(pinned$setPredictor(xPinJitter, forceUpdate = FALSE))
# the DECLINE arm, beside each: a two-level replacement column empties leaves,
# so the whole transaction rolls back and the per-row session declines the rows
# that would empty one
xPinTwoLevel <- ifelse(seq_len(nPin) %% 2L == 0L, 0.25, 0.75)
expect_false(pinned$setPredictor(
  xPinTwoLevel,
  column = 1L,
  forceUpdate = FALSE,
  updateCutPoints = "none"
))
expect_true(any(
  !pinned$setPredictor(
    xPinTwoLevel,
    column = 1L,
    forceUpdate = "partial"
  )
))
# ... while the forced entries and the cut-grid change stay supported
xPinNew <- xPin * 0.9 + 0.05
expect_silent(pinned$setPredictor(xPinNew, forceUpdate = TRUE))
expect_silent(pinned$setPredictor(xPin[, 1L], column = 1L, forceUpdate = TRUE))
expect_silent(pinned$setCutPoints(rep(list(c(1 / 3, 2 / 3)), 3L), 1:3))
pinnedRun <- pinned$run(0L, 5L)
expect_true(all(is.finite(pinnedRun$variance)))
expect_true(all(pinnedRun$variance > 0))

# ---- setState merges a variance bottom no row reaches ----
# The transactional entries above install a row only if it empties no leaf of
# any tree, the variance forest included. A state can still carry a variance
# bottom no row of this data reaches; it carries no drawn scale, so setState
# merges it into its parent, as a forced setPredictor does, and the installed
# tree is occupied.
set.seed(53, sample.kind = "Rejection")
stateSampler <- buildVarianceSampler(xPin, yPin)
# an explicit grid, so the hand-built splits below sit on known cut values
stateSampler$setCutPoints(list(c(0.25, 0.5, 0.75)), 1L)
invisible(stateSampler$run(20L, 0L))
stateSampler$storeState()
# replace variance tree 1 with a five-node tree: an ordinal split, then a
# NESTED split on the same column. The pre-order layout is (root, root's left
# child, that child's two leaves, root's right leaf), so the second split
# lands inside the first's left branch.
replaceFirstVarianceTree <- function(state, values) {
  chainState <- state[[1L]]
  sizes <- chainState$variance.sizes
  keptNodes <- -seq_len(sizes[1L])
  keptBytes <- -seq_len(sizes[1L] * 8L)
  chainState$variance.vars <- c(
    c(1L, 1L, -1L, -1L, -1L),
    chainState$variance.vars[keptNodes]
  )
  chainState$variance.values <- c(
    writeBin(values, raw()),
    chainState$variance.values[keptBytes]
  )
  # bits 1-2 of the flag byte hold the node kind; 2 is an ordinal split
  chainState$variance.flags <- c(
    as.raw(c(2L, 2L, 0L, 0L, 0L)),
    chainState$variance.flags[keptNodes]
  )
  sizes[1L] <- 5L
  chainState$variance.sizes <- sizes
  state[[1L]] <- chainState
  state
}
# x1 <= 0.25 and then x1 > 0.75: a region no row can reach
strandedState <- replaceFirstVarianceTree(
  stateSampler$state,
  c(0.25, 0.75, 1.3, 0.7, 1.1)
)
# declined, the surface left as it was; forced, merged
strandedBefore <- stateSampler$state
expect_silent(status <- stateSampler$setState(strandedState))
expect_identical(status, FALSE)
stateSampler$storeState()
expect_identical(stateSampler$state, strandedBefore)
expect_silent(
  status <- stateSampler$setState(strandedState, forceUpdate = TRUE)
)
expect_null(status)
stateSampler$storeState()
# the nested split merged away: root split, then its two leaves
expect_identical(stateSampler$state[[1L]]$variance.sizes[1L], 3L)
expect_identical(
  stateSampler$state[[1L]]$variance.vars[1:3],
  c(1L, -1L, -1L)
)
# non-vacuity: the same hand-built shape with the nesting the other way round
# leaves every bottom occupied and installs
occupiedState <- replaceFirstVarianceTree(
  stateSampler$state,
  c(0.5, 0.25, 1.3, 0.7, 1.1)
)
expect_silent(status <- stateSampler$setState(occupiedState))
expect_true(status)
stateRun <- stateSampler$run(0L, 3L)
expect_true(all(is.finite(stateRun$variance)))
expect_true(all(stateRun$variance > 0))

# ---- setResponse / setOffset at updateScale = TRUE: the prior moves with the
# ---- transform, not just the surface ----
# The scale leaf is calibrated on the WORKING scale, so a swap that re-anchors
# the response transform has to restate it; the drawn surface is an
# original-scale quantity held in those same units and moves with it. The gate
# is an identity: the swapped sampler must be the sampler creation on the new
# response would have built. sigest is named on both so the residual prior is
# the same original-scale triple, which is what updateScale = TRUE holds fixed.
# Its own samplers, at the end of the file, so no assertion above sees a
# different rng stream; the leaf's own two parameters are compared in
# tests/cpp, which can read them.
set.seed(53, sample.kind = "Rejection")
nScale <- 200L
xScale <- cbind(x1 = runif(nScale), x2 = runif(nScale))
yScale <- 2 *
  xScale[, 1L] +
  ifelse(xScale[, 2L] < 0.5, 0.4, 1.5) * rnorm(nScale)
scaleSampler <- function(response, offset = NULL) {
  dbarts::dbarts(
    xScale,
    response,
    offset = offset,
    control = control,
    variance = varianceForest(n.trees = 8L),
    sigest = 1.3,
    seed = 77L,
    n.trees = 25L
  )
}

scaleSwapped <- scaleSampler(yScale)
scaleSwapped$setResponse(3 * yScale, updateScale = TRUE)
scaleFresh <- scaleSampler(3 * yScale)
# the same transform is in force on both, which is what the calibration is
# stated against
expect_identical(
  scaleSwapped$getLeafPrior()$response.scale,
  scaleFresh$getLeafPrior()$response.scale
)
swappedDraws <- scaleSwapped$run(0L, 3L)
freshDraws <- scaleFresh$run(0L, 3L)
expect_equal(swappedDraws$variance, freshDraws$variance, tolerance = 1e-10)
expect_equal(swappedDraws$train, freshDraws$train, tolerance = 1e-10)
# non-vacuity: what the identity compares moves by the square of the factor, so
# a swap that left either the prior or the surface on the old scale fails it by
# orders of magnitude rather than by rounding
unswappedDraws <- scaleSampler(yScale)$run(0L, 3L)
expect_true(mean(freshDraws$variance) > 4 * mean(unswappedDraws$variance))

# the offset conduit carries the same swap under a different pointer
offsetSwapped <- scaleSampler(yScale, rep(0.25, nScale))
offsetSwapped$setOffset(3 * xScale[, 1L], updateScale = TRUE)
offsetFresh <- scaleSampler(yScale, 3 * xScale[, 1L])
offsetSwappedDraws <- offsetSwapped$run(0L, 3L)
offsetFreshDraws <- offsetFresh$run(0L, 3L)
expect_equal(
  offsetSwappedDraws$variance,
  offsetFreshDraws$variance,
  tolerance = 1e-10
)
expect_equal(
  offsetSwappedDraws$train,
  offsetFreshDraws$train,
  tolerance = 1e-10
)

# ---- setData: the whole-data conduit re-anchors the transform too ----
# A replacement data set that derives the scale re-anchors the response
# transform, so the scale leaf and the drawn surface are owed
# the restatement the response-side swaps take, and the pinned sigma, which the
# response rewrites as the ratio of the two transforms on its way through, is
# owed its 1 back. The same identity carries it, over a replacement that moves
# the row count and the predictors as well as the scale: the swapped sampler
# must be the sampler creation on the replacement data would have built. Its
# own samplers, at the end of the file, so no assertion above sees a different
# rng stream.
set.seed(59, sample.kind = "Rejection")
nDataSwap <- 150L
nDataRepl <- 240L
xDataSwap <- cbind(x1 = runif(nDataSwap), x2 = runif(nDataSwap))
yDataSwap <- 2 *
  xDataSwap[, 1L] +
  ifelse(xDataSwap[, 2L] < 0.5, 0.4, 1.5) * rnorm(nDataSwap)
xDataRepl <- cbind(x1 = runif(nDataRepl), x2 = runif(nDataRepl))
yDataRepl <- 2 *
  xDataRepl[, 1L] +
  ifelse(xDataRepl[, 2L] < 0.5, 0.4, 1.5) * rnorm(nDataRepl)
pinnedSampler <- function(predictors, response) {
  dbarts::dbarts(
    predictors,
    response,
    control = control,
    variance = varianceForest(n.trees = 8L),
    sigest = 1.3,
    seed = 77L,
    n.trees = 25L
  )
}

dataSwapped <- pinnedSampler(xDataSwap, yDataSwap)
dataSwapped$setData(
  dbarts::dbartsData(xDataRepl, 3 * yDataRepl),
  updateScale = TRUE
)
dataFresh <- pinnedSampler(xDataRepl, 3 * yDataRepl)
expect_identical(
  dataSwapped$getLeafPrior()$response.scale,
  dataFresh$getLeafPrior()$response.scale
)
dataSwappedDraws <- dataSwapped$run(0L, 3L)
dataFreshDraws <- dataFresh$run(0L, 3L)
# run() reports no sigma on a heteroscedastic sampler and its state holds
# none, sigma being pinned; the pinned 1 on the original scale is the
# response scale in force
pinnedSigma <- function(sampler) sampler$getLeafPrior()$response.scale
expect_equal(
  pinnedSigma(dataSwapped),
  pinnedSigma(dataFresh),
  tolerance = 1e-12
)
expect_equal(
  dataSwappedDraws$variance,
  dataFreshDraws$variance,
  tolerance = 1e-10
)
expect_equal(dataSwappedDraws$train, dataFreshDraws$train, tolerance = 1e-10)
# non-vacuity, on both halves of what the identity compares. The reported sigma
# is the pinned 1 read through the transform in force, so a swap that left the
# old one pinned reports the value the sampler had BEFORE it - a different
# number here by more than half - and the surface, an original-scale quantity,
# is off by the square of the response factor rather than by rounding.
staleSigma <- pinnedSigma(pinnedSampler(xDataSwap, yDataSwap))
expect_true(abs(pinnedSigma(dataFresh) / staleSigma - 1) > 0.5)
expect_true(
  mean(dataFreshDraws$variance) >
    4 * mean(pinnedSampler(xDataRepl, yDataRepl)$run(0L, 3L)$variance)
)

rm(
  nDataSwap,
  nDataRepl,
  xDataSwap,
  yDataSwap,
  xDataRepl,
  yDataRepl,
  pinnedSampler,
  dataSwapped,
  dataFresh,
  dataSwappedDraws,
  dataFreshDraws,
  staleSigma,
  pinnedSigma,
  nScale,
  xScale,
  yScale,
  scaleSampler,
  scaleSwapped,
  scaleFresh,
  swappedDraws,
  freshDraws,
  unswappedDraws,
  offsetSwapped,
  offsetFresh,
  offsetSwappedDraws,
  offsetFreshDraws,
  n,
  x,
  y,
  control,
  buildVarianceSampler,
  numDistinct,
  sampler,
  identicalRows,
  swapped,
  fresh,
  coarse,
  quantized,
  nAgree,
  xOld,
  xNew,
  yAgree,
  mutated,
  sMutated,
  scratch,
  sScratch,
  nSmall,
  nLarge,
  xSmall,
  ySmall,
  xLarge,
  yLarge,
  resized,
  grownRun,
  shrunkRun,
  identicalDesign,
  replaced,
  replacedRun,
  nDataOld,
  nDataNew,
  xDataOld,
  yDataOld,
  xDataNew,
  yDataNew,
  swappedData,
  sSwapped,
  scratchData,
  sScratchData,
  nPin,
  xPin,
  yPin,
  pinned,
  xPinJitter,
  installed,
  installedJointly,
  xPinTwoLevel,
  xPinNew,
  pinnedRun,
  stateSampler,
  replaceFirstVarianceTree,
  strandedState,
  occupiedState,
  stateRun
)
