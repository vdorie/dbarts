# Heteroscedastic BART: a `variance` selector
# adds a second forest modeling s^2(x). The fit recovers f(x) and a plausible
# s(x); a homoscedastic truth does not manufacture spurious heteroscedasticity;
# the surface is gaussian + constant-leaf only, and predict returns s(x).

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(9, sample.kind = "Rejection")

# ---- a step-heteroscedastic truth: the fit recovers f(x) and s(x) ----
n <- 800L
x <- runif(n)
fTrue <- 2 * x
sTrue <- ifelse(x < 0.5, 0.3, 1.5)
y <- fTrue + sTrue * rnorm(n)

fit <- bart(
  x,
  y,
  variance = varianceForest(n.trees = 25L),
  n.trees = 50L,
  n.samples = 400L,
  n.burn = 400L,
  n.chains = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)

# s(x) is reported, one posterior slab per training row
expect_true(!is.null(fit$s.train))
expect_equal(dim(fit$s.train), c(400L, n))

sHat <- apply(fit$s.train, 2L, mean)
fHat <- fit$yhat.train.mean

# the mean surface tracks the ramp
expect_true(cor(fHat, fTrue) > 0.9)

# s(x) is larger where the truth is noisier, and tracks the two levels within a
# factor of ~2 (the estimate attenuates with finite trees)
sLow <- mean(sHat[x < 0.5])
sHigh <- mean(sHat[x >= 0.5])
expect_true(sHigh > 2 * sLow)
expect_true(sLow > 0.15 && sLow < 0.6)
expect_true(sHigh > 0.9 && sHigh < 2.2)

# ---- predict returns s(x) alongside f(x) on new data ----
xNew <- matrix(c(0.25, 0.75), 2L, 1L)
pred <- predict(fit, xNew)
s <- attr(pred, "s")
expect_true(!is.null(s))
expect_equal(dim(s), c(400L, 2L))
sNew <- apply(s, 2L, mean)
expect_true(sNew[2L] > 2 * sNew[1L]) # x = 0.75 noisier than x = 0.25

# ---- the SAVED variance trees survive a state round trip ----
# predict addresses the saved variance buffer, never the live trees, so a
# re-created sampler that restored only the live ones replays the identity fill
# and reports s(x) == 0.
fit$fit$storeState()
expect_false(is.null(fit$fit$state[[1L]][["variance.saved.vars"]]))

fitLoaded <- reloadOf(fit)
predLoaded <- predict(fitLoaded, xNew)
expect_identical(predLoaded, pred)
expect_identical(attr(predLoaded, "s"), s)
expect_true(all(attr(predLoaded, "s") > 0))

fitCopy <- fit
fitCopy$fit <- fit$fit$copy()
predCopy <- predict(fitCopy, xNew)
expect_identical(predCopy, pred)
expect_identical(attr(predCopy, "s"), s)

# the state-comparison helper reaches the chain-level variance blocks; every
# other caller is homoscedastic, where both sides read NULL and the comparison
# is vacuous
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
fitCopy$fit$storeState()
statesAgree(fitCopy$fit$state, fit$fit$state)
# and it bites: one perturbed saved variance leaf is detected
mutatedState <- fit$fit$state
mutatedState[[1L]][["variance.saved.values"]][1:8] <- as.raw(0L)
expect_false(statesAgree(mutatedState, fit$fit$state, expect = FALSE))

# an ABSENT saved block against a live capacity can only be a state written
# before the channel existed; restoring it would substitute the identity fill
# for the recorded surface and report a plausible constant s(x)
strippedState <- fit$fit$state
for (block in c("vars", "values", "sizes", "flags")) {
  strippedState[[1L]][[paste0("variance.saved.", block)]] <- NULL
}
expect_error(
  fit$fit$setState(strippedState),
  "state is not consistent with this sampler"
)

# a PRESENT but malformed block is named rather than reported generically
badSavedState <- fit$fit$state
badSavedState[[1L]][["variance.saved.sizes"]] <- c(1L, 2L)
expect_error(
  fit$fit$setState(badSavedState),
  "block 'variance.saved.sizes' is malformed"
)

# ---- a keepTrees state stored before any recorded sweep is legal ----
# the unwritten slots hold the MULTIPLICATIVE identity 1.0: a 0-valued leaf
# would both annihilate the product predict forms and fail the positivity
# rule validation applies to every saved variance tree.
preData <- data.frame(x = x, y = y)
preControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  keepTrees = TRUE,
  updateState = FALSE
)
makePre <- function() {
  dbarts(
    y ~ x,
    preData,
    variance = varianceForest(n.trees = 5L),
    control = preControl,
    n.trees = 10L
  )
}
preDonor <- makePre()
preDonor$storeState()
preDest <- makePre()
preDest$setState(preDonor$state)
preDest$storeState()
statesAgree(preDest$state, preDonor$state)

# ---- a wide (pooled) categorical predictor under a variance forest ----
# a variance tree splitting on a >63-level column keeps its rule's words in a
# side channel rather than the flat record, so flatten, rebuild, validation and
# replay each need it - and the saved buffer carries its own copy.
set.seed(21, sample.kind = "Rejection")
nWide <- 400L
wideData <- data.frame(
  g = factor(sample(80L, nWide, replace = TRUE)),
  z = runif(nWide)
)
wideSd <- ifelse(wideData$z < 0.5, 0.3, 1.2)
wideData$y <- as.numeric(wideData$g) / 40 + wideData$z + wideSd * rnorm(nWide)
fitWide <- bart(
  y ~ g + z,
  wideData,
  variance = varianceForest(n.trees = 8L),
  n.trees = 20L,
  n.samples = 15L,
  n.burn = 15L,
  n.chains = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
wideNew <- wideData[1:5, c("g", "z")]
predWide <- predict(fitWide, wideNew)
expect_true(all(attr(predWide, "s") > 0))
fitWide$fit$storeState()
fitWideLoaded <- reloadOf(fitWide)
predWideLoaded <- predict(fitWideLoaded, wideNew)
expect_identical(predWideLoaded, predWide)
expect_identical(attr(predWideLoaded, "s"), attr(predWide, "s"))

# ---- a homoscedastic truth does not manufacture heteroscedasticity ----
set.seed(11, sample.kind = "Rejection")
xHom <- runif(n)
yHom <- 2 * xHom + 0.8 * rnorm(n)
fitHom <- bart(
  xHom,
  yHom,
  variance = varianceForest(n.trees = 25L),
  n.trees = 50L,
  n.samples = 400L,
  n.burn = 400L,
  n.chains = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
sHom <- apply(fitHom$s.train, 2L, mean)
# no region should read as wildly more variable than another: the spread of the
# per-observation s(x) around its mean stays modest (no spurious structure)
expect_true(sd(sHom) / mean(sHom) < 0.35)
# and the recovered level is near the truth (0.8)
expect_true(mean(sHom) > 0.55 && mean(sHom) < 1.15)

# ---- a homoscedastic fit (no variance forest) carries no s channel ----
fitPlain <- bart(
  x,
  y,
  n.trees = 50L,
  n.samples = 100L,
  n.burn = 100L,
  n.chains = 1L,
  verbose = FALSE
)
expect_null(fitPlain$s.train)

# ---- the variance forest is gaussian only ----
expect_error(
  bart(
    x,
    as.integer(y > median(y)),
    variance = TRUE,
    family = "probit",
    n.samples = 10L,
    n.burn = 10L,
    n.chains = 1L,
    verbose = FALSE
  ),
  "variance forest requires"
)

# ---- constant leaves only: a leaf covariate is refused by name ----
expect_error(
  dbarts(x, y, variance = TRUE, leaf.prior = linear(1L)),
  "variance forest is not supported with a linear leaf prior"
)

# ---- Student-t residuals: unadjudicated with 'variance' ----
# a bare family constructor is NSE (parsed in
# dbarts's own vocabulary), so these stay literal calls rather than do.call.
expect_error(
  bart(
    xHom,
    yHom,
    family = student(3),
    variance = TRUE,
    n.samples = 2L,
    n.burn = 2L,
    n.chains = 1L,
    verbose = FALSE
  ),
  "variance forest does not support"
)
expect_inherits(
  bart(
    xHom,
    yHom,
    family = student(3),
    n.samples = 2L,
    n.burn = 2L,
    n.chains = 1L,
    verbose = FALSE
  ),
  "bart"
)
# the variance forest alone still constructs
expect_inherits(
  dbarts(
    xHom,
    yHom,
    control = dbartsControl(
      n.chains = 1L,
      n.samples = 2L,
      n.burn = 2L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 7L
    ),
    variance = varianceForest(n.trees = 3L),
    n.trees = 5L
  ),
  "dbartsSampler"
)

# ---- the variance forest's own prior draw -----------------------------------
#
# sampleTreesFromPrior and sampleLeafParametersFromPrior are MEAN-forest
# entries by contract, so a heteroscedastic chain had no path to a prior-drawn
# s(x) before sampleVarianceForestFromPrior. What is pinned here is the R
# surface: the draw moves the scale surface, leaves it live (positive, and a
# state that restores), leaves the mean forest and sigma where it found them,
# and does nothing at all - not even a generator call - on a homoscedastic
# sampler.

set.seed(41L)
nPrior <- 200L
xPrior <- matrix(
  runif(nPrior * 2L),
  nPrior,
  2L,
  dimnames = list(NULL, c("a", "b"))
)
sPrior <- ifelse(xPrior[, 1L] < 0.5, 0.3, 1.5)
yPrior <- 2 * xPrior[, 2L] + sPrior * rnorm(nPrior)
priorControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  updateState = FALSE,
  seed = 41L
)
priorSampler <- dbarts(
  xPrior,
  yPrior,
  test = xPrior[1:10, , drop = FALSE],
  variance = varianceForest(n.trees = 5L),
  control = priorControl,
  n.trees = 20L
)
beforeDraw <- priorSampler$run(20L, 4L)
beforeTrees <- priorSampler$getTrees()
priorSampler$sampleVarianceForestFromPrior()
afterDraw <- priorSampler$run(0L, 1L)

# the surface moved, and it is still a legal scale surface
expect_true(
  !identical(
    afterDraw$variance[, 1L],
    beforeDraw$variance[, 4L]
  )
)
expect_true(all(afterDraw$variance > 0))
expect_true(all(afterDraw$varianceTest > 0))
# the mean forest is untouched by a variance-forest entry
expect_identical(
  beforeTrees[beforeTrees$sample == 4L, c("var", "value")],
  priorSampler$getTrees()[
    priorSampler$getTrees()$sample == 4L,
    c("var", "value")
  ]
)
# a heteroscedastic run carries no sigma - absent, not NULL within the list -
# and its variance channel is the per-observation scale squared
expect_false("sigma" %in% names(beforeDraw))
expect_true(all(c("variance", "varianceTest") %in% names(beforeDraw)))
expect_identical(dim(beforeDraw$variance), c(nPrior, 4L))

# and the drawn state is live state: the validation a restore runs demands
# every variance leaf a positive scale and every bottom occupied
priorSampler$sampleVarianceForestFromPrior()
priorSampler$storeState()
drawnState <- priorSampler$state
restored <- dbarts(
  xPrior,
  yPrior,
  test = xPrior[1:10, , drop = FALSE],
  variance = varianceForest(n.trees = 5L),
  control = priorControl,
  n.trees = 20L
)
expect_silent(status <- restored$setState(drawnState))
expect_true(status)

# a homoscedastic sampler has nothing to draw: not a refusal, and not a
# generator call either, so the next draws are the ones it would have made
homoControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  updateState = FALSE,
  seed = 41L
)
homo <- dbarts(xPrior, yPrior, control = homoControl, n.trees = 20L)
homoBefore <- homo$run(5L, 4L)
# a homoscedastic run still carries its sigma draws and no variance channel
expect_identical(length(homoBefore$sigma), 4L)
expect_false("variance" %in% names(homoBefore))
homoAgain <- dbarts(xPrior, yPrior, control = homoControl, n.trees = 20L)
expect_silent(homoAgain$sampleVarianceForestFromPrior())
expect_identical(homoAgain$run(5L, 4L)$train, homoBefore$train)

# ---- getVariance: the current variance surface, read without a run ----
# The accessor reports exactly what a run records as `variance` and
# `varianceTest`, at the state the read finds rather than at a kept sample, so
# a host driving the sampler one sweep at a time - or drawing the surface from
# its prior - reads s^2(x) here instead of through a recorded channel.

set.seed(23L)
nAcc <- 200L
xAcc <- matrix(
  runif(nAcc * 2L),
  nAcc,
  2L,
  dimnames = list(NULL, c("a", "b"))
)
sAcc <- ifelse(xAcc[, 1L] < 0.5, 0.3, 1.5)
yAcc <- 2 * xAcc[, 2L] + sAcc * rnorm(nAcc)
xAccTest <- xAcc[1:10, , drop = FALSE]
accControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  updateState = FALSE,
  seed = 23L
)
accSampler <- dbarts(
  xAcc,
  yAcc,
  test = xAccTest,
  variance = varianceForest(n.trees = 5L),
  control = accControl,
  n.trees = 20L
)
accRun <- accSampler$run(20L, 4L)

# the state a recorded sweep left: the accessor and the channel agree bitwise,
# one column per chain
expect_equal(dim(accSampler$getVariance()), c(nAcc, 1L))
expect_equal(dim(accSampler$getVariance(test = TRUE)), c(10L, 1L))
expect_identical(as.vector(accSampler$getVariance()), accRun$variance[, 4L])
expect_identical(
  as.vector(accSampler$getVariance(test = TRUE)),
  accRun$varianceTest[, 4L]
)

# several chains report per chain, the channel's own chain margin
multiControl <- dbartsControl(
  n.chains = 3L,
  n.threads = 1L,
  n.samples = 2L,
  updateState = FALSE,
  seed = 24L
)
multiSampler <- dbarts(
  xAcc,
  yAcc,
  test = xAccTest,
  variance = varianceForest(n.trees = 5L),
  control = multiControl,
  n.trees = 20L
)
multiRun <- multiSampler$run(10L, 2L)
expect_identical(multiSampler$getVariance(), multiRun$variance[, 2L, ])
expect_identical(
  multiSampler$getVariance(test = TRUE),
  multiRun$varianceTest[, 2L, ]
)

# NULL exactly where the channels report nothing: no variance forest, and a
# test read with no test rows
homoAccessor <- dbarts(
  xAcc,
  yAcc,
  test = xAccTest,
  control = accControl,
  n.trees = 20L
)
expect_null(homoAccessor$getVariance())
expect_null(homoAccessor$getVariance(test = TRUE))
noTestSampler <- dbarts(
  xAcc,
  yAcc,
  variance = varianceForest(n.trees = 5L),
  control = accControl,
  n.trees = 20L
)
noTestSampler$run(5L, 1L)
expect_null(noTestSampler$getVariance(test = TRUE))
expect_true(all(noTestSampler$getVariance() > 0))

# the test read REBUILDS: it is maintained only at a recorded sweep, so a
# test-predictor swap has to move it. The new rows are training rows, so the
# two reads must agree entry for entry.
accSampler$setTestPredictor(xAcc[21:30, , drop = FALSE])
expect_identical(
  as.vector(accSampler$getVariance(test = TRUE)),
  accSampler$getVariance()[21:30, 1L]
)

# a prior draw moves the surface, and the accessor answers at the drawn trees
beforePriorDraw <- accSampler$getVariance()
accSampler$sampleVarianceForestFromPrior()
afterPriorDraw <- accSampler$getVariance()
expect_true(!identical(beforePriorDraw, afterPriorDraw))
expect_true(all(afterPriorDraw > 0))

# and the drawn factor is the calibrated one. One variance tree under a
# structure prior that practically never grows is a bare root, so the whole
# surface IS one leaf factor h, whose reciprocal is exactly
# chisq(nu) / (nu lambda^2) at the nu and lambda^2 the sigma prior is
# calibrated to: mean 1 and variance 2 / nu after scaling, so the band below is
# a closed-form standard error rather than a guess.
flatControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 1L,
  updateState = FALSE,
  seed = 25L
)
flatSampler <- dbarts(
  xAcc,
  yAcc,
  variance = varianceForest(n.trees = 1L, base = 1e-10),
  control = flatControl,
  n.trees = 20L
)
# the seeded surface before any draw is the variance the calibration is stated
# against, so nothing here assumes a response transform
initialVariance <- flatSampler$getVariance()[1L]
residDf <- flatSampler$model@resid.prior@df
rawScale <- qchisq(1 - flatSampler$model@resid.prior@quantile, residDf) /
  residDf
leafScale <- initialVariance * rawScale
numLeafDraws <- 2000L
leafDraws <- numeric(numLeafDraws)
bareRoot <- TRUE
for (i in seq_len(numLeafDraws)) {
  flatSampler$sampleVarianceForestFromPrior()
  surface <- flatSampler$getVariance()
  # a bare root is one factor: every row carries it
  bareRoot <- bareRoot && all(surface == surface[1L])
  leafDraws[i] <- leafScale / surface[1L]
}
expect_true(bareRoot)
standardError <- sqrt(2 / (residDf * numLeafDraws))
expect_true(abs(mean(leafDraws) - 1) < 5 * standardError)
expect_true(abs(2 / var(leafDraws) - residDf) < 0.6)

# ---- samplePriorPredictive(type = "ppd") on a heteroscedastic sampler ----
# The noise is the drawn s(x) itself, read at the rows being predicted. With
# the leaf prior tightened the mean forest's own prior spread is negligible, so
# the ppd's variance IS the prior mean of s^2(x) - which the accessor reports
# directly, and against which the draws are scored here.
ppdControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 4L,
  updateState = FALSE,
  seed = 26L
)
ppdTest <- xAcc[1:4, , drop = FALSE]
ppdSampler <- dbarts(
  xAcc,
  yAcc,
  test = ppdTest,
  variance = varianceForest(n.trees = 5L),
  leaf.prior = normal(k = 40),
  control = ppdControl,
  n.trees = 20L
)
set.seed(27L)
ppdDraws <- ppdSampler$samplePriorPredictive(
  x.test = ppdTest,
  n.samples = 500L,
  type = "ppd"
)
evDraws <- ppdSampler$samplePriorPredictive(
  x.test = ppdTest,
  n.samples = 500L,
  type = "ev"
)
expect_equal(dim(ppdDraws), c(500L, 4L))
expect_true(all(is.finite(ppdDraws)))

priorVariance <- replicate(500L, {
  ppdSampler$sampleVarianceForestFromPrior()
  ppdSampler$getVariance(test = TRUE)[, 1L]
})
# the mean forest contributes almost nothing at k = 40, and what remains is
# the drawn surface: a heavy-tailed mean, hence the factor-of-two band
expect_true(all(apply(evDraws, 2L, var) < 0.1 * apply(ppdDraws, 2L, var)))
varianceRatio <- apply(ppdDraws, 2L, var) / rowMeans(priorVariance)
expect_true(all(varianceRatio > 0.5 & varianceRatio < 2))

# the "ev" surface carries no noise at all, so it is untouched by the lift
expect_true(all(is.finite(evDraws)))

# ---- getVariance at the other reachable states ----
# A state a sweep produced has the channel as its oracle; anywhere else the
# oracle is the test read, which rebuilds from the trees in force - and the
# test rows here are training rows, so the two must agree entry for entry.

stateRows <- 41:50
stateControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 2L,
  updateState = TRUE,
  seed = 28L
)
makeStateSampler <- function(control) {
  dbarts(
    xAcc,
    yAcc,
    test = xAcc[stateRows, , drop = FALSE],
    variance = varianceForest(n.trees = 5L),
    control = control,
    n.trees = 20L
  )
}

# updateState = TRUE serializes after every sweep; the read is still of the
# live trees, not of the stored blob
stateSampler <- makeStateSampler(stateControl)
stateRun <- stateSampler$run(10L, 2L)
expect_identical(as.vector(stateSampler$getVariance()), stateRun$variance[, 2L])
expect_identical(
  stateSampler$getVariance()[stateRows, 1L],
  as.vector(stateSampler$getVariance(test = TRUE))
)

# a state round trip carries the surface entry for entry, on both arms: the
# test product is rebuilt from the restored trees, setState leaving it stale
donorTrain <- stateSampler$getVariance()
donorTest <- stateSampler$getVariance(test = TRUE)
restored <- makeStateSampler(stateControl)
invisible(restored$run(5L, 1L))
restored$setState(stateSampler$state)
expect_identical(restored$getVariance(), donorTrain)
expect_identical(restored$getVariance(test = TRUE), donorTest)

# and so does copy(), which installs that same state
copied <- stateSampler$copy()
expect_identical(copied$getVariance(), donorTrain)
expect_identical(copied$getVariance(test = TRUE), donorTest)

# keepTrees puts the saved draws in front of predict; the accessor still reads
# the trees in force, so a prior draw moves it
keepControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 2L,
  updateState = FALSE,
  keepTrees = TRUE,
  seed = 29L
)
keepSampler <- makeStateSampler(keepControl)
keepRun <- keepSampler$run(10L, 2L)
expect_identical(as.vector(keepSampler$getVariance()), keepRun$variance[, 2L])
keepBefore <- keepSampler$getVariance()
keepSampler$sampleVarianceForestFromPrior()
expect_false(identical(keepBefore, keepSampler$getVariance()))
expect_identical(
  keepSampler$getVariance()[stateRows, 1L],
  as.vector(keepSampler$getVariance(test = TRUE))
)

# ---- a residual prior df of 2 or below beside two or more variance trees ----
# each tree's prior is calibrated to the residual prior's mean of sigma^2,
# which is infinite there, so creation by every door and setModel refuse it by
# name; one variance tree takes the residual prior itself, at any df
set.seed(31)
xDf <- matrix(runif(100L), 50L, 2L)
yDf <- xDf[, 1L] + rnorm(50L)
dfControl <- dbartsControl(
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  updateState = FALSE,
  seed = 5L
)
dfRefusal <- function(df, numTrees = 40L) {
  paste0(
    "a variance forest of ",
    numTrees,
    " trees does not support a residual prior df of ",
    df,
    ": its leaves are calibrated to the prior mean of sigma^2, which is ",
    "infinite at df 2 or below; give chisq() a df above 2, or use ",
    "varianceForest(n.trees = 1)"
  )
}
for (df in c(1.5, 2)) {
  expect_error(
    dbarts(
      xDf,
      yDf,
      family = gaussian(sigma = chisq(df, 0.9)),
      variance = TRUE,
      control = dfControl,
      n.trees = 5L
    ),
    dfRefusal(df),
    fixed = TRUE
  )
  # a specification builds no sampler, so the R surface refuses it alone
  expect_error(
    dbartsSpec(
      dbartsData(xDf, yDf),
      family = gaussian(sigma = chisq(df, 0.9)),
      variance = TRUE,
      n.trees = 5L
    ),
    dfRefusal(df),
    fixed = TRUE
  )
  expect_error(
    bart(
      xDf,
      yDf,
      family = gaussian(sigma = chisq(df, 0.9)),
      variance = varianceForest(n.trees = 2L),
      n.trees = 5L,
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      verbose = FALSE
    ),
    dfRefusal(df, 2L),
    fixed = TRUE
  )
  expect_error(
    dbarts:::holdingBartNotices(bart(
      xDf,
      yDf,
      sigdf = df,
      variance = TRUE,
      n.trees = 5L,
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      verbose = FALSE
    )),
    dfRefusal(df),
    fixed = TRUE
  )
}
oneTree <- dbarts(
  xDf,
  yDf,
  family = gaussian(sigma = chisq(1.5, 0.9)),
  variance = varianceForest(n.trees = 1L),
  control = dfControl,
  n.trees = 5L
)
expect_true(all(is.finite(oneTree$run()$variance)))
# setModel refuses before anything is written: the sampler runs on as a twin
# never handed the model does
twin <- function() {
  dbarts(xDf, yDf, variance = TRUE, control = dfControl, n.trees = 5L)
}
refused <- twin()
untouched <- twin()
newModel <- refused$model
newModel@resid.prior <- dbartsPriors$chisq(1.5, 0.9)
expect_error(refused$setModel(newModel), dfRefusal(1.5), fixed = TRUE)
expect_identical(refused$model, untouched$model)
expect_identical(refused$run(), untouched$run())
# the bridge's own install refuses it as well, before anything is written,
# where the R surface's check is passed by
bridgeRefused <- twin()
bridgeUntouched <- twin()
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setModel,
    bridgeRefused$getPointer(),
    newModel,
    bridgeRefused$data,
    bridgeRefused$control
  ),
  dfRefusal(1.5),
  fixed = TRUE
)
expect_identical(bridgeRefused$run(), bridgeUntouched$run())
rm(bridgeRefused, bridgeUntouched)
# above df 2 the same install is taken
newModel@resid.prior <- dbartsPriors$chisq(2.5, 0.9)
refused$setModel(newModel)
expect_true(all(is.finite(refused$run()$variance)))
# the bridge refuses a model of its own that the R surface never checked
expect_error(
  new(
    "dbartsSampler",
    dfControl,
    `slot<-`(
      untouched$model,
      "resid.prior",
      value = dbartsPriors$chisq(2, 0.9)
    ),
    untouched$data
  ),
  dfRefusal(2),
  fixed = TRUE
)
rm(
  xDf,
  yDf,
  dfControl,
  dfRefusal,
  df,
  oneTree,
  twin,
  refused,
  untouched,
  newModel
)

# ---- a held sigma has no place beside a variance forest ----
set.seed(12, sample.kind = "Rejection")
xHeld <- cbind(runif(30), runif(30))
yHeld <- rnorm(30)
heldRefusal <- "sigma = fixed() cannot be used with a variance forest"
expect_error(
  bart(
    xHeld,
    yHeld,
    family = gaussian(sigma = fixed(0.01)),
    variance = TRUE,
    verbose = FALSE
  ),
  heldRefusal,
  fixed = TRUE
)
expect_error(
  dbarts(
    xHeld,
    cbind(exp(yHeld), 1),
    family = aft(sigma = fixed(0.01)),
    variance = TRUE
  ),
  heldRefusal,
  fixed = TRUE
)
expect_error(
  dbartsSpec(
    data = dbartsData(xHeld, yHeld),
    family = gaussian(sigma = fixed(0.01)),
    variance = TRUE
  ),
  heldRefusal,
  fixed = TRUE
)
heldSampler <- dbarts(
  xHeld,
  yHeld,
  variance = TRUE,
  control = dbartsControl(n.chains = 1L, n.threads = 1L)
)
heldModel <- heldSampler$model
heldModel@resid.prior <- dbartsPriors$fixed(0.01)
expect_error(heldSampler$setModel(heldModel), heldRefusal, fixed = TRUE)
rm(xHeld, yHeld, heldRefusal, heldSampler, heldModel)
