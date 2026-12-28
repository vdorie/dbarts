source(system.file("common", "hillData.R", package = "dbarts"), local = TRUE)
source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

# test that dbarts sampler settors raise errors
train <- data.frame(y = testData$y, x = testData$x, z = testData$z)
test <- data.frame(x = testData$x, z = 1 - testData$z)

control <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 1L,
  n.thin = 5L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  verbose = FALSE
)
sampler <- dbarts::dbarts(y ~ x + z, train, test, control = control)

expect_error(
  sampler$setControl("not-a-control"),
  "'control' must inherit from dbartsControl"
)
expect_error(
  sampler$setResponse(numeric(0L)),
  paste0("y must be of length equal to ", nrow(train))
)

# new() on a spec made with the default control names the control and the
# count it left for the fitting function to fill in
defaultSpec <- dbarts::dbartsSpec(dbarts::dbartsData(y ~ x + z, train))
expect_error(
  new(
    "dbartsSampler",
    defaultSpec$control,
    defaultSpec$model,
    defaultSpec$data
  ),
  "the control's 'n.samples' is NA",
  fixed = TRUE
)
rm(defaultSpec)

# a pair of successes and failures names itself, not a length it never was
expect_error(
  sampler$setResponse(cbind(train$y, 1 - train$y)),
  paste0(
    "y must be of length equal to ",
    nrow(train),
    ", one value per observation; a two-column y, the successes and failures ",
    "of a binomial response, is not this sampler's response"
  ),
  fixed = TRUE
)

expect_error(
  sampler$setOffset(numeric(0L)),
  "length of replacement offset is not equal to number of observations"
)
expect_error(
  sampler$setPredictor(numeric(0L), 1L),
  paste0("'x' must have length ", nrow(train))
)
expect_error(
  sampler$setPredictor(testData$z, 3L),
  "column '3' is out of range"
)
# a fractional column is refused, naming the argument, rather than silently
# truncated (coerceOrError's integer branch)
expect_error(
  sampler$setPredictor(testData$z, 1.5),
  "'column' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  sampler$setTestPredictor(numeric(0L), 1L),
  paste0("'x.test' must have length ", nrow(test))
)
expect_error(
  sampler$setTestPredictor(numeric(0L)),
  "number of columns in 'x.test' must be equal to that of 'x'"
)
expect_error(
  sampler$setTestPredictor(testData$z, 3L),
  "column '3' is out of range"
)
expect_error(
  sampler$setTestPredictor(testData$z, 1.5),
  "'column' must be a whole number; got '1.5'",
  fixed = TRUE
)

n <- length(testData$y)
expect_error(
  sampler$setPredictor(matrix(numeric(n * 3L), n)),
  paste0(
    "dimension of x must be equal to ",
    ncol(dbarts:::dataPredictors(sampler$data)),
    ": a full update takes one column per predictor, and 'column' updates one"
  ),
  fixed = TRUE
)
expect_error(
  sampler$setPredictor(matrix(numeric((n - 1L) * 2L), n - 1L)),
  paste0(
    "dimension of x must be equal to ",
    nrow(dbarts:::dataPredictors(sampler$data))
  )
)
expect_error(
  sampler$setPredictor(matrix(numeric(n * 2L), n), 1L),
  "'x' must have 1 column"
)

# setResponse/setWeights/setOffset/setSigma reject the same class of bad
# input dbartsData's construction/validity reject, and do so before any
# sampler state is touched (the rejected value never reaches data@... or
# the engine)

yBad <- testData$y
yBad[1L] <- NA
yBefore <- unname(model.frame(sampler$data)[[1L]])
expect_error(sampler$setResponse(yBad), "response contains missing values")
expect_identical(unname(model.frame(sampler$data)[[1L]]), yBefore)

weightsBefore <- model.frame(sampler$data)[["(weights)"]]
expect_error(
  sampler$setWeights(rep(1, n - 1L)),
  "'weights' must have the same length as 'y'"
)
expect_identical(model.frame(sampler$data)[["(weights)"]], weightsBefore)

# NA and NaN case weights are refused as missing, a negative one as off the
# support; the direct-.Call route below meets the family weight policy, which
# states the same rule for the surfaces with no R layer ahead of them.
weightsBad <- rep(1, n)
weightsBad[1L] <- NA_real_
expect_error(sampler$setWeights(weightsBad), "'weights' cannot be NA")
expect_identical(model.frame(sampler$data)[["(weights)"]], weightsBefore)

weightsBad <- rep(1, n)
weightsBad[1L] <- NaN
expect_error(sampler$setWeights(weightsBad), "'weights' cannot be NA")
expect_identical(model.frame(sampler$data)[["(weights)"]], weightsBefore)

weightsBad <- rep(1, n)
weightsBad[1L] <- -1
expect_error(
  sampler$setWeights(weightsBad),
  "'weights' must all be non-negative"
)
expect_identical(model.frame(sampler$data)[["(weights)"]], weightsBefore)

expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setWeights,
    sampler$getPointer(),
    c(NaN, rep(1, n - 1L)),
    FALSE,
    FALSE,
    NULL
  ),
  "gaussian case weights must be finite and non-negative"
)
expect_identical(model.frame(sampler$data)[["(weights)"]], weightsBefore)

offsetBad <- rep(0, n)
offsetBad[1L] <- NA
offsetBefore <- model.frame(sampler$data)[["(offset)"]]
expect_error(sampler$setOffset(offsetBad), "'offset' contains missing values")
expect_identical(model.frame(sampler$data)[["(offset)"]], offsetBefore)

sigmasBefore <- sampler$getSigmas()
expect_error(sampler$setSigma(c(1, 2)), "'sigma' must be of length 1")
expect_identical(sampler$getSigmas(), sigmasBefore)
expect_error(sampler$setSigma(NA_real_), "'sigma' must be finite and positive")
expect_identical(sampler$getSigmas(), sigmasBefore)
expect_error(sampler$setSigma(-1), "'sigma' must be finite and positive")
expect_identical(sampler$getSigmas(), sigmasBefore)

# a well-formed value is installed on the gaussian sampler the rejections above
# left untouched
sampler$setSigma(2)
expect_equal(sampler$getSigmas(), 2)

# setSigma is refused where the residual standard deviation is not a free
# parameter: the binary/latent families pin it at 1 by the model definition,
# and a heteroscedastic sampler's variance forest owns the residual scale. In
# both cases the value would be installed with the redraw that corrects it
# gated off, silently rescaling every leaf posterior precision. The predicate
# is the FAMILY, not "sigma is fixed": a gaussian sigma = fixed() prior
# sampler pins sigma too, and driving it per sweep is the supported outer-Gibbs
# conditioning idiom, asserted positively below.
xErr <- cbind(x = testData$x)
yBinary <- as.double(testData$z.0)
sampler.probit <- dbarts::dbarts(
  xErr,
  yBinary,
  family = "probit",
  control = control
)
expect_error(
  sampler.probit$setSigma(2),
  "response family fixes the residual standard deviation"
)
sampler.logistic <- dbarts::dbarts(
  xErr,
  yBinary,
  family = "logistic",
  control = control
)
expect_error(
  sampler.logistic$setSigma(2),
  "response family fixes the residual standard deviation"
)

sampler.variance <- dbarts::dbarts(
  y ~ x + z,
  train,
  control = control,
  variance = varianceForest(n.trees = 10L)
)
expect_error(
  sampler.variance$setSigma(2),
  "variance forest owns the residual scale"
)

# the two permitted fixed-sigma cases: gaussian + sigma = fixed() (the
# outer-Gibbs conduit stan4bart's mvbart drives) and aft, whose sigma is drawn
# conjugately like gaussian's
sampler.fixed <- dbarts::dbarts(
  y ~ x + z,
  train,
  family = gaussian(sigma = fixed(1)),
  control = control
)
sampler.fixed$setSigma(0.4)
expect_equal(sampler.fixed$getSigmas(), 0.4)

sampler.aft <- dbarts::dbarts(
  xErr,
  cbind(time = exp(scale(testData$y)[, 1L]), status = testData$z.0),
  family = "aft",
  control = control
)
sampler.aft$setSigma(0.7)
expect_equal(sampler.aft$getSigmas(), 0.7)

# The transactional and per-observation predictor entries are accepted on a
# heteroscedastic sampler: the two-phase revalidation and the session's cell
# guard reach the variance forest, so every variance tree is re-routed with the
# mean ones or the change is refused - the transaction rolling back, or the row
# declining. The forced paths, setCutPoints and setData re-route it too
# (setData resizes its n-sized buffers first), and are covered by the mutation
# test file.
# Its own sampler: these entries now INSTALL, so driving them on
# sampler.variance would move the surface the recalibration assertions below
# measure.
sampler.mutable <- dbarts::dbarts(
  y ~ x + z,
  train,
  control = control,
  variance = varianceForest(n.trees = 10L)
)
xVariance <- as.matrix(train[, c("x", "z")])
xReplacement <- xVariance
xReplacement[, 1L] <- rev(xVariance[, 1L])
# a single column without forceUpdate is the transactional path (a whole
# matrix defaults to the forced one, which is routed and tested elsewhere). A
# row-reversal preserves every value and so every cut, but re-routes rows: the
# verdict is the engine's, and both arms leave a runnable sampler
expect_true(is.logical(sampler.mutable$setPredictor(xReplacement[, 1L], 1L)))
expect_true(any(sampler.mutable$setPredictor(
  xReplacement[, 1L],
  1L,
  forceUpdate = "partial"
)))
expect_true(any(dbarts::updatePredictorPerObservationJointly(
  list(sampler.mutable),
  xReplacement[, 1L],
  "x"
)))
expect_true(all(is.finite(sampler.mutable$run(0L, 2L)$variance)))

# the residual prior calibrates the variance forest's scale leaf rather than a sigma
# that is not a parameter here, so setModel recalibrates the leaf from the
# incoming triple instead of refusing it. A prior
# this tight swamps the residuals: every leaf factor is drawn at essentially
# its prior value, so the surface collapses onto sigest^2 * scale wherever the
# data would have put it (it sat 20% below that pin beforehand).
varianceSurface <- sampler.variance$run(100L, 50L)$variance
expect_true(sd(varianceSurface) / mean(varianceSurface) > 0.5)
modelWithNewPrior <- sampler.variance$model
modelWithNewPrior@resid.prior@df <- 2000
modelWithNewPrior@resid.prior@quantile <- 0.001
sampler.variance$setModel(modelWithNewPrior)
recalibrated <- sampler.variance$run(0L, 50L)$variance
pinned <- attr(sampler.variance$data, "sigma")^2 * qchisq(0.999, 2000) / 2000
expect_true(sd(recalibrated) / mean(recalibrated) < 0.1)
expect_true(abs(mean(recalibrated) / pinned - 1) < 0.05)
expect_true(abs(mean(varianceSurface) / pinned - 1) > 0.1)

# and sigma stays pinned across setModel: under a variance forest it is not a
# parameter, so neither branch of the model's sigma clause may move it
pinnedSigma <- sampler.variance$getSigmas()
sampler.variance$setModel(sampler.variance$model)
expect_true(all(sampler.variance$run(0L, 5L)$sigma == pinnedSigma))
expect_equal(sampler.variance$getSigmas(), pinnedSigma)
# non-vacuity: the same recipe moves sigma where it IS a parameter
sampler.homoscedastic <- dbarts::dbarts(y ~ x + z, train, control = control)
homoscedasticSigma <- sampler.homoscedastic$getSigmas()
sampler.homoscedastic$setModel(sampler.homoscedastic$model)
expect_true(
  any(sampler.homoscedastic$run(0L, 5L)$sigma != homoscedasticSigma)
)

# a warm start carries the donor's variance trees where both have a variance
# forest; where one side alone has it, the trees go in, the donor's variance
# trees left behind or the destination's started as a new fit's
donor.variance <- dbarts::dbarts(
  y ~ x + z,
  train,
  control = control,
  variance = varianceForest(n.trees = 10L)
)
invisible(donor.variance$run(0L, 1L))
donor.homoscedastic <- dbarts::dbarts(y ~ x + z, train, control = control)
invisible(donor.homoscedastic$run(0L, 1L))
expect_true(sampler.homoscedastic$installTrees(donor.variance))
expect_true(sampler.variance$installTrees(donor.homoscedastic))
# two heteroscedastic samplers agree on the shape, and the donor's variance
# trees now ride the install; the state-level gate is in tests/cpp
expect_silent(sampler.variance$installTrees(donor.variance))

# The response-side conduits re-anchor the variance forest along with the
# transform: the scale leaf is restated from the residual prior on the new
# working scale and the drawn surface is carried into those units with it, so
# updateScale = TRUE is supported here as it is homoscedastically. The
# fresh-versus-swapped identity behind that is in
# test-heteroscedastic-mutation.R.
expect_silent(sampler.variance$setResponse(train$y, updateScale = TRUE))
expect_silent(sampler.variance$setOffset(rep(0.5, n), updateScale = TRUE))
expect_silent(sampler.variance$setResponse(train$y))
expect_silent(sampler.variance$setOffset(rep(0.5, n)))

# A binary sampler's latents are drawn against y directly, so an out-of-support
# swap is silently garbage rather than an error; mutation now accepts exactly
# what creation accepts. The refusal names the family, not the length.
binaryRefusal <- "must be coded 0 or 1"
expect_error(sampler.probit$setResponse(rnorm(length(yBinary))), binaryRefusal)
expect_error(sampler.logistic$setResponse(yBinary + 0.5), binaryRefusal)
# a well-formed swap still lands
sampler.probit$setResponse(1 - yBinary)
expect_identical(
  unname(model.frame(sampler.probit$data)[[1L]]),
  1 - yBinary
)

# the weight-change refusal names the family that refuses: the single message
# it used to carry told an aft, ordinal or nbinom caller about "a binary
# response" they never asked for
expect_error(
  sampler.aft$setWeights(rep(
    1,
    length(unname(model.frame(sampler.aft$data)[[1L]]))
  )),
  "aft \\(survival\\) models do not support case weights"
)

# $run's numBurnIn/numSamples refuse a fractional double, naming the
# argument, rather than silently truncating it (coerceOrError's integer
# branch)
expect_error(
  sampler$run(numBurnIn = 1.5, numSamples = 1L),
  "'numBurnIn' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  sampler$run(numBurnIn = 1L, numSamples = 1.5),
  "'numSamples' must be a whole number; got '1.5'",
  fixed = TRUE
)

# a positionally-supplied second argument to $setResponse warns once per
# session that it now sets updateScale, not updateState; reset the flag so
# this pin does not depend on suite execution order. onceWarnState is an
# environment (reference semantics), so a two-step extract-then-assign
# mutates the same one the package uses - pkg:::name$key <- value is not
# valid R (name is not itself an assignable slot of the pkg:::-selected
# binding).
onceWarnState <- dbarts:::onceWarnState
onceWarnState$setResponsePositionalUpdateScale <- NULL
yForResponse <- unname(model.frame(sampler$data)[[1L]])
warnings.setResponsePositional <- captureWarnings({
  sampler$setResponse(yForResponse, TRUE)
  sampler$setResponse(yForResponse, TRUE)
})
expect_equal(length(warnings.setResponsePositional), 1L)
expect_match(
  conditionMessage(warnings.setResponsePositional[[1L]]),
  "second argument to \\$setResponse is 'updateScale'"
)
# class pin needs its own fresh firing - the once-per-session flag the
# block above just set stays TRUE otherwise, and the class is orthogonal to
# that flag regardless
onceWarnState$setResponsePositionalUpdateScale <- NULL
warnings.setResponsePositionalClass <- captureWarnings(
  sampler$setResponse(yForResponse, TRUE)
)
expect_equal(length(warnings.setResponsePositionalClass), 1L)
expect_match(
  conditionMessage(warnings.setResponsePositionalClass[[1L]]),
  "second argument to .setResponse"
)
# a named call never warns, whichever name is used
warnings.setResponseNamed <- captureWarnings(
  sampler$setResponse(yForResponse, updateScale = TRUE)
)
expect_equal(length(warnings.setResponseNamed), 0L)
warnings.setResponseNamedState <- captureWarnings(
  sampler$setResponse(yForResponse, updateState = FALSE)
)
expect_equal(length(warnings.setResponseNamedState), 0L)
# a call naming updateScale first still leaves one unnamed argument (y,
# positional second), but only one - not the two-unnamed-argument shape the
# warning targets - so it does not warn either
warnings.setResponseNamedFirst <- captureWarnings(
  sampler$setResponse(updateScale = FALSE, yForResponse)
)
expect_equal(length(warnings.setResponseNamedFirst), 0L)

rm(
  binaryRefusal,
  sampler.mutable,
  xVariance,
  xReplacement,
  varianceSurface,
  modelWithNewPrior,
  recalibrated,
  pinned,
  pinnedSigma,
  homoscedasticSigma,
  sampler.homoscedastic,
  donor.variance,
  donor.homoscedastic,
  n,
  sampler,
  control,
  test,
  train,
  yBad,
  yBefore,
  weightsBefore,
  weightsBad,
  offsetBad,
  offsetBefore,
  sigmasBefore,
  xErr,
  yBinary,
  sampler.probit,
  sampler.logistic,
  sampler.variance,
  sampler.fixed,
  sampler.aft,
  onceWarnState,
  yForResponse,
  warnings.setResponsePositional,
  warnings.setResponsePositionalClass,
  warnings.setResponseNamed,
  warnings.setResponseNamedState
)

rm(testData)
