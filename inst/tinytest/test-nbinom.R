# The negative-binomial (count) R surface: explicit family dispatch
# and refusals, response and shape validation, fit-object shapes, the
# shape draws and mean-count reporting, prediction, offset (log-exposure)
# semantics, state save/load through the R surface, setResponse mutation
# semantics (r kept), and a seeded statistical recovery smoke. The
# exact-posterior gate lives in benchmarks/R/negbin-exact.R.

source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)

set.seed(99)
n <- 200L
x <- matrix(runif(n * 3L), n, 3L)
etaTrue <- 0.9 * (x[, 1L] - 0.5) + 0.6 * (x[, 2L] - 0.5)
y <- rnbinom(n, size = 5L, mu = exp(etaTrue))
x.test <- matrix(runif(10L * 3L), 10L, 3L)

n.samples <- 60L
n.burn <- 30L
n.trees <- 15L

# --- explicit family = "nbinom" on a bart fit: no auto, a distinct class ---

fit <- bart(
  x,
  y,
  test = x.test,
  family = "nbinom",
  n.samples = n.samples,
  n.burn = n.burn,
  n.trees = n.trees,
  n.chains = 1L,
  verbose = FALSE,
  keepTrees = TRUE
)
expect_inherits(fit, "bartNegbin")
expect_false(inherits(fit, "bart"))
expect_equal(fit$family, "nbinom")

# a count response under family = "auto" is a plain numeric (gaussian) fit -
# counts carry no unambiguous class, so nbinom is never inferred
suppressMessages(
  fitAuto <- bart(
    x,
    y,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = n.trees,
    n.chains = 1L,
    verbose = FALSE
  )
)
expect_equal(fitAuto$family, "gaussian")

# --- channel shapes: mean counts, log means, and the shape draws ---

expect_equal(dim(fit$yhat.train), c(n.samples, n))
expect_equal(dim(fit$yhat.test), c(n.samples, 10L))
expect_equal(dim(fit$latent.train), c(n.samples, n))
expect_equal(dim(fit$latent.test), c(n.samples, 10L))
expect_equal(length(fit$shape), n.samples)
expect_equal(dim(fit$varcount), c(n.samples, 3L))
expect_equal(length(fit$y), n)
# mean counts are positive, and so are the shape draws, each a new number
expect_true(all(fit$yhat.train > 0))
expect_true(all(fit$shape > 0 & is.finite(fit$shape)))
expect_identical(anyDuplicated(fit$shape), 0L)
# the forest models the log mean: mu = exp(link) holds draw by draw, and r
# does not enter it
expect_equal(fit$yhat.train, exp(fit$latent.train))

# --- fitted ---

meanCounts <- fitted(fit)
expect_equal(length(meanCounts), n)
expect_true(all(meanCounts > 0))
expect_equal(meanCounts, colMeans(fit$yhat.train))
latentMean <- fitted(fit, type = "bart")
expect_equal(length(latentMean), n)
expect_equal(latentMean, colMeans(fit$latent.train))

# --- extract ---

expect_equal(extract(fit, type = "ev"), fit$yhat.train)
expect_equal(extract(fit, type = "bart"), fit$latent.train)
expect_equal(extract(fit, type = "bart", sample = "test"), fit$latent.test)
ppd <- extract(fit, type = "ppd")
expect_equal(dim(ppd), c(n.samples, n))
expect_true(all(ppd >= 0 & ppd == round(ppd)))

# --- residuals: observed count minus posterior-mean count ---

res <- residuals(fit)
expect_equal(length(res), n)
expect_equal(res, y - fitted(fit))

# --- predict: replay reproduces the recorded test channels (draw-neutral) ---

expect_equal(predict(fit, x.test), fit$yhat.test)
expect_equal(predict(fit, x.test, type = "bart"), fit$latent.test)
ppdNew <- predict(fit, x.test, type = "ppd")
expect_equal(dim(ppdNew), c(n.samples, 10L))
expect_true(all(ppdNew >= 0 & ppdNew == round(ppdNew)))

# a log-exposure offset scales the mean counts multiplicatively
evPlain <- predict(fit, x.test, type = "ev")
evDoubled <- predict(fit, x.test, type = "ev", offset = rep(log(2), 10L))
expect_equal(evDoubled, 2 * evPlain)
# a single value recycles over the predicted rows; a missing value, alone or
# in a per-row vector, is refused rather than giving NA predictions
expect_identical(predict(fit, x.test, type = "ev", offset = log(2)), evDoubled)
expect_error(predict(fit, x.test, offset = NA), "'offset' has missing values")
expect_error(
  predict(fit, x.test[1L, , drop = FALSE], offset = NA_real_),
  "'offset' has missing values"
)
expect_error(
  predict(fit, x.test, offset = c(NA, rep(0, 9L))),
  "'offset' has missing values"
)

# --- predict requires keepTrees ---

fitNoTrees <- bart(
  x,
  y,
  family = "nbinom",
  n.samples = 20L,
  n.burn = 10L,
  n.trees = n.trees,
  n.chains = 1L,
  verbose = FALSE
)
expect_error(predict(fitNoTrees, x.test), pattern = "keepTrees")

# --- keepSampler retains $fit independent of keepTrees ---
fitKeepSampler <- bart(
  x,
  y,
  family = "nbinom",
  n.samples = 20L,
  n.burn = 10L,
  n.trees = n.trees,
  n.chains = 1L,
  verbose = FALSE,
  keepSampler = TRUE,
  keepTrees = FALSE
)
expect_false(is.null(fitKeepSampler$fit))
rm(fitKeepSampler)

# --- the retained $fit is the engine that ran: reads and mutations
# succeed, and getShape() answers with the fit's own last r ---
expect_equal(ncol(dbarts:::dataPredictors(fit$fit$data)), ncol(x))
expect_equal(predict(fit, x.test), fit$yhat.test)
expect_equal(fit$fit$getShape(), fit$shape[n.samples])
expect_silent(fit$fit$setResponse(as.double(y)))
expect_identical(
  unname(model.frame(fit$fit$data)[[1L]]),
  as.double(y)
)
expect_silent(fit$fit$setData(dbartsData(x, as.double(y))))
expect_silent(invisible(fit$fit$run(0L, 1L)))

# --- print names the family and reports the shape ---

printed <- capture.output(print(fit))
expect_true(any(grepl("negative binomial", printed)))
expect_true(any(grepl("shape", printed)))

# --- multi-chain shapes, uncombined ---

fit2c <- bart(
  x,
  y,
  family = "nbinom",
  n.samples = 20L,
  n.burn = 10L,
  n.trees = n.trees,
  n.chains = 2L,
  combineChains = FALSE,
  verbose = FALSE,
  keepTrees = TRUE
)
expect_equal(dim(fit2c$yhat.train), c(2L, 20L, n))
expect_equal(dim(fit2c$shape), c(2L, 20L))
expect_equal(
  dim(predict(fit2c, x.test, combineChains = FALSE)),
  c(2L, 20L, 10L)
)

# --- fixed shape: r held at the supplied number, whole or not, below 1 too ---

for (shape in c(4, 0.6)) {
  fitFixed <- bart(
    x,
    y,
    family = nbinom(shape = shape),
    n.samples = 20L,
    n.burn = 10L,
    n.trees = n.trees,
    n.chains = 1L,
    verbose = FALSE
  )
  # a held shape is no channel of draws; the fit says the number it was held at
  expect_null(fitFixed$shape)
  expect_identical(fitFixed$fixed$shape, shape)
  expect_true(all(is.finite(fitFixed$yhat.train)))
}

# --- validation refusals ---

expect_error(
  dbarts(x, y - 1, family = "nbinom"),
  pattern = "non-negative integer"
)
expect_error(
  dbarts(x, y + 0.5, family = "nbinom"),
  pattern = "non-negative integer"
)
for (shape in list(-3, 0, Inf, c(1, 2), "2")) {
  expect_error(
    dbartsFamilies$nbinom(shape = shape),
    "nbinom 'shape' must be NULL (estimate it) or a single positive number",
    fixed = TRUE
  )
}
expect_error(
  dbarts(x, y, family = "nbinom", weights = runif(n, 0.5, 2)),
  pattern = "weights"
)
# weights identically 1 are kept as given and run as none
samplerW1 <- dbarts(x, y, family = "nbinom", weights = rep(1, n))
expect_identical(model.frame(samplerW1$data)[["(weights)"]], rep(1, n))
# weights of 0 and 1 name the rows in the data set and ride the data object,
# as on probit and ordinal; the log-likelihood is NaN at a 0
mask01 <- rep_len(c(1, 1, 0), n)
samplerMask <- dbarts(x, y, family = "nbinom", weights = mask01)
expect_identical(model.frame(samplerMask$data)[["(weights)"]], mask01)
expect_null(dbarts:::dataActive(samplerMask$data))
fitMask <- bart(
  x,
  y,
  family = "nbinom",
  weights = mask01,
  n.samples = 5L,
  n.burn = 5L,
  n.trees = 10L,
  n.chains = 1L,
  verbose = FALSE
)
expect_identical(fitMask$active, mask01)
loglikMask <- extract(fitMask, type = "loglik")
expect_true(all(is.nan(loglikMask[, mask01 == 0])))
expect_true(all(is.finite(loglikMask[, mask01 == 1])))

# xbart refuses the count family (family-vector omission)
expect_error(
  xbart(x, y, family = "nbinom", n.samples = 10L, n.reps = 1L),
  "'family' should be one of"
)

# --- dbarts()-direct sampler: coding, attribute, leaf.scale, and state ---

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = TRUE
)
sampler <- dbarts(
  x,
  y,
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
expect_equal(sampler$model@family, "nbinom")
expect_equal(sampler$model@shape, -1)
# the log-mean anchor, with k drawn under the binary families' chi(1.5, 2)
expect_equal(sampler$model@leaf.scale, 3)
expect_true(is(sampler$model@leaf.hyperprior, "dbartsChiHyperprior"))

invisible(sampler$run(20L, 5L))
state1 <- sampler$state
expect_true(state1[[1L]]$shape > 0)
expect_true(is.finite(state1[[1L]]$shape))
expect_equal(length(state1[[1L]]$latents), n)

# a zero (default) offset is kept for this fixed-unit-scale family, as probit's
offsetSampler <- dbarts(
  x,
  y,
  family = "nbinom",
  offset = rep(0, n),
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
expect_false(is.null(model.frame(offsetSampler$data)[["(offset)"]]))

# --- state save/load through the R surface: restore is deterministic ---

saved <- sampler$state
samplerB <- dbarts(
  x,
  y,
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
samplerC <- dbarts(
  x,
  y,
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
samplerB$setState(saved)
samplerC$setState(saved)
statesAgree(samplerB$state, saved)
expect_identical(samplerB$state[[1L]]$shape, saved[[1L]]$shape)
rB <- samplerB$run(0L, 5L)
rC <- samplerC$run(0L, 5L)
expect_identical(rB$train, rC$train)

# any positive shape is taken with a state, and no other
otherShape <- saved
otherShape[[1L]]$shape <- 0.37
samplerC$setState(otherShape)
expect_identical(samplerC$getShape(), 0.37)
otherShape[[1L]]$shape <- 0
expect_error(samplerC$setState(otherShape), "not consistent with this sampler")
rm(otherShape)

# the state carries the log-mean shift c as the increasing pair (c, c + 1); a
# state without it - (0, 0), every state written before the log-mean model -
# is refused rather than installed without its shift
expect_equal(saved[[1L]]$fit.scale[1L], log(sum(y) / n))
expect_identical(saved[[1L]]$fit.scale[2L], saved[[1L]]$fit.scale[1L] + 1)
unshifted <- saved
unshifted[[1L]]$fit.scale <- c(0, 0)
expect_error(samplerC$setState(unshifted), "not consistent with this sampler")
rm(unshifted)

# an nbinom sampler refuses a state lacking its shape/latents block
gaussSampler <- dbarts(x, as.double(y), verbose = FALSE)
invisible(gaussSampler$run(5L, 2L))
expect_error(
  samplerB$setState(gaussSampler$state),
  "'state' length must equal number of chains"
)

# --- mutation semantics: setResponse keeps r and omega ---

before <- sampler$state
rBefore <- before[[1L]]$shape
latentsBefore <- before[[1L]]$latents

set.seed(101)
swap <- sample.int(n, 40L)
yNew <- y
yNew[swap] <- rnbinom(40L, size = 5L, mu = 3)
# updateState = TRUE re-stores the state so the post-mutation snapshot reflects
# the swap (the $state field is otherwise a stale stored copy)
sampler$setResponse(as.double(yNew), updateState = TRUE)

after <- sampler$state
# the count swap draws nothing: r and the omega latents are kept for the next
# sweep to draw against the new counts
expect_identical(after[[1L]]$shape, rBefore)
expect_identical(after[[1L]]$latents, latentsBefore)

# the support rule creation applies is applied at mutation too, the cap on a
# count's size with it (below); a non-finite element is refused ahead of the
# support rule, as for every family.
countRefusal <- "family \"nbinom\" requires a non-negative integer"
expect_error(
  sampler$setResponse(replace(as.double(yNew), 1L, -1)),
  countRefusal
)
expect_error(
  sampler$setResponse(replace(as.double(yNew), 1L, 2.5)),
  countRefusal
)
expect_error(
  sampler$setResponse(replace(as.double(yNew), 1L, Inf)),
  "response contains non-finite values"
)
# a refused swap leaves the installed response alone, and a valid one still
# lands afterwards
expect_identical(
  unname(model.frame(sampler$data)[[1L]]),
  as.double(yNew)
)
sampler$setResponse(as.double(replace(yNew, 1L, yNew[1L] + 1L)))
expect_identical(
  unname(model.frame(sampler$data)[[1L]]),
  as.double(replace(yNew, 1L, yNew[1L] + 1L))
)

# --- the magnitude cap: 1e6, at creation and on both mutation conduits ---
# the time a fit takes grows with its counts, so a count has a bound,
# which creation and every conduit that swaps y state alike (the flat C
# surface's half is in test-capi.R)
capRefusal <- paste0(
  "counts no larger than 1000000; the time a fit takes grows with its ",
  "counts"
)
overBound <- as.double(replace(y, 1L, 1000001))
expect_error(dbarts(x, overBound, family = "nbinom"), capRefusal)

capSampler <- dbarts(
  x,
  as.double(y),
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
expect_error(capSampler$setResponse(overBound), capRefusal)
expect_error(capSampler$setData(dbartsData(x, overBound)), capRefusal)
# a refused swap leaves the installed response alone, and both conduits still
# take an in-bound one
expect_identical(
  unname(model.frame(capSampler$data)[[1L]]),
  as.double(y)
)
capSampler$setResponse(as.double(replace(y, 1L, y[1L] + 1L)))
capSampler$setData(dbartsData(x, as.double(y)))
expect_identical(
  unname(model.frame(capSampler$data)[[1L]]),
  as.double(y)
)
# the bound itself is IN - the comparison is > and not >= - so a response whose
# largest count is exactly 1e6 builds
atBound <- dbarts(
  x,
  as.double(replace(y, 1L, 1000000)),
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = n.trees
)
expect_equal(max(unname(model.frame(atBound$data)[[1L]])), 1e6)

# --- recovery: mean-count calibration and r, statistically ---

set.seed(4242)
nRec <- 400L
xRec <- matrix(runif(nRec * 2L), nRec, 2L)
fRec <- 0.8 * sin(2 * pi * xRec[, 1L]) + 0.4 * (xRec[, 2L] - 0.5)
muRec <- exp(fRec)
rTrue <- 5L
yRec <- rnbinom(nRec, size = rTrue, mu = muRec)

fitRec <- bart(
  xRec,
  yRec,
  family = "nbinom",
  n.samples = 250L,
  n.burn = 150L,
  n.trees = 50L,
  n.chains = 1L,
  verbose = FALSE
)
muHat <- fitted(fitRec)
# mean counts track the truth
expect_true(mean(abs(muHat - muRec)) < 0.6)
# at means near 1, r is barely identified (the variance mu + mu^2 / r is
# close to mu); at the mixing gate's means, about 8, it is, and the draws
# leave the cold start of 8 and bracket rTrue
yRec8 <- rnbinom(nRec, size = rTrue, mu = 8 * muRec)
fitRec8 <- bart(
  xRec,
  yRec8,
  family = "nbinom",
  n.samples = 250L,
  n.burn = 150L,
  n.trees = 50L,
  n.chains = 1L,
  verbose = FALSE
)
rBand <- quantile(fitRec8$shape, c(0.025, 0.975), names = FALSE)
expect_true(rBand[1L] <= rTrue && rTrue <= rBand[2L])
expect_true(abs(mean(fitRec8$shape) - rTrue) < 2)
expect_true(mean(fitRec8$shape == 8) < 0.5)

# --- type synonyms: "response" and "link" are the predict.glm spellings of
# "ev" and "bart", accepted here exactly as on a "bart" fit ---

expect_identical(extract(fit, type = "response"), extract(fit, type = "ev"))
expect_identical(extract(fit, type = "link"), extract(fit, type = "bart"))
expect_identical(fitted(fit, type = "link"), fitted(fit, type = "bart"))
expect_identical(
  predict(fit, x.test, type = "response"),
  predict(fit, x.test, type = "ev")
)
expect_identical(
  predict(fit, x.test, type = "link"),
  predict(fit, x.test, type = "bart")
)
# a value this family does not offer refuses against the set it does
expect_error(predict(fit, x.test, type = "forest"), "type must be in 'ev'")

# defaultLeafScale's switch() has an explicit default arm: a family with no
# leaf scale defined errors by name rather than returning NULL silently
expect_error(
  dbarts:::defaultLeafScale("hazard"),
  "no leaf scale is defined for family \"hazard\""
)

# --- extract's combineChains formal, honored instead of returning the
# fit's own stored layout ---

combinedEv <- extract(fit2c, type = "ev")
expect_equal(dim(combinedEv), c(40L, n))
splitBart <- extract(fit2c, type = "bart", combineChains = FALSE)
expect_equal(dim(splitBart), c(2L, 20L, n))

# --- extract(type = "loglik"): dnbinom(y, size = shape, mu = yhat.train)
# against an independently coded oracle; extract-only, sample = "test"
# refused, dims = dim(ev) (no K margin for this family) ---

ll <- extract(fit, type = "loglik")
ev <- extract(fit, type = "ev")
oracleLl <- dnbinom(y, size = fit$shape[1L], mu = ev[1L, ], log = TRUE)
expect_equal(ll[1L, ], oracleLl, tolerance = 1e-12)
expect_equal(dim(ll), dim(ev))
expect_error(
  extract(fit, type = "loglik", sample = "test"),
  "no test response exists"
)
expect_error(predict(fit, x.test, type = "loglik"), "type must be in")
expect_error(fitted(fit, type = "loglik"), "type must be in")

# --- fitted/predict's ci.level: a plain 3-column matrix (no K margin) ---

fitCi <- fitted(fit, ci.level = 0.9)
expect_equal(dim(fitCi), c(n, 3L))
expect_equal(colnames(fitCi), c("est", "ci.lower", "ci.upper"))
predCi <- predict(fit, x.test, ci.level = 0.9)
expect_equal(dim(predCi), c(10L, 3L))

# --- bart-family-only formals refused by name ---

expect_error(
  extract(fit, forest = 1L),
  "'forest' is not used by extract on a bartNegbin fit",
  fixed = TRUE
)
expect_error(
  extract(fit, contribution = TRUE),
  "'contribution' is not used by extract on a bartNegbin fit",
  fixed = TRUE
)
expect_error(
  predict(fit, x.test, forest = 1L),
  "'forest' is not used by predict on a bartNegbin fit",
  fixed = TRUE
)
# 'sample' is a real argument of fitted.bartNegbin now (test-fitted-sample-
# order.R covers the general case); this fit carries a test channel, so it is
# reachable rather than refused
expect_equal(
  fitted(fit, sample = "test"),
  dbarts:::channelMeans(fit$yhat.test)
)
expect_error(
  residuals(fit, type = "bart"),
  "'type' is not used by residuals on a bartNegbin fit",
  fixed = TRUE
)

# --- own-class extract's 'sample' validation shares bart's wording ---

expect_error(extract(fit, sample = "bogus"), "sample must be in 'train'")

# --- plotTree/survivalProbabilities refused by name ---

expect_error(
  plotTree(fit),
  "plotTree is defined for bart and dbartsSampler fits",
  fixed = TRUE
)
expect_error(
  survivalProbabilities(fit),
  "survivalProbabilities applies to a discrete-time hazard fit",
  fixed = TRUE
)

# --- plot(object): shape step-trace + counts panel, and the caller's
# par is restored afterward - assert restoration against a sentinel value
# distinct from both the plot's own layout and the device default ---

pdf(NULL)
par(mfrow = c(3L, 3L))
plot(fit)
restoredMfrow <- par("mfrow")
dev.off()
expect_equal(restoredMfrow, c(3L, 3L))

# --- extract(type = "shape"): the per-draw shape r ---

d <- extract(fit, type = "shape")
expect_equal(d, fit$shape)
rm(d)

# --- extract(type = "k"): k is drawn under chi(1.5, 2) by default and its
# --- draws are packaged, one per kept draw; a named sd reports the spread ---

kDraws <- extract(fit, type = "k")
expect_equal(length(kDraws), n.samples)
expect_true(all(kDraws > 0) && length(unique(kDraws)) > 1L)
expect_equal(
  extract(fit, type = "leaf.prior.sd"),
  fit$leaf.prior$k.scale / kDraws
)
expect_error(extract(fit, type = "k", sample = "train"), "sample")
fitSd <- bart(
  x,
  y,
  family = "nbinom",
  leaf.prior = normal(sd = invchi(1.5, 1.5)),
  n.samples = 10L,
  n.burn = 5L,
  n.trees = n.trees,
  n.chains = 1L,
  verbose = FALSE
)
# named by sd, k is still the sampler's: a drawn k, and the spread is the
# anchor over it
expect_equal(length(fitSd[["k"]]), 10L)
expect_equal(
  extract(fitSd, type = "leaf.prior.sd"),
  fitSd$leaf.prior$k.scale / extract(fitSd, type = "k")
)
fitFixedK <- bart(
  x,
  y,
  family = "nbinom",
  k = 2,
  n.samples = 10L,
  n.burn = 5L,
  n.trees = n.trees,
  n.chains = 1L,
  verbose = FALSE
)
# a fixed k is no channel, and extract returns it as the one number
expect_null(fitFixedK[["k"]])
expect_null(fitFixedK$k)
expect_identical(extract(fitFixedK, type = "k"), 2)
expect_identical(extract(fitFixedK, type = "k", combineChains = FALSE), 2)
expect_equal(
  extract(fitFixedK, type = "leaf.prior.sd"),
  fitFixedK$leaf.prior$k.scale / 2
)
rm(kDraws, fitSd, fitFixedK)

rm(
  combinedEv,
  splitBart,
  ll,
  ev,
  oracleLl,
  fitCi,
  predCi,
  restoredMfrow
)

# --- fitted(type = "ppd"): a Monte Carlo mean over ppd draws, near the
# --- posterior mean of the same quantity at a loose tolerance - placed at
# --- the file's end since it is the one fitted() arm that consumes RNG ---
fittedPpd <- fitted(fit, type = "ppd")
expect_equal(length(fittedPpd), n)
expect_true(all(fittedPpd >= 0))
expect_equal(fittedPpd, fitted(fit, type = "ev"), tolerance = 0.5)

# predict(type = "ppd") pairs each mean-count draw with its own draw's
# shape whichever layout the fit stored and the caller asks for, and draws
# in the split layout's chain-fastest order, as extract does, taking the
# counts to the caller's layout after
x.pair <- data.frame(x = runif(60L))
y.pair <- rnbinom(60L, size = 4L, mu = 3 * exp(x.pair$x))
newdata.pair <- data.frame(x = c(0.2, 0.8))
mergeChains <- function(split) {
  matrix(aperm(split, c(2L, 1L, 3L)), prod(dim(split)[1:2]), dim(split)[3L])
}
for (fitCombined in c(TRUE, FALSE)) {
  fit.pair <- bart(
    x.pair,
    y.pair,
    family = "nbinom",
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 25L,
    n.burn = 20L,
    n.trees = 10L,
    keepTrees = TRUE,
    combineChains = fitCombined,
    verbose = FALSE,
    seed = 1L
  )
  means <- predict(fit.pair, newdata.pair, combineChains = FALSE)
  # samples x chains, laid out chain-fastest as the split means' draw margin is
  r <- as.vector(t(fit.pair$shape.raw))
  set.seed(3L)
  expected <- array(
    rnbinom(length(means), size = rep(r, 2L), mu = as.vector(means)),
    dim(means)
  )
  for (predictCombined in c(TRUE, FALSE)) {
    set.seed(3L)
    ppd <- predict(
      fit.pair,
      newdata.pair,
      type = "ppd",
      combineChains = predictCombined
    )
    expect_equal(
      as.vector(ppd),
      as.vector(if (predictCombined) mergeChains(expected) else expected)
    )
  }

  # under one seed the merged counts at newdata are the merge of the
  # per-chain call's, and newdata at the training rows is the call with no
  # newdata, with the chains merged or not
  set.seed(4L)
  merged <- predict(fit.pair, newdata.pair, type = "ppd")
  set.seed(4L)
  perChain <- predict(
    fit.pair,
    newdata.pair,
    type = "ppd",
    combineChains = FALSE
  )
  expect_identical(dim(perChain), c(2L, 25L, 2L))
  expect_identical(as.vector(merged), as.vector(mergeChains(perChain)))
  for (predictCombined in c(TRUE, FALSE)) {
    set.seed(5L)
    atTraining <- predict(
      fit.pair,
      x.pair,
      type = "ppd",
      combineChains = predictCombined
    )
    set.seed(5L)
    noNewdata <- predict(
      fit.pair,
      type = "ppd",
      combineChains = predictCombined
    )
    expect_equal(atTraining, noNewdata)
  }
}
rm(
  x.pair,
  y.pair,
  newdata.pair,
  mergeChains,
  fitCombined,
  fit.pair,
  predictCombined,
  means,
  r,
  expected,
  ppd,
  merged,
  perChain,
  atTraining,
  noNewdata
)

# --- nbinom() written as a call draws the shape as the token does: the
# --- model's resolved shape, not the family object's setting, says held ---

# the family reaches bart() through the dots, where a call resolves in the
# family vocabulary as if written in bart()'s own call
drawnShapeFit <- function(...) {
  bart(
    x,
    y,
    test = x.test,
    ...,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = n.trees,
    n.chains = 2L,
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE,
    keepTrees = TRUE
  )
}
fitToken <- drawnShapeFit(family = "nbinom")
expect_true(length(unique(as.vector(fitToken$shape))) > 1L)
expect_null(fitToken$fixed$shape)
for (fitCall in list(
  drawnShapeFit(family = nbinom()),
  drawnShapeFit(family = nbinom(shape = NULL)),
  drawnShapeFit(family = dbartsFamilies$nbinom())
)) {
  expect_identical(fitCall$yhat.train, fitToken$yhat.train)
  expect_identical(fitCall$shape, fitToken$shape)
  expect_identical(fitCall$shape.raw, fitToken$shape.raw)
  expect_identical(fitCall$fixed, fitToken$fixed)
  set.seed(4L)
  ppdCall <- extract(fitCall, type = "ppd")
  set.seed(4L)
  expect_identical(ppdCall, extract(fitToken, type = "ppd"))
  set.seed(5L)
  ppdCall <- predict(fitCall, x.test[1:3, , drop = FALSE], type = "ppd")
  set.seed(5L)
  expect_identical(
    ppdCall,
    predict(fitToken, x.test[1:3, , drop = FALSE], type = "ppd")
  )
  expect_identical(
    extract(fitCall, type = "loglik"),
    extract(fitToken, type = "loglik")
  )
  # the summary prints the call, which spells the family as written
  fitCall$call <- fitToken$call
  expect_identical(
    capture.output(summary(fitCall)),
    capture.output(summary(fitToken))
  )
}
expect_false(any(grepl("Fixed", capture.output(summary(fitToken)))))
# a held shape is reported where it lives, fit$fixed, and only there
fitHeld <- drawnShapeFit(family = nbinom(4))
expect_identical(fitHeld$fixed$shape, 4)
expect_null(fitHeld$shape)
expect_null(fitHeld$shape.raw)
rm(drawnShapeFit, fitToken, fitCall, ppdCall, fitHeld)

# --- counts swapped to nearly all 0: the recorded fits stay the trees' ---
# The log means in force are then far above the counts, and the shape's first
# draws can fall near 0, where the working response is near its inverse. The
# fits the sampler keeps must still be what its trees give, at every sweep and
# not only once it sums them, at its 100th.
set.seed(20261226)
n.zero <- 1000L
x.zero <- matrix(runif(n.zero * 3L), n.zero)
sampler.zero <- dbarts(
  x.zero,
  as.double(rpois(n.zero, 5)),
  family = "nbinom",
  control = control,
  verbose = FALSE,
  n.trees = 25L
)
invisible(sampler.zero$run(20L, 1L))
sampler.zero$setResponse(
  as.double(replace(numeric(n.zero), 1:2, 3)),
  updateScale = FALSE
)
gap.zero <- vapply(
  1:40,
  function(i) {
    recorded <- sampler.zero$run(0L, 1L)$train[, 1L]
    max(abs(recorded - as.numeric(sampler.zero$predict(x.zero))))
  },
  0
)
expect_true(max(gap.zero) < 1e-6)
