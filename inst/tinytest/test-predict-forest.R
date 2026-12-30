# Out-of-sample per-forest replay: predict(type = "forest") on an
# amplitude-coupled fit, and the $predictForests method under it. The
# in-sample twin is test-bcf-forest-channel.R;
# the contract here is that the same quantity comes back at NEW rows, raw and
# per forest, with the recombination left to the caller.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(709)
n <- 60L
p <- 3L
x <- matrix(runif(n * p), n, p)
z <- rbinom(n, 1L, 0.5)
y <- 2 * sin(pi * x[, 1L]) + z * (1 + 2 * x[, 2L]) + rnorm(n, sd = 0.2)

nNew <- 25L
xNew <- matrix(runif(nNew * p), nNew, p)

n.samples <- 6L
twoForests <- list(
  dbarts::dbartsForests$forest(),
  dbarts::dbartsForests$forest(basis = ~ factor(z))
)

# keepTrees rides the SAMPLING run only, as bart() turns it on: the store is a
# circular buffer, so recording burn-in sweeps too would rotate the saved slots
# away from the recorded draws the identity below reads.
keptControlPredictForest <- function(n.chains = 1L, keepTrees = FALSE) {
  dbartsControl(
    n.threads = 1L,
    n.chains = n.chains,
    n.samples = n.samples,
    n.burn = 2L,
    keepTrees = keepTrees,
    updateState = FALSE,
    seed = 709L
  )
}

fitFromPredictForest <- function(forests, n.chains = 1L, combineChains = TRUE) {
  sampler <- dbarts(
    x,
    y,
    forests = forests,
    control = keptControlPredictForest(n.chains),
    n.trees = 8L
  )
  burn <- dbarts:::runWithBurnIn(
    sampler,
    sampler$control,
    TRUE,
    combineChains
  )
  dbarts:::packageBartResults(
    sampler,
    burn$samples,
    burn$burnInSigma,
    burn$burnInK,
    TRUE
  )
}

fit <- fitFromPredictForest(twoForests)

# --- shape and naming: the in-sample channel's layout at the new rows ---
predicted <- predict(fit, xNew, type = "forest")
expect_equal(dim(predicted), c(n.samples, nNew, 2L))
expect_identical(dimnames(predicted)[[3L]], c("forest1", "factor(z)"))
expect_true(all(is.finite(predicted)))

# --- the identity: replayed at the TRAINING rows, the per-forest channel is
# the one the run recorded. Not bitwise - each forest's running total is kept
# by difference updates and carries their additive rounding, while the replay
# sums the saved leaves afresh - so the same 1e-12 bar
# test-argument-surface.R's reconstruction identity uses.
inSample <- extract(fit, type = "forest")
atTraining <- predict(fit, x, type = "forest")
expect_equal(dim(atTraining), dim(inSample))
expect_true(max(abs(atTraining - inSample)) < 1e-12)

# --- and the whole point of the channel: with the caller's own bases, the
# three-line recombination reproduces a fit at new rows, exactly as the
# in-sample identity does. response.shift and the glue belong to the
# combination, which is why neither is folded into what comes back.
shift <- fit$fit$getLeafPrior(1L)$response.shift
glueForest <- attr(fit$glue, "forest")
source(
  system.file("common", "recombine.R", package = "dbarts"),
  local = TRUE
)
expect_true(
  max(abs(recombine(atTraining, fit$bases, n) - fit$yhat.train)) < 1e-12
)
# the same arithmetic at the new rows is finite and moves with the basis: a
# control-row and a treated-row recombination differ by the treatment forest
zeroBasis <- list(NULL, unname(cbind(rep(1, nNew), rep(0, nNew))))
oneBasis <- list(NULL, unname(cbind(rep(0, nNew), rep(1, nNew))))
newAtZero <- recombine(predicted, zeroBasis, nNew)
newAtOne <- recombine(predicted, oneBasis, nNew)
expect_true(all(is.finite(newAtZero)) && all(is.finite(newAtOne)))
expect_true(max(abs(newAtOne - newAtZero)) > 1e-6)

# --- forest selection reuses extract's vocabulary, and always keeps the
# trailing margin ---
byIndex <- predict(fit, xNew, type = "forest", forest = 2L)
byName <- predict(fit, xNew, type = "forest", forest = "forest2")
expect_equal(dim(byIndex), c(n.samples, nNew, 1L))
expect_identical(byIndex, byName)
expect_equal(byIndex[,, 1L], predicted[,, 2L])
expect_error(
  predict(fit, xNew, type = "forest", forest = "forest3"),
  pattern = "'forest' names no forest of this model: \"forest3\""
)
expect_error(
  predict(fit, xNew, type = "forest", forest = 3L),
  pattern = "index must be between"
)

# --- chains: combineChains folds and splits the same way the in-sample
# channel does ---
fit2 <- fitFromPredictForest(twoForests, n.chains = 2L)
combined <- predict(fit2, xNew, type = "forest")
split <- predict(fit2, xNew, type = "forest", combineChains = FALSE)
expect_equal(dim(combined), c(2L * n.samples, nNew, 2L))
expect_equal(dim(split), c(2L, n.samples, nNew, 2L))
expect_equal(split[1L, , , ], combined[seq_len(n.samples), , ])
splitSecond <- predict(
  fit2,
  xNew,
  type = "forest",
  forest = 2L,
  combineChains = FALSE
)
expect_identical(splitSecond, split[,,, 2L, drop = FALSE])

# --- refusals ---
# an offset shifts the recombination, never one forest's own total
expect_error(
  predict(fit, xNew, type = "forest", offset = rep(0.5, nNew)),
  pattern = "takes no offset"
)
# a fit with no per-forest reporting, by the same predicate extract reads
plainFit <- fitFromPredictForest(NULL)
expect_error(
  predict(plainFit, xNew, type = "forest"),
  pattern = "per-forest reporting"
)
# the engine gate itself, reached through the sampler surface: a single-forest
# sampler and a multinomial one both report no per-forest fits, the latter
# although its raw per-category totals are perfectly well defined
expect_error(
  plainFit$fit$predictForests(xNew),
  pattern = "no per-forest fits"
)
yMulti <- factor(c("lo", "mid", "hi")[1L + (z + as.integer(x[, 3L] > 0.5))])
multiFit <- bart(
  x,
  yMulti,
  family = "multinomial",
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 2L,
  n.samples = n.samples,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_error(
  multiFit$fit$predictForests(xNew),
  pattern = "no per-forest fits"
)

# a numeric matrix of codes on a factor design is refused by name, as predict
# does, and a data frame of labels is coded
dfFactor <- data.frame(x1 = x[, 1L], f = factor(sample(c("a", "b"), n, TRUE)))
factorSampler <- dbarts(
  y ~ x1 + f,
  dfFactor,
  forests = twoForests,
  control = keptControlPredictForest(keepTrees = TRUE),
  n.trees = 8L
)
factorSampler$run(2L, n.samples)
newFactor <- data.frame(
  x1 = xNew[, 1L],
  f = factor(rep(c("a", "b"), length.out = nNew))
)
expect_error(
  factorSampler$predictForests(cbind(xNew[, 1L], 1)),
  pattern = "'x.test' is a numeric matrix, but the predictor 'f' is a factor"
)
expect_equal(
  dim(factorSampler$predictForests(newFactor)),
  c(nNew, 2L, n.samples)
)

# --- a stored state round trip replays the same forests: the trees ride the
# state, so a reloaded sampler answers identically without re-running ---
sampler <- dbarts(
  x,
  y,
  forests = twoForests,
  control = keptControlPredictForest(keepTrees = TRUE),
  n.trees = 8L
)
sampler$run(2L, n.samples)
before <- sampler$predictForests(xNew)
expect_equal(dim(before), c(nNew, 2L, n.samples))
sampler$storeState()
reloaded <- reloadOf(sampler)
expect_true(max(abs(reloaded$predictForests(xNew) - before)) < 1e-12)

# --- forestFits' own storage shape can be 4-d: n.chains > 1 with
# combineChains = FALSE stores (chains, samples, obs, forests), so the forest
# margin is the LAST axis, not the third - predict(type = "forest") must read
# it off the same axis extract's reshape-first path already does ---
fit3 <- fitFromPredictForest(twoForests, n.chains = 2L, combineChains = FALSE)
expect_equal(length(dim(fit3$forestFits)), 4L)
predicted3 <- predict(fit3, xNew, type = "forest")
expect_equal(dim(predicted3), c(2L * n.samples, nNew, 2L))
expect_identical(dimnames(predicted3)[[3L]], c("forest1", "factor(z)"))

byIndex3 <- predict(fit3, xNew, type = "forest", forest = 2L)
byName3 <- predict(fit3, xNew, type = "forest", forest = "forest2")
expect_identical(byIndex3, byName3)
expect_equal(byIndex3[,, 1L], predicted3[,, 2L])

inSample3 <- extract(fit3, type = "forest")
atTraining3 <- predict(fit3, x, type = "forest")
expect_equal(dim(atTraining3), dim(inSample3))
expect_true(max(abs(atTraining3 - inSample3)) < 1e-12)

# --- newdata may arrive sparse: a bare dgCMatrix rides resident through the
# same funnel the "bart" channel uses ---
if (requireNamespace("Matrix", quietly = TRUE)) {
  xNewSparse <- as(as(xNew, "CsparseMatrix"), "generalMatrix")
  predictedSparse <- predict(fit, xNewSparse, type = "forest")
  expect_equal(dim(predictedSparse), dim(predicted))
  expect_true(max(abs(predictedSparse - predicted)) < 1e-12)
}
