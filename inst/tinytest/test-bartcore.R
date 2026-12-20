# bartcore engine surface through the dbartsSampler methods (R/bartcore.R,
# src/bartcore/); the statistical-equivalence gates live outside the package
# in benchmarks/.

set.seed(99)
n <- 200L
p <- 5L
x <- matrix(runif(n * p), n, p)
f <- 10 * sin(pi * x[, 1L] * x[, 2L]) + 5 * x[, 4L]
y <- f + rnorm(n)
x.test <- matrix(runif(10L * p), 10L, p)
colnames(x) <- colnames(x.test) <- paste0("x", seq_len(p))

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler <- dbarts(x, y, test = x.test, control = control, n.trees = 50L)

result <- sampler$run(100L, 200L)

expect_equal(dim(result$train), c(n, 200L))
expect_equal(dim(result$test), c(10L, 200L))
expect_equal(dim(result$varcount), c(p, 200L))
expect_true(all(result$sigma > 0))

# the fit should explain most of the signal
fitMean <- rowMeans(result$train)
expect_true(mean((fitMean - f)^2) < 0.25 * mean((mean(y) - f)^2))

# embedded-Gibbs pattern: mutate offset between single draws
sampler$setOffset(rep(0.5, n))
result.offset <- sampler$run(0L, 1L)
expect_equal(dim(result.offset$train), c(n, 1L))

sampler$setResponse(y + 1)
result.response <- sampler$run(0L, 1L)
expect_true(mean(result.response$train) > mean(result.offset$train))

# no latents for a continuous response
expect_null(sampler$getLatents())

# binary response: probit latents match the response's signs; k pinned so
# this exercises the fixed-k path (the default binary chi hyperprior is
# tested below)
y.binary <- rbinom(n, 1L, pnorm(scale(f)))
sampler.binary <- dbarts(
  x,
  y.binary,
  control = control,
  leaf.prior = normal(2),
  n.trees = 50L
)
invisible(sampler.binary$run(50L, 1L))

latents <- sampler.binary$getLatents()
expect_equal(length(latents), n)
expect_true(
  all(latents[y.binary == 1L] > 0) && all(latents[y.binary == 0L] < 0)
)

# fixed-k runs return no k samples
expect_null(result$k)

# the default binary spec uses the chi hyperprior on k
sampler.chik <- dbarts(x, y.binary, control = control, n.trees = 50L)
result.chik <- sampler.chik$run(50L, 30L)
expect_equal(length(result.chik$k), 30L)
expect_true(all(result.chik$k > 0) && sd(result.chik$k) > 0)

# predictor mutation; on dedicated copies of x, since column and
# per-observation updates write into the borrowed matrix in place
x.mut <- x + 0
sampler.mut <- dbarts(x.mut, y, control = control, n.trees = 50L)
invisible(sampler.mut$run(100L, 1L))

# an identity swap is always accepted; degenerate predictors would empty a
# leaf in some tree and roll back
expect_true(sampler.mut$setPredictor(x.mut + 0, forceUpdate = FALSE))
x.degenerate <- matrix(0.5, n, p)
expect_false(sampler.mut$setPredictor(x.degenerate, forceUpdate = FALSE))
expect_false(sampler.mut$setPredictor(
  x.degenerate,
  forceUpdate = FALSE,
  updateCutPoints = "position"
))
result.mut <- sampler.mut$run(0L, 5L)
expect_true(all(is.finite(result.mut$train)))

# column-subset update: tiny jitter is accepted, degenerate column rejected
x.jitter <- x.mut[, 2L] + rnorm(n, 0, 1e-4)
expect_true(sampler.mut$setPredictor(x.jitter, 2L))
expect_false(sampler.mut$setPredictor(rep(0.5, n), 2L))
expect_error(
  sampler.mut$setPredictor(rep(0.5, n), p + 1L),
  "column '6' is out of range"
)

# per-observation update: extreme values install except where an observation
# is the last occupant of a leaf
installed <- sampler.mut$setPredictor(rep(10, n), 1L, forceUpdate = "partial")
expect_equal(length(installed), n)
expect_true(any(installed) && any(!installed))
result.perobs <- sampler.mut$run(0L, 5L)
expect_true(all(is.finite(result.perobs$train)))

# forced degenerate update collapses emptied splits instead of rolling back;
# a forced whole-matrix update returns nothing, and installs the matrix
sampler.mut$setPredictor(
  x.degenerate,
  forceUpdate = TRUE,
  updateCutPoints = "position"
)
expect_identical(
  unname(dbarts:::dataPredictors(sampler.mut$data)),
  x.degenerate
)
result.forced <- sampler.mut$run(0L, 2L)
expect_true(all(is.finite(result.forced$train)))

# joint per-observation update: one mask, all-or-none across samplers that
# share an index-aligned column
x.jointA <- x + 0
x.jointB <- x + 0
x.jointB[, 2L:p] <- matrix(runif(n * (p - 1L)), n, p - 1L)
y.jointB <- -2 * x.jointB[, 1L] + rnorm(n)
colnames(x.jointA) <- colnames(x.jointB) <- paste0("x", seq_len(p))
sampler.jointA <- dbarts(x.jointA, y, control = control, n.trees = 50L)
sampler.jointB <- dbarts(x.jointB, y.jointB, control = control, n.trees = 50L)
invisible(sampler.jointA$run(100L, 1L))
invisible(sampler.jointB$run(100L, 1L))

installed.joint <- updatePredictorPerObservationJointly(
  list(sampler.jointA, sampler.jointB),
  rep(10, n),
  1L
)
expect_equal(length(installed.joint), n)
expect_true(any(installed.joint) && any(!installed.joint))
expect_true(all(is.finite(
  sampler.jointA$run(0L, 1L)$train
)))
expect_true(all(is.finite(
  sampler.jointB$run(0L, 1L)$train
)))

# quantile cut points and heterogeneous n.cuts
x.quants <- x + 0
x.quants[, 3L] <- round(x.quants[, 3L], 1L) # 11 levels -> 10 quantile cuts
control.quants <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler.quants <- dbarts(
  x.quants,
  y,
  control = control.quants,
  n.trees = 50L,
  useQuantiles = TRUE,
  n.cuts = c(100L, 50L, 100L, 100L, 25L)
)
result.quants <- sampler.quants$run(100L, 100L)
expect_equal(dim(result.quants$train), c(n, 100L))
fitMean.quants <- rowMeans(result.quants$train)
expect_true(mean((fitMean.quants - f)^2) < 0.25 * mean((mean(y) - f)^2))

# a coarser column refreshes quantile cuts to the fewer points its values
# induce: unforced it is taken or declined, forced it is taken
coarse.quants <- round(x.quants[, 3L] * 2) / 2
refreshed.quants <- sampler.quants$setPredictor(
  coarse.quants,
  3L,
  updateCutPoints = "position"
)
expect_true(isTRUE(refreshed.quants) || isFALSE(refreshed.quants))
expect_null(sampler.quants$setPredictor(
  coarse.quants,
  3L,
  forceUpdate = TRUE,
  updateCutPoints = "position"
))
sampler.quants$storeState()
expect_identical(
  length(attr(sampler.quants$state, "cutPoints")[[3L]]),
  length(unique(coarse.quants)) - 1L
)
expect_true(all(is.finite(sampler.quants$run(0L, 2L)$train)))

# explicit cut points: installing a coarse grid collapses orphaned splits
sampler.mut$setCutPoints(c(0.25, 0.5, 0.75), 1L)
result.cuts <- sampler.mut$run(0L, 2L)
expect_true(all(is.finite(result.cuts$train)))
expect_error(
  sampler.mut$setCutPoints(c(0.5, 0.5), 1L),
  pattern = "a cut point may appear only once"
)

# multiple chains: per-chain slabs with a trailing chain dimension, run on
# worker threads; each chain gets its own generator seeded from R's stream
control.chains <- dbartsControl(
  n.chains = 2L,
  n.threads = 2L,
  updateState = FALSE
)
sampler.chains <- dbarts(
  x + 0,
  y,
  test = x.test,
  control = control.chains,
  n.trees = 50L
)
result.chains <- sampler.chains$run(100L, 60L)
expect_equal(dim(result.chains$sigma), c(60L, 2L))
expect_equal(dim(result.chains$train), c(n, 60L, 2L))
expect_equal(dim(result.chains$test), c(10L, 60L, 2L))
expect_equal(dim(result.chains$varcount), c(p, 60L, 2L))
expect_true(all(result.chains$sigma > 0))
expect_false(identical(result.chains$sigma[, 1L], result.chains$sigma[, 2L]))
fitMean.chains <- rowMeans(result.chains$train, dims = 1L)
expect_true(mean((fitMean.chains - f)^2) < 0.25 * mean((mean(y) - f)^2))

# transactions span chains; the sampler stays runnable afterward
expect_false(sampler.chains$setPredictor(
  matrix(0.5, n, p),
  forceUpdate = FALSE
))
installed.chains <- sampler.chains$setPredictor(
  rep(10, n),
  1L,
  forceUpdate = "partial"
)
expect_true(any(installed.chains) && any(!installed.chains))
expect_true(all(is.finite(
  sampler.chains$run(0L, 2L)$train
)))

# multi-chain binary: latents and k gain the chain dimension
sampler.chains.binary <- dbarts(
  x + 0,
  y.binary,
  control = control.chains,
  n.trees = 50L
)
result.chains.binary <- sampler.chains.binary$run(50L, 10L)
expect_equal(dim(result.chains.binary$k), c(10L, 2L))
latents.chains <- sampler.chains.binary$getLatents()
expect_equal(dim(latents.chains), c(n, 2L))

# the standard dbartsSampler surface
control.engine <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.burn = 100L,
  n.samples = 100L
)
x.engine <- x + 0
colnames(x.engine) <- paste0("x", seq_len(p))
sampler.engine <- dbarts(
  x.engine,
  y,
  test = x.test,
  control = control.engine,
  n.trees = 50L
)
r.engine <- sampler.engine$run()
expect_equal(dim(r.engine$train), c(n, 100L))
expect_equal(dim(r.engine$test), c(10L, 100L))
expect_true(all(r.engine$sigma > 0))
expect_true(
  mean((rowMeans(r.engine$train) - f)^2) < 0.25 * mean((mean(y) - f)^2)
)

# standard mutation methods route to the new engine
sampler.engine$setOffset(rep(0.5, n))
r.offset.engine <- sampler.engine$run(0L, 1L)
expect_equal(dim(r.offset.engine$train), c(n, 1L))
sampler.engine$setResponse(y + 1)
sampler.engine$setSigma(1.0)
expect_equal(length(sampler.engine$getSigmas()), 1L)
# the formal is held so it cannot be quietly repurposed - getLatents alone
# fills a caller's buffer in place
expect_error(
  sampler.engine$getSigmas(numeric(1)),
  "'result' is not used by getSigmas: this reader allocates its own vector",
  fixed = TRUE
)
# the refused call leaves the sampler untouched - the nullary read still works
expect_equal(length(sampler.engine$getSigmas()), 1L)

# column updates default to the transaction and resolve names
expect_true(sampler.engine$setPredictor(
  dbarts:::dataPredictors(sampler.engine$data)[, 2L] + rnorm(n, 0, 1e-4),
  "x2"
))
# full-matrix setPredictor defaults to forceUpdate = TRUE, which always
# installs and so returns NULL, invisibly; it replaces data@x wholesale
forcedReturn <- withVisible(
  sampler.engine$setPredictor(matrix(runif(n * p), n, p))
)
expect_null(forcedReturn$value)
expect_false(forcedReturn$visible)
rm(forcedReturn)
expect_true(all(is.finite(sampler.engine$run(0L, 2L)$train)))
# a degenerate matrix rolls back when not forced, and data@x is untouched
x.before <- dbarts:::dataPredictors(sampler.engine$data)
expect_false(sampler.engine$setPredictor(
  matrix(0.5, n, p),
  forceUpdate = FALSE
))
expect_identical(dbarts:::dataPredictors(sampler.engine$data), x.before)
# partial updates return the per-observation mask
installed.engine <- sampler.engine$setPredictor(
  rep(10, n),
  1L,
  forceUpdate = "partial"
)
expect_equal(length(installed.engine), n)

sampler.engine$setCutPoints(list(c(0.25, 0.5, 0.75)), 1L)
# one cut point vector is required per named column - a length mismatch is
# refused rather than recycled
expect_error(
  sampler.engine$setCutPoints(list(c(0.25, 0.5, 0.75)), 1:2),
  "one cut point vector per column"
)
# a fractional column is refused, naming the argument, rather than silently
# truncated (coerceOrError's integer branch)
expect_error(
  sampler.engine$setCutPoints(list(c(0.25, 0.5, 0.75)), 1.5),
  "'column' must be a whole number; got '1.5'",
  fixed = TRUE
)
sampler.engine$setTestPredictor(matrix(
  runif(10L * p),
  10L,
  p,
  dimnames = list(NULL, colnames(x.engine))
))
sampler.engine$setTestPredictor(runif(10L), 2L)
expect_true(all(is.finite(sampler.engine$run(0L, 2L)$test)))

# test data can be removed (bart's burn-in does this) and later restored
sampler.engine$setTestPredictorAndOffset(NULL, NULL)
expect_null(sampler.engine$data@x.test)
expect_null(sampler.engine$run(0L, 2L)$test)
sampler.engine$setTestPredictorAndOffset(x.test, rep(0.25, 10L))
expect_equal(sampler.engine$data@offset.test, rep(0.25, 10L))
expect_true(all(is.finite(sampler.engine$run(0L, 2L)$test)))

# printTrees dumps the live trees in the classic engine's format, one line
# per node
print.live <- capture.output(sampler.engine$printTrees(1L))
expect_equal(length(print.live), nrow(sampler.engine$getTrees(treeNums = 1L)))
expect_true(all(grepl(
  "^ *n: [0-9]+ TBN: [01]{3} Avail: [01]+ (var: [0-9]+ |ave: )",
  print.live
)))

# weights swap like the classic engine's: a pointer swap reflected in the
# data slot, nothing else touched
w.engine <- runif(n, 0.5, 1.5)
sampler.engine$setWeights(w.engine)
expect_equal(model.frame(sampler.engine$data)[["(weights)"]], w.engine)
expect_true(all(is.finite(sampler.engine$run(0L, 2L)$train)))
expect_error(sampler.engine$setWeights(rep(-1, n)), pattern = "non-negative")

# test offsets: created from a scalar offset the test offset starts at it and
# is its own from then on
sampler.offset <- dbarts(
  x.engine + 0,
  y,
  test = x.test,
  offset = 0.5,
  control = control.engine,
  n.trees = 50L
)
expect_equal(sampler.offset$data@offset.test, rep(0.5, 10L))
invisible(sampler.offset$run(20L, 1L))
# $setOffset says, once a session, that a test offset taken from the training
# one stays behind; the key is reset so each such call says it here
expectTestOffsetKept <- function(expr) {
  state <- dbarts:::onceWarnState
  state[["testOffsetKept"]] <- NULL
  expect_warning(
    expr,
    "changes the offset of the training rows only",
    class = "dbartsTestOffsetKeptWarning"
  )
}
expectTestOffsetKept(sampler.offset$setOffset(1.5))
expect_equal(sampler.offset$data@offset.test, rep(0.5, 10L))
offset.explicit <- seq_len(10L) / 10
sampler.offset$setTestOffset(offset.explicit)
expect_equal(sampler.offset$data@offset.test, offset.explicit)
expect_error(
  sampler.offset$setTestOffset(rep(0, 3L)),
  pattern = "same number of rows"
)

# recorded test fits carry exactly the test offset: the same creation seed
# with and without an offset differs by it alone
set.seed(11)
sampler.to1 <- dbarts(
  x.engine + 0,
  y,
  test = x.test,
  control = control.engine,
  n.trees = 50L
)
set.seed(11)
sampler.to2 <- dbarts(
  x.engine + 0,
  y,
  test = x.test,
  control = control.engine,
  n.trees = 50L
)
sampler.to2$setTestOffset(rep(2, 10L))
r.to1 <- sampler.to1$run(20L, 3L)
r.to2 <- sampler.to2$run(20L, 3L)
expect_identical(r.to1$train, r.to2$train)
expect_identical(r.to1$test + 2, r.to2$test)

# replacing test predictors alone keeps the offset only when the row count
# still matches; the combined setter changes both. Named like x.engine so
# the named/unnamed column-matching diagnostic does not fire here.
newTestPredictor <- matrix(
  runif(10L * p),
  10L,
  p,
  dimnames = list(NULL, colnames(x.engine))
)
expect_silent(sampler.to2$setTestPredictor(newTestPredictor))
expect_error(
  sampler.to2$setTestPredictor(matrix(
    runif(5L * p),
    5L,
    p,
    dimnames = list(NULL, colnames(x.engine))
  )),
  pattern = "together"
)
sampler.to2$setTestPredictorAndOffset(
  matrix(runif(5L * p), 5L, p, dimnames = list(NULL, colnames(x.engine))),
  rep(1, 5L)
)
expect_equal(sampler.to2$data@offset.test, rep(1, 5L))
expect_equal(dim(sampler.to2$run(0L, 2L)$test), c(5L, 2L))

# thinning counts burn-in and samples at the kept rate
control.thin <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.thin = 2L
)
sampler.thin <- dbarts(x + 0, y, control = control.thin, n.trees = 25L)
r.thin <- sampler.thin$run(50L, 20L)
expect_equal(dim(r.thin$train), c(n, 20L))

# multiple chains through the flag: chain-dimensioned results and latents
control.engine2 <- dbartsControl(n.chains = 2L, n.threads = 2L)
sampler.engine2 <- dbarts(
  x + 0,
  y.binary,
  control = control.engine2,
  n.trees = 50L
)
r.engine2 <- sampler.engine2$run(50L, 10L)
expect_equal(dim(r.engine2$k), c(10L, 2L))
expect_equal(dim(sampler.engine2$getLatents()), c(n, 2L))
expect_equal(length(sampler.engine2$getSigmas()), 2L)

# the package-level joint updater over full samplers
x.jointC <- x + 0
colnames(x.jointC) <- paste0("x", seq_len(p))
sampler.jointC <- dbarts(x.jointC, y, control = control.engine, n.trees = 50L)
sampler.jointD <- dbarts(
  x.jointC + 0,
  y,
  control = control.engine,
  n.trees = 50L
)
invisible(sampler.jointC$run(50L, 1L))
invisible(sampler.jointD$run(50L, 1L))
installed.engine.joint <- updatePredictorPerObservationJointly(
  list(sampler.jointC, sampler.jointD),
  rep(10, n),
  "x1"
)
expect_equal(length(installed.engine.joint), n)

# whole-data replacement: cut points rebuild, splits remap, observation
# counts may change, and sigma holds on the original scale
control.setdata <- dbartsControl(n.chains = 1L, n.threads = 1L)
sampler.setdata <- dbarts(x + 0, y, control = control.setdata, n.trees = 50L)
invisible(sampler.setdata$run(100L, 1L))

sigma.before <- sampler.setdata$getSigmas()
sampler.setdata$setData(dbartsData(x + 0, y))
expect_equal(sampler.setdata$getSigmas(), sigma.before)
sampler.setdata$setData(dbartsData(x + 0, 2 * y + 3))
expect_equal(sampler.setdata$getSigmas(), sigma.before, tolerance = 1e-10)

n2 <- 150L
x2 <- matrix(runif(n2 * p), n2, p)
colnames(x2) <- colnames(x)
y2 <- 10 * sin(pi * x2[, 1L] * x2[, 2L]) + 5 * x2[, 4L] + rnorm(n2)
w2 <- runif(n2, 0.5, 1.5)
expect_silent(
  sampler.setdata$setData(dbartsData(x2, y2, test = x.test, weights = w2))
)
r.setdata <- sampler.setdata$run(0L, 5L)
expect_equal(dim(r.setdata$train), c(n2, 5L))
expect_equal(dim(r.setdata$test), c(10L, 5L))
expect_true(all(is.finite(r.setdata$train)))

# invalid replacements error and roll the data slot back
y.saved <- unname(model.frame(sampler.setdata$data)[[1L]])
expect_error(
  sampler.setdata$setData(dbartsData(x2[, 1:2], y2)),
  pattern = "same predictors"
)
expect_identical(
  unname(model.frame(sampler.setdata$data)[[1L]]),
  y.saved
)
expect_true(all(is.finite(sampler.setdata$run(0L, 1L)$train)))

# same column count, but a column's type changes (continuous to categorical)
x2.typed <- as.data.frame(x2)
x2.typed[[1L]] <- factor(sample(1:3, n2, replace = TRUE))
expect_error(
  sampler.setdata$setData(dbartsData(x2.typed, y2)),
  pattern = "same predictor types"
)
expect_identical(
  unname(model.frame(sampler.setdata$data)[[1L]]),
  y.saved
)

# whole-data replacement carries a test offset into the recorded test fits
sampler.setdata$setData(dbartsData(x2, y2 + 0.5, test = x.test, offset = 0.5))
expect_equal(sampler.setdata$data@offset.test, rep(0.5, 10L))
expect_true(all(is.finite(sampler.setdata$run(0L, 1L)$test)))

# binary samplers resize their latents with the data
sampler.setdata.binary <- dbarts(
  x + 0,
  y.binary,
  control = control.setdata,
  n.trees = 50L
)
invisible(sampler.setdata.binary$run(50L, 1L))
y2.binary <- rbinom(n2, 1L, 0.5)
sampler.setdata.binary$setData(dbartsData(x2, y2.binary))
expect_equal(length(sampler.setdata.binary$getLatents()), n2)
expect_true(all(is.finite(sampler.setdata.binary$run(0L, 2L)$train)))

# logistic via Polya-Gamma; latents are the omega draws. The leaf scale is
# pinned at the probit default of 3 this check was calibrated against: the
# binary default k ~ chi(1.5, 2) against that anchor, in sd terms
sampler.logit <- dbarts(
  x,
  y.binary,
  family = "logistic",
  leaf.prior = normal(sd = invchi(1.5, 1.5)),
  control = control,
  n.trees = 50L
)
result.logit <- sampler.logit$run(100L, 100L)
expect_equal(dim(result.logit$train), c(n, 100L))
expect_true(all(is.finite(result.logit$train)))
# log-odds fits classify well above the base rate
phat.logit <- plogis(rowMeans(result.logit$train))
expect_true(mean((phat.logit > 0.5) == (y.binary == 1L)) > 0.7)
omega <- sampler.logit$getLatents()
expect_equal(length(omega), n)
expect_true(all(omega > 0))

# family validation
expect_error(
  dbarts(x, y.binary, family = "cauchit", control = control, n.trees = 50L),
  pattern = "'family' should be one of"
)
expect_error(
  dbarts(x, y, family = "logistic", control = control, n.trees = 50L),
  pattern = "requires a response coded 0/1"
)

# probit weights are rejected: a weighted probit has no tractable form
expect_error(
  dbarts(
    x,
    y.binary,
    weights = runif(n, 0.5, 1.5),
    control = control,
    n.trees = 50L
  ),
  pattern = "probit models do not support weights"
)

# categorical predictors, through a factor column (codes 0-3 are the levels'
# own positions)
x.cat <- cbind(as.double(rep(0:3, length.out = n)), runif(n))
mu.cat <- c(2, -1, 3, 0)[x.cat[, 1L] + 1L]
y.cat <- mu.cat + 2 * x.cat[, 2L] + rnorm(n, 0, 0.5)
sampler.cat <- dbarts(
  data.frame(a = factor(x.cat[, 1L]), b = x.cat[, 2L]),
  y.cat,
  control = control,
  n.trees = 50L
)
result.cat <- sampler.cat$run(100L, 100L)
expect_true(all(is.finite(result.cat$train)))
# category means recovered after removing the known continuous effect
residual.means <- tapply(
  rowMeans(result.cat$train) - 2 * x.cat[, 2L],
  x.cat[, 1L],
  mean
)
expect_true(max(abs(residual.means - c(2, -1, 3, 0))) < 0.5)

# a column update on a categorical column takes its labels, so numbers and a
# label it does not declare are refused by name; codes outside the existing
# set are refused on a whole-matrix update
expect_error(
  sampler.cat$setPredictor(rep(9, n), 1L),
  pattern = "column 'a' is categorical; give its values as a factor"
)
expect_error(
  sampler.cat$setPredictor(rep("9", n), 1L),
  pattern = "column 'a' has label '9' not among its training levels"
)
expect_error(
  sampler.cat$setTestPredictor(cbind(a = rep(7, 5L), b = runif(5L))),
  pattern = "the predictor 'a' is a factor"
)
expect_error(
  sampler.cat$setTestPredictor(data.frame(
    a = factor(rep("7", 5L)),
    b = runif(5L)
  )),
  pattern = "has a level not present in the training data: '7'"
)
expect_error(
  sampler.cat$setCutPoints(0.5, 1L),
  pattern = "categorical predictor"
)

# valid categorical mutation routes through the mask logic
installed.cat <- sampler.cat$setPredictor(
  as.character((x.cat[, 1L] + 1) %% 4),
  1L,
  forceUpdate = "partial"
)
expect_equal(length(installed.cat), n)
expect_true(all(is.finite(sampler.cat$run(0L, 2L)$train)))

# non-integer codes are rejected at creation; a factor cannot carry one, so
# the column is declared categorical on the matrix dbartsData reads
x.cat.bad <- x.cat
x.cat.bad[1L, 1L] <- 0.5
attr(x.cat.bad, "varTypes") <- c(1L, 0L)
expect_error(
  dbarts(x.cat.bad, y.cat, control = control, n.trees = 50L),
  pattern = "integer category codes"
)

# setData accepts categorical predictors (regression: a leftover ordinal-only
# check refused them) and refuses a label the sampler never had, by name
x.cat2 <- cbind(as.double(rep(c(1, 3, 0, 2), length.out = n)), runif(n))
frame.cat2 <- data.frame(
  a = factor(x.cat2[, 1L], levels = 0:3),
  b = x.cat2[, 2L]
)
sampler.cat$setData(dbartsData(frame.cat2, mu.cat + 2 * x.cat2[, 2L]))
expect_true(all(is.finite(sampler.cat$run(0L, 2L)$train)))
frame.cat2$a <- factor(replace(x.cat2[, 1L], 1L, 11), levels = c(0:3, 11))
expect_error(
  sampler.cat$setData(dbartsData(frame.cat2, mu.cat + 2 * x.cat2[, 2L])),
  pattern = "has label '11' not among its training levels"
)

# categories are capped at the code type's limit (65535); codes past 31
# exercise the high bits of the inline direction masks, and codes past 53
# the pooled tier (see test-data-categorical-wide.R)
n.wide <- 424L
x.wide <- matrix(as.double(rep(0:52, length.out = n.wide)), n.wide)
y.wide <- ifelse(x.wide[, 1L] >= 27, 2, 0) + rnorm(n.wide, 0, 0.3)
sampler.wide <- dbarts(
  data.frame(w = factor(x.wide[, 1L])),
  y.wide,
  control = control,
  n.trees = 50L
)
result.wide <- sampler.wide$run(100L, 100L)
group.means <- tapply(rowMeans(result.wide$train), x.wide[, 1L] >= 27, mean)
expect_true(abs(group.means[[1L]]) < 0.3 && abs(group.means[[2L]] - 2) < 0.3)

x.over <- x.wide
x.over[1L, 1L] <- 65535
attr(x.over, "varTypes") <- 1L
expect_error(
  dbarts(x.over, y.wide, control = control, n.trees = 50L),
  pattern = "codes in \\[0, 65535\\)"
)

# keepTrees through the flag: predictions from the saved trees reproduce the
# run's recorded test fits exactly
control.keep <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 25L,
  n.burn = 50L,
  keepTrees = TRUE,
  updateState = FALSE
)
sampler.keep <- dbarts(
  x,
  y,
  test = x.test,
  control = control.keep,
  n.trees = 20L
)
result.keep <- sampler.keep$run()
predictions.keep <- sampler.keep$predict(x.test)
expect_equal(dim(predictions.keep), c(10L, 25L))
expect_identical(predictions.keep, unname(result.keep$test))

# getTrees: saved trees carry a sample dimension in the classic format
trees.saved <- sampler.keep$getTrees()
expect_equal(
  names(trees.saved),
  c("sample", "tree", "n", "var", "value")
)
tree.first <- trees.saved[trees.saved$sample == 1L & trees.saved$tree == 1L, ]
expect_equal(tree.first$n[1L], n)
expect_equal(sum(tree.first$n[tree.first$var == -1L]), n)
expect_true(all(
  trees.saved$var == -1L |
    (trees.saved$var >= 1L & trees.saved$var <= p)
))

# live working trees have no sample dimension
trees.live <- sampler.keep$getTrees(current = TRUE)
expect_equal(names(trees.live), c("tree", "n", "var", "value"))

# newdata replays its rows through the trees for the counts
trees.newdata <- sampler.keep$getTrees(
  treeNums = 1L,
  sampleNums = 1L,
  newdata = x.test
)
expect_equal(trees.newdata$n[1L], 10L)

# plotTree runs off the getTrees output
pdf(NULL)
expect_silent(sampler.keep$plotTree(1L))
dev.off()

# printTrees on a keepTrees sampler dumps the requested saved slots in the
# classic engine's saved-tree format
print.saved <- capture.output(
  sampler.keep$printTrees(treeNums = 1L, sampleNums = 1L)
)
expect_equal(
  length(print.saved),
  nrow(sampler.keep$getTrees(treeNums = 1L, sampleNums = 1L))
)
expect_true(all(grepl(
  "^ *TBN: [01]{3}  (var: [0-9]+ ORDRule: |pred: )",
  print.saved
)))

# printTrees's treeNums/chainNums/sampleNums refuse a fractional double,
# naming the argument, rather than silently truncating it (coerceOrError's
# integer branch) - the same site getTrees was already routed through
expect_error(
  sampler.keep$printTrees(treeNums = 1.5, sampleNums = 1L),
  "'treeNums' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  sampler.keep$printTrees(treeNums = 1L, chainNums = 1.5),
  "'chainNums' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  sampler.keep$printTrees(treeNums = 1L, sampleNums = 1.5),
  "'sampleNums' must be a whole number; got '1.5'",
  fixed = TRUE
)

# prediction without keepTrees comes from the live trees, one set per chain
control.bc <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler.livepred <- dbarts(x, y, control = control.bc, n.trees = 20L)
invisible(sampler.livepred$run(50L, 1L))
predictions.live <- sampler.livepred$predict(x.test)
expect_equal(length(predictions.live), 10L)
expect_equal(
  sampler.livepred$predict(x.test, offset.test = 2),
  predictions.live + 2
)

# multiple chains add their dimension to predictions and a chain column to
# the trees
control.keep2 <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 5L,
  keepTrees = TRUE,
  updateState = FALSE
)
sampler.keep2 <- dbarts(x, y, control = control.keep2, n.trees = 10L)
invisible(sampler.keep2$run(30L, 5L))
expect_equal(dim(sampler.keep2$predict(x.test)), c(10L, 5L, 2L))
trees.keep2 <- sampler.keep2$getTrees()
expect_equal(
  names(trees.keep2),
  c("chain", "sample", "tree", "n", "var", "value")
)

# multiple chains and samples get their header lines in the print dump
print.keep2 <- capture.output(
  sampler.keep2$printTrees(treeNums = 1L, sampleNums = 1:2)
)
expect_true(any(grepl("^chain [12]$", print.keep2)))
expect_true(any(grepl("sample [12]$", print.keep2)))

# Under semantic restore a continued chain reproduces the model, not the last
# ulp of its accumulation history. statesAgree gates the structural round trip
# (identical trees, sigma to within the original-scale round trip); the
# version-refusal case below adds a statistical continuation gate.
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)

# state serialization: a restored sampler continues an equivalent chain;
# multiple chains run on their own generators, so no seed sync is needed
control.state <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 5L,
  updateState = FALSE
)
sampler.state <- dbarts(x, y, control = control.state, n.trees = 10L)
invisible(sampler.state$run(30L, 2L))
sampler.state$storeState()
state <- sampler.state$state
expect_inherits(state, "bartcoreState")

sampler.restored <- dbarts(x, y, control = control.state, n.trees = 10L)
sampler.restored$setState(state)
sampler.restored$storeState()
statesAgree(sampler.restored$state, state)

# a single chain's state carries its generator like any other, so a restored
# sampler reproduces the model without any R-stream synchronization
sampler.state1 <- dbarts(x, y, control = control.bc, n.trees = 20L)
invisible(sampler.state1$run(30L, 1L))
sampler.state1$storeState()
state1 <- sampler.state1$state
expect_true(length(sampler.state1$state[[1L]]$rng.state) > 0L)
sampler.restored1 <- dbarts(x, y, control = control.bc, n.trees = 20L)
sampler.restored1$setState(state1)
sampler.restored1$storeState()
statesAgree(sampler.restored1$state, state1)

# save/load: runs store state by default (updateState), and getPointer
# transparently re-creates the sampler from it after deserialization
control.us <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 5L
)
sampler.us <- dbarts(x, y, control = control.us, n.trees = 10L)
invisible(sampler.us$run(20L, 2L))
expect_inherits(sampler.us$state, "bartcoreState")
state.us <- sampler.us$state
serialized <- tempfile(fileext = ".rds")
saveRDS(sampler.us, serialized)
sampler.loaded <- readRDS(serialized)
# getPointer lazily re-creates the C++ sampler from the stored state;
# storeState forces it and must reproduce the saved model, and a run confirms
# the re-created sampler is live
sampler.loaded$storeState()
statesAgree(sampler.loaded$state, state.us)
expect_silent(invisible(sampler.loaded$run(0L, 1L)))
unlink(serialized)

# malformed and inconsistent states are refused
expect_error(sampler.us$setState(list()), pattern = "bartcoreState")
state.bad <- sampler.us$state
forest.bad <- state.bad[[1L]]$forests[[1L]]
internal.nodes <- which(forest.bad$tree.vars > 0L)
expect_true(length(internal.nodes) > 0L)
# tree.values is a tagged raw payload per node; x is all ordinal, so the
# first internal node's word is a cut point. Nudge it off the grid.
value.bytes <- (internal.nodes[1L] - 1L) * 8L + seq_len(8L)
old.cut <- readBin(forest.bad$tree.values[value.bytes], "double", 1L)
forest.bad$tree.values[value.bytes] <- writeBin(old.cut + 1e-3, raw())
state.bad[[1L]]$forests[[1L]] <- forest.bad
expect_error(sampler.us$setState(state.bad), pattern = "not consistent")

# a state whose encoding predates the reader's floor refuses cleanly, naming
# both versions, and mutates nothing; a current-version state still restores
# it. A FUTURE additive version, by contrast, loads (test-sampler-state-format
# covers that by-name path); only a below-floor encoding is refused.
sampler.version <- dbarts(x, y, control = control.state, n.trees = 10L)
invisible(sampler.version$run(30L, 2L))
sampler.version$storeState()
state.goodVersion <- sampler.version$state
state.oldVersion <- state.goodVersion
attr(state.oldVersion, "formatVersion") <-
  attr(state.oldVersion, "formatVersion") - 1L

sampler.reference <- dbarts(x, y, control = control.state, n.trees = 10L)
expect_error(
  sampler.reference$setState(state.oldVersion),
  pattern = "encoding version.*oldest"
)
expect_null(sampler.reference$state)
sampler.reference$setState(state.goodVersion)
# the refusal above left the reference untouched (rejection mutates nothing);
# the good state restores structurally and continues the same posterior. Draws
# diverge in the last ulp then chaotically, so the window means must only agree
# inside a generous Monte Carlo band, not draw for draw.
sampler.reference$storeState()
statesAgree(sampler.reference$state, state.goodVersion)
cont.a <- sampler.version$run(0L, 200L, updateState = FALSE)
cont.b <- sampler.reference$run(0L, 200L, updateState = FALSE)
mcse <- sd(cont.a$sigma) / sqrt(length(cont.a$sigma))
expect_true(abs(mean(cont.a$sigma) - mean(cont.b$sigma)) < 8 * mcse)

# prior sampling: tree structures and leaf parameters come from the CGM and
# leaf priors
control.prior.bc <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
samplePrior <- function(sampler, numReplications) {
  leafCounts <- integer(0)
  leafValues <- numeric(0)
  for (r in seq_len(numReplications)) {
    sampler$sampleTreesFromPrior()
    sampler$sampleLeafParametersFromPrior()
    trees <- sampler$getTrees()
    leaves <- trees$var == -1L
    leafCounts <- c(leafCounts, tabulate(trees$tree[leaves], 50L))
    leafValues <- c(leafValues, trees$value[leaves])
  }
  list(counts = leafCounts, values = leafValues)
}
sampler.prior.bc <- dbarts(x, y, control = control.prior.bc, n.trees = 50L)
set.seed(20)
prior.bc <- samplePrior(sampler.prior.bc, 10L)

# structures: the CGM(0.95, 2) prior's mean leaf count is about 2.5
expect_true(mean(prior.bc$counts) > 2.2 && mean(prior.bc$counts) < 2.8)

# parameters: leaf values match the leaf prior's spread
prior.sd <- 0.5 / (2 * sqrt(50))
expect_true(abs(sd(prior.bc$values) - prior.sd) < 0.15 * prior.sd)

# a sampler keeps running from a prior-drawn state
expect_true(all(is.finite(sampler.prior.bc$run(0L, 2L)$train)))

# setControl reconfigures a live sampler: the bart() dance of burning
# without training fits or stored trees, then flipping keepTrees on for
# the real samples
control.sc <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 8L,
  n.burn = 50L,
  updateState = FALSE
)
sampler.sc <- dbarts(x, y, test = x.test, control = control.sc, n.trees = 20L)
control.burn <- control.sc
control.burn@keepTrainingFits <- FALSE
sampler.sc$setControl(control.burn)
r.burn <- sampler.sc$run(0L, 50L)
expect_null(r.burn$train)
expect_equal(length(r.burn$sigma), 50L)

control.keep <- control.sc
control.keep@keepTrees <- TRUE
sampler.sc$setControl(control.keep)
r.keep <- sampler.sc$run(0L, 8L)
expect_equal(dim(r.keep$train), c(n, 8L))
predictions.sc <- sampler.sc$predict(x.test)
expect_equal(dim(predictions.sc), c(10L, 8L))
expect_identical(predictions.sc, unname(r.keep$test))
expect_true(all(c("sample", "tree") %in% names(sampler.sc$getTrees())))

# turning storage back off frees it; predictions come from the live trees
sampler.sc$setControl(control.sc)
expect_equal(length(sampler.sc$predict(x.test)), 10L)

# settings fixed at creation refuse
control.bad <- control.sc
control.bad@n.trees <- 30L
expect_error(sampler.sc$setControl(control.bad), pattern = "n.trees")
control.bad <- control.sc
control.bad@n.chains <- 2L
expect_error(sampler.sc$setControl(control.bad), pattern = "n.chains")
control.bad <- control.sc
control.bad@seed <- 71L
expect_error(sampler.sc$setControl(control.bad), pattern = "seed")

# a control the bridge refuses is not stored: the sampler keeps the control it
# had and runs under it (an NA n.samples is no longer one: the sampler keeps
# its own draw count)
control.bad <- control.sc
control.bad@n.threads <- NA_integer_
control.before <- sampler.sc$control
expect_error(
  sampler.sc$setControl(control.bad),
  pattern = "number of threads cannot be NA"
)
expect_identical(sampler.sc$control, control.before)
expect_equal(dim(sampler.sc$run(0L, 8L)$train), c(n, 8L))
rm(control.before)

# thinning through setControl matches creating with the rate
control.thin <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  n.thin = 3L,
  updateState = FALSE
)
set.seed(31)
sampler.thin1 <- dbarts(x, y, control = control.thin, n.trees = 20L)
control.nothin <- control.thin
control.nothin@n.thin <- 1L
set.seed(31)
sampler.thin2 <- dbarts(x, y, control = control.nothin, n.trees = 20L)
sampler.thin2$setControl(control.thin)
r.thin1 <- sampler.thin1$run(5L, 5L)
r.thin2 <- sampler.thin2$run(5L, 5L)
expect_identical(r.thin1, r.thin2)

# setModel before running is indistinguishable from creating with the model
control.sm <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 5L,
  updateState = FALSE
)
set.seed(43)
sampler.sm1 <- dbarts(x, y, control = control.sm, n.trees = 20L)
model.new <- sampler.sm1$model
model.new@tree.prior@power <- 1.5
model.new@tree.prior@base <- 0.8
model.new@leaf.prior@k <- 3
model.new@leaf.hyperprior@k <- 3
sampler.sm1$setModel(model.new)
set.seed(43)
sampler.sm2 <- dbarts(
  x,
  y,
  control = control.sm,
  power = 1.5,
  base = 0.8,
  leaf.prior = normal(3),
  n.trees = 20L
)
r.sm1 <- sampler.sm1$run(20L, 5L)
r.sm2 <- sampler.sm2$run(20L, 5L)
expect_identical(r.sm1, r.sm2)

# a fixed residual prior holds sigma at sqrt(value), the documented
# variance semantics, at creation and through setModel alike
sampler.fix <- dbarts(
  x,
  y,
  family = gaussian(sigma = fixed(4)),
  control = control.sm,
  n.trees = 20L
)
r.fix <- sampler.fix$run(10L, 3L)
expect_equal(unique(r.fix$sigma), 2)
model.fixed <- sampler.sm1$model
model.fixed@resid.prior <- methods::new("dbartsFixedPrior", value = 9)
sampler.sm1$setModel(model.fixed)
expect_equal(unique(sampler.sm1$run(5L, 3L)$sigma), 3)
expect_equal(sampler.sm1$getSigmas(), 3)

# sums of squared residuals report on the original scale against the current
# (last recorded) fits
sampler.ssr <- dbarts(x, y, control = control.sm, n.trees = 20L)
r.ssr <- sampler.ssr$run(20L, 1L)
expect_equal(
  sampler.ssr$getSumsOfSquaredResiduals(),
  sum((y - r.ssr$train[, 1L])^2)
)

# verbose keeps the classic engine's format: the creation summary, the loop
# header, the iteration counter, and the terminal summary
mkVerboseControl <- function() {
  dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 5L,
    verbose = TRUE,
    printEvery = 2L,
    updateState = FALSE
  )
}
out.create.bc <- capture.output(
  sampler.vb <- dbarts(
    x,
    y,
    test = x.test,
    offset = 0.5,
    control = mkVerboseControl(),
    n.trees = 10L
  )
)
expect_true(any(out.create.bc == "Running BART with numeric y"))
expect_true(any(out.create.bc == "number of trees: 10"))
expect_true(any(grepl(
  "^\tnumber of training observations: 200$",
  out.create.bc
)))
expect_true(any(grepl("^\treg : 0\\.50", out.create.bc)))

run.bc <- capture.output(invisible(sampler.vb$run(2L, 4L)))
expect_equal(sum(grepl("^iteration: ", run.bc)), 3L) # printEvery = 2, 6 total
expect_identical(run.bc[1L], "Running mcmc loop:")
expect_true(any(grepl("^total seconds in loop: ", run.bc)))
expect_true(any(run.bc == "Tree sizes, last iteration:"))
expect_true(any(run.bc == "DONE BART"))

# verbose toggles off through setControl
control.quiet <- mkVerboseControl()
control.quiet@verbose <- FALSE
sampler.vb$setControl(control.quiet)
expect_identical(
  capture.output(invisible(sampler.vb$run(0L, 2L))),
  character(0)
)

# worker threads relay chain-prefixed progress through the main thread
control.threaded <- dbartsControl(
  n.chains = 2L,
  n.threads = 2L,
  n.samples = 5L,
  verbose = TRUE,
  printEvery = 25L,
  updateState = FALSE
)
out.threaded <- capture.output({
  sampler.vt <- dbarts(x, y, control = control.threaded, n.trees = 10L)
  invisible(sampler.vt$run(25L, 25L))
})
expect_true(any(grepl("^\\[1\\] iteration: ", out.threaded)))
expect_true(any(grepl("^\\[2\\] iteration: ", out.threaded)))

# the state stores the response transform: an offset installed with
# updateScale moves it after creation, and a sampler restored over the same
# data must reproduce the moved scale and predict identically before it
# continues
control.sc <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler.sc <- dbarts(x, y, control = control.sc, sigest = 1, n.trees = 25L)
set.seed(31)
invisible(sampler.sc$run(20L, 0L))
offset.sc <- 2 * sin(0.1 * seq_len(n))
sampler.sc$setOffset(offset.sc, updateScale = TRUE)
invisible(sampler.sc$run(20L, 0L))
sampler.sc$storeState()
state.sc <- sampler.sc$state

# the same specification: an explicit sigma keeps the creation-time lm from
# folding the offset into a different variance prior
sampler.sc2 <- dbarts(
  x,
  y,
  offset = offset.sc,
  control = control.sc,
  sigest = 1,
  n.trees = 25L
)
sampler.sc2$setState(state.sc)

# the restored sampler reproduces the saved trees and the moved scale, and
# its live-tree predictions match the source before either sampler continues
sampler.sc2$storeState()
reState.sc <- sampler.sc2$state
statesAgree(reState.sc, state.sc)
expect_identical(reState.sc[[1L]]$fit.scale, state.sc[[1L]]$fit.scale)

pred.sc <- sampler.sc$predict(x[1:5, , drop = FALSE])
pred.sc2 <- sampler.sc2$predict(x[1:5, , drop = FALSE])
expect_identical(pred.sc2, pred.sc)

# single-chain states gather into a multi-chain restore (the stan4bart
# pattern: fit chains separately, splice their states into one sampler for
# prediction); the R-stream-backed single-chain generators cannot restore
# into the dedicated multi-chain generators and are skipped
states.g <- lapply(1:3, function(i) {
  control.g <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    n.samples = 6L,
    updateState = FALSE
  )
  sampler.g <- dbarts(x, y, control = control.g, sigest = 1, n.trees = 11L)
  invisible(sampler.g$run(7L, 6L))
  sampler.g$storeState()
  sampler.g$state
})
control.g3 <- dbartsControl(
  n.chains = 3L,
  n.threads = 1L,
  keepTrees = TRUE,
  n.samples = 6L,
  updateState = FALSE
)
sampler.g3 <- dbarts(x, y, control = control.g3, sigest = 1, n.trees = 11L)
state.g <- states.g[[1L]]
state.g[[2L]] <- states.g[[2L]][[1L]]
state.g[[3L]] <- states.g[[3L]][[1L]]
expect_silent(status <- sampler.g3$setState(state.g))
expect_true(status)
pred.g <- sampler.g3$predict(x[1:4, , drop = FALSE])
expect_equal(dim(pred.g), c(4L, 6L, 3L))
# each restored chain predicts what its source sampler predicts
for (i in 1:3) {
  control.g1 <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    n.samples = 6L,
    updateState = FALSE
  )
  sampler.g1 <- dbarts(x, y, control = control.g1, sigest = 1, n.trees = 11L)
  sampler.g1$setState(states.g[[i]])
  expect_equal(
    sampler.g1$predict(x[1:4, , drop = FALSE]),
    pred.g[,, i, drop = FALSE][,, 1L]
  )
}
