source(
  system.file("common", "leafPriorChecks.R", package = "dbarts"),
  local = TRUE
)

library(dbarts, quietly = TRUE)

set.seed(99)
n <- 250L
x1 <- runif(n)
x2 <- runif(n, -1, 1)
x3 <- runif(n)
g <- factor(sample(letters[1:3], n, replace = TRUE))
mu <- ifelse(x1 > 0.5, x2, 0)
y <- mu + rnorm(n, 0, 0.2)
df <- data.frame(x1, x2, x3, y)

# designation validation happens when the prior resolves against the data
expect_error(
  dbarts(y ~ x1 + x2 + x3, df, leaf.prior = linear("zz")),
  pattern = "unrecognized column"
)
expect_error(
  dbarts(y ~ x1 + x2 + x3, df, leaf.prior = linear(10)),
  pattern = "out of range"
)
expect_error(
  dbarts(y ~ x1 + x2 + x3, df, leaf.prior = linear(c(2, 2))),
  pattern = "duplicate"
)
# a fractional numeric columns index is refused, naming the argument, rather
# than silently truncated (coerceOrError's integer branch)
expect_error(
  dbarts(y ~ x1 + x2 + x3, df, leaf.prior = linear(1.5)),
  "'columns' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  dbarts(y ~ x1 + x2 + g, data.frame(df, g), leaf.prior = linear("g")),
  pattern = "must be continuous"
)
# an unresolved designation cannot enter a model object directly
expect_error(
  new("dbartsModel", leaf.prior = dbarts:::linear("x2")),
  pattern = "resolved against data"
)

# fitting recovers the varying slope structure
control <- dbartsControl(
  n.chains = 1L,
  n.samples = 40L,
  n.burn = 150L,
  keepTrees = TRUE,
  updateState = FALSE
)
set.seed(0)
sampler <- dbarts(
  y ~ x1 + x2 + x3,
  df,
  test = df[1:5, c("x1", "x2", "x3")],
  leaf.prior = linear("x2"),
  control = control,
  n.trees = 20L
)
samples <- sampler$run()
fits <- rowMeans(samples$train)
expect_true(sum((fits - mu)^2) < 0.2 * sum((mean(y) - mu)^2))

# recorded test fits match a saved-tree replay of the same rows
predictions <- sampler$predict(as.matrix(df[1:5, c("x1", "x2", "x3")]))
expect_equal(predictions, samples$test, tolerance = 1e-10)

# getTrees reports one slope column per covariate, NA on internal nodes
trees <- sampler$getTrees(treeNums = 1:2, sampleNums = 1L)
expect_true("beta.x2" %in% names(trees))
expect_true(all(is.na(trees$beta.x2[trees$var > 0])))
expect_true(all(!is.na(trees$beta.x2[trees$var == -1])))

# plotTree labels linear leaves with their coefficients; the leaf
# covariate designation is fixed at creation: a replacement model with a
# constant leaf prior is refused
checkPlotTreeAndFixedPrior(sampler)

source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
# state serialization carries the slope arrays: a restored sampler
# reproduces the model
list2env(
  # unlike a literal leaf.prior = linear(...) written directly inside a
  # dbarts() call, a linear() object threaded through this helper's own
  # 'leaf.prior' parameter does not reach dbarts()'s NSE routing, so it
  # must be built through the qualified name here
  checkStateRoundTrip(
    y ~ x1 + x2 + x3,
    df,
    dbarts:::linear("x2"),
    10L
  ),
  environment()
)

# the mutable-data surface stays live under linear leaves: a mutated
# sampler's continued fit agrees with a from-scratch fit of the mutated
# data (setPredictor re-quantizes differently from a fresh build, so the
# comparison is statistical, not identical), and the live trees stay
# well-formed
set.seed(1)
sampler.mut <- dbarts(
  y ~ x1 + x2 + x3,
  df,
  leaf.prior = linear("x2"),
  control = control,
  n.trees = 20L
)
invisible(sampler.mut$run(50L, 5L))
x2.new <- df$x2 * 1.1
expect_silent(sampler.mut$setPredictor(x2.new, "x2", forceUpdate = TRUE))
more <- sampler.mut$run(0L, 200L)
fits.mut <- rowMeans(more$train)
liveTrees <- sampler.mut$getTrees(current = TRUE)
expect_true(
  all(is.na(liveTrees$beta.x2[liveTrees$var > 0])) &&
    all(!is.na(liveTrees$beta.x2[liveTrees$var == -1]))
)

df.mut <- df
df.mut$x2 <- x2.new
set.seed(101)
sampler.fresh <- dbarts(
  y ~ x1 + x2 + x3,
  df.mut,
  leaf.prior = linear("x2"),
  control = control,
  n.trees = 20L
)
fits.fresh <- rowMeans(sampler.fresh$run(150L, 200L)$train)
# rmse between independently-seeded fits of the same mutated data, 60
# seeds: mean 0.041, sd 0.0076; bound clears mean + 4 sd (0.072)
expect_true(sqrt(mean((fits.mut - fits.fresh)^2)) < 0.08)

# a probit response composes with linear leaves
z <- rbinom(n, 1L, pnorm(mu / 0.5))
df.binary <- data.frame(x1, x2, x3, z)
set.seed(2)
sampler.binary <- dbarts(
  z ~ x1 + x2 + x3,
  df.binary,
  leaf.prior = linear("x2"),
  control = control,
  n.trees = 20L
)
samples.binary <- sampler.binary$run(100L, 20L)
expect_true(all(is.finite(samples.binary$train)))

# linear leaves ride the data-handle views: a full-rows view matches the
# raw-data path bitwise, standardizing with the parent's constants; a
# proper fold serves its held-out rows through the gathered covariates
# threaded through checkDataHandleViews()'s own 'leaf.prior' parameter, so
# linear() must be the qualified name (see the checkStateRoundTrip() call
# above)
list2env(
  checkDataHandleViews(
    y ~ x1 + x2 + x3,
    df,
    dbarts:::linear("x2"),
    15L,
    n,
    mu
  ),
  environment()
)

# views still refuse raw-predictor mutation under linear leaves
x.view <- as.matrix(dbarts:::dataPredictors(sampler.view$data))
storage.mode(x.view) <- "double"
expect_error(
  .Call(
    dbarts:::C_dbarts_bartcore_setPredictor,
    fold$ptr,
    sampler.view$data,
    x.view,
    FALSE,
    0L,
    FALSE,
    NULL
  ),
  pattern = "views hold none"
)

# xbart accepts a linear leaf prior, with its k standing in for a missing
# k argument and the k grid overriding per cell
xbart.linear <- xbart(
  y ~ x1 + x2 + x3,
  df,
  leaf.prior = linear("x2", k = 3),
  n.samples = 60L,
  n.burn = c(60L, 30L),
  n.reps = 2L,
  n.trees = 15L,
  n.threads = 1L,
  seed = 1L
)
expect_true(all(is.finite(xbart.linear)))
xbart.grid <- xbart(
  y ~ x1 + x2 + x3,
  df,
  leaf.prior = linear("x2"),
  k = c(1, 4),
  n.samples = 60L,
  n.burn = c(60L, 30L),
  n.reps = 2L,
  n.trees = 15L,
  n.threads = 1L,
  seed = 1L,
  drop = FALSE
)
expect_equal(dim(xbart.grid)[3L], 2L)
expect_error(
  xbart(
    y ~ x1 + x2 + g,
    data.frame(df, g),
    leaf.prior = linear("g"),
    n.threads = 1L
  ),
  pattern = "must be continuous"
)

rm(
  sampler,
  sampler.state,
  sampler.restored,
  sampler.mut,
  sampler.fresh,
  sampler.binary,
  samples,
  samples.binary,
  more,
  fits.mut,
  fits.fresh,
  liveTrees,
  trees,
  predictions,
  fits,
  control,
  control.state,
  df,
  df.mut,
  df.binary,
  x1,
  x2,
  x3,
  g,
  y,
  z,
  mu,
  x2.new,
  n,
  control.view,
  sampler.view,
  handle,
  view,
  full,
  samples.view,
  samples.full,
  testRows,
  fold,
  x.view,
  samples.fold,
  xbart.linear,
  xbart.grid
)

# a refused whole-matrix replacement leaves the leaf covariates as they were:
# a constant x1 empties every leaf a split on it bounds, so the change rolls
# back, and the sampler then continues as a twin that never attempted it.
set.seed(711)
n <- 120L
df.roll <- data.frame(x1 = runif(n), x2 = runif(n, -1, 1))
df.roll$y <- ifelse(df.roll$x1 > 0.5, df.roll$x2, 0) + rnorm(n, 0, 0.2)
control.roll <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 20L,
  updateState = FALSE
)
makeRollSampler <- function() {
  set.seed(712)
  sampler <- dbarts(
    y ~ x1 + x2,
    df.roll,
    leaf.prior = linear("x2"),
    control = control.roll,
    n.trees = 10L
  )
  set.seed(713)
  invisible(sampler$run(30L, 0L))
  sampler
}
refused <- makeRollSampler()
twin <- makeRollSampler()
expect_false(refused$setPredictor(
  cbind(x1 = rep(0.5, n), x2 = -df.roll$x2),
  forceUpdate = FALSE
))
set.seed(714)
samples.refused <- refused$run(0L, 20L)
set.seed(714)
samples.twin <- twin$run(0L, 20L)
expect_identical(samples.refused$train, samples.twin$train)
rm(n, df.roll, control.roll, makeRollSampler, refused, twin)
rm(samples.refused, samples.twin)

# no cap on leaf covariates: 9 and 12 columns fit, and the saved-tree replay
# at the training rows is the recorded train fits
set.seed(41)
xWide <- matrix(runif(200L * 12L), 200L, 12L)
colnames(xWide) <- paste0("w", 1:12)
yWide <- xWide[, 1L] + xWide[, 2L] * (xWide[, 3L] > 0.5) + rnorm(200L, 0, 0.2)
for (q in c(9L, 12L)) {
  set.seed(1)
  wideSampler <- dbarts(
    xWide,
    yWide,
    leaf.prior = linear(seq_len(q)),
    control = dbartsControl(
      n.chains = 1L,
      n.samples = 20L,
      n.burn = 20L,
      keepTrees = TRUE,
      updateState = FALSE
    ),
    n.trees = 10L
  )
  wideSamples <- wideSampler$run()
  expect_true(all(is.finite(wideSamples$train)))
  expect_true(all(is.finite(wideSamples$sigma)))
  expect_equal(
    wideSampler$predict(xWide),
    wideSamples$train,
    tolerance = 1e-12
  )
}

# a test row's fit and its prediction agree to rounding, whatever the number of
# covariates: up to 4 have loops of their own. An ordered factor is among them,
# whose cells a data frame's predictors hold as codes, and values are missing.
set.seed(43)
dfMany <- data.frame(matrix(runif(200L * 6L), 200L, 6L))
dfMany$X2 <- cut(dfMany$X2, 4L, labels = letters[1:4], ordered_result = TRUE)
dfMany$X1[c(3L, 60L)] <- NA
dfMany$X2[c(7L, 61L)] <- NA
yMany <- rnorm(200L, dfMany$X3 + (dfMany$X4 > 0.5) * dfMany$X5, 0.2)
for (q in 1:6) {
  manySampler <- dbarts(
    dfMany,
    yMany,
    test = dfMany[1:80, ],
    leaf.prior = linear(names(dfMany)[seq_len(q)]),
    control = dbartsControl(
      n.chains = 1L,
      keepTrees = TRUE,
      updateState = FALSE
    ),
    n.trees = 7L,
    seed = 11L
  )
  manySamples <- manySampler$run(20L, 5L)
  expect_equal(
    manySampler$predict(dfMany[1:80, ]),
    manySamples$test,
    tolerance = 1e-12,
    info = paste(q, "covariates")
  )
}
rm(dfMany, yMany, manySampler, manySamples)

# a sampler and its copy draw alike after a run and again after setWeights:
# a copy derives every cached leaf statistic afresh, so a live sampler whose
# cache went stale when the weights changed, or when a Student-t sweep redrew
# its latent weights, parts from it. Each copy is taken after the run that
# precedes it, since one taken before shares the stale cache, and the two
# agree to rounding rather than bit for bit.
set.seed(5)
nCopy <- 100L
xCopy <- cbind(x1 = runif(nCopy), x2 = runif(nCopy))
yCopy <- 2 * xCopy[, 1L] + rnorm(nCopy, sd = 0.3)
ytCopy <- 2 * xCopy[, 1L] + rt(nCopy, 2) * 0.3
wCopy <- runif(nCopy, 0.1, 5)
for (family in c("gaussian", "student")) {
  live <- dbarts(
    xCopy,
    if (family == "student") ytCopy else yCopy,
    family = family,
    leaf.prior = dbartsPriors$linear("x1"),
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 9L
    ),
    n.trees = 10L
  )
  invisible(live$run(20L, 1L))
  live$storeState()
  twin <- live$copy()
  expect_equal(
    live$run(0L, 5L)$train,
    twin$run(0L, 5L)$train,
    tolerance = 1e-10,
    info = paste(family, "run")
  )
  live$storeState()
  twin <- live$copy()
  live$setWeights(wCopy)
  twin$setWeights(wCopy)
  expect_equal(
    live$run(0L, 5L)$train,
    twin$run(0L, 5L)$train,
    tolerance = 1e-10,
    info = paste(family, "setWeights")
  )
}
rm(family, live, twin)

# A small k leaves a linear leaf whose rows share one covariate value close to
# singular: a logistic fit with k near 1e-8 on a four-level leaf covariate the
# trees also split on, and one at an offset of 1e9, whose leaves take tiny
# weights. Both used to give non-finite fits on most draws.
local({
  set.seed(20261211L)
  n <- 80L
  x <- data.frame(
    x1 = runif(n),
    x2 = runif(n),
    x3 = runif(n),
    xd = sample(0:3, n, TRUE)
  )
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 1L,
    updateState = FALSE
  )
  set.seed(1)
  data <- cbind(x, y = rbinom(n, 1, 0.5))
  sampler <- dbarts(
    y ~ .,
    data,
    family = "logistic",
    n.trees = 5L,
    control = control,
    leaf.prior = linear("xd", k = chi(1.5, 1e-8))
  )
  expect_true(
    all(is.finite(sampler$run(0L, 200L)$train)),
    info = "logistic fit at a small k on a discrete leaf covariate"
  )

  set.seed(1)
  data <- cbind(x[c("x1", "x2", "x3")], y = rbinom(n, 1, 0.5))
  sampler <- dbarts(
    y ~ .,
    data,
    family = "logistic",
    offset = rep(1e9, n),
    n.trees = 5L,
    control = control,
    leaf.prior = linear("x1", k = chi(1.5, 2))
  )
  expect_true(
    all(is.finite(sampler$run(0L, 100L)$train)),
    info = "logistic fit at a large offset"
  )
})

# A k so small that a linear leaf's values are set by rounding rather than by
# its rows and prior stops the fit with the sweep check's error, naming that
# cause and k: a fixed k, a small scale in k's prior, and a logistic offset of
# 1e20, which draws k down with it. Leaves the rows determine run at every k
# from 1e-10 to 1e-20, their fits those of the limit k -> 0. Two leaf covariates
# with the same values make every leaf one its rows do not determine.
local({
  set.seed(20261215L)
  n <- 60L
  d <- data.frame(x1 = runif(n), x2 = runif(n), xd = sample(0:3, n, TRUE))
  d$x1Twin <- d$x1
  d$y <- d$x1 + 0.3 * rnorm(n)
  d$yb <- rbinom(n, 1L, plogis(2 * d$x1 - 1))
  caughtBy <- function(call) {
    tryCatch(
      {
        eval(call)
        NULL
      },
      error = identity
    )
  }

  fixedK <- quote(bart(
    y ~ x1 + x2 + x1Twin,
    d,
    leaf.prior = linear(c("x1", "x1Twin"), k = 1e-20),
    n.trees = 5L,
    n.samples = 20L,
    n.burn = 20L,
    n.chains = 1L,
    verbose = FALSE
  ))
  caught <- caughtBy(fixedK)
  expect_inherits(caught, "dbartsNonFiniteSweepError")
  expect_identical(caught$call, fixedK)
  expect_identical(caught$quantity, "linear leaves")
  expect_identical(caught$chain, 1L)
  expect_identical(caught$sweep, 1)
  expect_false(caught$grow)
  expect_identical(
    caught$message,
    paste(
      "the fit stopped at chain 1, sweep 1: k is too small for the linear",
      "leaves to be computed accurately (k = 1e-20, fixed). A very large",
      "response or offset can cause this. So can a very small k."
    )
  )

  priorScale <- quote(bart(
    y ~ x1 + x2 + x1Twin,
    d,
    leaf.prior = linear(c("x1", "x1Twin"), k = chi(1.5, 1e-16)),
    n.trees = 5L,
    n.samples = 20L,
    n.burn = 20L,
    n.chains = 1L,
    seed = 1L,
    verbose = FALSE
  ))
  caught <- caughtBy(priorScale)
  expect_inherits(caught, "dbartsNonFiniteSweepError")
  expect_identical(caught$call, priorScale)
  expect_identical(caught$quantity, "linear leaves")
  expect_true(grepl(
    paste0(
      "^the fit stopped at chain 1, sweep [0-9]+: k is too small for the ",
      "linear leaves to be computed accurately \\(k = [-+.e0-9]+\\)\\. A very ",
      "large response or offset can cause this\\. So can a very small scale ",
      "in k's prior\\.$"
    ),
    format(caught$message)
  ))

  offset <- quote(bart(
    yb ~ x1 + x2 + x1Twin,
    d,
    family = "logistic",
    offset = rep(1e20, n),
    leaf.prior = linear(c("x1", "x1Twin")),
    n.trees = 5L,
    n.samples = 100L,
    n.burn = 100L,
    n.chains = 1L,
    seed = 3L,
    verbose = FALSE
  ))
  caught <- caughtBy(offset)
  expect_inherits(caught, "dbartsNonFiniteSweepError")
  expect_identical(caught$call, offset)
  expect_identical(caught$quantity, "linear leaves")

  # the fixed-k fit's leaves at k = 1e-10 run
  fit <- bart(
    y ~ x1 + x2,
    d,
    leaf.prior = linear("x1", k = 1e-10),
    n.trees = 5L,
    n.samples = 20L,
    n.burn = 20L,
    n.chains = 1L,
    verbose = FALSE
  )
  expect_true(all(is.finite(fit$yhat.train)))

  # started from single-leaf trees, which a k this small keeps, every leaf
  # holds all 60 rows
  trainAt <- function(k) {
    sampler <- dbarts(
      y ~ x1 + x2,
      d,
      leaf.prior = linear("x1", k = k),
      n.trees = 5L,
      control = dbartsControl(
        n.chains = 1L,
        n.threads = 1L,
        updateState = FALSE
      ),
      seed = 1L
    )
    sampler$run(0L, 30L)$train
  }
  limit <- trainAt(1e-20)
  expect_true(all(is.finite(limit)))
  for (k in c(1e-10, 1e-12, 1e-14, 1e-16, 1e-18)) {
    expect_equal(trainAt(k), limit, tolerance = 1e-6, info = paste("k =", k))
  }
})
