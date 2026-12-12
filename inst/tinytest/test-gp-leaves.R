source(
  system.file("common", "leafPriorChecks.R", package = "dbarts"),
  local = TRUE
)

library(dbarts, quietly = TRUE)

# The small max.leaf.size values below keep the fits fast; the run reports how
# often a leaf exceeded the cap and fell back to a constant leaf, which is
# expected here and pinned where it arises.
gpFallback <- "fell back to a constant leaf"
runCapped <- function(sampler, ...) {
  out <- NULL
  expect_warning(out <- sampler$run(...), gpFallback, strict = TRUE)
  out
}

set.seed(99)
n <- 250L
x1 <- runif(n)
x2 <- runif(n, -1, 1)
g <- factor(sample(letters[1:3], n, replace = TRUE))
mu <- sin(4 * pi * x1)
y <- mu + rnorm(n, 0, 0.2)
df <- data.frame(x1, x2, y)
z <- rbinom(n, 1L, pnorm(2 * mu / 3))
df.binary <- data.frame(x1, x2, z)

# designation and argument validation happens when the prior resolves
expect_error(
  dbarts(y ~ x1 + x2, df, leaf.prior = gp("zz", k = 2)),
  pattern = "unrecognized column"
)
# a fractional numeric columns index is refused, naming the argument, rather
# than silently truncated (coerceOrError's integer branch); shared with
# linear()'s own resolveLeafCovariates path
expect_error(
  dbarts(y ~ x1 + x2, df, leaf.prior = gp(1.5, k = 2)),
  "'columns' must be a whole number; got '1.5'",
  fixed = TRUE
)
expect_error(
  dbarts:::gp("x1", k = 2, lengthscale = -1),
  pattern = "must be positive"
)
expect_error(
  dbarts:::gp("x1", k = 2, max.leaf.size = 0L),
  pattern = "positive integer"
)
expect_error(
  dbarts(y ~ x1 + x2, df, leaf.prior = gp("x1", k = 2, lengthscale = c(1, 2))),
  pattern = "length 1 or match"
)
expect_error(
  dbarts(y ~ x1 + x2 + g, data.frame(df, g), leaf.prior = gp("g", k = 2)),
  pattern = "must be continuous"
)
expect_error(
  new("dbartsModel", leaf.prior = dbarts:::gp("x1")),
  pattern = "resolved against data"
)

# the chi hyperprior composes with gp leaves: k is sampled from the drawn
# functions' standardized magnitudes
control.chi <- dbartsControl(n.chains = 1L, updateState = FALSE)
set.seed(3)
sampler.chi <- dbarts(
  y ~ x1 + x2,
  df,
  leaf.prior = gp("x1", k = chi(1.25), max.leaf.size = 100L),
  control = control.chi,
  n.trees = 10L
)
samples.chi <- runCapped(sampler.chi, 100L, 20L)
expect_true(all(is.finite(samples.chi$k)) && all(samples.chi$k > 0))
expect_true(length(unique(samples.chi$k)) > 1L)

# binary responses default k to chi under gp leaves like everywhere else
set.seed(4)
sampler.chi.binary <- dbarts(
  z ~ x1 + x2,
  df.binary,
  leaf.prior = gp("x1", max.leaf.size = 100L),
  control = control.chi,
  n.trees = 10L
)
samples.chi.binary <- runCapped(sampler.chi.binary, 60L, 10L)
expect_true(all(is.finite(samples.chi.binary$train)))
expect_true(length(unique(samples.chi.binary$k)) > 1L)

# zero weights are ignored like the other leaf types: no likelihood
# contribution, fits ride the conditional and stay finite
w0 <- rep_len(c(1, 2, 1, 1, 0), n)
set.seed(6)
sampler.w0 <- suppressWarnings(
  dbarts(
    y ~ x1 + x2,
    df,
    weights = w0,
    leaf.prior = gp("x1", k = 2, max.leaf.size = 100L),
    control = control.chi,
    n.trees = 10L
  )
)
samples.w0 <- runCapped(sampler.w0, 60L, 10L)
expect_true(all(is.finite(samples.w0$train)))
expect_true(all(is.finite(samples.w0$sigma)))

# fitting recovers the smooth signal; the small cap keeps large leaves on
# the constant fallback while splits grow
control <- dbartsControl(
  n.chains = 1L,
  n.samples = 40L,
  n.burn = 150L,
  keepTrees = TRUE,
  updateState = FALSE
)
set.seed(0)
sampler <- dbarts(
  y ~ x1 + x2,
  df,
  test = df[1:5, c("x1", "x2")],
  leaf.prior = gp("x1", max.leaf.size = 100L),
  control = control,
  n.trees = 10L
)
samples <- sampler$run()
fits <- rowMeans(samples$train)
expect_true(sum((fits - mu)^2) < 0.2 * sum((mean(y) - mu)^2))

# recorded test fits match a saved-tree replay of the same rows: the saved
# blocks hold the exact weights the live evaluation used
predictions <- sampler$predict(as.matrix(df[1:5, c("x1", "x2")]))
expect_equal(predictions, samples$test, tolerance = 1e-12)

# getTrees reports no coefficient columns and NA leaf values: the function
# rides prediction only
trees <- sampler$getTrees(treeNums = 1:2, sampleNums = 1L)
expect_false(any(startsWith(names(trees), "beta.")))
expect_true(all(is.na(trees$value[trees$var == -1L])))
expect_true(all(!is.na(trees$value[trees$var > 0L])))

# plotTree labels gp leaves; the leaf covariate designation and kind are
# fixed at creation
checkPlotTreeAndFixedPrior(sampler)

source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)
# state serialization carries the fits slabs and saved blocks: a restored
# sampler reproduces the model
roundTrip <- NULL
expect_warning(
  # unlike a literal leaf.prior = gp(...) written directly inside a dbarts()
  # call, a gp() object threaded through this helper's own 'leaf.prior'
  # parameter does not reach dbarts()'s NSE routing, so it must be built
  # through the qualified name here
  roundTrip <- checkStateRoundTrip(
    y ~ x1 + x2,
    df,
    dbarts:::gp("x1", max.leaf.size = 100L),
    5L
  ),
  gpFallback,
  strict = TRUE
)
list2env(roundTrip, environment())
rm(roundTrip)

# the mutable-data surface stays live under gp leaves, including the
# designated column itself: a mutated sampler's continued fit agrees with
# a from-scratch fit of the mutated data (setPredictor re-quantizes
# differently from a fresh build, so the comparison is statistical, not
# identical), and the live trees stay well-formed
set.seed(1)
sampler.mut <- dbarts(
  y ~ x1 + x2,
  df,
  leaf.prior = gp("x1", max.leaf.size = 100L),
  control = control,
  n.trees = 10L
)
invisible(runCapped(sampler.mut, 50L, 5L))
x1.new <- pmin(df$x1 * 1.1, 1)
expect_silent(sampler.mut$setPredictor(x1.new, "x1", forceUpdate = TRUE))
more <- runCapped(sampler.mut, 0L, 200L)
fits.mut <- rowMeans(more$train)
liveTrees <- sampler.mut$getTrees(current = TRUE)
expect_true(
  all(is.na(liveTrees$value[liveTrees$var == -1L])) &&
    all(!is.na(liveTrees$value[liveTrees$var > 0L]))
)

df.mut <- df
df.mut$x1 <- x1.new
set.seed(101)
sampler.fresh <- dbarts(
  y ~ x1 + x2,
  df.mut,
  leaf.prior = gp("x1", max.leaf.size = 100L),
  control = control,
  n.trees = 10L
)
fits.fresh <- rowMeans(runCapped(sampler.fresh, 150L, 200L)$train)
# rmse between independently-seeded fits of the same mutated data, 30
# seeds: mean 0.084, sd 0.0093; bound clears mean + 4 sd (0.121)
expect_true(sqrt(mean((fits.mut - fits.fresh)^2)) < 0.15)

# a probit response composes with gp leaves under an explicit fixed k
set.seed(2)
sampler.binary <- dbarts(
  z ~ x1 + x2,
  df.binary,
  leaf.prior = gp("x1", k = 2, max.leaf.size = 100L),
  control = control,
  n.trees = 10L
)
samples.binary <- runCapped(sampler.binary, 100L, 20L)
expect_true(all(is.finite(samples.binary$train)))

# gp leaves ride the data-handle views: a full-rows view matches the
# raw-data path bitwise, standardizing with the parent's constants; a
# proper fold serves its held-out rows through the gathered covariates
# threaded through checkDataHandleViews()'s own 'leaf.prior' parameter, so
# gp() must be the qualified name (see the checkStateRoundTrip() call above).
# At this cap about half the evaluations fall back, well clear of the
# quarter that reports it, so the one run that goes through the sampler's
# run() warns once (the view and fold run below the reporting layer); at 100
# the share sat at the quarter and the warning came and went with the draws.
viewWarnings <- character()
list2env(
  withCallingHandlers(
    checkDataHandleViews(
      y ~ x1 + x2,
      df,
      dbarts:::gp("x1", max.leaf.size = 50L),
      10L,
      n,
      mu
    ),
    warning = function(w) {
      viewWarnings <<- c(viewWarnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ),
  environment()
)
expect_equal(length(viewWarnings), 1L)
expect_true(all(grepl(gpFallback, viewWarnings, fixed = TRUE)))

# xbart accepts a gp leaf prior, with its k standing in for a missing k
# argument
xbart.gp <- NULL
expect_warning(
  xbart.gp <- xbart(
    y ~ x1 + x2,
    df,
    leaf.prior = gp("x1", k = 3, max.leaf.size = 100L),
    n.samples = 60L,
    n.burn = c(60L, 30L),
    n.reps = 2L,
    n.trees = 10L,
    n.threads = 1L,
    seed = 1L
  ),
  gpFallback,
  strict = TRUE
)
expect_true(all(is.finite(xbart.gp)))

# sparse predictor matrices hold no raw covariate values
if (requireNamespace("Matrix", quietly = TRUE)) {
  x.sparse <- Matrix::Matrix(as.matrix(df[, c("x1", "x2")]), sparse = TRUE)
  expect_error(
    dbarts(x.sparse, y, leaf.prior = gp(1L, k = 2), sigest = 1),
    pattern = "sparse predictor matrices"
  )
}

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
  control.view,
  sampler.view,
  handle,
  view,
  full,
  samples.view,
  samples.full,
  testRows,
  fold,
  samples.fold,
  xbart.gp,
  df,
  df.mut,
  df.binary,
  x1,
  x2,
  g,
  y,
  z,
  mu,
  x1.new,
  n,
  control.chi,
  sampler.chi,
  samples.chi,
  sampler.chi.binary,
  samples.chi.binary,
  w0,
  sampler.w0,
  samples.w0
)

# no cap on leaf covariates: 9 and 12 columns fit, and the saved-tree replay
# of new rows is the recorded test fits (at the training rows the replay is
# the conditional mean, off the drawn values by the nugget)
set.seed(41)
xWide <- matrix(runif(200L * 12L), 200L, 12L)
colnames(xWide) <- paste0("w", 1:12)
yWide <- xWide[, 1L] + xWide[, 2L] * (xWide[, 3L] > 0.5) + rnorm(200L, 0, 0.2)
xWideTest <- matrix(runif(30L * 12L), 30L, 12L)
colnames(xWideTest) <- colnames(xWide)
for (q in c(9L, 12L)) {
  set.seed(1)
  wideSampler <- dbarts(
    xWide,
    yWide,
    test = xWideTest,
    leaf.prior = gp(seq_len(q), max.leaf.size = 60L),
    control = dbartsControl(
      n.chains = 1L,
      n.samples = 20L,
      n.burn = 20L,
      keepTrees = TRUE,
      updateState = FALSE
    ),
    n.trees = 10L
  )
  wideSamples <- runCapped(wideSampler)
  expect_true(all(is.finite(wideSamples$train)))
  expect_true(all(is.finite(wideSamples$sigma)))
  expect_equal(
    wideSampler$predict(xWideTest),
    wideSamples$test,
    tolerance = 1e-12
  )
}
rm(xWide, yWide, xWideTest, q, wideSampler, wideSamples)

# a copy, a state installed into a sampler of another seed, and a reload each
# continue the sampler they came from: a restore rebuilds the trees with
# their members in another span order, and gp leaves read members by
# observation index, so the order does not reach the draws. Train and test
# fits agree to rounding (at most 1.6e-11 measured; 0.56 or more when the
# order reached them). The weighted case's two warnings are emitted at each
# creation and counted.
set.seed(97)
n <- 150L
xCont <- matrix(
  runif(n * 3L),
  n,
  3L,
  dimnames = list(NULL, c("x1", "x2", "x3"))
)
xContTest <- xCont[1:20, ] + 0.01
yCont <- 2 * sin(pi * xCont[, 1L]) + rnorm(n, sd = 0.3)
contCases <- list(
  plain = list(y = yCont, weights = NULL, family = "gaussian"),
  weights = list(
    y = yCont,
    weights = rep_len(c(1, 0.5, 2, 0), n),
    family = "gaussian"
  ),
  probit = list(y = as.numeric(yCont > 0.8), weights = NULL, family = "probit")
)
contWarnings <- "rows with 'weights' of 0 are left out of the likelihood"
contFile <- tempfile(fileext = ".rds")
for (contName in names(contCases)) {
  contCase <- contCases[[contName]]
  numCreated <- 0L
  makeCont <- function(updateState = TRUE, seed = 5L) {
    numCreated <<- numCreated + 1L
    args <- list(
      xCont,
      contCase$y,
      test = xContTest,
      family = contCase$family,
      leaf.prior = dbarts:::gp("x1"),
      control = dbartsControl(
        updateState = updateState,
        n.chains = 2L,
        n.threads = 2L,
        n.samples = 10L,
        n.burn = 3L,
        verbose = FALSE,
        seed = seed
      ),
      n.trees = 15L
    )
    args$weights <- contCase$weights
    sampler <- do.call(dbarts, args)
    invisible(sampler$run(2L, 3L))
    sampler
  }
  seen <- character()
  withCallingHandlers(
    {
      twin <- makeCont()$run(1L, 10L)
      gap <- function(samples) {
        max(abs(samples$train - twin$train), abs(samples$test - twin$test))
      }
      gaps <- c(
        copy = gap(makeCont()$copy()$run(1L, 10L)),
        copyNoState = gap(makeCont(updateState = FALSE)$copy()$run(1L, 10L))
      )
      source <- makeCont()
      source$storeState()
      target <- makeCont(seed = 11L)
      target$setState(source$state)
      gaps["setState"] <- gap(target$run(1L, 10L))
      saveRDS(source, contFile)
      gaps["reload"] <- gap(readRDS(contFile)$run(1L, 10L))
    },
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(all(gaps < 1e-8), info = paste(contName, toString(gaps)))
  numExpected <- if (is.null(contCase$weights)) 0L else numCreated
  expect_equal(length(seen), numExpected, info = contName)
  expect_true(
    all(vapply(
      seen,
      function(m) any(startsWith(m, contWarnings)),
      logical(1L)
    )),
    info = contName
  )
}
unlink(contFile)

# At k = 0, which a chain writes once k^2 underflows and a state may hold, the
# gp leaf takes its limit, the flat-prior posterior, so every fit stays finite:
# under a k prior whose draws are all 0, at a logistic offset whose leaves
# drive k to 0, and from a k of 0 set by hand, where the next k draw leaves 0.
# At a k above 0 but tiny, the draw is as accurate as at k = 0: the fits sit
# about as far from the truth, x1, as the response does.
set.seed(7L)
n.zero <- 30L
df.zero <- data.frame(x1 = runif(n.zero), x2 = runif(n.zero))
df.zero$y <- df.zero$x1 + rnorm(n.zero, 0, 0.3)
df.zero$z <- rbinom(n.zero, 1L, 0.5)
control.zero <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 1L,
  updateState = FALSE
)
makeZero <- function(formula, ...) {
  dbarts(
    formula,
    df.zero,
    n.trees = 5L,
    control = control.zero,
    ...
  )
}
tiny <- makeZero(y ~ x1 + x2, leaf.prior = gp("x1", k = chi(1.5, 1e-160)))
tiny <- tiny$run(0L, 10L)
expect_true(all(tiny$k == 0))
expect_true(all(is.finite(tiny$sigma)) && all(is.finite(tiny$train)))
expect_true(all(apply(tiny$train - df.zero$x1, 2L, sd) < 1))
small <- makeZero(y ~ x1 + x2, leaf.prior = gp("x1", k = chi(1.5, 1e-20)))
small <- small$run(0L, 10L)
expect_true(all(small$k > 0))
expect_true(all(apply(small$train - df.zero$x1, 2L, sd) < 1))
huge <- makeZero(
  z ~ x1 + x2,
  leaf.prior = gp("x1", k = chi(1.5, 2)),
  family = "logistic",
  offset = rep(1e154, n.zero)
)$run(0L, 15L)
# k reaches 0 before the last sweep, so a sweep draws its leaves at k = 0
expect_true(any(head(huge$k, -1L) == 0))
expect_true(all(is.finite(huge$train)))
# the fits are 1e154 where z is 1 and -1e154 where it is 0, each on its side
expect_true(all((huge$train[, 15L] > 0) == (df.zero$z == 1L)))
held <- makeZero(y ~ x1 + x2, leaf.prior = gp("x1", k = chi(1.5, 2)))
invisible(held$run(5L, 1L))
held$storeState()
zero <- held$state
zero[[1L]]$forests[[1L]]$k <- 0
expect_true(held$setState(zero))
after <- held$run(0L, 2L)
expect_true(all(after$k > 0 & is.finite(after$k)))
expect_true(all(is.finite(after$sigma)) && all(is.finite(after$train)))
