# dbartsControl(rescaleTrees = ): the setting that turns off the step binary
# and negative binomial fits take to rescale the leaves and k together, every
# iteration under probit and in a quarter of them under the other two. On by
# default, which changes no draw; off, the step is left out of every such fit
# that draws k and of no other fit. The step's own distribution is a tests/cpp
# gate and the posterior one the exact-posterior harness; what is here is the
# surface: the control, which fits it reaches, that $setControl changes it on a
# live sampler, and that a copy and a reload keep it.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(101)
n <- 120L
x <- matrix(runif(n * 3L), n, 3L, dimnames = list(NULL, c("x1", "x2", "x3")))
eta <- 1.5 * sin(3 * x[, 1L]) + x[, 2L] - 0.7
yBinary <- as.numeric(eta + rnorm(n) > 0)
yGaussian <- eta + rnorm(n)
yCounts <- rnbinom(n, size = 2, mu = exp(eta))
heldShape <- dbarts::dbartsFamilies$nbinom(shape = 2)
counts <- rep(c(1, 2, 3), length.out = n)
periods <- rep(1:3, length.out = n)
events <- as.numeric(runif(n) < 0.6)
trials <- rep(1:3, length.out = n)
successes <- rbinom(n, trials, plogis(eta))
dBinomial <- data.frame(successes, failures = trials - successes, x)
groups <- rep(1:4, length.out = n)

# ---- the control ----

ctl <- dbarts::dbartsControl()
expect_true(ctl@rescaleTrees)
expect_true("rescaleTrees" %in% names(formals(dbarts::dbartsControl)))
expect_false("rescaleTrees" %in% names(formals(dbarts::bart)))
# sampler-wide: no forest states its own
expect_error(
  dbarts::dbarts(
    x,
    yBinary,
    family = "probit",
    forests = list(forest(n.trees = 5L, rescaleTrees = FALSE)),
    control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
  ),
  "unused argument (rescaleTrees = FALSE)",
  fixed = TRUE
)
expect_false(dbarts::dbartsControl(rescaleTrees = FALSE)@rescaleTrees)
expect_true(dbarts::dbartsControl(rescaleTrees = TRUE)@rescaleTrees)
for (bad in list(NA, NULL, "yes", c(TRUE, FALSE), NA_integer_)) {
  expect_error(
    dbarts::dbartsControl(rescaleTrees = bad),
    "'rescaleTrees' must be TRUE or FALSE"
  )
}
# a hand-written slot goes through the class's own check
badSlot <- ctl
badSlot@rescaleTrees <- NA
expect_error(validObject(badSlot), "'rescaleTrees' must be TRUE or FALSE")
# printing a control lists the setting, as it lists the others
expect_true(any(grepl(
  "rescaleTrees",
  capture.output(print(dbarts::dbartsControl(rescaleTrees = FALSE)))
)))
rm(badSlot, ctl)

# ---- which fits it reaches ----

stepControl <- function(rescale, n.chains = 1L, n.samples = 100L) {
  arguments <- list(
    n.chains = n.chains,
    n.threads = 1L,
    n.burn = 0L,
    n.samples = n.samples,
    seed = 11L
  )
  # NULL leaves the setting out, so the control takes its default
  if (!is.null(rescale)) {
    arguments$rescaleTrees <- rescale
  }
  do.call(dbarts::dbartsControl, arguments)
}

fitK <- function(
  rescale,
  family = NULL,
  ...,
  y = yBinary,
  kind = c("bart", "counts", "hazard")
) {
  kind <- match.arg(kind)
  control <- stepControl(rescale)
  common <- list(
    n.trees = 10L,
    n.samples = 100L,
    n.burn = 30L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE,
    control = control
  )
  fit <- switch(
    kind,
    bart = do.call(
      dbarts::bart,
      c(list(x, y, family = family, ...), common)
    ),
    counts = dbarts::bart(
      cbind(successes, failures) ~ x1 + x2 + x3,
      dBinomial,
      family = binomial,
      weights = rep(1:2, length.out = n),
      n.trees = 10L,
      n.samples = 100L,
      n.burn = 30L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 11L,
      verbose = FALSE,
      control = control
    ),
    hazard = dbarts::bart(
      x,
      cbind(periods, events),
      family = family,
      n.trees = 10L,
      n.samples = 100L,
      n.burn = 30L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 11L,
      verbose = FALSE,
      control = control
    )
  )
  list(k = as.vector(fit$k), fits = fit$yhat.train)
}

# a sampler made with dbarts(), of one forest or two sharing one prior, on
# every chain
samplerK <- function(rescale, family, twoForests = FALSE, y = yBinary) {
  control <- stepControl(rescale, n.chains = 2L, n.samples = 40L)
  sampler <- if (twoForests) {
    dbarts::dbarts(
      x,
      y,
      family = family,
      forests = list(forest(n.trees = 5L), forest(n.trees = 5L)),
      control = control
    )
  } else {
    dbarts::dbarts(
      x,
      y,
      family = family,
      n.trees = 10L,
      control = control
    )
  }
  result <- sampler$run(20L, 40L)
  list(k = as.vector(result$k), fits = result$train)
}

# xbart builds its samplers at a call site of its own
xbartLoss <- function(rescale, family) {
  loss <- dbarts::xbart(
    x,
    yBinary,
    family = family,
    n.trees = 10L,
    n.samples = 20L,
    n.burn = 10L,
    n.reps = 2L,
    power = c(1.5, 2),
    n.threads = 1L,
    seed = 11L,
    verbose = FALSE,
    control = stepControl(rescale)
  )
  # a loss per grid cell and replication; no k is returned
  list(fits = as.vector(loss))
}

# rbart_vi takes the control's names through its dots; its binary fit is
# probit
rbartK <- function(rescale) {
  arguments <- list(
    yBinary ~ x,
    group.by = groups,
    n.samples = 40L,
    n.burn = 20L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )
  if (!is.null(rescale)) {
    arguments$rescaleTrees <- rescale
  }
  fit <- suppressWarnings(
    do.call(dbarts::rbart_vi, arguments),
    classes = "dbartsDeprecatedWarning"
  )
  list(k = as.vector(fit$k), fits = fit$yhat.train)
}

# every path that takes the step: left out, the setting is TRUE and the draws
# are those of TRUE written out; FALSE changes them, k's among them
paths <- list(
  logistic = function(rescale) fitK(rescale, "logistic"),
  weights = function(rescale) fitK(rescale, "logistic", weights = counts),
  counts = function(rescale) fitK(rescale, kind = "counts"),
  hazardLogistic = function(rescale) {
    fitK(rescale, "hazard.logistic", kind = "hazard")
  },
  probit = function(rescale) fitK(rescale, "probit"),
  hazardProbit = function(rescale) {
    fitK(rescale, "hazard.probit", kind = "hazard")
  },
  samplerLogistic = function(rescale) samplerK(rescale, "logistic"),
  samplerProbit = function(rescale) samplerK(rescale, "probit"),
  twoForestsLogistic = function(rescale) {
    samplerK(rescale, "logistic", twoForests = TRUE)
  },
  twoForestsProbit = function(rescale) {
    samplerK(rescale, "probit", twoForests = TRUE)
  },
  xbartLogistic = function(rescale) xbartLoss(rescale, "logistic"),
  xbartProbit = function(rescale) xbartLoss(rescale, "probit"),
  nbinom = function(rescale) fitK(rescale, "nbinom", y = yCounts),
  samplerNbinomHeldShape = function(rescale) {
    samplerK(rescale, heldShape, y = yCounts)
  },
  rbart = function(rescale) rbartK(rescale)
)
for (path in names(paths)) {
  byDefault <- paths[[path]](NULL)
  on <- paths[[path]](TRUE)
  off <- paths[[path]](FALSE)
  expect_identical(on, byDefault, info = path)
  expect_false(isTRUE(all.equal(on$fits, off$fits)), info = path)
  if (!is.null(on$k)) {
    expect_true(all(is.finite(on$k)) && all(is.finite(off$k)), info = path)
    expect_false(isTRUE(all.equal(on$k, off$k)), info = path)
  }
  # a second run at the same seed repeats the arm that is off
  expect_identical(paths[[path]](FALSE), off, info = path)
}
rm(path, paths, byDefault, on, off)

# a fit the step does not reach draws the same either way: a gaussian one, one
# of each other kind that holds k, and a logistic and a negative binomial one
# whose k prior has an infinite scale
sameBoth <- function(...) {
  fitWith <- function(rescale, y, ...) {
    fit <- dbarts::bart(
      x,
      y,
      n.trees = 10L,
      n.samples = 60L,
      n.burn = 30L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 11L,
      verbose = FALSE,
      control = dbarts::dbartsControl(
        n.chains = 1L,
        n.threads = 1L,
        rescaleTrees = rescale
      ),
      ...
    )
    fit$yhat.train
  }
  identical(fitWith(TRUE, ...), fitWith(FALSE, ...))
}
expect_true(sameBoth(yGaussian))
expect_true(sameBoth(yBinary, family = "logistic", k = 2))
expect_true(sameBoth(yBinary, family = "probit", k = 2))
expect_true(sameBoth(yCounts, family = "nbinom", k = 2))
infiniteScale <- dbarts::dbartsPriors$normal(dbarts::dbartsPriors$chi(1.5, Inf))
expect_true(sameBoth(
  yBinary,
  family = "logistic",
  leaf.prior = infiniteScale
))
expect_true(sameBoth(yCounts, family = "nbinom", leaf.prior = infiniteScale))
rm(sameBoth, infiniteScale)

# ---- $setControl changes it on a live sampler ----

makeSampler <- function(rescale, family) {
  dbarts::dbarts(
    x,
    if (family == "nbinom") yCounts else yBinary,
    family = family,
    n.trees = 10L,
    control = stepControl(rescale, n.chains = 2L, n.samples = 20L)
  )
}
withRescale <- function(control, rescale) {
  control@rescaleTrees <- rescale
  control
}
# Two copies of one two-chain sampler, one switched by $setControl: the
# switched one draws what a copy and a reload of it draw, and not what its
# unswitched twin draws. Every chain takes the new value, and the stored
# control carries it to the copy and the reload, which are made from it.
for (family in c("logistic", "probit", "nbinom")) {
  for (from in c(TRUE, FALSE)) {
    original <- makeSampler(from, family)
    invisible(original$run(0L, 20L))
    original$storeState()
    twin <- original$copy()
    switched <- original$copy()
    expect_null(switched$setControl(withRescale(switched$control, !from)))
    expect_identical(switched$control@rescaleTrees, !from)
    switched$storeState()
    copied <- switched$copy()
    reloaded <- reloadOf(switched)
    expect_identical(copied$control@rescaleTrees, !from)
    expect_identical(reloaded$control@rescaleTrees, !from)
    info <- paste(family, "from", from)
    nextSwitched <- switched$run(0L, 20L)$k
    expect_identical(copied$run(0L, 20L)$k, nextSwitched, info = info)
    expect_identical(reloaded$run(0L, 20L)$k, nextSwitched, info = info)
    expect_false(
      isTRUE(all.equal(twin$run(0L, 20L)$k, nextSwitched)),
      info = info
    )
  }
}
rm(family, from, original, twin, switched, copied, reloaded, info)
rm(nextSwitched, makeSampler, withRescale)

# a fresh control is taken as any other: leaving the setting out, it turns
# the step back on
fresh <- dbarts::dbarts(
  x,
  yBinary,
  family = "logistic",
  n.trees = 10L,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    rescaleTrees = FALSE
  )
)
expect_null(fresh$setControl(dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L
)))
expect_true(fresh$control@rescaleTrees)
rm(fresh)
