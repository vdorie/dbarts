# How logistic, negative binomial and multinomial samplers draw their
# Polya-Gamma latents, from R: the internal switch that forces a method, and the
# warning close calls raise under the test widening: once a run from run(),
# once a fit from bart()'s logistic, negative binomial and multinomial fits, and
# carried on the fit. A sampler copy, a reload and a new sampler given the state
# go on as the one they came from. Which row is drawn how, and the draws
# themselves, are the tests/cpp pgrows suite's.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(7)
n <- 60L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
tails <- rep(c(-12, 12), length.out = n)
y <- as.numeric(runif(n) < plogis(tails))
counts <- rep(c(8, 20, 50), length.out = n)

latentControl <- function(n.burn = 0L, n.samples = 10L, ...) {
  dbarts::dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.burn = n.burn,
    n.samples = n.samples,
    seed = 3L,
    ...
  )
}
tailSampler <- function(control = latentControl()) {
  dbarts::dbarts(
    x,
    y,
    weights = counts,
    offset = tails,
    family = "logistic",
    n.trees = 10L,
    control = control
  )
}
# the warnings of one class a call raises, muffled, with its value
collectWarnings <- function(expr, class) {
  caught <- list()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      if (inherits(w, class)) {
        caught[[length(caught) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    }
  )
  list(value = value, warnings = caught)
}

# ---- the forced methods ----

# rows at log-odds -12 and 12 take rejection draws under the rule; the sum of
# units, forced, draws them otherwise, and the rule put back goes on
sampler <- tailSampler()
drawnBy <- function(method) {
  sampler <- tailSampler()
  dbarts:::setLatentMethod(sampler, method)
  sampler$run(0L, 5L)$train
}
byRule <- sampler$run(0L, 5L)$train
expect_identical(drawnBy("rule"), byRule)
expect_identical(drawnBy("rejection"), byRule)
expect_false(identical(drawnBy("split"), byRule))
expect_error(dbarts:::setLatentMethod(sampler, "sum"), "should be one of")

# the rejection draws, forced, serve rows near even odds too, which the rule
# draws as a sum
heavyLatents <- function(method) {
  heavy <- dbarts::dbarts(
    x,
    y,
    weights = rep(50, n),
    family = "logistic",
    n.trees = 10L,
    control = latentControl()
  )
  dbarts:::setLatentMethod(heavy, method)
  invisible(heavy$run(0L, 1L))
  heavy$getLatents()
}
expect_identical(heavyLatents("split"), heavyLatents("rule"))
expect_false(any(heavyLatents("rejection") == heavyLatents("rule")))
rm(drawnBy, byRule, heavyLatents)

# ---- close calls ----

# under the widening some exact draws are close calls, each made again; run()
# warns once a run with the run's count
dbarts:::setLatentTestWidening(sampler, widen = 0.05)
first <- collectWarnings(sampler$run(0L, 5L), "dbartsCloseCallWarning")
expect_identical(length(first$warnings), 1L)
expect_true(first$warnings[[1L]]$count > 0)
expect_equal(first$warnings[[1L]]$count, attr(first$value, "close.calls"))
second <- collectWarnings(sampler$run(2L, 3L), "dbartsCloseCallWarning")
expect_identical(length(second$warnings), 1L)
expect_true(grepl(
  "random draws were left undecided by rounding error",
  conditionMessage(
    second$warnings[[1L]]
  )
))
dbarts:::setLatentTestWidening(sampler, widen = 0)
quiet <- collectWarnings(sampler$run(0L, 5L), "dbartsCloseCallWarning")
expect_identical(length(quiet$warnings), 0L)
expect_null(attr(quiet$value, "close.calls"))
expect_error(
  dbarts:::setLatentTestWidening(sampler, widen = -1),
  "non-negative"
)
expect_error(
  dbarts:::setLatentTestWidening(sampler, widen = NaN),
  "non-negative"
)
rm(sampler, first, second, quiet)

# the burn-in and kept runs bart() makes warn once between them,
# and the count goes to the fit
twoRuns <- tailSampler(latentControl(n.burn = 4L, n.samples = 4L))
dbarts:::setLatentTestWidening(twoRuns, widen = 0.05)
burn <- collectWarnings(
  dbarts:::runWithBurnIn(twoRuns, twoRuns$control, FALSE),
  "dbartsCloseCallWarning"
)
expect_identical(length(burn$warnings), 1L)
expect_true(burn$value$closeCalls > 0)
expect_equal(burn$warnings[[1L]]$count, burn$value$closeCalls)
expect_equal(
  dbarts:::withCloseCalls(list(), burn$value$closeCalls)$close.calls,
  burn$value$closeCalls
)
rm(twoRuns, burn)

# a fit's own samplers, widened as dbarts() returns them, warn once a fit,
# logistic and negative binomial, and the fit carries the count
widenedFit <- function(expr) {
  widen <- function(sampler) {
    if (inherits(sampler, "dbartsSampler")) {
      dbarts:::setLatentTestWidening(sampler, widen = 0.05)
    }
  }
  trace(
    "dbarts",
    exit = bquote(.(widen)(returnValue())),
    print = FALSE,
    where = asNamespace("dbarts")
  )
  on.exit(untrace("dbarts", where = asNamespace("dbarts")))
  collectWarnings(expr, "dbartsCloseCallWarning")
}
fitArgs <- list(
  x,
  n.trees = 10L,
  n.burn = 4L,
  n.samples = 4L,
  n.chains = 2L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
logisticFit <- widenedFit(do.call(
  dbarts::bart,
  c(fitArgs, list(y, weights = counts, offset = tails, family = "logistic"))
))
expect_identical(length(logisticFit$warnings), 1L)
expect_true(logisticFit$value$close.calls > 0)
expect_equal(logisticFit$warnings[[1L]]$count, logisticFit$value$close.calls)
# a size of 60 against means of a few puts every row far from even odds, where
# it takes rejection draws
yCount <- rpois(n, 3 + 2 * x[, 1L])
nbinomFit <- widenedFit(do.call(
  dbarts::bart,
  c(fitArgs, list(yCount, family = dbarts::dbartsFamilies$nbinom(shape = 60)))
))
expect_identical(length(nbinomFit$warnings), 1L)
expect_true(nbinomFit$value$close.calls > 0)
expect_equal(nbinomFit$warnings[[1L]]$count, nbinomFit$value$close.calls)
rm(logisticFit, nbinomFit)

# ---- multinomial ----

# rows of 20 trials whose first category an offset puts far from the others, so
# that they take rejection draws there
trialCounts <- cbind(rep(20L, n), rep(0L, n), rep(0L, n))
trialCounts[1:2, ] <- cbind(19L, 1:0, 0:1)
categoryOffset <- cbind(rep(6, n), rep(0, n), rep(0, n))
multinomialFit <- widenedFit(do.call(
  dbarts::bart,
  c(
    fitArgs,
    list(trialCounts, offset = categoryOffset, family = "multinomial")
  )
))
expect_identical(length(multinomialFit$warnings), 1L)
expect_true(multinomialFit$value$close.calls > 0)
expect_equal(
  multinomialFit$warnings[[1L]]$count,
  multinomialFit$value$close.calls
)
rm(multinomialFit, trialCounts, categoryOffset)

# a fit with none carries no count
fit <- dbarts::bart(
  x,
  y,
  weights = counts,
  family = "logistic",
  offset = tails,
  n.trees = 10L,
  n.burn = 5L,
  n.samples = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
expect_null(fit$close.calls)
rm(fit)

# ---- a copy, a reload and a stored state ----

# whatever was changed since the last sweep, each goes on as the sampler does,
# its fits the same but for rounding
control <- latentControl()
control@updateState <- FALSE
fractional <- rep(c(0.5, 2.5, 20), length.out = n)
mask <- replace(rep(1, n), c(3L, 17L), 0)
continuations <- list(
  copy = function(sampler) sampler$copy(),
  reload = function(sampler) {
    sampler$storeState()
    reloadOf(sampler)
  },
  setState = function(sampler) {
    sampler$storeState()
    new <- dbarts::dbarts(
      x,
      y,
      weights = dbarts:::dataWeights(sampler$data),
      family = "logistic",
      n.trees = 10L,
      control = control
    )
    # no state carries the mask
    active <- dbarts:::dataActive(sampler$data)
    if (!is.null(active)) {
      new$setActiveRows(active)
    }
    expect_true(new$setState(sampler$state))
    new
  }
)
changes <- list(
  none = function(sampler) NULL,
  setWeights = function(sampler) {
    sampler$setWeights(replace(fractional, 5L, 21))
  },
  mask = function(sampler) sampler$setActiveRows(mask)
)
for (change in names(changes)) {
  for (how in names(continuations)) {
    sampler <- dbarts::dbarts(
      x,
      y,
      weights = fractional,
      family = "logistic",
      n.trees = 10L,
      control = control
    )
    invisible(sampler$run(3L, 1L))
    changes[[change]](sampler)
    other <- continuations[[how]](sampler)
    label <- paste(change, how)
    expect_equal(
      other$run(0L, 3L)$train,
      sampler$run(0L, 3L)$train,
      tolerance = 1e-10,
      info = label
    )
  }
}
rm(control, fractional, mask, continuations, changes, change, how, label)
rm(sampler, other)
