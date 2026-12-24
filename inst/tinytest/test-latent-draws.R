# How logistic and negative binomial samplers draw their Polya-Gamma latents,
# from R: getLatentStepCounts() and the signs of its counts on rows far in the
# tails, the internal switch that forces a method and its refusal, and the
# warning close calls raise under the test widening: once a run from run(),
# once a fit from bart()'s logistic, negative binomial and multinomial fits, and
# carried on the fit. A multinomial sampler's draws are never the step, and are
# made again after a close call. A sampler copy, setOffset and setData with the
# step forced reach the per-row draw's memory. Which row is drawn how, and the
# draws themselves, are the tests/cpp pgrows suite's.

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
closeCalls <- function(sampler) {
  sum(sampler$getLatentStepCounts()[, "close.calls"])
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

# ---- the counts ----

sampler <- tailSampler()
invisible(sampler$run(0L, 10L))
stepCounts <- sampler$getLatentStepCounts()
expect_identical(dim(stepCounts), c(2L, 4L))
expect_identical(
  colnames(stepCounts),
  c("steps", "rejections", "rejection.splits", "close.calls")
)
# rows at log-odds -12 and 12 take one exact draw, never the step, and whole
# rows split nothing
expect_true(all(stepCounts[, "rejections"] > 0))
expect_true(all(stepCounts[, "steps"] == 0))
expect_true(all(stepCounts[, "rejection.splits"] == 0))
expect_true(all(stepCounts[, "close.calls"] == 0))

# a family without Polya-Gamma latents has no counts
probit <- dbarts::dbarts(x, y, n.trees = 10L, control = latentControl())
invisible(probit$run(0L, 5L))
expect_null(probit$getLatentStepCounts())
rm(probit)

# ---- the forced methods ----

# the sum of units, forced, draws every whole row as a sum and counts nothing
dbarts:::setLatentMethod(sampler, "split")
before <- sampler$getLatentStepCounts()
invisible(sampler$run(0L, 5L))
expect_identical(sampler$getLatentStepCounts(), before)
dbarts:::setLatentMethod(sampler, "rule")
invisible(sampler$run(0L, 5L))
expect_true(all(
  sampler$getLatentStepCounts()[, "rejections"] > before[, "rejections"]
))
expect_error(dbarts:::setLatentMethod(sampler, "sum"), "should be one of")

# the exact draw, forced, is refused where it would take more than four tries
# on average, naming the row
heavy <- dbarts::dbarts(
  x,
  y,
  weights = rep(50, n),
  family = "logistic",
  n.trees = 10L,
  control = latentControl()
)
dbarts:::setLatentMethod(heavy, "rejection")
expect_error(heavy$run(0L, 1L), "^row [0-9]+: ")
rm(heavy)

# ---- close calls ----

# under the widening every exact draw is a close call; run() warns once a run
# with the run's count
dbarts:::setLatentTestSettings(sampler, widen = 1e300)
before <- closeCalls(sampler)
first <- collectWarnings(sampler$run(0L, 5L), "dbartsCloseCallWarning")
expect_identical(length(first$warnings), 1L)
expect_true(first$warnings[[1L]]$count > 0)
expect_equal(first$warnings[[1L]]$count, closeCalls(sampler) - before)
second <- collectWarnings(sampler$run(2L, 3L), "dbartsCloseCallWarning")
expect_identical(length(second$warnings), 1L)
expect_true(grepl(
  "random draws were left undecided by rounding error",
  conditionMessage(
    second$warnings[[1L]]
  )
))
dbarts:::setLatentTestSettings(sampler, widen = 0)
before <- closeCalls(sampler)
quiet <- collectWarnings(sampler$run(0L, 5L), "dbartsCloseCallWarning")
expect_identical(length(quiet$warnings), 0L)
expect_identical(closeCalls(sampler), before)
expect_error(
  dbarts:::setLatentTestSettings(sampler, widen = -1),
  "non-negative"
)
expect_error(
  dbarts:::setLatentTestSettings(sampler, widen = NaN),
  "non-negative"
)
expect_error(
  dbarts:::setLatentTestSettings(sampler, stepKeep = NaN),
  "from 0 to 1"
)
rm(sampler, first, second, quiet)

# the burn-in and kept runs bart() makes warn once between them,
# and the count goes to the fit
twoRuns <- tailSampler(latentControl(n.burn = 4L, n.samples = 4L))
dbarts:::setLatentTestSettings(twoRuns, widen = 1e300)
burn <- collectWarnings(
  dbarts:::runWithBurnIn(twoRuns, twoRuns$control, FALSE),
  "dbartsCloseCallWarning"
)
expect_identical(length(burn$warnings), 1L)
expect_equal(burn$value$closeCalls, closeCalls(twoRuns))
expect_equal(burn$warnings[[1L]]$count, closeCalls(twoRuns))
expect_equal(
  dbarts:::withCloseCalls(list(), burn$value$closeCalls)$close.calls,
  closeCalls(twoRuns)
)
rm(twoRuns, burn)

# a fit's own samplers, widened as dbarts() returns them, warn once a fit,
# logistic and negative binomial, and the fit carries the count
widenedFit <- function(expr, by = 1e300) {
  widen <- function(sampler) {
    if (inherits(sampler, "dbartsSampler")) {
      dbarts:::setLatentTestSettings(sampler, widen = by)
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
# a shape of 1000 has the rows step once a sweep has drawn them fresh; the
# shapes are whole, and a whole shape's sum decides nothing. A fresh draw's cost
# grows with the shape, so one chain and three sweeps, one of them burn-in
yCount <- rpois(n, 3 + 2 * x[, 1L])
nbinomFit <- widenedFit(do.call(
  dbarts::bart,
  c(
    modifyList(fitArgs, list(n.burn = 1L, n.samples = 2L, n.chains = 1L)),
    list(yCount, family = dbarts::dbartsFamilies$nbinom(shape = 1000))
  )
))
expect_identical(length(nbinomFit$warnings), 1L)
expect_true(nbinomFit$value$close.calls > 0)
expect_equal(nbinomFit$warnings[[1L]]$count, nbinomFit$value$close.calls)
rm(logisticFit, nbinomFit)

# ---- multinomial ----

# rows of 20 trials whose first category an offset puts far from the others: one
# exact draw a row and category there, never the step, forced or not. A draw left
# undecided is made again, so the widening here leaves some draws decided.
trialCounts <- cbind(rep(20L, n), rep(0L, n), rep(0L, n))
trialCounts[1:2, ] <- cbind(19L, 1:0, 0:1)
categoryOffset <- cbind(rep(6, n), rep(0, n), rep(0, n))
multinomial <- dbarts::dbarts(
  x,
  trialCounts,
  family = "multinomial",
  n.trees = 5L,
  control = latentControl()
)
multinomial$setCategoryOffset(categoryOffset)
dbarts:::setLatentMethod(multinomial, "step")
quiet <- collectWarnings(multinomial$run(0L, 10L), "dbartsCloseCallWarning")
expect_identical(length(quiet$warnings), 0L)
stepCounts <- multinomial$getLatentStepCounts()
expect_identical(dim(stepCounts), c(2L, 4L))
expect_true(all(stepCounts[, "rejections"] > 0))
expect_true(all(stepCounts[, c("steps", "rejection.splits")] == 0))
expect_true(all(stepCounts[, "close.calls"] == 0))
rm(multinomial, quiet, stepCounts)
multinomialFit <- widenedFit(
  do.call(
    dbarts::bart,
    c(
      fitArgs,
      list(trialCounts, offset = categoryOffset, family = "multinomial")
    )
  ),
  by = 0.05
)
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

# ---- the step's memory through a copy and the setters ----

# rows of 400 at log-odds near 0 step from their values, keeping a cache per
# row, in every sweep but the first; a copy goes on from them, and setOffset and
# setData each mark every row, whose next draws are fresh. The rescaling of the
# trees is off: a sweep that rescales draws every row fresh, so the counts would
# not be exact, and with 400 like outcomes a row it can reach log-odds in the
# thousands, where forced steps are slow: some seeds then take minutes.
stepping <- dbarts::dbarts(
  x,
  y,
  weights = rep(400, n),
  family = "logistic",
  n.trees = 10L,
  control = latentControl(rescaleTrees = FALSE)
)
dbarts:::setLatentMethod(stepping, "step")
invisible(stepping$run(0L, 20L))
expect_true(all(stepping$getLatentStepCounts()[, "steps"] == 19 * n))
copied <- stepping$copy()
dbarts:::setLatentMethod(copied, "step")
invisible(copied$run(0L, 20L))
expect_true(all(copied$getLatentStepCounts()[, "steps"] == 20 * n))
stepping$setOffset(rep(0.1, n))
invisible(stepping$run(0L, 2L))
stepping$setData(dbarts::dbartsData(x[n:1L, ], y[n:1L], weights = rep(400, n)))
afterData <- stepping$run(0L, 2L)
expect_true(all(is.finite(afterData$train)))
expect_true(all(stepping$getLatentStepCounts()[, "close.calls"] == 0))
rm(stepping, copied, afterData)
