source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

x <- testData$x
y <- testData$y

## warm.start and n.grow.sweeps both request an initialization: refuse
donor <- dbarts::bart(
  x,
  y,
  n.trees = 8L,
  n.samples = 4L,
  n.burn = 50L,
  n.chains = 1L,
  keepTrees = TRUE,
  keepSampler = TRUE,
  verbose = FALSE,
  seed = 1L
)
expect_error(
  dbarts::bart(
    x,
    y,
    n.trees = 8L,
    n.samples = 4L,
    n.burn = 0L,
    n.chains = 1L,
    verbose = FALSE,
    warm.start = donor,
    n.grow.sweeps = 2L
  ),
  "at most one"
)

## a negative sweep count is refused
expect_error(
  dbarts::bart(
    x,
    y,
    n.samples = 4L,
    n.burn = 0L,
    n.chains = 1L,
    verbose = FALSE,
    n.grow.sweeps = -1L
  ),
  "non-negative"
)

## a fractional sweep count is refused, naming the argument, rather than
## silently truncated (coerceOrError's integer branch)
expect_error(
  dbarts::bart(
    x,
    y,
    n.samples = 4L,
    n.burn = 0L,
    n.chains = 1L,
    verbose = FALSE,
    n.grow.sweeps = 2.5
  ),
  "'n.grow.sweeps' must be a whole number; got '2.5'",
  fixed = TRUE
)

## seeded reproducibility of a grow-initialized fit
fitA <- dbarts::bart(
  x,
  y,
  n.trees = 50L,
  n.samples = 10L,
  n.burn = 0L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 3L,
  n.grow.sweeps = 2L
)
fitB <- dbarts::bart(
  x,
  y,
  n.trees = 50L,
  n.samples = 10L,
  n.burn = 0L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 3L,
  n.grow.sweeps = 2L
)
expect_equal(fitA$yhat.train, fitB$yhat.train)
expect_true(all(is.finite(fitA$yhat.train)))

## the COUNT is forwarded, not just the request: one sweep and two from the
## same seed initialize differently, so their draws cannot coincide
fitOne <- dbarts::bart(
  x,
  y,
  n.trees = 50L,
  n.samples = 10L,
  n.burn = 0L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 3L,
  n.grow.sweeps = 1L
)
expect_false(isTRUE(all.equal(fitA$yhat.train, fitOne$yhat.train)))

## the measurable claim: with no burn-in, a grow-from-root start reaches a much
## lower early-iteration training RMSE than the prior-init cold start, over the
## first ten draws of five fits each
earlyRMSE <- function(...) {
  mean(vapply(
    1:5,
    function(seed) {
      fit <- dbarts::bart(
        x,
        y,
        n.trees = 50L,
        power = 1.5,
        n.samples = 10L,
        n.burn = 0L,
        n.chains = 1L,
        verbose = FALSE,
        seed = seed,
        ...
      )
      mean(sqrt(rowMeans(sweep(fit$yhat.train, 2L, y)^2)))
    },
    0
  ))
}
expect_true(earlyRMSE(n.grow.sweeps = 2L) < 0.9 * earlyRMSE())

## a longer grow-initialized run converges to a sensible fit
convergedFit <- dbarts::bart(
  x,
  y,
  n.trees = 50L,
  n.samples = 200L,
  n.burn = 100L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 5L,
  n.grow.sweeps = 2L
)
postMean <- apply(convergedFit$yhat.train, 2L, mean)
expect_true(sqrt(mean((postMean - y)^2)) < sd(y))
