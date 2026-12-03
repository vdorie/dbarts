# A control's n.samples, n.burn and printEvery count kept draws wherever it is
# read: bart() divides by n.thin only the counts its own arguments (or its
# defaults) supply.

set.seed(1L)
xTU <- matrix(runif(120), 60L)
yTU <- xTU[, 1L] + rnorm(60L)
fitTU <- function(...) {
  suppressWarnings(bart(
    xTU,
    yTU,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    keepSampler = TRUE,
    ...
  ))
}

f <- fitTU(n.samples = 100L, n.burn = 100L, n.thin = 2L)
expect_equal(nrow(f$yhat.train), 50L)
expect_equal(f$fit$control@n.samples, 50L)
expect_equal(f$fit$control@n.burn, 50L)

# a fit's control carries its counts into the next call unchanged, repeatedly
g <- fitTU(control = f$fit$control)
expect_equal(nrow(g$yhat.train), 50L)
expect_equal(g$fit$control@n.burn, 50L)
g2 <- fitTU(control = g$fit$control)
expect_equal(nrow(g2$yhat.train), 50L)
expect_equal(g2$fit$control@n.burn, 50L)

expect_equal(nrow(suppressWarnings(update(f))$yhat.train), 50L)

# a control built by hand counts draws too
h <- fitTU(
  control = dbartsControl(n.samples = 100L, n.burn = 100L, n.thin = 2L)
)
expect_equal(nrow(h$yhat.train), 100L)
expect_equal(h$fit$control@n.burn, 100L)

# a sampler's control does
s <- dbarts(
  xTU,
  yTU,
  n.trees = 5L,
  n.samples = 100L,
  control = dbartsControl(
    n.burn = 100L,
    n.thin = 2L,
    n.chains = 1L,
    n.threads = 1L
  )
)
expect_equal(ncol(s$run()$train), 100L)
expect_equal(nrow(fitTU(control = s$control)$yhat.train), 100L)

# a count written in the call beside a control is a sweep budget
m <- fitTU(control = f$fit$control, n.samples = 100L)
expect_equal(nrow(m$yhat.train), 50L)
m2 <- fitTU(control = dbartsControl(n.thin = 2L), n.samples = 100L)
expect_equal(nrow(m2$yhat.train), 50L)

# a count the control does not state takes bart()'s default sweeps
m3 <- fitTU(
  control = dbartsControl(n.thin = 5L),
  n.samples = 100L,
  n.burn = 50L
)
expect_equal(nrow(m3$yhat.train), 20L)
expect_equal(m3$fit$control@n.burn, 10L)
# printEvery counts kept draws too: a control's is not divided, one it leaves
# out is the default 100, kept as stated
expect_equal(
  fitTU(
    control = dbartsControl(printEvery = 10L, n.thin = 2L)
  )$fit$control@printEvery,
  10L
)
expect_equal(
  fitTU(control = dbartsControl(n.thin = 2L))$fit$control@printEvery,
  100L
)
expect_equal(
  fitTU(printEvery = 10L, n.thin = 2L)$fit$control@printEvery,
  5L
)
rm(xTU, yTU, fitTU, f, g, g2, h, s, m, m2, m3)
