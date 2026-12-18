# A Polya-Gamma sampler at fractional weights inside a larger sampler: the
# random-intercept example of ?dbarts-embedding draws every row afresh each
# sweep, and the membership step of ?dbartsSampler's 'Changing data between
# sweeps' reads, at a row held out through a weight of 0, the latent it left
# with and the fit, its log odds matching the same quantity computed another
# way. That the outer steps target their posteriors is the outer-step exact
# gate's.

# --- the example ------------------------------------------------------------
set.seed(0)
n <- 120L
groups <- 6L
tau <- 1
g <- rep(seq_len(groups), length.out = n)
x <- matrix(runif(n * 2L), n)
y <- rbinom(n, 1L, plogis(2 * x[, 1L] - 1 + rnorm(groups, 0, tau)[g]))
w <- runif(n, 0.2, 0.8)
kappa <- w * (y - 0.5)
u <- rep(0, groups)
sampler <- dbarts::dbarts(
  x,
  y,
  weights = w,
  offset = u[g],
  family = "logistic",
  n.trees = 25L,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
)
iterations <- 40L
for (i in seq_len(iterations)) {
  sampler$run(0L, 1L)
  omega <- sampler$getLatents()
  f <- sampler$getFitsWithoutOffset()[, 1L]
  v <- 1 / (1 / tau^2 + tapply(omega, g, sum))
  u <- rnorm(groups, v * tapply(kappa - omega * f, g, sum), sqrt(v))
  sampler$setOffset(u[g])
}
counts <- sampler$getLatentStepCounts()
# every row every sweep drawn afresh: below shape 1 by one exact draw, none
# stepped, and the close calls read
expect_identical(unname(counts[, "steps"]), 0)
expect_identical(
  unname(counts[, "rejections"] + counts[, "rejection.splits"]),
  as.double(n * iterations)
)
expect_true(counts[, "close.calls"] >= 0)
rm(sampler, counts, omega, f, v, u, kappa, i, iterations)

# --- the membership step given the latents ------------------------------------
# The log odds the help states against the row's log-likelihood plus the log
# of the Polya-Gamma tilt, cosh(psi / 2)^b exp(-omega psi^2 / 2), the ratio of
# PG(b, psi)'s density to PG(b, 0)'s.
toggleRow <- 7L
heldThroughZero <- function(sampler, weights, sweeps = 3L) {
  invisible(sampler$run(4L, 1L))
  sampler$setWeights(replace(weights, toggleRow, 0))
  invisible(sampler$run(0L, 1L))
  held <- sampler$getLatents()[toggleRow]
  invisible(sampler$run(0L, sweeps))
  expect_identical(sampler$getLatents()[toggleRow], held)
  expect_true(is.finite(sampler$getFitsWithoutOffset()[toggleRow, 1L]))
}
memberControl <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 5L
)
offset <- rep(c(-0.25, 0, 0.25), length.out = n)

logistic <- dbarts::dbarts(
  x,
  y,
  weights = w,
  offset = offset,
  family = "logistic",
  n.trees = 25L,
  control = memberControl
)
heldThroughZero(logistic, w)
psi <- logistic$getFitsWithoutOffset()[, 1L] + offset
omega <- logistic$getLatents()
p.in <- 0.7
logOdds <- qlogis(p.in) - w * log(2) + w * (y - 0.5) * psi - omega * psi^2 / 2
tilted <- w *
  dbinom(y, 1L, plogis(psi), log = TRUE) +
  w * log(cosh(psi / 2)) -
  omega * psi^2 / 2
expect_equal(logOdds, qlogis(p.in) + tilted, tolerance = 1e-12)
# the row comes back in and is drawn afresh at the next sweep
before <- logistic$getLatents()[toggleRow]
logistic$setWeights(w)
invisible(logistic$run(0L, 1L))
expect_false(identical(logistic$getLatents()[toggleRow], before))

# nbinom with its shape fixed: psi is the log mean less log r, and the row's
# constant gamma(y + r) / (gamma(r) y!) enters at its weight's power
r <- 3
yCount <- rnbinom(n, size = r, mu = exp(0.5 + x[, 1L]))
countWeights <- rep(c(1, 2), length.out = n)
nbinom <- dbarts::dbarts(
  x,
  yCount,
  weights = countWeights,
  offset = offset,
  family = nbinom(shape = 3),
  n.trees = 25L,
  control = memberControl
)
heldThroughZero(nbinom, countWeights)
eta <- nbinom$getFitsWithoutOffset()[, 1L] + offset
psi <- eta - log(r)
omega <- nbinom$getLatents()
b <- countWeights * (yCount + r)
logOdds <- qlogis(p.in) -
  b * log(2) +
  countWeights * (yCount - r) / 2 * psi -
  omega * psi^2 / 2 +
  countWeights * (lgamma(yCount + r) - lgamma(r) - lgamma(yCount + 1))
tilted <- countWeights *
  dnbinom(yCount, size = r, mu = exp(eta), log = TRUE) +
  b * log(cosh(psi / 2)) -
  omega * psi^2 / 2
expect_equal(logOdds, qlogis(p.in) + tilted, tolerance = 1e-10)

rm(
  n,
  groups,
  tau,
  g,
  x,
  y,
  w,
  toggleRow,
  heldThroughZero,
  memberControl,
  offset,
  logistic,
  psi,
  omega,
  p.in,
  logOdds,
  tilted,
  before,
  r,
  yCount,
  countWeights,
  nbinom,
  eta,
  b
)
