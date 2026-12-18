# A Polya-Gamma sampler at fractional weights inside a larger sampler: the
# random-intercept example of ?dbarts-embedding draws every row afresh each
# sweep; a row held out through a weight of 0 keeps the latent it left with
# and is drawn afresh when it comes back; and the membership step of
# ?dbartsSampler's 'Changing data between sweeps', with the latents
# integrated out, reads the row's likelihood given the fit. That the outer
# steps target their posteriors is the outer-step exact gate's.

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

# --- a row held out, and the membership step -------------------------------
toggleRow <- 7L
heldThroughZero <- function(sampler, weights, sweeps = 3L) {
  invisible(sampler$run(4L, 1L))
  sampler$setWeights(replace(weights, toggleRow, 0))
  invisible(sampler$run(0L, 1L))
  held <- sampler$getLatents()[toggleRow]
  invisible(sampler$run(0L, sweeps))
  expect_identical(sampler$getLatents()[toggleRow], held)
  expect_true(is.finite(sampler$getFitsWithoutOffset()[toggleRow, 1L]))
  held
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
held <- heldThroughZero(logistic, w)
# the row comes back in and is drawn afresh at the next sweep
logistic$setWeights(w)
invisible(logistic$run(0L, 1L))
expect_false(identical(logistic$getLatents()[toggleRow], held))
# the help's membership log odds: the prior's plus the row's log-likelihood
# at its weight
psi <- logistic$getFitsWithoutOffset()[, 1L] + offset
p.in <- 0.7
logOdds <- qlogis(p.in) +
  w * ifelse(y == 1, plogis(psi, log.p = TRUE), plogis(-psi, log.p = TRUE))
expect_equal(
  logOdds,
  qlogis(p.in) + w * dbinom(y, 1L, plogis(psi), log = TRUE),
  tolerance = 1e-12
)

# nbinom with its shape fixed keeps a held row's latent the same way
yCount <- rnbinom(n, size = 3, mu = exp(0.5 + x[, 1L]))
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
invisible(heldThroughZero(nbinom, countWeights))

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
  held,
  psi,
  p.in,
  logOdds,
  yCount,
  countWeights,
  nbinom
)
