# A variance forest under family = "aft": log-normal survival with a
# covariate-dependent dispersion, log T = f(x) + s(x) eps. The channels that
# report a residual scale read s(x) rather than the pinned sigma - the
# log-likelihood, the survival curves - each censored latent is redrawn at its
# own row's scale, and the composed fit carries the heteroscedastic refusals
# beside aft's own.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(24, sample.kind = "Rejection")

n <- 400L
p <- 3L
x <- matrix(
  runif(n * p),
  n,
  p,
  dimnames = list(NULL, c("x1", "x2", "x3"))
)
f <- 1.5 * x[, 2L] - 0.8 * x[, 3L]
s.true <- ifelse(x[, 1L] < 0.5, 0.25, 1.0)
log.t <- f + s.true * rnorm(n)
log.c <- f + 0.6 + 0.9 * rnorm(n)
status <- as.numeric(log.t <= log.c)
time <- exp(ifelse(status == 1, log.t, log.c))
x.test <- matrix(
  runif(20L * p),
  20L,
  p,
  dimnames = list(NULL, colnames(x))
)

# a real censoring rate, so the truncated redraw is actually exercised
expect_true(mean(status == 0) > 0.15 && mean(status == 0) < 0.6)

warnings.fit <- captureWarnings(
  fit <- bart(
    x,
    cbind(time, status),
    test = x.test,
    family = "aft",
    variance = varianceForest(n.trees = 20L),
    n.trees = 50L,
    n.burn = 300L,
    n.samples = 300L,
    n.chains = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 12L
  )
)
expect_equal(length(warnings.fit), 0L)

n.draws <- 300L
expect_identical(fit[["family"]], "aft")
expect_equal(dim(fit$s.train), c(n.draws, n))
expect_equal(dim(fit$s.test), c(n.draws, 20L))

# the surface separates the two levels of the truth
s.hat <- apply(fit$s.train, 2L, mean)
s.low <- mean(s.hat[x[, 1L] < 0.5])
s.high <- mean(s.hat[x[, 1L] >= 0.5])
expect_true(s.high > 2 * s.low)
expect_true(s.low > 0.1 && s.low < 0.6)
expect_true(s.high > 0.6 && s.high < 1.6)

# the mean surface still tracks the signal
expect_true(cor(fit$yhat.train.mean, f) > 0.8)

# the fit carries no scalar sigma: the engine pins one at a unit residual
# times the response range, which carries no posterior content
expect_false(any(c("sigma", "first.sigma") %in% names(fit)))
expect_identical(extract(fit, type = "sigma"), fit$s.train)
pinned <- diff(range(fit$y))

# ---- the log-likelihood scores at s(x_i), events and censored rows alike ----
ev <- extract(fit, type = "bart", sample = "train")
warnings.loglik <- captureWarnings(loglik <- extract(fit, type = "loglik"))
expect_equal(length(warnings.loglik), 0L)

y.rep <- rep(fit$y, each = n.draws)
loc <- as.vector(ev)
sd.rep <- as.vector(fit$s.train)
expected <- dnorm(y.rep, loc, sd.rep, log = TRUE)
censored <- rep(status, each = n.draws) == 0
expected[censored] <- pnorm(
  y.rep[censored],
  loc[censored],
  sd.rep[censored],
  lower.tail = FALSE,
  log.p = TRUE
)
expect_equal(loglik, matrix(expected, n.draws, n), tolerance = 1e-12)

# and is nowhere near the pinned scalar's answer, so the check has teeth
at.scalar <- dnorm(y.rep, loc, pinned, log = TRUE)
at.scalar[censored] <- pnorm(
  y.rep[censored],
  loc[censored],
  pinned,
  lower.tail = FALSE,
  log.p = TRUE
)
expect_true(abs(sum(loglik) - sum(at.scalar)) > 100)

# ---- survival curves divide by the surface, on training rows ----
times <- c(0.5, 1, 2)
sp <- extract(fit, type = "survival", times = times)
expect_equal(dim(sp), c(n.draws, length(times), n))
expect_equal(
  sp[, 2L, ],
  matrix(
    pnorm((log(times[2L]) - loc) / sd.rep, lower.tail = FALSE),
    n.draws,
    n
  ),
  tolerance = 1e-12
)
# monotone decreasing in t, on every draw
expect_true(all(sp[, -1L, ] <= sp[, -length(times), ] + 1e-8))

# ---- and at newdata, off the replayed surface predict parks on its result ----
pred <- predict(fit, x.test, type = "bart")
s.new <- attr(pred, "s")
expect_equal(dim(s.new), c(n.draws, 20L))
sp.new <- predict(fit, x.test, type = "survival", times = times)
expect_equal(dim(sp.new), c(n.draws, length(times), 20L))
expect_equal(
  sp.new[, 1L, ],
  matrix(
    pnorm(
      (log(times[1L]) - as.vector(pred)) / as.vector(s.new),
      lower.tail = FALSE
    ),
    n.draws,
    20L
  ),
  tolerance = 1e-12
)

# ---- without saved trees there are no draws at newdata to make curves of ----
fit.no.trees <- bart(
  x,
  cbind(time, status),
  family = "aft",
  variance = varianceForest(n.trees = 8L),
  n.trees = 20L,
  n.burn = 20L,
  n.samples = 20L,
  n.chains = 1L,
  keepSampler = TRUE,
  verbose = FALSE,
  seed = 12L
)
expect_error(
  predict(fit.no.trees, x.test, type = "survival", times = times),
  "saved trees; refit with keepTrees = TRUE"
)
# predict gives the current trees' one evaluation, of s(x) as of f(x)
s.current <- predict(fit.no.trees, x.test, type = "sigma")
expect_equal(length(s.current), 20L)
expect_true(all(s.current > 0))
expect_identical(
  attr(predict(fit.no.trees, x.test, type = "bart"), "s"),
  s.current
)
# the TRAINING rows are unaffected: s.train is a run channel, not a replay
expect_equal(
  dim(extract(fit.no.trees, type = "survival", times = times)),
  c(20L, length(times), n)
)
# a fit whose s.train keepFits dropped has no scale at its training rows, and
# the refusal names the argument bart() drops it by
fit.no.scale <- fit.no.trees
fit.no.scale$s.train <- NULL
expect_error(
  extract(fit.no.scale, type = "survival", times = times),
  paste0(
    "survival probabilities need this heteroscedastic fit's 's.train' ",
    "draws, which 'keepFits = FALSE' dropped (automatically, when a ",
    "'callback' was supplied, unless overridden); refit with ",
    "'keepFits = TRUE'"
  ),
  fixed = TRUE
)
rm(fit.no.scale)

# ---- sample = "test" reads the stored test draws and the stored test scale,
# ---- with no trees; no newdata is always the training subjects ----
sp.test <- extract(fit, type = "survival", times = times, sample = "test")
expect_equal(dim(sp.test), c(n.draws, length(times), 20L))
expect_equal(
  sp.test,
  predict(fit, x.test, type = "survival", times = times),
  tolerance = 1e-12
)
loc.test <- extract(fit, "bart", sample = "test")
expect_equal(
  sp.test[, 2L, ],
  pnorm(
    (log(times[2L]) - loc.test) / extract(fit, "sigma", sample = "test"),
    lower.tail = FALSE
  ),
  tolerance = 1e-12,
  check.attributes = FALSE
)
# a test set leaves the call with no newdata at the training subjects
expect_equal(
  dim(extract(fit, type = "survival", times = times)),
  c(n.draws, length(times), n)
)
fit.test.bare <- fit
fit.test.bare$fit <- NULL
expect_identical(
  extract(fit.test.bare, type = "survival", times = times, sample = "test"),
  sp.test
)
# a fit whose s.test keepFits dropped has no scale at its test subjects, and
# the refusal names the argument bart() drops it by
fit.no.test.scale <- fit
fit.no.test.scale$s.test <- NULL
expect_error(
  extract(fit.no.test.scale, type = "survival", times = times, sample = "test"),
  paste0(
    "survival probabilities need this heteroscedastic fit's 's.test' ",
    "draws, which 'keepFits = FALSE' dropped (automatically, when a ",
    "'callback' was supplied, unless overridden); refit with ",
    "'keepFits = TRUE'"
  ),
  fixed = TRUE
)
# the fit with no test set at all
expect_error(
  extract(fit.no.trees, type = "survival", times = times, sample = "test"),
  "no test data exists",
  fixed = TRUE
)
rm(fit.no.test.scale, fit.test.bare, loc.test, sp.test)

# ---- the composed fit carries both families' refusals ----
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE
)
sampler <- dbarts(
  x,
  cbind(time, status),
  family = "aft",
  variance = varianceForest(n.trees = 8L),
  control = control,
  n.trees = 20L
)

# the variance forest owns the residual scale, so sigma is not settable - the
# heteroscedastic refusal, which names the forest before the family
expect_error(sampler$setSigma(2), "variance forest owns the residual scale")

# a re-anchoring response or offset swap restates the scale leaf and the drawn
# surface on the new working scale, so both flavors are taken here as they are
# under the gaussian family
expect_silent(sampler$setResponse(
  dbarts:::dataResponse(sampler$data),
  updateScale = TRUE
))
expect_silent(sampler$setOffset(rep(0.1, n), updateScale = TRUE))
sampler$setResponse(dbarts:::dataResponse(sampler$data), updateScale = FALSE)
sampler$setOffset(rep(0.1, n), updateScale = FALSE)

# aft's own refusals stand: the declined user weight channel is what frees the
# internal one, and the censoring structure is fixed at creation
expect_error(sampler$setWeights(rep(1, n)), "weight")
expect_error(sampler$setData(sampler$data), "aft")

# ---- the other latent families still refuse a variance forest ----
expect_error(
  bart(
    x,
    as.integer(log.t > median(log.t)),
    family = "probit",
    variance = TRUE,
    n.trees = 10L,
    n.samples = 10L,
    n.burn = 10L,
    n.chains = 1L,
    verbose = FALSE
  ),
  "a variance forest requires family = \"gaussian\" or \"aft\""
)

# ---- reduction: an uncensored heteroscedastic aft IS the gaussian fit ----
# every hook delegates and refreshLatents returns before drawing, so the two
# samplers must walk the same RNG stream draw for draw
control.seeded <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 271L
)
# every observation an event; the gaussian fit reads the aft sampler's own
# logged response, since log(exp(log.t)) need not return log.t bitwise
samp.a <- dbarts(
  x,
  cbind(exp(log.t), rep(1, n)),
  family = "aft",
  control = control.seeded,
  variance = TRUE,
  n.trees = 25L
)
expect_identical(samp.a$model@family, "aft")
res.a <- samp.a$run(100L, 100L)

samp.g <- dbarts(
  x,
  dbarts:::dataResponse(samp.a$data),
  control = control.seeded,
  variance = TRUE,
  n.trees = 25L
)
expect_identical(samp.g$model@family, "gaussian")
res.g <- samp.g$run(100L, 100L)
# the engine's own family: aft imputes a latent log-time per row, all observed
expect_identical(samp.a$getLatents(), dbarts:::dataResponse(samp.a$data))

expect_identical(res.g$train, res.a$train)
expect_identical(res.g$variance, res.a$variance)
# the surface is not a constant, so the equality is over a forest that moved
expect_true(length(unique(res.a$variance[, 1L])) > 1L)

# ---- the exported latent replay stays scalar, and says so ----
expect_error(
  dbartsDrawLatents("aft", rep(0, 5L), rep(1, 5L), sigma = rep(0.5, 5L)),
  "single residual scale for every row"
)

# ---- a re-anchoring response swap keeps each censored row's residual scale ----
# The variance surface is the host's and is restated on the new working scale
# after AFTResponse::setResponse returns; the next sweep draws the censored
# rows first, against that surface. Its own sampler, at the end of the file, so
# no assertion above sees a different rng stream. Every censored bound sits far
# below the fitted mean, leaving the truncation slack, so the draws' spread IS
# the row's residual scale; the surface is flat before any tree moves, so that
# scale is sigest in response units on both sides of the swap. A draw that
# read the surface against the other transform would be off by the ratio of
# the two scales - a factor of 3 here.
set.seed(91, sample.kind = "Rejection")
nSwap <- 1200L
xSwap <- matrix(
  runif(nSwap * 2L),
  nSwap,
  2L,
  dimnames = list(NULL, c("x1", "x2"))
)
logTimeSwap <- 2 * xSwap[, 1L] + rnorm(nSwap)
statusSwap <- rep(1, nSwap)
censoredSwap <- seq_len(400L)
statusSwap[censoredSwap] <- 0
logTimeSwap[censoredSwap] <- -30
swapSampler <- dbarts(
  xSwap,
  cbind(exp(logTimeSwap), statusSwap),
  family = "aft",
  variance = varianceForest(n.trees = 8L),
  control = control,
  sigest = 1.3,
  seed = 77L,
  n.trees = 20L
)
swapSampler$setResponse(3 * logTimeSwap, updateScale = TRUE)
invisible(swapSampler$run(0L, 1L))
expect_true(
  abs(sd(swapSampler$getLatents()[censoredSwap]) / 1.3 - 1) < 0.15
)

# a residual prior df of 2 or below beside two or more variance trees is
# refused under aft as under gaussian: each tree's prior is calibrated to the
# prior mean of sigma^2, infinite there; one variance tree takes any df
set.seed(92)
xDf <- matrix(runif(100L), 50L, 2L)
timeDf <- exp(xDf[, 1L] + rnorm(50L))
statusDf <- rbinom(50L, 1L, 0.7)
for (df in c(1.5, 2)) {
  expect_error(
    dbarts(
      xDf,
      cbind(timeDf, statusDf),
      family = aft(sigma = chisq(df, 0.9)),
      variance = TRUE,
      control = control,
      n.trees = 5L
    ),
    paste0(
      "a variance forest of 40 trees does not support a residual prior df ",
      "of ",
      df,
      ": its leaves are calibrated to the prior mean of sigma^2, which is ",
      "infinite at df 2 or below; give chisq() a df above 2, or use ",
      "varianceForest(n.trees = 1)"
    ),
    fixed = TRUE
  )
}
oneTree <- dbarts(
  xDf,
  cbind(timeDf, statusDf),
  family = aft(sigma = chisq(1.5, 0.9)),
  variance = varianceForest(n.trees = 1L),
  control = control,
  n.trees = 5L
)
expect_true(all(is.finite(oneTree$run(5L, 5L)$variance)))
rm(xDf, timeDf, statusDf, df, oneTree)
