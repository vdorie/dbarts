# $samplePriorPredictive (issue #31): draws from the BART prior on a private
# freshly built sampler, so the caller's own sampler is left exactly as it
# was.

library(dbarts, quietly = TRUE)

set.seed(0)
n <- 30L
p <- 2L
x <- matrix(runif(n * p), n, p)
y <- x[, 1L] - x[, 2L] + rnorm(n, 0, 0.3)
z <- rbinom(n, 1L, pnorm(x[, 1L] - x[, 2L]))

control.plain <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L
)

sampler.gauss <- dbarts(y ~ x, control = control.plain, n.trees = 15L)
sampler.binary <- dbarts(z ~ x, control = control.plain, n.trees = 15L)
colnames(x) <- colnames(dbarts:::dataPredictors(sampler.gauss$data))

x.test <- matrix(runif(6L * p), 6L, p)
colnames(x.test) <- colnames(dbarts:::dataPredictors(sampler.gauss$data))

# (a) shapes: default x.test (training predictors) and an explicit x.test,
# both response families, both types
ev.gauss <- sampler.gauss$samplePriorPredictive(n.samples = 25L, type = "ev")
expect_equal(dim(ev.gauss), c(25L, n))
ppd.gauss <-
  sampler.gauss$samplePriorPredictive(n.samples = 25L, type = "ppd")
expect_equal(dim(ppd.gauss), c(25L, n))

ev.gauss.test <- sampler.gauss$samplePriorPredictive(
  x.test = x.test,
  n.samples = 10L,
  type = "ev"
)
expect_equal(dim(ev.gauss.test), c(10L, nrow(x.test)))

ev.binary <-
  sampler.binary$samplePriorPredictive(n.samples = 25L, type = "ev")
expect_equal(dim(ev.binary), c(25L, n))
expect_true(all(ev.binary >= 0 & ev.binary <= 1))

ppd.binary <-
  sampler.binary$samplePriorPredictive(n.samples = 25L, type = "ppd")
expect_equal(dim(ppd.binary), c(25L, n))
expect_true(all(ppd.binary %in% c(0, 1)))

ppd.binary.test <- sampler.binary$samplePriorPredictive(
  x.test = x.test,
  n.samples = 8L,
  type = "ppd"
)
expect_equal(dim(ppd.binary.test), c(8L, nrow(x.test)))

# (b) the caller's sampler is left untouched: fits off its live trees, and
# its residual sd, are bit-identical before and after
fitsBefore <- sampler.gauss$predict(x)
sigmasBefore <- sampler.gauss$getSigmas()
invisible(sampler.gauss$samplePriorPredictive(n.samples = 25L, type = "ppd"))
expect_identical(sampler.gauss$predict(x), fitsBefore)
expect_identical(sampler.gauss$getSigmas(), sigmasBefore)

# a bad count is refused in the method's own name
refusal <- tryCatch(
  sampler.gauss$samplePriorPredictive(n.samples = 0),
  error = identity
)
expect_equal(
  conditionMessage(refusal),
  "'n.samples' must be a positive integer"
)
expect_true(grepl("samplePriorPredictive", deparse(conditionCall(refusal))))

# (c) seeding semantics. Successive calls are independent by default: each
# call constructs its private sampler fresh, seeding the engine RNG from
# R's stream when the control's seed is NA
indep1 <- sampler.gauss$samplePriorPredictive(n.samples = 20L, type = "ev")
indep2 <- sampler.gauss$samplePriorPredictive(n.samples = 20L, type = "ev")
expect_false(identical(indep1, indep2))

# set.seed() reproduces the whole draw, engine and observation layer alike
set.seed(11)
repeat1 <- sampler.gauss$samplePriorPredictive(n.samples = 20L, type = "ppd")
set.seed(11)
repeat2 <- sampler.gauss$samplePriorPredictive(n.samples = 20L, type = "ppd")
expect_identical(repeat1, repeat2)

set.seed(12)
repeatBinary1 <-
  sampler.binary$samplePriorPredictive(n.samples = 20L, type = "ppd")
set.seed(12)
repeatBinary2 <-
  sampler.binary$samplePriorPredictive(n.samples = 20L, type = "ppd")
expect_identical(repeatBinary1, repeatBinary2)

# a control-fixed seed pins the engine stream instead, so two ev calls
# repeat identically without any set.seed
control.pinned <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  seed = 99L
)
sampler.pinned <- dbarts(y ~ x, control = control.pinned, n.trees = 15L)
pinned1 <- sampler.pinned$samplePriorPredictive(n.samples = 20L, type = "ev")
pinned2 <- sampler.pinned$samplePriorPredictive(n.samples = 20L, type = "ev")
expect_identical(pinned1, pinned2)

# (d) statistical sanity: ppd adds observation noise on top of ev, so its
# aggregate variance is at least as large (gaussian). The pinned sampler
# pairs the forests across the two calls, making the comparison structural
# rather than luck across independent forest sets; binary ev draws staying
# valid probabilities is checked above
ppd.pinned <-
  sampler.pinned$samplePriorPredictive(n.samples = 20L, type = "ppd")
expect_true(var(as.vector(ppd.pinned)) >= var(as.vector(pinned1)))

# that noise is DRAWN from the sigma prior rather than held at sigest: with
# the forests pinned, the residual scale of draw s is the row sd of the
# difference, and those vary far more than the row estimates' own sampling
# error (which over 30 observations spans well under a factor of 2)
ev.spread <- sampler.pinned$samplePriorPredictive(n.samples = 60L, type = "ev")
ppd.spread <-
  sampler.pinned$samplePriorPredictive(n.samples = 60L, type = "ppd")
sigmaByDraw <- apply(ppd.spread - ev.spread, 1L, sd)
expect_true(max(sigmaByDraw) / min(sigmaByDraw) > 3)

# (e) validation errors
expect_error(
  sampler.gauss$samplePriorPredictive(type = "bogus"),
  pattern = "should be one of"
)
# a fractional n.samples is refused, naming the argument, rather than
# silently truncated (coerceOrError's integer branch)
expect_error(
  sampler.gauss$samplePriorPredictive(n.samples = 5.5, type = "ev"),
  "'n.samples' must be a whole number; got '5.5'",
  fixed = TRUE
)

# (f) a heteroscedastic sampler has no scalar sigma to add as observation
# noise: "ppd" draws the variance forest from its prior too and adds
# s(x) eps at the predicted rows. "ev" never reaches that draw and is a
# mean-surface prior draw either way. The distribution of the added noise is
# pinned in test-heteroscedastic.R, beside the accessor it reads s(x) with.
sampler.variance <- dbarts(
  y ~ x,
  control = control.plain,
  variance = varianceForest(n.trees = 5L),
  n.trees = 15L
)
# a fractional varianceForest(n.trees) is refused by name too, not merely
# by "value" (R/spec.R hoists the if-expression coerceOrError otherwise
# sees into a named local so coercionSubject can quote it)
expect_error(
  dbarts(
    y ~ x,
    control = control.plain,
    variance = varianceForest(n.trees = 5.5),
    n.trees = 15L
  ),
  "'n.trees' must be a whole number; got '5.5'",
  fixed = TRUE
)
ppd.variance <- sampler.variance$samplePriorPredictive(
  n.samples = 5L,
  type = "ppd"
)
expect_equal(dim(ppd.variance), c(5L, n))
expect_true(all(is.finite(ppd.variance)))
ev.variance <- sampler.variance$samplePriorPredictive(
  n.samples = 5L,
  type = "ev"
)
expect_equal(dim(ev.variance), c(5L, n))
expect_true(all(is.finite(ev.variance)))

# --- the prior the sampler runs ---------------------------------------------
# Each sample draws k, a Student-t df, a negative-binomial shape, the ordinal
# cutpoints and DART's split weights from their priors, then the trees and
# leaves, and each family's observation layer is its own. The checks below
# are exact distributions: under constant leaves each tree puts one leaf at a
# point, so f(x) | k ~ N(prior.mean, (k.scale / k)^2) at any tree structure,
# and with k = scale chi_df, (f(x) - prior.mean) scale sqrt(df) / k.scale is
# t_df. Under a seeded control the "ev" and "ppd" calls share their forests,
# so ppd given ev is the observation layer alone. Every seed derives from
# seedBase; each KS and chi-squared test passes at p > 1e-3.
normal <- dbartsPriors$normal
invchi <- dbartsPriors$invchi
chi <- dbartsPriors$chi
fixed <- dbartsPriors$fixed
dart <- dbartsPriors$dart
seedBase <- 2611L
control.seeded <- dbartsControl(n.chains = 1L, n.threads = 1L, seed = seedBase)
pAbove <- 1e-3
ksP <- function(...) suppressWarnings(ks.test(...))$p.value
# a KS test of the values inside (lower, upper) against the CDF truncated
# there, for an "ev" whose latent reads back only inside the range a double
# probability resolves
truncatedKsP <- function(z, cdf, lower, upper) {
  z <- z[z > lower & z < upper]
  low <- cdf(lower)
  mass <- cdf(upper) - low
  list(n = length(z), p = ksP(z, function(v) (cdf(v) - low) / mass))
}
chiSquaredP <- function(observed, expected) {
  pchisq(
    sum((observed - expected)^2 / expected),
    length(observed) - 1L,
    lower.tail = FALSE
  )
}

set.seed(seedBase)
nPrior <- 60L
xPrior <- matrix(runif(nPrior * 2L), nPrior, 2L)
colnames(xPrior) <- c("a", "b")

# k drawn from its prior: the default probit chi(1.5, 2), 20 trees, and
# normal(sd = invchi(3, 0.5)), which is k ~ chi(3, k.scale / 0.5), the sd
# 0.5 / chi_3. qnorm(ev) recovers the latent where pnorm resolves it, so the
# test truncates at |latent| < 7
kScaleOf <- list(
  default = function(lp) 2,
  invchi = function(lp) lp$k.scale / 0.5
)
kForms <- list(
  default = list(prior = NULL, df = 1.5),
  invchi = list(prior = normal(sd = invchi(3, 0.5)), df = 3)
)
for (name in names(kForms)) {
  set.seed(seedBase + 1L)
  args <- list(
    xPrior,
    rbinom(nPrior, 1L, 0.5),
    family = "probit",
    n.trees = 20L,
    control = control.plain
  )
  if (!is.null(kForms[[name]]$prior)) {
    args$leaf.prior <- kForms[[name]]$prior
  }
  probit <- do.call(dbarts, args)
  lp <- probit$getLeafPrior()
  df <- kForms[[name]]$df
  multiplier <- kScaleOf[[name]](lp) * sqrt(df) / lp$k.scale
  ev <- probit$samplePriorPredictive(n.samples = 2200L, type = "ev")
  fit <- truncatedKsP(
    (qnorm(ev[, 1L]) - lp$prior.mean) * multiplier,
    function(v) pt(v, df),
    (-7 - lp$prior.mean) * multiplier,
    (7 - lp$prior.mean) * multiplier
  )
  expect_true(fit$n >= 2000L, info = paste("k draw", name))
  expect_true(fit$p > pAbove, info = paste("k draw", name))
}

# a fixed-k gaussian sampler draws what a hand loop of the two existing prior
# entries draws under one seed: the hyperparameter entry draws nothing
set.seed(seedBase + 2L)
handEv <- sampler.gauss$samplePriorPredictive(n.samples = 10L, type = "ev")
set.seed(seedBase + 2L)
handControl <- sampler.gauss$control
handControl@keepTrees <- FALSE
handControl@verbose <- FALSE
hand <- dbarts:::dbartsSampler$new(
  handControl,
  sampler.gauss$model,
  sampler.gauss$data
)
handX <- dbarts:::dataPredictorMatrix(hand$data)
handLoop <- do.call(
  rbind,
  lapply(seq_len(10L), function(i) {
    hand$sampleTreesFromPrior(updateState = FALSE)
    hand$sampleLeafParametersFromPrior(updateState = FALSE)
    dbarts:::withCodedPredictors(hand$predict(handX, NULL, 1L))
  })
)
expect_identical(handEv, handLoop)

# Student-t: at a fixed df, (ppd - ev) / sigma is t_3, over 30,000 values
# (the grid mixture below is 0.027 from t_3 in KS distance); with df drawn,
# the mixture of t's over the engine's nine-point grid under its gamma(2, 0.1)
# weights
student <- dbartsFamilies$student
set.seed(seedBase + 3L)
heavy <- dbarts(
  xPrior,
  rnorm(nPrior),
  family = student(df = 3, sigma = fixed(1)),
  n.trees = 10L,
  control = control.seeded
)
set.seed(seedBase + 3L)
ev <- heavy$samplePriorPredictive(n.samples = 500L, type = "ev")
set.seed(seedBase + 3L)
ppd <- heavy$samplePriorPredictive(n.samples = 500L, type = "ppd")
expect_true(
  ksP(as.vector(ppd - ev) / heavy$getSigmas()[1L], "pt", df = 3) > pAbove
)
heavyDrawn <- dbarts(
  xPrior,
  rnorm(nPrior),
  family = student(sigma = fixed(1)),
  n.trees = 10L,
  control = control.seeded
)
dfGrid <- c(3, 4, 5, 6, 8, 10, 12, 15, 20)
dfWeights <- dfGrid * exp(-0.1 * dfGrid)
dfWeights <- dfWeights / sum(dfWeights)
set.seed(seedBase + 4L)
ev <- heavyDrawn$samplePriorPredictive(n.samples = 2000L, type = "ev")
set.seed(seedBase + 4L)
ppd <- heavyDrawn$samplePriorPredictive(n.samples = 2000L, type = "ppd")
expect_true(
  ksP(
    (ppd - ev)[, 1L] / heavyDrawn$getSigmas()[1L],
    function(v) {
      vapply(v, function(u) sum(dfWeights * pt(u, dfGrid)), numeric(1L))
    }
  ) >
    pAbove
)

# the entry's drawn df, over 3,000 calls, against the grid's weights
hyperDraws <- function(sampler, what, m = 3000L) {
  ptr <- sampler$getPointer()
  vapply(
    seq_len(m),
    function(i) {
      .Call(
        dbarts:::C_dbarts_bartcore_sampleHyperparametersFromPrior,
        ptr,
        0L
      )[[what]]
    },
    numeric(1L)
  )
}
dfDraws <- hyperDraws(heavyDrawn, "residual.df")
expect_true(all(dfDraws %in% dfGrid))
expect_true(
  chiSquaredP(
    tabulate(match(dfDraws, dfGrid), length(dfGrid)),
    length(dfDraws) * dfWeights
  ) >
    pAbove
)

# with sigma drawn from its prior, the scaled inverse chi-squared that puts
# the prior's quantile at the data's sigma estimate, (ppd - ev) at one row is
# sigma t_3: its CDF the average of pt(v / sigma, 3) over sigma's quantiles
set.seed(seedBase + 15L)
heavySigma <- dbarts(
  xPrior,
  rnorm(nPrior),
  family = student(df = 3),
  n.trees = 10L,
  control = control.seeded
)
set.seed(seedBase + 15L)
ev <- heavySigma$samplePriorPredictive(n.samples = 2000L, type = "ev")
set.seed(seedBase + 15L)
ppd <- heavySigma$samplePriorPredictive(n.samples = 2000L, type = "ppd")
residPrior <- heavySigma$model@resid.prior
sigmaScale <- heavySigma$data@sigma^2 *
  qchisq(1 - residPrior@quantile, residPrior@df) /
  residPrior@df
sigmaGrid <- sqrt(
  residPrior@df *
    sigmaScale /
    qchisq((seq_len(2000L) - 0.5) / 2000L, residPrior@df)
)
expect_true(
  ksP(
    (ppd - ev)[, 1L],
    function(v) vapply(v, function(u) mean(pt(u / sigmaGrid, 3)), numeric(1L))
  ) >
    pAbove
)

# nbinom: "ev" is exp(predict), the center c in it, at the drawn k; "ppd" a
# randomized PIT against pnbinom at the fixed shape and, with the shape drawn,
# against the mixture over the engine's 13-point grid
nbinomFamily <- dbartsFamilies$nbinom
set.seed(seedBase + 5L)
counts <- rnbinom(nPrior, mu = 3, size = 2)
countDefault <- dbarts(
  xPrior,
  counts,
  family = nbinomFamily(),
  n.trees = 10L,
  control = control.seeded
)
lp <- countDefault$getLeafPrior()
multiplier <- 2 * sqrt(1.5) / lp$k.scale
ev <- countDefault$samplePriorPredictive(n.samples = 2100L, type = "ev")
expect_true(all(ev >= 0))
fit <- truncatedKsP(
  (log(ev[, 1L]) - lp$prior.mean) * multiplier,
  function(v) pt(v, 1.5),
  (-700 - lp$prior.mean) * multiplier,
  (700 - lp$prior.mean) * multiplier
)
expect_true(fit$n >= 2000L && fit$p > pAbove)

randomizedPit <- function(y, lowerCdf, density) {
  lowerCdf + runif(length(y)) * density
}
countFixed <- dbarts(
  xPrior,
  counts,
  family = nbinomFamily(shape = 2),
  n.trees = 10L,
  control = control.seeded,
  leaf.prior = normal(k = 2)
)
set.seed(seedBase + 6L)
ev <- countFixed$samplePriorPredictive(n.samples = 50L, type = "ev")
set.seed(seedBase + 6L)
ppd <- countFixed$samplePriorPredictive(n.samples = 50L, type = "ppd")
expect_true(all(ppd == round(ppd) & ppd >= 0))
pit <- randomizedPit(
  ppd,
  pnbinom(ppd - 1, mu = ev, size = 2),
  dnbinom(ppd, mu = ev, size = 2)
)
expect_true(ksP(as.vector(pit), "punif") > pAbove)

# a drawn shape's prior is inverse gamma(0.4, 0.3), cut at a million: its
# reciprocal is gamma
shapeProbability <- function(shape) {
  pgamma(0.3 / shape, 0.4, lower.tail = FALSE) /
    pgamma(0.3 / 1e6, 0.4, lower.tail = FALSE)
}
shapeQuantile <- function(p) {
  p <- p * pgamma(0.3 / 1e6, 0.4, lower.tail = FALSE)
  0.3 / qgamma(p, 0.4, lower.tail = FALSE)
}
countDrawn <- dbarts(
  xPrior,
  counts,
  family = nbinomFamily(),
  n.trees = 10L,
  control = control.seeded,
  leaf.prior = normal(k = 2)
)
set.seed(seedBase + 7L)
ev <- countDrawn$samplePriorPredictive(n.samples = 2000L, type = "ev")[, 1L]
set.seed(seedBase + 7L)
ppd <- countDrawn$samplePriorPredictive(n.samples = 2000L, type = "ppd")[, 1L]
# f averaged over that prior, at 1000 even steps of its distribution
mixture <- function(f, y) {
  rowMeans(vapply(
    shapeQuantile((seq_len(1000L) - 0.5) / 1000),
    function(shape) f(y, mu = ev, size = shape),
    numeric(length(y))
  ))
}
pit <- randomizedPit(ppd, mixture(pnbinom, ppd - 1), mixture(dnbinom, ppd))
expect_true(ksP(pit, "punif") > pAbove)

# the entry's drawn shape, over 3,000 calls, against the prior
shapeDraws <- hyperDraws(countDrawn, "shape")
expect_true(ksP(shapeDraws, shapeProbability) > pAbove)

# ordinal (K = 4, fixed k = 2): one x row at a grid of offsets, so that each
# cutpoint reads back at a row where its cumulative probability resolves. The
# latent, f = -qnorm(ev[, , 1]) less the offset, read at each sample's row
# nearest ev[, , 1] = 1 / 2, is N(prior.mean, (k.scale / 2)^2); each
# sample's cutpoints, gamma_s = qnorm(cumulative ev) + f + offset, agree
# across rows, with gamma_1 = 0 and the two log gaps N(0, 1.5^2); the
# categories drawn follow the probabilities
set.seed(seedBase + 8L)
ordinal <- dbarts(
  xPrior,
  factor(sample(1:4, nPrior, TRUE), ordered = TRUE),
  family = "ordinal",
  n.trees = 10L,
  control = control.seeded,
  leaf.prior = normal(k = 2)
)
lp <- ordinal$getLeafPrior()
offsets <- seq(-16, 2400, by = 8)
zeroRow <- which(offsets == 0)
xOffsets <- xPrior[rep(1L, length(offsets)), , drop = FALSE]
set.seed(seedBase + 9L)
ev <- ordinal$samplePriorPredictive(
  x.test = xOffsets,
  offset.test = offsets,
  n.samples = 2000L,
  type = "ev"
)
set.seed(seedBase + 9L)
ppd <- ordinal$samplePriorPredictive(
  x.test = xOffsets,
  offset.test = offsets,
  n.samples = 2000L,
  type = "ppd"
)
expect_identical(dim(ev), c(2000L, length(offsets), 4L))
centralRow <- apply(abs(ev[,, 1L] - 0.5), 1L, which.min)
f <- -qnorm(ev[cbind(seq_len(2000L), centralRow, 1L)]) - offsets[centralRow]
expect_true(
  ksP(f, "pnorm", mean = lp$prior.mean, sd = lp$k.scale / 2) > pAbove
)
offsetMatrix <- matrix(offsets, 2000L, length(offsets), byrow = TRUE)
cutpoints <- vapply(
  1:3,
  function(s) {
    cumulative <- apply(ev[,, seq_len(s), drop = FALSE], c(1L, 2L), sum)
    gamma <- qnorm(cumulative) + f + offsetMatrix
    gamma[!(cumulative > 1e-6 & cumulative < 1 - 1e-6)] <- NA
    spread <- apply(gamma, 1L, function(g) diff(range(g, na.rm = TRUE)))
    expect_true(all(is.finite(spread) & spread < 1e-8), info = s)
    rowMeans(gamma, na.rm = TRUE)
  },
  numeric(2000L)
)
expect_true(all(abs(cutpoints[, 1L]) < 1e-8))
expect_true(
  ksP(log(as.vector(apply(cutpoints, 1L, diff))), "pnorm", sd = 1.5) > pAbove
)
expect_true(is.integer(ppd) && all(ppd %in% 1:4))
expect_true(
  chiSquaredP(
    tabulate(ppd[, zeroRow], 4L),
    colSums(ev[, zeroRow, ])
  ) >
    pAbove
)

# a seeded ordinal "ev" repeats across calls and leaves R's stream alone: the
# cutpoints are the engine's draw
seedBefore <- .Random.seed
ordinal1 <- ordinal$samplePriorPredictive(n.samples = 5L, type = "ev")
ordinal2 <- ordinal$samplePriorPredictive(n.samples = 5L, type = "ev")
expect_identical(ordinal1, ordinal2)
expect_identical(.Random.seed, seedBefore)

# multinomial (K = 3, fixed k = 2): rows of "ev" sum to 1, the log ratio
# log(ev_k / ev_1) is N(0, 2 (k.scale / k)^2), an offset.test moves it by
# o_k - o_1 exactly, and the categories drawn follow the probabilities
set.seed(seedBase + 10L)
categories <- factor(sample(c("u", "v", "w"), nPrior, TRUE))
multinomial <- dbarts(
  xPrior,
  categories,
  family = "multinomial",
  n.trees = 10L,
  control = control.seeded,
  leaf.prior = normal(k = 2)
)
lp <- multinomial$getLeafPrior()[[1L]]
xTwo <- xPrior[1:2, , drop = FALSE]
set.seed(seedBase + 11L)
ev <- multinomial$samplePriorPredictive(
  x.test = xTwo,
  n.samples = 2000L,
  type = "ev"
)
expect_identical(dim(ev), c(2000L, 2L, 3L))
expect_true(all(abs(apply(ev, c(1L, 2L), sum) - 1) < 1e-12))
expect_true(
  ksP(
    log(ev[, 1L, 2L] / ev[, 1L, 1L]),
    "pnorm",
    sd = sqrt(2) * lp$k.scale / 2
  ) >
    pAbove
)
categoryOffset <- matrix(c(0, 0.5, -1.25, 0.25, 0, 2), 2L, 3L, byrow = TRUE)
set.seed(seedBase + 11L)
evOffset <- multinomial$samplePriorPredictive(
  x.test = xTwo,
  offset.test = categoryOffset,
  n.samples = 2000L,
  type = "ev"
)
for (k in 2:3) {
  shift <- log(evOffset[,, k] / evOffset[,, 1L]) - log(ev[,, k] / ev[,, 1L])
  expected <- matrix(
    categoryOffset[, k] - categoryOffset[, 1L],
    2000L,
    2L,
    byrow = TRUE
  )
  expect_true(max(abs(shift - expected)) < 1e-10, info = k)
}
set.seed(seedBase + 11L)
ppd <- multinomial$samplePriorPredictive(
  x.test = xTwo,
  n.samples = 2000L,
  type = "ppd"
)
expect_true(is.integer(ppd) && identical(dim(ppd), c(2000L, 2L)))
expect_true(chiSquaredP(tabulate(ppd[, 1L], 3L), colSums(ev[, 1L, ])) > pAbove)

# a count-row sampler draws a one-trial count vector per row
countRows <- dbarts(
  xPrior,
  t(rmultinom(nPrior, 2L, rep(1, 3) / 3)),
  family = "multinomial",
  n.trees = 10L,
  control = control.seeded
)
ppd <- countRows$samplePriorPredictive(
  x.test = xTwo,
  n.samples = 5L,
  type = "ppd"
)
expect_identical(dim(ppd), c(5L, 2L, 3L))
expect_true(all(apply(ppd, c(1L, 2L), sum) == 1))

# the shape follows how the response was written, not the rows' trials: a
# factor draws category codes, a count matrix of one trial per row draws count
# vectors of one trial
oneTrial <- t(rmultinom(nPrior, 1L, rep(1, 3) / 3))
oneTrialRows <- dbarts(
  xPrior,
  oneTrial,
  family = "multinomial",
  n.trees = 10L,
  control = control.seeded
)
factorRows <- dbarts(
  xPrior,
  factor(max.col(oneTrial, ties.method = "first"), levels = 1:3),
  family = "multinomial",
  n.trees = 10L,
  control = control.seeded
)
expect_false(oneTrialRows$data@counts.as.factor)
expect_true(factorRows$data@counts.as.factor)
ppdShape <- function(sampler) {
  sampler$samplePriorPredictive(x.test = xTwo, n.samples = 5L, type = "ppd")
}
ppd <- ppdShape(oneTrialRows)
expect_identical(dim(ppd), c(5L, 2L, 3L))
expect_true(all(apply(ppd, c(1L, 2L), sum) == 1))
ppd <- ppdShape(factorRows)
expect_identical(dim(ppd), c(5L, 2L))
expect_true(all(ppd %in% 1:3))
# a later $setResponse, given a count matrix, makes the response one written
# as a count matrix, one trial or more
factorRows$setResponse(oneTrial)
expect_false(factorRows$data@counts.as.factor)
ppd <- ppdShape(factorRows)
expect_identical(dim(ppd), c(5L, 2L, 3L))
expect_true(all(apply(ppd, c(1L, 2L), sum) == 1))
countRows$setResponse(oneTrial)
expect_identical(dim(ppdShape(countRows)), c(5L, 2L, 3L))

# with no x.test the draws are at the training rows in full: a count-row
# sampler's count vectors at each row's trials (dec-B729)
set.seed(seedBase + 12L)
ppd <- countRows$samplePriorPredictive(n.samples = 5L, type = "ppd")
expect_identical(dim(ppd), c(5L, nPrior, 3L))
expect_true(all(apply(ppd, c(1L, 2L), sum) == 1))
twoTrials <- t(rmultinom(nPrior, 2L, rep(1, 3) / 3))
twoTrials[1L, ] <- c(3L, 4L, 0L)
countRows$setResponse(twoTrials)
ppd <- countRows$samplePriorPredictive(n.samples = 5L, type = "ppd")
expect_true(all(
  apply(ppd, c(1L, 2L), sum) == rep(rowSums(twoTrials), each = 5L)
))

# a sampler carrying a category offset needs offset.test at an x.test, the
# all-zero matrix for the offset-free surface; at the training rows its own
# is read
categoryOffset <- matrix(rnorm(nPrior * 3L), nPrior, 3L)
offsetSampler <- dbarts(
  xPrior,
  categories,
  family = "multinomial",
  n.trees = 10L,
  control = control.seeded,
  offset = categoryOffset
)
expect_error(
  offsetSampler$samplePriorPredictive(x.test = xTwo, n.samples = 2L),
  "'offset.test' must be given on a sampler that carries a category offset",
  fixed = TRUE
)
expect_identical(
  offsetSampler$samplePriorPredictive(n.samples = 2L),
  offsetSampler$samplePriorPredictive(
    x.test = xPrior,
    offset.test = categoryOffset,
    n.samples = 2L
  )
)
expect_identical(
  dim(offsetSampler$samplePriorPredictive(
    x.test = xTwo,
    offset.test = matrix(0, 2L, 3L),
    n.samples = 2L
  )),
  c(2L, 2L, 3L)
)

# a binomial sampler's training rows draw the successes out of their own
# trials, and the rows of an x.test out of one, their trials unknown
# (dec-B729)
binomialTrials <- rep(c(1L, 5L, 20L), length.out = nPrior)
successes <- rbinom(nPrior, binomialTrials, 0.5)
binomialSampler <- dbarts(
  xPrior,
  cbind(successes, binomialTrials - successes),
  family = "logistic",
  n.trees = 10L,
  control = control.seeded
)
set.seed(seedBase + 13L)
ppd <- binomialSampler$samplePriorPredictive(n.samples = 400L, type = "ppd")
trialsByDraw <- matrix(binomialTrials, 400L, nPrior, byrow = TRUE)
expect_true(all(ppd >= 0 & ppd <= trialsByDraw))
expect_true(all(ppd[, binomialTrials == 20L] %in% 0:20))
expect_true(max(ppd[, binomialTrials == 20L]) > 5)
ev <- binomialSampler$samplePriorPredictive(n.samples = 400L)
expect_true(abs(mean(ppd / trialsByDraw) - mean(ev)) < 0.03)
ppd <- binomialSampler$samplePriorPredictive(
  x.test = xPrior,
  n.samples = 20L,
  type = "ppd"
)
expect_true(all(ppd %in% c(0, 1)))

# the training offset is in every draw at the training rows, an offset.test
# given there replacing it
trainingOffset <- rep(c(-2, 0, 2), length.out = nPrior)
offsetGaussian <- dbarts(
  xPrior,
  rnorm(nPrior),
  n.trees = 10L,
  control = control.seeded,
  offset = trainingOffset
)
expect_identical(
  offsetGaussian$samplePriorPredictive(n.samples = 3L),
  offsetGaussian$samplePriorPredictive(
    x.test = xPrior,
    offset.test = trainingOffset,
    n.samples = 3L
  )
)
expect_identical(
  offsetGaussian$samplePriorPredictive(offset.test = 1, n.samples = 3L),
  offsetGaussian$samplePriorPredictive(
    x.test = xPrior,
    offset.test = 1,
    n.samples = 3L
  )
)

# an offset.test given with no x.test that fits neither one value nor the
# training rows is refused by what it is read against, not an x.test the user
# never gave
expect_error(
  offsetGaussian$samplePriorPredictive(offset.test = c(1, 2), n.samples = 2L),
  paste0(
    "'offset.test' must have one value, or one per training row of the ",
    "sampler (",
    nPrior,
    "), when no 'x.test' is given"
  ),
  fixed = TRUE
)
expect_error(
  offsetGaussian$samplePriorPredictive(
    offset.test = rep(1, nPrior + 1L),
    n.samples = 2L
  ),
  "when no 'x.test' is given",
  fixed = TRUE
)
expect_error(
  offsetSampler$samplePriorPredictive(
    offset.test = matrix(0, 2L, 3L),
    n.samples = 2L
  ),
  paste0(
    "'offset.test' must be a per-category matrix with one row per training ",
    "row of the sampler (",
    nPrior,
    ") and 3 categories"
  ),
  fixed = TRUE
)
# an x.test keeps its own wording
expect_error(
  offsetGaussian$samplePriorPredictive(
    x.test = xPrior,
    offset.test = c(1, 2),
    n.samples = 2L
  ),
  "'offset.test' must have the same number of rows as 'x.test'",
  fixed = TRUE
)

# a precision-weighted gaussian or Student-t sampler draws its training rows'
# noise at sigma / sqrt(w), NA at a row of weight 0 or one the active-row mask
# leaves out; the rows of an x.test are at unit weight, frequency weights
# change nothing (dec-B872)
weightsPrior <- rep(c(1, 4, 16, 100), length.out = nPrior)
yPrior <- rnorm(nPrior)
for (fam in list(
  dbartsFamilies$gaussian(sigma = fixed(1)),
  dbartsFamilies$student(df = 4, sigma = fixed(1))
)) {
  makeSampler <- function(weights = NULL, ...) {
    dbarts(
      xPrior,
      yPrior,
      weights = weights,
      family = fam,
      n.trees = 5L,
      control = control.seeded,
      ...
    )
  }
  unitSampler <- makeSampler()
  weightedSampler <- makeSampler(weightsPrior)
  draws <- function(sampler, type, ...) {
    set.seed(seedBase + 20L)
    sampler$samplePriorPredictive(n.samples = 30L, type = type, ...)
  }
  noiseOf <- function(sampler) {
    draws(sampler, "ppd") - draws(sampler, "ev")
  }
  # forests and the noise stream are the same, so each row's noise is the
  # unit-weight noise over sqrt(w)
  expect_equal(
    noiseOf(weightedSampler),
    noiseOf(unitSampler) *
      matrix(1 / sqrt(weightsPrior), 30L, nPrior, byrow = TRUE),
    tolerance = 1e-8
  )
  # an x.test is at unit weight, as predict is given no weights
  expect_identical(
    draws(weightedSampler, "ppd", x.test = xPrior),
    draws(unitSampler, "ppd", x.test = xPrior)
  )
  # the type "ev" is not weighted
  expect_identical(draws(weightedSampler, "ev"), draws(unitSampler, "ev"))

  # a row of weight 0 or one the mask leaves out draws NA, the others as the
  # sampler without them does; the stream is the same
  heldWeights <- weightsPrior
  heldWeights[c(2L, 7L)] <- 0
  expect_warning(
    held <- makeSampler(heldWeights),
    "left out of the likelihood",
    fixed = TRUE
  )
  held$setActiveRows(rep(c(1, 1, 1, 0, 1), length.out = nPrior))
  maskOut <- which(rep(c(1, 1, 1, 0, 1), length.out = nPrior) == 0)
  heldDraws <- draws(held, "ppd")
  expect_identical(
    which(colSums(is.na(heldDraws)) == nrow(heldDraws)),
    sort(union(c(2L, 7L), maskOut))
  )
  expect_identical(
    sum(is.na(heldDraws)),
    nrow(heldDraws) * length(union(c(2L, 7L), maskOut))
  )
  expect_false(anyNA(draws(held, "ev")))
}

# frequency weights count copies of an observation and scale nothing
frequencySampler <- dbarts(
  xPrior,
  yPrior,
  weights = weightsPrior,
  weights.type = "frequency",
  family = dbartsFamilies$gaussian(sigma = fixed(1)),
  n.trees = 5L,
  control = control.seeded
)
unitFixed <- dbarts(
  xPrior,
  yPrior,
  family = dbartsFamilies$gaussian(sigma = fixed(1)),
  n.trees = 5L,
  control = control.seeded
)
noiseSeeded <- function(sampler) {
  set.seed(seedBase + 21L)
  ppd <- sampler$samplePriorPredictive(n.samples = 10L, type = "ppd")
  set.seed(seedBase + 21L)
  ppd - sampler$samplePriorPredictive(n.samples = 10L, type = "ev")
}
expect_equal(noiseSeeded(frequencySampler), noiseSeeded(unitFixed))
# a row of frequency weight 0 is NA, as the posterior's draw at it is
frequencyZero <- weightsPrior
frequencyZero[5L] <- 0
expect_warning(
  zeroSampler <- dbarts(
    xPrior,
    yPrior,
    weights = frequencyZero,
    weights.type = "frequency",
    family = dbartsFamilies$gaussian(sigma = fixed(1)),
    n.trees = 5L,
    control = control.seeded
  ),
  "left out of the likelihood",
  fixed = TRUE
)
zeroDraws <- zeroSampler$samplePriorPredictive(n.samples = 4L, type = "ppd")
expect_identical(which(colSums(is.na(zeroDraws)) == 4L), 5L)
expect_identical(sum(is.na(zeroDraws)), 4L)

# a row out of the data set, by weight 0 or by the active-row mask, draws NA on
# every family, as the posterior's draw does; the row is still drawn, so every
# other value is the one the sampler without it draws (a family whose prior
# reads the response aside), and the NA runs across
# the categories of an ordinal, multinomial or count-vector draw
outRows <- c(2L, 4L, 9L)
outFamilies <- list(
  probit = list(rbinom(nPrior, 1L, 0.5), "probit"),
  logistic = list(rbinom(nPrior, 1L, 0.5), "logistic"),
  nbinom = list(rnbinom(nPrior, mu = 3, size = 2), dbartsFamilies$nbinom()),
  ordinal = list(factor(sample(1:4, nPrior, TRUE), ordered = TRUE), "ordinal"),
  multinomial = list(
    factor(sample(c("u", "v", "w"), nPrior, TRUE)),
    "multinomial"
  ),
  counts = list(t(rmultinom(nPrior, 3L, rep(1, 3) / 3)), "multinomial")
)
for (name in names(outFamilies)) {
  response <- outFamilies[[name]][[1L]]
  family <- outFamilies[[name]][[2L]]
  makeOut <- function(weights = NULL) {
    dbarts(
      xPrior,
      response,
      weights = weights,
      family = family,
      n.trees = 5L,
      control = control.seeded
    )
  }
  fullDraws <- function(sampler) {
    set.seed(seedBase + 30L)
    sampler$samplePriorPredictive(n.samples = 6L, type = "ppd")
  }
  everyRow <- fullDraws(makeOut())
  masked <- makeOut()
  masked$setActiveRows(as.double(!seq_len(nPrior) %in% outRows))
  weighted <- if (name != "counts") {
    suppressWarnings(makeOut(as.double(!seq_len(nPrior) %in% outRows)))
  }
  for (sampler in list(masked, weighted)) {
    if (is.null(sampler)) {
      next
    }
    drawn <- fullDraws(sampler)
    expect_identical(dim(drawn), dim(everyRow), info = name)
    inside <- if (length(dim(drawn)) == 3L) {
      drawn[, outRows, , drop = FALSE]
    } else {
      drawn[, outRows, drop = FALSE]
    }
    expect_true(all(is.na(inside)), info = name)
    keep <- setdiff(seq_len(nPrior), outRows)
    kept <- function(a) {
      if (length(dim(a)) == 3L) a[, keep, , drop = FALSE] else a[, keep]
    }
    # a negative-binomial prior takes its center from the rows in, so taking
    # rows out moves its draws at the others
    if (name != "nbinom") {
      expect_identical(kept(drawn), kept(everyRow), info = name)
    }
    expect_false(anyNA(kept(drawn)), info = name)
    # the type "ev" is an expectation, not a draw, and is not marked
    set.seed(seedBase + 31L)
    expect_false(
      anyNA(sampler$samplePriorPredictive(n.samples = 3L, type = "ev")),
      info = name
    )
    # an x.test is at no row of the data set
    expect_false(
      anyNA(sampler$samplePriorPredictive(
        x.test = xPrior,
        n.samples = 3L,
        type = "ppd"
      )),
      info = name
    )
  }
}

# an improper leaf prior has no prior draws, by either spelling
for (prior in list(normal(sd = invchi(3, 0)), normal(k = chi(1.5, Inf)))) {
  improper <- dbarts(
    xPrior,
    rbinom(nPrior, 1L, 0.5),
    family = "probit",
    n.trees = 5L,
    control = control.plain,
    leaf.prior = prior
  )
  expect_error(
    improper$samplePriorPredictive(n.samples = 2L),
    paste0(
      "samplePriorPredictive does not support an improper leaf prior ",
      "(invchi() with scale 0, or chi() with an infinite scale): it has no ",
      "prior draws"
    ),
    fixed = TRUE
  )
}

# under dart() the split weights and the trees are one draw, rejected whole
# while any tree has an empty leaf, so the weights' prior is the stated
# Dirichlet times P(every tree held | s). In a small case that probability is
# exact: x1 binary, x2 on {0, 1, 2} (two equal cuts), four of the six cells
# occupied, 20 trees, alpha fixed at 2 so s_1 is uniform under the stated
# prior. The tree prior grows a node with probability 0.95 / (1 + depth)^2
# while a cut is left in its interval, the column drawn by s over the columns
# with one, the cut uniform; a tree is held when no leaf is empty.
cells <- rbind(c(0, 0), c(0, 1), c(0, 2), c(1, 2))
xCells <- cells[rep(1:4, each = 5L), ]
colnames(xCells) <- c("x1", "x2")
occupied <- function(lo1, hi1, lo2, hi2) {
  any(
    cells[, 1L] >= lo1 &
      cells[, 1L] <= hi1 &
      cells[, 2L] >= lo2 &
      cells[, 2L] <= hi2
  )
}
heldProbability <- function(s1, lo1, hi1, lo2, hi2, depth) {
  if (!occupied(lo1, hi1, lo2, hi2)) {
    return(0)
  }
  open1 <- hi1 > lo1
  open2 <- hi2 > lo2
  if (!open1 && !open2) {
    return(1)
  }
  growth <- 0.95 / (1 + depth)^2
  weights <- c(if (open1) s1 else 0, if (open2) 1 - s1 else 0)
  weights <- weights / sum(weights)
  grown <- 0
  if (open1) {
    grown <- grown +
      weights[1L] *
        heldProbability(s1, lo1, lo1, lo2, hi2, depth + 1) *
        heldProbability(s1, hi1, hi1, lo2, hi2, depth + 1)
  }
  if (open2) {
    split <- 0
    for (cut in lo2:(hi2 - 1L)) {
      split <- split +
        heldProbability(s1, lo1, hi1, lo2, cut, depth + 1) *
          heldProbability(s1, lo1, hi1, cut + 1L, hi2, depth + 1)
    }
    grown <- grown + weights[2L] * split / (hi2 - lo2)
  }
  (1 - growth) + growth * grown
}
grid <- seq(0.0005, 0.9995, by = 0.001)
density <- vapply(
  grid,
  function(s1) heldProbability(s1, 0, 1, 0, 2, 0),
  numeric(1L)
)^20
cdf <- c(0, cumsum(density / sum(density)))
dartOracle <- function(v) approx(c(0, grid + 0.0005), cdf, xout = v, rule = 2)$y
set.seed(seedBase + 12L)
dartSmall <- dbarts(
  xCells,
  rnorm(nrow(xCells)),
  n.trees = 20L,
  control = control.plain,
  split.probs = dart(alpha = 2, update.alpha = FALSE)
)
dartDraws <- lapply(seq_len(2000L), function(i) {
  .Call(
    dbarts:::C_dbarts_bartcore_sampleHyperparametersFromPrior,
    dartSmall$getPointer(),
    1000L
  )
})
expect_true(all(vapply(dartDraws, `[[`, logical(1L), "forests.drawn")))
dartFirst <- vapply(
  dartDraws,
  function(d) d$split.probabilities[1L],
  numeric(1L)
)
expect_true(ksP(dartFirst, dartOracle) > pAbove)
# the stated prior alone is far off here: the draw is not the per-tree retry
expect_true(ksP(dartFirst, "punif") < 1e-6)

# dart() moves the draws: under one seeded control, "ev" differs from the
# same sampler's at uniform split.probs
set.seed(seedBase + 13L)
yPrior <- rnorm(nPrior)
dartEv <- dbarts(
  xPrior,
  yPrior,
  n.trees = 10L,
  control = control.seeded,
  split.probs = dart()
)$samplePriorPredictive(n.samples = 10L, type = "ev")
uniformEv <- dbarts(
  xPrior,
  yPrior,
  n.trees = 10L,
  control = control.seeded
)$samplePriorPredictive(n.samples = 10L, type = "ev")
expect_false(identical(dartEv, uniformEv))

# where few joint draws are held (60 rows, 8 columns, 200 trees: about one in
# two hundred), every sample is still the accepted joint draw, with no cap on
# the attempts: 400 samples take about 80,000. k and the shape are drawn once
# the joint draw is held, so on a negative-binomial sampler k follows its
# chi(1.5, 2) prior and the shape its inverse gamma one
set.seed(seedBase + 14L)
xWide <- matrix(runif(nPrior * 8L), nPrior, 8L)
wide <- dbarts(
  xWide,
  rnorm(nPrior),
  n.trees = 200L,
  control = control.plain,
  split.probs = dart()
)
wideCounts <- dbarts(
  xWide,
  rnbinom(nPrior, mu = 3, size = 2),
  family = nbinomFamily(),
  n.trees = 200L,
  control = control.plain,
  split.probs = dart()
)
wideDraws <- dbarts:::drawPriorForests(
  wideCounts,
  xWide[1:2, ],
  NULL,
  400L,
  1L,
  FALSE
)$hyperparameters
expect_true(all(vapply(wideDraws, `[[`, logical(1L), "forests.drawn")))
expect_true(sum(vapply(wideDraws, `[[`, numeric(1L), "attempts")) > 8000)
kPrior <- wideCounts$model@leaf.hyperprior
expect_true(
  ksP(
    vapply(wideDraws, `[[`, numeric(1L), "k"),
    function(v) pchisq((v / kPrior@scale)^2, kPrior@degreesOfFreedom)
  ) >
    pAbove
)
wideShapes <- vapply(wideDraws, `[[`, numeric(1L), "shape")
expect_true(ksP(wideShapes, shapeProbability) > pAbove)

# elapsed time sizes the engine calls the attempts are made in, and how they
# are divided moves nothing: under one seed the draws are the same on a clock
# that stands still, where a call's attempts double each time, and on one that
# adds 0.3 seconds a reading, where every call makes one attempt. The clock is
# a stand-in for proc.time in the environment of a copy of the function
drawUnderClock <- function(secondsPerReading) {
  clock <- new.env(parent = asNamespace("dbarts"))
  now <- 0
  clock$proc.time <- function() {
    now <<- now + secondsPerReading
    c(elapsed = now)
  }
  drawForests <- dbarts:::drawPriorForests
  environment(drawForests) <- clock
  set.seed(seedBase + 17L)
  sampler <- dbarts(
    xWide,
    rnbinom(nPrior, mu = 3, size = 2),
    family = nbinomFamily(),
    n.trees = 200L,
    control = control.plain,
    split.probs = dart()
  )
  drawn <- drawForests(sampler, xWide[1:5, ], NULL, 10L, 1L, FALSE)
  # the attempts of the call that held each draw follow the division
  drawn$attempts <- vapply(
    drawn$hyperparameters,
    `[[`,
    numeric(1L),
    "attempts"
  )
  drawn$hyperparameters <- lapply(drawn$hyperparameters, function(h) {
    h[names(h) != "attempts"]
  })
  drawn
}
oldOptions <- options(dbarts.priorPredictiveWarnSeconds = Inf)
stoppedClock <- drawUnderClock(0)
slowClock <- drawUnderClock(0.3)
options(oldOptions)
expect_true(all(slowClock$attempts == 1))
expect_true(any(stoppedClock$attempts > 1))
expect_identical(slowClock$fits, stoppedClock$fits)
expect_identical(slowClock$hyperparameters, stoppedClock$hyperparameters)

# a call projected to run long warns once, naming the acceptance so far and
# the projected time; an internal option sets the threshold, here 0 seconds so
# the warning comes at every seed, and the default stays silent on a short call
warnings <- character()
oldOptions <- options(dbarts.priorPredictiveWarnSeconds = 0)
fit <- withCallingHandlers(
  wide$samplePriorPredictive(n.samples = 5L, type = "ev"),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
options(oldOptions)
expect_identical(length(warnings), 1L)
expect_true(grepl(
  paste0(
    "under dart\\(\\) .*acceptance .*(projected to take|at least) about ",
    "[0-9.]+ (seconds|minutes|hours); it can be interrupted"
  ),
  warnings[1L]
))
expect_identical(dim(fit), c(5L, nPrior))
expect_silent(dartSmall$samplePriorPredictive(n.samples = 5L, type = "ev"))

# an interrupt is honored after a call of attempts and leaves the caller's
# sampler as it was: a seeded draw afterward is the draw before
countHooks <- function(interruptAfterPolls) {
  .Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    NA_real_,
    FALSE,
    as.integer(interruptAfterPolls)
  )
}
seeded <- dbarts(
  xWide,
  rnorm(nPrior),
  n.trees = 200L,
  control = control.seeded,
  split.probs = dart()
)
set.seed(seedBase + 16L)
before <- seeded$samplePriorPredictive(n.samples = 3L, type = "ev")
countHooks(1L)
interrupted <- tryCatch(
  {
    seeded$samplePriorPredictive(n.samples = 3L, type = "ev")
    "not interrupted"
  },
  interrupt = function(cond) "interrupted"
)
countHooks(0L)
expect_identical(interrupted, "interrupted")
set.seed(seedBase + 16L)
expect_identical(
  seeded$samplePriorPredictive(n.samples = 3L, type = "ev"),
  before
)

# where no forest is ever held (two points on the diagonal, 200 trees: each
# tree is held with probability about 0.6), a call holding nothing never ends
# a sample, and the first projection, at a sixtieth of the threshold, is the
# time so far times n.samples, so a 3-second threshold warns within a fraction
# of a second
never <- dbarts(
  matrix(c(0, 1), 10L, 2L),
  rnorm(10L),
  n.trees = 200L,
  control = control.plain,
  split.probs = dart()
)
countHooks(12L)
interrupted <- tryCatch(
  {
    never$samplePriorPredictive(n.samples = 1L, type = "ev")
    "not interrupted"
  },
  interrupt = function(cond) "interrupted"
)
countHooks(0L)
expect_identical(interrupted, "interrupted")
oldOptions <- options(dbarts.priorPredictiveWarnSeconds = 3)
started <- proc.time()[["elapsed"]]
warned <- tryCatch(
  never$samplePriorPredictive(n.samples = 100L, type = "ev"),
  warning = function(w) conditionMessage(w)
)
options(oldOptions)
expect_true(proc.time()[["elapsed"]] - started < 1.5)
expect_true(grepl("none of .*\\(acceptance none in .*at least about ", warned))

rm(
  normal,
  invchi,
  chi,
  fixed,
  dart,
  seedBase,
  control.seeded,
  pAbove,
  ksP,
  truncatedKsP,
  chiSquaredP,
  nPrior,
  xPrior,
  kScaleOf,
  kForms,
  name,
  args,
  probit,
  df,
  lp,
  multiplier,
  ev,
  fit,
  handEv,
  handControl,
  hand,
  handX,
  handLoop,
  student,
  heavy,
  ppd,
  heavyDrawn,
  dfGrid,
  dfWeights,
  nbinomFamily,
  counts,
  countDefault,
  randomizedPit,
  countFixed,
  pit,
  countDrawn,
  mixture,
  ordinal,
  offsets,
  zeroRow,
  centralRow,
  xOffsets,
  f,
  offsetMatrix,
  cutpoints,
  seedBefore,
  ordinal1,
  ordinal2,
  categories,
  multinomial,
  xTwo,
  categoryOffset,
  evOffset,
  k,
  shift,
  expected,
  countRows,
  offsetSampler,
  prior,
  improper,
  cells,
  xCells,
  occupied,
  heldProbability,
  grid,
  density,
  cdf,
  dartOracle,
  dartSmall,
  dartDraws,
  dartFirst,
  yPrior,
  dartEv,
  uniformEv,
  xWide,
  wide,
  hyperDraws,
  dfDraws,
  heavySigma,
  residPrior,
  sigmaScale,
  sigmaGrid,
  shapeDraws,
  oldOptions,
  wideDraws,
  wideCounts,
  kPrior,
  wideShapes,
  drawUnderClock,
  stoppedClock,
  slowClock,
  warnings,
  countHooks,
  seeded,
  before,
  interrupted,
  never,
  started,
  warned
)

rm(
  sampler.variance,
  ppd.variance,
  ev.variance,
  n,
  p,
  x,
  y,
  z,
  control.plain,
  control.pinned,
  sampler.gauss,
  sampler.binary,
  sampler.pinned,
  x.test,
  ev.gauss,
  ppd.gauss,
  ev.gauss.test,
  ev.binary,
  ppd.binary,
  ppd.binary.test,
  fitsBefore,
  sigmasBefore,
  indep1,
  indep2,
  repeat1,
  repeat2,
  repeatBinary1,
  repeatBinary2,
  pinned1,
  pinned2,
  ppd.pinned
)
