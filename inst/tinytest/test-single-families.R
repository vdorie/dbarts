# storage = "single" under every model that takes it. A single sampler
# that starts an iteration from a double one's state, its generator with it,
# draws the same latents from the same fits, so it makes the same trees, and
# fits that differ by rounding alone. Over a longer run the two part, since a
# latent draw takes as many random numbers as its value needs.

set.seed(1)
n <- 150L
x <- matrix(runif(n * 3L), n)
mean <- 2 * sin(pi * x[, 1L] * x[, 2L]) + 2 * x[, 3L] - 1.5
noisy <- mean + rnorm(n)
arm <- rep(0:1, length.out = n)
dose <- rnorm(n)
# rows at almost no dose, far from the fit of the forest the dose multiplies
dose[1:3] <- c(1e-6, -1e-5, 1e-4)
treated <- list(
  dbartsForests$forest(),
  dbartsForests$forest(basis = factor(arm))
)
dosed <- list(dbartsForests$forest(), dbartsForests$forest(basis = dose))
thirds <- 1L + (noisy > -0.5) + (noisy > 0.5)

models <- list(
  gaussian = list(noisy),
  student = list(noisy, family = "student"),
  probit = list(as.integer(noisy > 0)),
  hazard = list(
    survival::Surv(rep_len(1:4, n), as.integer(noisy > 0)),
    family = "hazard"
  ),
  ordinal = list(factor(thirds, ordered = TRUE), family = "ordinal"),
  aft = list(cbind(exp(noisy), rep_len(c(1, 1, 0), n)), family = "aft"),
  logistic = list(as.integer(noisy > 0), family = "logistic"),
  trials = list(
    cbind(rbinom(n, 20L, plogis(mean)), 20L),
    family = "logistic"
  ),
  nbinom = list(rnbinom(n, size = 2, mu = exp(mean)), family = "nbinom"),
  "nbinom, far rows" = list(
    rep_len(c(0, 0, 0, 1, 0, 7), n),
    family = dbartsFamilies$nbinom(shape = 0.001)
  ),
  variance = list(mean + rnorm(n, 0, 0.3 + x[, 1L]), variance = TRUE),
  "two arms" = list(noisy + arm, forests = treated),
  "two arms, logistic" = list(
    as.integer(noisy + arm > 0),
    forests = treated,
    family = "logistic"
  ),
  dose = list(noisy + dose, forests = dosed),
  monotone = list(noisy, monotone = c(0L, 0L, 1L)),
  "monotone, probit" = list(as.integer(noisy > 0), monotone = c(0L, 0L, 1L))
)
samplerOf <- function(model, storage) {
  control <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 11L,
    storage = storage
  )
  do.call(
    dbarts::dbarts,
    c(list(x, model[[1L]], control = control, n.trees = 20L), model[-1L])
  )
}
# each forest's prior standard deviation at k = 1, in the units of its fits
priorSds <- function(sampler) {
  priors <- sampler$getLeafPrior()
  if (!is.null(priors$k.scale)) {
    priors <- list(priors)
  }
  vapply(priors, function(prior) prior$k.scale / prior$response.scale, 0)
}
# a column a forest, as parts of its prior's standard deviation
fitsOf <- function(sampler) {
  fits <- sampler$getForestFits()
  sweep(matrix(fits, dim(fits)[1L]), 2L, priorSds(sampler), "/")
}
treesOf <- function(sampler) {
  trees <- sampler$getTrees()
  trees[setdiff(names(trees), "value")]
}

for (name in names(models)) {
  double <- samplerOf(models[[name]], "double")
  single <- samplerOf(models[[name]], "single")
  invisible(double$run(10L, 1L))
  sameTrees <- 0L
  apart <- 0
  for (start in 1:5) {
    double$storeState()
    double$setState(double$state)
    single$setState(double$state)
    invisible(double$run(0L, 1L))
    invisible(single$run(0L, 1L))
    sameTrees <- sameTrees + identical(treesOf(double), treesOf(single))
    apart <- max(apart, abs(fitsOf(double) - fitsOf(single)))
  }
  expect_equal(sameTrees, 5L, info = name)
  expect_true(apart > 0 && apart < 1e-4, info = paste(name, apart))
}

# the fits that a run keeps by adding and taking away stay the sums of their
# trees, which a sampler takes again where a state is put in
for (name in c("nbinom, far rows", "dose")) {
  single <- samplerOf(models[[name]], "single")
  invisible(single$run(98L, 1L))
  held <- fitsOf(single)
  single$storeState()
  single$setState(single$state)
  apart <- max(abs(held - fitsOf(single)))
  expect_true(apart < 1e-3, info = paste(name, apart))
}

# and where weights up to 1e11 leave next to nothing unknown, the fits at a row
# are the predictions there, beside the posterior's own standard deviation
cells <- cbind(
  rep(0:1, length.out = 60L),
  rep(0:1, each = 2L, length.out = 60L)
)
weights <- rep(10^c(0, 9, 2, 11, 1), each = 12L)
sampler <- dbarts::dbarts(
  cells,
  drop(cells %*% c(0.8, -0.5)) + rnorm(60L) / sqrt(weights),
  cells,
  weights = weights,
  sigest = 1,
  n.trees = 20L,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 11L,
    storage = "single"
  )
)
draws <- sampler$run(300L, 400L)
apart <- sqrt(rowMeans((draws$train - draws$test)^2)) /
  apply(draws$test, 1L, sd)
expect_true(max(apart) < 0.05, info = max(apart))

expect_error(
  dbarts::dbarts(
    x,
    noisy,
    leaf.prior = dbarts:::linear(1L),
    control = dbarts::dbartsControl(storage = "single")
  ),
  "storage = \"single\" does not work with linear leaves",
  fixed = TRUE
)
expect_error(
  dbarts::dbarts(
    x,
    factor(thirds),
    family = "multinomial",
    control = dbarts::dbartsControl(storage = "single")
  ),
  "does not work with a multinomial model; use storage = \"double\"",
  fixed = TRUE
)

rm(
  n,
  x,
  mean,
  noisy,
  arm,
  dose,
  treated,
  dosed,
  thirds,
  models,
  samplerOf,
  priorSds,
  fitsOf,
  treesOf,
  name,
  double,
  single,
  sameTrees,
  apart,
  start,
  held,
  cells,
  weights,
  sampler,
  draws
)
