# The data object keeps weights as given on every family. All-ones weights on a
# family whose weights are membership or counts (probit, ordinal, nbinom,
# multinomial) run as no weights in the engine: the bridge hands the engine
# none, so the draws equal an unweighted sampler's, bit for bit, while
# data@weights and fit$weights hold the vector the user gave.

set.seed(20261208L)
n <- 60L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
yBinary <- as.double(x[, 1L] + rnorm(n, 0, 0.3) > 0.5)
yOrdinal <- as.double(1L + (seq_len(n) %% 3L))
yCount <- as.double(rpois(n, exp(1 + x[, 1L])))
counts <- t(vapply(
  seq_len(n),
  function(i) as.double(rmultinom(1L, 1L, c(0.3, 0.3, 0.4))),
  double(3L)
))
storage.mode(counts) <- "integer"
one <- rep(1, n)

control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 10L,
  updateState = FALSE,
  seed = 7L
)
make <- function(family, weights = NULL) {
  if (family == "multinomial") {
    return(dbarts::dbarts(
      dbarts::dbartsData(x, counts = counts, weights = weights),
      family = family,
      control = control,
      n.trees = 10L
    ))
  }
  y <- switch(
    family,
    probit = yBinary,
    ordinal = yOrdinal,
    nbinom = yCount
  )
  dbarts::dbarts(
    x,
    y,
    weights = weights,
    family = family,
    control = control,
    n.trees = 10L
  )
}
draws <- function(s) s$run(5L, 8L)$train

for (family in c("probit", "ordinal", "nbinom", "multinomial")) {
  info <- family
  plain <- draws(make(family))

  # creation: kept as given, run as none
  s <- make(family, one)
  expect_identical(s$data@weights, one, info = info)
  expect_identical(draws(s), plain, info = info)
  expect_identical(dbarts:::fitWeightsRecord(s)$weights, one, info = info)

  # a copy and a state restore carry the same
  s <- make(family, one)
  expect_identical(s$copy()$data@weights, one, info = info)
  expect_identical(draws(s$copy()), plain, info = info)

  # the data object is what the sampler was given, so a fresh one built from it
  # runs the same
  s <- make(family, one)
  expect_identical(draws(make(family, s$data@weights)), plain, info = info)

  if (family != "multinomial") {
    # $setWeights and $setData
    s <- make(family)
    s$setWeights(one)
    expect_identical(s$data@weights, one, info = info)
    expect_identical(draws(s), plain, info = info)

    y <- switch(family, probit = yBinary, ordinal = yOrdinal, nbinom = yCount)
    s <- make(family)
    s$setData(dbarts::dbartsData(x, y, weights = one))
    expect_identical(s$data@weights, one, info = info)
    expect_identical(draws(s), plain, info = info)

    # a swap back to none holds none
    s$setData(dbarts::dbartsData(x, y))
    expect_null(s$data@weights, info = info)

    # a mask beside all-ones weights is the mask alone
    mask <- rep(c(1, 1, 0, 1), length.out = n)
    s <- make(family, one)
    s$setActiveRows(mask)
    p <- make(family)
    p$setActiveRows(mask)
    expect_identical(draws(s), draws(p), info = info)
    expect_identical(dbarts:::fitActiveRows(s), mask, info = info)
    expect_null(dbarts:::fitActiveRows(make(family, one)), info = info)
  }
}

# a gaussian sampler keeps all-ones weights in the engine as before: they
# install and are carried as given
s <- dbarts::dbarts(
  x,
  yCount,
  weights = one,
  control = control,
  n.trees = 10L
)
expect_identical(s$data@weights, one)

# a fit carries what the user gave on every family
for (family in c("probit", "nbinom")) {
  y <- if (family == "probit") yBinary else yCount
  f <- dbarts::bart(
    x,
    y,
    weights = one,
    family = family,
    n.trees = 10L,
    n.samples = 8L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
  g <- dbarts::bart(
    x,
    y,
    family = family,
    n.trees = 10L,
    n.samples = 8L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
  expect_identical(f$weights, one, info = family)
  expect_null(g$weights, info = family)
  expect_identical(f$yhat.train, g$yhat.train, info = family)
}
