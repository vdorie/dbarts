# The data object keeps weights as given on every family. All-ones weights on a
# family whose weights are membership or counts (probit, ordinal, nbinom,
# multinomial) run as no weights: the engine draws them as none, and the bridge
# also hands it none, which the verbose summary's "using observation weights"
# line shows. data@weights and fit$weights hold the vector the user gave.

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
  expect_identical(model.weights(model.frame(s$data)), one, info = info)
  expect_identical(draws(s), plain, info = info)
  expect_identical(dbarts:::fitWeightsRecord(s)$weights, one, info = info)

  # a copy carries the same
  s <- make(family, one)
  expect_identical(
    model.weights(model.frame(s$copy()$data)),
    one,
    info = info
  )
  expect_identical(draws(s$copy()), plain, info = info)

  # the data object is what the sampler was given, so a fresh one built from it
  # runs the same
  s <- make(family, one)
  expect_identical(
    draws(make(family, model.weights(model.frame(s$data)))),
    plain,
    info = info
  )

  if (family != "multinomial") {
    # $setWeights and $setData
    s <- make(family)
    s$setWeights(one)
    expect_identical(model.weights(model.frame(s$data)), one, info = info)
    expect_identical(draws(s), plain, info = info)

    y <- switch(family, probit = yBinary, ordinal = yOrdinal, nbinom = yCount)
    s <- make(family)
    s$setData(dbarts::dbartsData(x, y, weights = one))
    expect_identical(model.weights(model.frame(s$data)), one, info = info)
    expect_identical(draws(s), plain, info = info)

    # a swap back to none holds none
    s$setData(dbarts::dbartsData(x, y))
    expect_null(model.weights(model.frame(s$data)), info = info)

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
expect_identical(model.weights(model.frame(s$data)), one)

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

# the engine is handed no weights where they are all ones, and weights where
# they are not: the verbose summary prints a line for the weights it holds, at
# creation and at a re-creation after each way the weights change
verboseLine <- function(expr) {
  any(grepl("using observation weights", capture.output(expr), fixed = TRUE))
}
verbose <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 10L,
  updateState = FALSE,
  seed = 7L,
  verbose = TRUE
)
makeVerbose <- function(family, weights = NULL) {
  y <- switch(family, probit = yBinary, ordinal = yOrdinal, nbinom = yCount)
  dbarts::dbarts(
    x,
    y,
    weights = weights,
    family = family,
    control = verbose,
    n.trees = 5L
  )
}
for (family in c("probit", "ordinal", "nbinom")) {
  info <- family
  y <- switch(family, probit = yBinary, ordinal = yOrdinal, nbinom = yCount)
  # 0/1 weights name the rows in, and nbinom's counts here are 1 and 2
  kept <- if (family == "nbinom") {
    rep(c(1, 2), length.out = n)
  } else {
    rep(c(1, 0), length.out = n)
  }

  expect_false(verboseLine(made <- makeVerbose(family, one)), info = info)
  expect_true(verboseLine(kept.made <- makeVerbose(family, kept)), info = info)
  expect_false(verboseLine(made$copy()), info = info)
  expect_true(verboseLine(kept.made$copy()), info = info)

  # $setWeights, then a copy re-creates from the data object
  made$setWeights(kept)
  expect_true(verboseLine(made$copy()), info = info)
  made$setWeights(one)
  expect_false(verboseLine(made$copy()), info = info)

  # $setData, then a copy
  made$setData(dbarts::dbartsData(x, y, weights = kept))
  expect_true(verboseLine(made$copy()), info = info)
  made$setData(dbarts::dbartsData(x, y, weights = one))
  expect_false(verboseLine(made$copy()), info = info)
}
