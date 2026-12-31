# Rows of large totals: a fit that has any draws its trees in blocks, each kept or
# refused, and one that has none draws none. What the draws are, tests/cpp and the
# exact gates of benchmarks/ hold.

set.seed(1L)
x <- matrix(runif(120L), 40L)
rate <- exp(0.5 * sin(6 * x[, 1L]))
control <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  n.samples = 5L,
  verbose = FALSE
)
makeSampler <- function(response, family, ...) {
  dbarts(x, response, family = family, control = control, n.trees = 5L, ...)
}
blocksOf <- function(sampler, n = 10L) {
  sampler$run(0L, n)
  dbarts:::gammaBlockCounts(sampler)[, "blocks"]
}

counts <- rpois(40L, 500 * rate)
trials <- rep(c(5, 400), 20L)
successes <- rbinom(40L, trials, 0.3)
zeroOne <- as.double(successes > median(successes))

# a count's total is y + r, a binomial row's its trials, a 0/1 row's its weight
expect_equal(blocksOf(makeSampler(counts, "nbinom")), c(10, 10))
expect_equal(
  blocksOf(makeSampler(cbind(successes, trials - successes), "binomial")),
  c(10, 10)
)
expect_equal(
  blocksOf(makeSampler(zeroOne, "logistic", weights = trials)),
  c(10, 10)
)
expect_equal(blocksOf(makeSampler(zeroOne, "logistic")), c(0, 0))
expect_equal(
  blocksOf(makeSampler(rpois(40L, 5), dbartsFamilies$nbinom(shape = 5))),
  c(0, 0)
)

# each category's trees are a block, and so are the trees of each forest that a
# log-odds adds up and the values that multiply each of them
categories <- t(vapply(
  trials,
  function(m) rmultinom(1L, m, c(0.5, 0.3, 0.2))[, 1L],
  integer(3L)
))
makeCategories <- function(counts) makeSampler(counts, "multinomial")
expect_equal(blocksOf(makeCategories(categories)), c(30, 30))
expect_equal(
  blocksOf(makeCategories(categories[trials < 100, ][rep(1:20, 2L), ])),
  c(0, 0)
)
group <- rep(c(0, 1), each = 20L)
makeForests <- function(...) {
  makeSampler(
    cbind(successes, trials - successes),
    "binomial",
    forests = list(
      dbartsForests$forest(...),
      dbartsForests$forest(basis = ~ factor(group), n.trees = 3L)
    )
  )
}
expect_equal(blocksOf(makeForests()), c(30, 30))
expect_equal(
  blocksOf(makeForests(amplitude = dbartsPriors$student(1))),
  c(40, 40)
)

# no row is such a row while a forest weighs any by a number other than 1, and
# they are again once every weight is 1
control@seed <- 5L
for (weights in list(rep(c(0, 1), 20L), c(0.5, rep(1, 39L)))) {
  sampler <- makeForests()
  other <- makeForests()
  dbarts:::setGammaRowTestSettings(other, leastTotal = Inf)
  sampler$setForestWeights(2L, weights)
  other$setForestWeights(2L, weights)
  # ones given to the other forest do not make every weight 1
  sampler$setForestWeights(1L, rep(1, 40L))
  other$setForestWeights(1L, rep(1, 40L))
  expect_identical(sampler$run(0L, 10L), other$run(0L, 10L))
  expect_equal(blocksOf(sampler), c(0, 0))
  sampler$setForestWeights(2L, rep(1, 40L))
  expect_equal(blocksOf(sampler), c(30, 30))
  sampler$setForestWeights(2L, weights)
  expect_equal(blocksOf(sampler), c(30, 30))
}

# a weight counts copies of a row in every category
weights <- rep_len(1:3, 40L)
sampler <- makeSampler(categories, "multinomial", weights = weights)
copies <- makeCategories(categories * weights)
for (each in list(sampler, copies)) {
  dbarts:::setGammaRowTestSettings(each, excess = 0.3)
}
expect_equal(sampler$run(0L, 20L), copies$run(0L, 20L))
expect_true(all(dbarts:::gammaBlockCounts(sampler)[, "refused"] > 0))

# rows that are all successes or all failures let the fit run off, to where few
# or none of the other are expected; the sweeps there are kept as others are
apart <- as.double(x[, 1L] > 0.5)
sampler <- makeSampler(apart, "logistic", weights = rep(500, 40L))
invisible(sampler$run(0L, 500L))
before <- dbarts:::gammaBlockCounts(sampler)
run <- sampler$run(0L, 500L)
expect_true(max(abs(run$train)) > 30)
since <- dbarts:::gammaBlockCounts(sampler) - before
expect_true(all(since[, "refused"] < 0.1 * since[, "blocks"]))

# counts a hundred times as large, under a shape held far above their own, are
# reached from the fit of the small ones
far <- matrix(runif(400L), 200L)
farCounts <- function(mean) {
  as.double(rnbinom(200L, mu = mean * exp(far[, 1L]), size = 0.5))
}
farSampler <- function(y) {
  sampler <- dbarts(
    far,
    y,
    family = dbartsFamilies$nbinom(shape = 1e6),
    n.trees = 25L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L, verbose = FALSE)
  )
  sampler$run(200L, 1L)
  sampler
}
small <- farSampler(farCounts(60))
largeCounts <- farCounts(6000)
small$setResponse(largeCounts)
expect_equal(
  mean(small$run(500L, 100L)$train),
  mean(farSampler(largeCounts)$run(300L, 100L)$train),
  tolerance = 0.02
)

# after a refused block the saved trees and the test rows go by the trees that
# stand, as the fits do
sampler <- dbarts(
  x,
  zeroOne,
  test = x,
  family = "logistic",
  n.trees = 5L,
  control = dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 100L,
    keepTrees = TRUE,
    verbose = FALSE
  )
)
dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 0.3)
run <- sampler$run(0L, 100L)
expect_true(all(dbarts:::gammaBlockCounts(sampler)[, "refused"] > 0))
expect_equal(run$test, run$train)
expect_equal(sampler$predict(x), run$train)

# a sweep gives a row of a large total no latent, and a read draws it one, the
# same until the next sweep; a run goes on as if nothing had been read
readable <- list(
  counts = function() makeSampler(counts, dbartsFamilies$nbinom(shape = 50)),
  # half the rows' totals are small, and those hold the sweep's latents
  binomial = function() {
    makeSampler(cbind(successes, trials - successes), "binomial")
  }
)
total <- list(counts = counts + 50, binomial = trials)
control@seed <- 7L
for (name in names(readable)) {
  sampler <- readable[[name]]()
  unread <- readable[[name]]()
  expect_identical(sampler$run(20L, 5L), unread$run(20L, 5L), info = name)
  latents <- sampler$getLatents()
  expect_true(all(latents > 0 & latents < total[[name]]), info = name)
  expect_identical(sampler$getLatents(), latents, info = name)
  small <- total[[name]] < 100
  sampler$storeState()
  held <- vapply(sampler$state, `[[`, numeric(40L), "latents")
  expect_equal(is.na(held), matrix(!small, 40L, 2L), info = name)
  expect_identical(latents[small, ], held[small, ], info = name)

  # a new offset leaves the latents, and the residuals are read against both
  offset <- rep(c(0, 0.5), 20L)
  sampler$setOffset(offset)
  unread$setOffset(offset)
  expect_identical(sampler$getLatents(), latents, info = name)
  if (name == "binomial") {
    working <- (successes - trials / 2) / latents - offset
    residuals <- working - sampler$getFitsWithoutOffset()
    expect_equal(
      sampler$getSumsOfSquaredResiduals(),
      colSums(residuals^2),
      info = name
    )
  }
  expect_identical(sampler$run(0L, 5L), unread$run(0L, 5L), info = name)
}

# saved, restored and copied, a sampler goes on as it would have, whichever way
# its sweeps had been turned
turned <- NULL
for (seed in 1:4) {
  control@seed <- seed
  sampler <- makeSampler(zeroOne, "logistic")
  dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 0.3)
  invisible(sampler$run(0L, 50L))
  sampler$storeState()
  turned <- c(
    turned,
    vapply(sampler$state, function(chain) chain$forests[[1L]]$backward, NA)
  )
  restored <- makeSampler(zeroOne, "logistic")
  restored$setState(sampler$state)
  copied <- sampler$copy()
  latents <- sampler$getLatents()
  run <- sampler$run(0L, 10L)
  for (other in list(restored, copied)) {
    dbarts:::setGammaRowTestSettings(other, leastTotal = 1, excess = 0.3)
    expect_equal(other$getLatents(), latents)
    expect_equal(other$run(0L, 10L), run)
  }
}
expect_true(any(turned) && !all(turned))
for (make in list(function() makeCategories(categories), makeForests)) {
  control@seed <- 11L
  sampler <- make()
  dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 0.3)
  invisible(sampler$run(0L, 50L))
  sampler$storeState()
  turned <- vapply(
    sampler$state[[1L]]$forests,
    function(forest) forest$backward,
    NA
  )
  expect_false(anyNA(turned))
  restored <- make()
  restored$setState(sampler$state)
  dbarts:::setGammaRowTestSettings(restored, leastTotal = 1, excess = 0.3)
  expect_equal(restored$run(0L, 10L), sampler$run(0L, 10L))
}

# the settings for tests
sampler <- makeSampler(zeroOne, "logistic")
dbarts:::setGammaRowTestSettings(sampler, leastTotal = 1, excess = 0.3)
expect_equal(blocksOf(sampler, 100L), c(100, 100))
refused <- dbarts:::gammaBlockCounts(sampler)[, "refused"]
expect_true(all(refused > 0 & refused < 100))
dbarts:::setGammaRowTestSettings(sampler)
expect_equal(blocksOf(sampler), c(100, 100))
sampler <- makeSampler(counts, "nbinom")
dbarts:::setGammaRowTestSettings(sampler, leastTotal = Inf)
expect_equal(blocksOf(sampler), c(0, 0))
expect_error(
  dbarts:::setGammaRowTestSettings(sampler, leastTotal = 0.5),
  "'leastTotal' must be a single number of at least 1 or NULL"
)
expect_error(
  dbarts:::setGammaRowTestSettings(sampler, excess = NA_real_),
  "'excess' must be a single finite number"
)
