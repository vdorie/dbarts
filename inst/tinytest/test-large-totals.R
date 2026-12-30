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
