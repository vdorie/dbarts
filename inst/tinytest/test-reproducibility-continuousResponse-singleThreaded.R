# Seeded-drift tripwire, not a correctness test: pins draws from a fixed
# seed so unintended RNG-affecting changes are caught. After an intentional
# shift, run tools/regenerate-snapshots.R and eyeball that the new values
# move by a plausible magnitude.

# The pinned values are exact, so they are checked only where exactness is
# the contract: the reference build (--enable-reference-build), whose draw
# path stays scalar and fixed-order should the shipped build ever vectorize it
# (today both builds compile the same kernels). They were recorded on arm64
# macOS; across hosts draws are never bitwise, but on x86-64 Linux they land
# within 2e-13 of these values, well inside the tolerance. CI installs that
# build and runs these files on both; locally, install it the same way and run
# them with tinytest::run_test_file(). This exit guards test runs only;
# tools/regenerate-snapshots.R evaluates this file outside tinytest, where
# exit_file() returns its message and stops nothing, so that tool carries its
# own refusal.
if (!identical(dbarts:::buildInfo()$mode, "reference")) {
  exit_file("seeded-drift snapshots are pinned to the reference build")
}

source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# basic Friedman example
n.burn <- 100L
n.sims <- 3000L

set.seed(99L)
bartFit <- dbarts::bart(
  testData$x,
  testData$y,
  ndpost = n.sims,
  nskip = n.burn,
  ntree = 50L,
  verbose = FALSE
)

burnRange <- -4L:0L + n.burn
simRange <- -4L:0L + n.sims

referenceBasic <- list(
  sigest = 2.75657293556356,
  firstSigma = c(
    1.43876563948225,
    1.4667573456237,
    1.38830811653529,
    1.57022929136451,
    1.44168643191244
  ),
  sigma = c(
    0.924663508923,
    1.0934420925223,
    1.09811908837392,
    1.00138030169328,
    1.16467990588133
  ),
  yhatTrain = c(
    7.93827246537868,
    16.7096931432044,
    16.21231546811,
    3.80966735289194,
    19.3073510776652
  ),
  yhatTrainMean = c(
    7.09688118396853,
    17.2346986591133,
    16.3636133960665,
    3.6388340992517,
    19.6771070505595
  ),
  varcount = c(12L, 12L, 11L, 10L, 7L, 5L, 4L, 2L, 8L, 7L)
)

expect_equal(bartFit$sigest, referenceBasic$sigest)
expect_equal(bartFit$first.sigma[burnRange], referenceBasic$firstSigma)
expect_equal(bartFit$sigma[simRange], referenceBasic$sigma)
expect_equal(bartFit$yhat.train[n.sims, 1L:5L], referenceBasic$yhatTrain)
expect_equal(bartFit$yhat.train.mean[1L:5L], referenceBasic$yhatTrainMean)
expect_null(bartFit$yhat.test)
expect_null(bartFit$yhat.test.mean)
expect_equal(bartFit$varcount[n.sims, ], referenceBasic$varcount)
expect_equal(bartFit$y, testData$y)

rm(bartFit, n.burn, n.sims, burnRange, simRange)

# weighted Friedman example: 10 observations duplicated with weight 2
n.burn <- 100L
n.sims <- 3000L
weights <- c(rep(1, 90), rep(2, 10))

set.seed(99L)
sampler <- dbarts::dbarts(
  y ~ x,
  testData,
  weights = weights,
  n.samples = n.sims,
  n.trees = 50L,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
)
samples <- sampler$run(n.burn)

simRange <- -4L:0L + n.sims

referenceWeighted <- list(
  sigma = c(
    0.95642763534725,
    0.969192534095468,
    1.0374501285574,
    1.036963589693,
    1.09056982912589
  ),
  train = c(
    6.89089288105825,
    16.4499936643729,
    16.899966491818,
    3.26055099467486,
    19.2130972778342
  ),
  trainMean = c(
    6.96733907618229,
    16.7863852411952,
    16.4808545970223,
    3.53117250869297,
    19.5562513227623
  ),
  varcount = c(9L, 15L, 18L, 6L, 6L, 5L, 1L, 4L, 7L, 4L)
)

expect_equal(samples$sigma[simRange], referenceWeighted$sigma)
expect_equal(samples$train[1L:5L, n.sims], referenceWeighted$train)
expect_equal(
  apply(samples$train, 1L, mean)[1L:5L],
  referenceWeighted$trainMean
)
expect_null(samples$test)
expect_equal(samples$varcount[, n.sims], referenceWeighted$varcount)

rm(sampler, samples, n.burn, n.sims, simRange, weights, testData)
