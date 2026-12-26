# Seeded-drift tripwire, not a correctness test: pins draws from a fixed
# seed so unintended RNG-affecting changes are caught. After an intentional
# shift, run tools/regenerate-snapshots.R and eyeball that the new values
# move by a plausible magnitude.

# The pinned values are exact, so they are checked only where exactness is
# the contract: the reference build (--enable-reference-build), which sums in
# one order on every processor where the shipped build takes the fastest for
# its own. They were recorded on arm64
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
  system.file("common", "multithreadData.R", package = "dbarts"),
  local = TRUE
)

n.sims <- 5L
n.burn <- 0L
n.tree <- 3L
weights <- c(
  rep(1, floor(.9 * nrow(testData$x))),
  rep(2, nrow(testData$x) - floor(.9 * nrow(testData$x)))
)

set.seed(99L)
bartFit <- dbarts::bart(
  testData$x,
  testData$y,
  weights = weights,
  ndpost = n.sims,
  nskip = n.burn,
  ntree = n.tree,
  verbose = FALSE,
  nthread = 2L
)

reference <- list(
  sigest = 1.08105693951868,
  sigma = c(
    1.23528011533956,
    1.2335098924597,
    1.1841401573364,
    1.18246247714035,
    1.18269604596201
  ),
  yhatTrain = c(
    0.0916787452470453,
    0.0916787452470455,
    0.091678745247046,
    0.0916787452470456,
    0.0916787452470453
  )
)

expect_equal(bartFit$sigest, reference$sigest)
expect_equal(bartFit$sigma, reference$sigma)
expect_equal(bartFit$yhat.train[n.sims, 1L:5L], reference$yhatTrain)

rm(testData, bartFit, weights, n.sims, n.burn, n.tree)
