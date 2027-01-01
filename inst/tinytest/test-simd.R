# A fit's draws are the same at every SIMD level, by way of the dispatched
# vector adds a fit takes, an offset's and the probit latent update's, and of
# the loops that take a tree's rows many at a time.

architectureIsArm <- R.version$arch %in% c("aarch64", "arm", "arm64")

maxSIMDLevel <- .Call(dbarts:::C_dbarts_getMaxSIMDInstructionSet)

# the levels that install other kernels than the scalar ones: NEON on arm64, AVX
# and AVX2 on x86, which keeps the scalar ones below them
simdLevels <- if (architectureIsArm) 1L else 7:8
simdLevels <- simdLevels[simdLevels <= maxSIMDLevel]

if (length(simdLevels) == 0L) {
  # neither fit below asserts anything, so say so explicitly rather than
  # exiting quietly at 0 tests
  exit_file("no non-scalar SIMD kernels run on this host")
}

# The kernels and their scalar twins are separate compiled copies of one
# arithmetic (AXPY multiplies and adds), which a build that fuses multiply-adds
# across statements may round differently, so the bitwise pin holds only where
# contraction stays within one expression or cannot happen.
if (identical(dbarts:::buildInfo()$fp.contract, "fast")) {
  exit_file("multiply-adds fuse across statements in this build")
}

# Fits bart(x, y, ...) at every non-scalar level this host supports and pins each
# fit against the scalar (level 0) draw, bitwise: the engine quantizes predictors
# to cut codes, so nothing short of a genuine kernel defect can move a draw.
# Compares three independently-computed channels (yhat.train, sigma, varcount),
# so a kernel defect confined to one has nowhere to hide.
fitAcrossLevels <- function(x, y, ..., n.burn = 5L) {
  fitAtLevel <- function(level) {
    .Call(dbarts:::C_dbarts_setSIMDInstructionSet, level)
    on.exit(.Call(dbarts:::C_dbarts_setSIMDInstructionSet, maxSIMDLevel))
    dbarts::bart(
      x,
      y,
      ...,
      n.trees = 10L,
      n.samples = 10L,
      n.burn = n.burn,
      n.chains = 1L,
      n.threads = 1L,
      seed = 99L,
      verbose = FALSE
    )
  }
  scalarFit <- fitAtLevel(0L)
  for (level in simdLevels) {
    levelFit <- fitAtLevel(level)
    # nolint next: object_usage_linter. tinytest attaches expect_* at run time.
    expect_equal(scalarFit$yhat.train, levelFit$yhat.train, tolerance = 0)
    # nolint next: object_usage_linter. tinytest attaches expect_* at run time.
    expect_equal(scalarFit$sigma, levelFit$sigma, tolerance = 0)
    # nolint next: object_usage_linter. tinytest attaches expect_* at run time.
    expect_equal(scalarFit$varcount, levelFit$varcount, tolerance = 0)
  }
  invisible(NULL)
}

source(
  system.file("common", "multithreadData.R", package = "dbarts"),
  local = TRUE
)

# a slice of the source set: odd length still straddles every kernel's vector
# width, at a fraction of the cost
testData$x <- testData$x[1:5001L, , drop = FALSE]
testData$y <- testData$y[1:5001L]

# continuous response with a genuinely nonzero per-observation offset (every
# element positive, strictly increasing), so that the offset's adds reach
# addVectorsInPlace and its output lands in yhat.train. No other fit here calls
# it, and an offset that is zero throughout is dropped before the engine
testOffset <- 0.1 + 0.01 * seq_len(nrow(testData$x))
fitAcrossLevels(testData$x, testData$y, offset = testOffset)

# binary response, same odd-length data: the probit latent-update path
# (z <- -1 + 2*y, then the offset removed) additionally takes
# setVectorToConstant, addVectorsInPlaceWithMultiplier and
# subtractVectorsInPlace, none of which the continuous fits above reach
yBinary <- as.numeric(testData$y > median(testData$y))
fitAcrossLevels(testData$x, yBinary, family = "probit")

# the loops that take a tree's rows many at a time, beside what they leave to
# the plain ones: weights, a column with missing values, one of few values and a
# factor, in either storage. Then trees too deep for them, whose nodes' numbers
# pass what the tables of the pass over every row hold, before and after ones
# that are not
set.seed(99L)
testFrame <- data.frame(
  x = testData$x[, 1L],
  missing = ifelse(runif(5001L) < 0.1, NA, rnorm(5001L)),
  few = sample.int(4L, 5001L, TRUE),
  factor = factor(sample(letters[1:5], 5001L, TRUE))
)
testFrame$y <- testData$y +
  testFrame$few +
  (testFrame$factor == "b") +
  ifelse(is.na(testFrame$missing), 1, testFrame$missing)
testWeights <- runif(5001L, 0.5, 2)
for (storage in c("double", "single")) {
  fitAcrossLevels(
    y ~ x + missing + few + factor,
    testFrame,
    weights = testWeights,
    storage = storage
  )
  for (fitWeights in list(NULL, testWeights)) {
    fitAcrossLevels(
      y ~ x + missing + few + factor,
      testFrame,
      weights = fitWeights,
      storage = storage,
      n.burn = 30L,
      base = 0.99,
      power = 0.5
    )
  }
}

rm(
  maxSIMDLevel,
  architectureIsArm,
  simdLevels,
  fitAcrossLevels,
  testData,
  testOffset,
  yBinary,
  testFrame,
  testWeights,
  storage,
  fitWeights
)
