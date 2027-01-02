# The engine's fixed limits and the control settings that move them: that each
# cap refuses (or routes) where it says it does, that a setting reaches the
# engine as observable behavior rather than as a stored value, and that every
# default leaves today's draws alone.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(0)
n <- 100L
x <- matrix(rnorm(2L * n), n)
y <- x[, 1L] + rnorm(n)

## the per-column cut ceiling refuses by name rather than clamping: a caller
## who asks for 100000 cuts must not silently receive 65533
expect_error(
  dbarts(y ~ x, control = dbartsControl(n.chains = 1L), n.cuts = 100000L),
  "over the cap of 65533"
)
expect_error(
  dbarts(y ~ x, control = dbartsControl(n.chains = 1L), n.cuts = 65534L),
  "over the cap of 65533"
)

## the last representable request is still accepted, and costs nothing beyond
## the distinct values a column actually has
sampler <- dbarts(
  y ~ x,
  control = dbartsControl(n.chains = 1L, updateState = FALSE),
  n.cuts = 65533L
)
expect_true(all(sampler$data@n.cuts == 65533L))
expect_true(all(is.finite(sampler$run(0L, 2L)$train)))

rm(sampler)


## ---------------------------------------------------------------------------
## the four settable limits. Each pair below fixes everything but the setting
## and asks the engine what it did, since three of the four are byte-identical
## either side of their cutoff and so invisible in the fits. That the DEFAULTS
## reproduce today's draws is what the equivalence baselines gate; here each
## setting is also passed at its default and must leave the draws alone.

## -- categoricalExhaustiveCap: proposal distribution, so the trees themselves
## move. At twelve present levels the default cap emits eleven sorted prefixes
## and a cap of twelve enumerates all 2047 partitions, so grow-from-root draws
## a different forest; at eight present levels both caps enumerate and the
## forests must agree.
growTrees <- function(nLevels, cap) {
  set.seed(20260910L)
  levels <- letters[seq_len(nLevels)]
  g <- factor(sample(levels, 400L, replace = TRUE))
  effect <- seq(-2, 2, length.out = nLevels)
  names(effect) <- levels
  frame <- data.frame(g = g, z = runif(400L))
  response <- unname(effect[g]) + rnorm(400L, 0, 0.3)
  set.seed(7L)
  sampler <- dbarts::dbarts(
    frame,
    response,
    control = dbarts::dbartsControl(
      n.chains = 1L,
      updateState = FALSE,
      categoricalExhaustiveCap = cap
    ),
    n.trees = 20L
  )
  sampler$growFromRoot(2L)
  trees <- sampler$getTrees(current = TRUE)
  trees[, c("var", "value", "directions")]
}

expect_identical(growTrees(12L, 10L), growTrees(12L, 10L))
expect_false(identical(growTrees(12L, 10L), growTrees(12L, 12L)))
# below either cap the two paths are the same code, so nothing moves
expect_identical(growTrees(8L, 10L), growTrees(8L, 12L))

## -- how many threads a job gets: one for each 65536 of its trees times its
## rows, each tree counted as 32 rows more, up to n.threads. No result shows it,
## so the engine is asked what it resolved. n.threads above n.chains warns; that
## warning is not what is under test.
set.seed(4L)
xTrain <- matrix(rnorm(200L * 2L), 200L)
yTrain <- xTrain[, 1L] + rnorm(200L)
xTest <- matrix(rnorm(842L * 2L), 842L)
testFits <- function(nTest, n.threads) {
  control <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = n.threads,
    updateState = FALSE,
    seed = 4L
  )
  sampler <- suppressWarnings(dbarts::dbarts(
    xTrain,
    yTrain,
    xTest[seq_len(nTest), ],
    control = control,
    n.trees = 150L
  ))
  fits <- sampler$run(0L, 2L)$test
  partition <- .Call(dbarts:::C_dbarts_bartcore_lastTestFitPartition)
  expect_equal(partition[["n.rows"]], nTest)
  list(workers = partition[["n.workers"]], fits = fits)
}
# 150 trees get their second thread at 842 rows
alone <- testFits(842L, 1L)
expect_equal(alone$workers, 1L)
expect_equal(testFits(841L, 2L)$workers, 1L)
split <- testFits(842L, 2L)
expect_equal(split$workers, 2L)
expect_identical(split$fits, alone$fits)

# predict counts the trees of every draw: 25 of them in each of 10 draws get
# their second thread at 493 rows
sampler <- dbarts::dbarts(
  xTrain,
  yTrain,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 0L,
    keepTrees = TRUE,
    updateState = FALSE
  ),
  n.trees = 25L
)
invisible(sampler$run(0L, 10L))
predictions <- function(nNew, n.threads) {
  values <- sampler$predict(xTest[seq_len(nNew), ], n.threads = n.threads)
  partition <- .Call(dbarts:::C_dbarts_bartcore_lastPredictPartition)
  list(workers = partition[["n.workers"]], values = values)
}
alone <- predictions(493L, 1L)
expect_equal(alone$workers, 1L)
expect_equal(predictions(492L, 2L)$workers, 1L)
split <- predictions(493L, 2L)
expect_equal(split$workers, 2L)
expect_identical(split$values, alone$values)

rm(xTrain, yTrain, xTest, testFits, sampler, predictions, alone, split)

## -- sparseDensityThreshold: the layout choice a CSC-built column takes at
## build, which moves no draw, so the store is asked directly.
if (requireNamespace("Matrix", quietly = TRUE)) {
  set.seed(8L)
  nSparse <- 400L
  density <- 0.25
  columns <- lapply(seq_len(3L), function(j) {
    values <- numeric(nSparse)
    values[sample.int(nSparse, round(nSparse * density))] <- runif(
      round(nSparse * density)
    )
    values
  })
  xCsc <- methods::as(
    methods::as(do.call(cbind, columns), "Matrix"),
    "CsparseMatrix"
  )
  ySparse <- as.vector(xCsc[, 1L]) + rnorm(nSparse, 0, 0.2)

  storageAt <- function(threshold) {
    set.seed(9L)
    sampler <- dbarts::dbarts(
      xCsc,
      ySparse,
      control = dbarts::dbartsControl(
        n.chains = 1L,
        updateState = FALSE,
        sparseDensityThreshold = threshold
      ),
      sigest = 1,
      n.trees = 5L
    )
    sparse <- .Call(
      dbarts:::C_dbarts_bartcore_columnStorageIsSparse,
      sampler$getPointer()
    )
    # twenty sweeps: the first splits every root from the same order whatever
    # the layout, so it alone could not tell the layouts apart
    samples <- sampler$run(0L, 20L)
    list(sparse = sparse, fits = samples$train, varcount = samples$varcount)
  }

  atDefault <- storageAt(0.2)
  raised <- storageAt(0.3)
  # a quarter-dense column is densified at the default and kept sparse above it
  expect_true(!any(atDefault$sparse))
  expect_true(all(raised$sparse))
  # the threshold trades memory for time and nothing else: a split sends the
  # same rows to each side in the same order from either layout, so the trees
  # and the leaves' sums agree to the bit
  expect_identical(atDefault$varcount, raised$varcount)
  expect_identical(atDefault$fits, raised$fits)

  rm(atDefault, raised)
}

## the defaults are the values the engine used before they were settable, and
## passing them explicitly leaves the draws untouched
defaults <- dbarts::dbartsControl()
expect_equal(defaults@categoricalExhaustiveCap, 10L)
expect_equal(defaults@sparseDensityThreshold, 0.2)

fitAt <- function(control) {
  set.seed(11L)
  sampler <- dbarts::dbarts(y ~ x, control = control, n.trees = 5L)
  sampler$run(0L, 3L)$train
}
expect_identical(
  fitAt(dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE
  )),
  fitAt(dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    categoricalExhaustiveCap = 10L,
    sparseDensityThreshold = 0.2
  ))
)

## each refuses what it cannot mean
expect_error(
  dbarts::dbartsControl(categoricalExhaustiveCap = 1L),
  "integer >= 2"
)
expect_error(
  dbarts::dbartsControl(categoricalExhaustiveCap = 31L),
  "at most 30"
)
expect_error(
  dbarts::dbartsControl(categoricalExhaustiveCap = 31L),
  "8 to 14"
)
## the bridge holds the same bound, for a control whose slot was written
## past the constructor's check
capSampler <- dbarts(
  y ~ x,
  control = dbartsControl(n.chains = 1L, n.threads = 1L)
)
capSampler$control@categoricalExhaustiveCap <- 31L
expect_error(capSampler$copy(), "categorical exhaustive cap")
rm(capSampler)
expect_error(
  dbarts::dbartsControl(sparseDensityThreshold = 1.5),
  "in \\[0, 1\\]"
)

## and each is fixed once the sampler exists: the engine reads both at
## creation, so setControl refuses rather than storing a value the engine will
## never see (and that a re-creation from the stored control would then act on)
fixedSampler <- dbarts::dbarts(
  y ~ x,
  control = dbartsControl(n.chains = 1L, updateState = FALSE),
  n.trees = 5L
)
for (change in list(
  c("categoricalExhaustiveCap", 12),
  c("sparseDensityThreshold", 0.5)
)) {
  moved <- fixedSampler$control
  methods::slot(moved, change[1L]) <- if (
    change[1L] == "sparseDensityThreshold"
  ) {
    as.numeric(change[2L])
  } else {
    as.integer(change[2L])
  }
  expect_error(
    fixedSampler$setControl(moved),
    paste0("'", change[1L], "' is fixed when the sampler is created"),
    fixed = TRUE
  )
}
rm(fixedSampler, moved, change)

## the residual's precision is fixed too, on a sampler, its copy and its reload
reloaded <- function(sampler) {
  sampler$storeState()
  reloadOf(sampler)
}
storageSampler <- function(storage, leaf.prior = dbarts:::normal()) {
  dbarts::dbarts(
    y ~ x,
    leaf.prior = leaf.prior,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      seed = 5L,
      storage = storage
    ),
    n.trees = 5L
  )
}
withStorage <- function(control, storage) {
  control@storage <- storage
  control
}
for (storage in c("double", "single")) {
  original <- storageSampler(storage)
  invisible(original$run(2L, 2L))
  other <- setdiff(c("double", "single"), storage)
  for (sampler in list(original, original$copy(), reloaded(original))) {
    expect_error(
      sampler$setControl(withStorage(sampler$control, other)),
      "'storage' is fixed when the sampler is created"
    )
    expect_identical(sampler$control@storage, storage)

    ## a control that keeps the precision is taken, its other edits with it
    edited <- sampler$control
    edited@n.thin <- 2L
    sampler$setControl(edited)
    expect_identical(sampler$control@n.thin, 2L)
    expect_identical(sampler$control@storage, storage)
    expect_true(all(is.finite(sampler$run(0L, 2L)$train)))
  }
}

## refused, the control leaves a sampler of linear leaves, which do not take
## single precision, able to run after a reload
linearSampler <- storageSampler("double", dbarts:::linear(1L))
invisible(linearSampler$run(2L, 2L))
expect_error(
  linearSampler$setControl(withStorage(linearSampler$control, "single")),
  paste0(
    "'storage' is fixed when the sampler is created: this sampler has ",
    "\"double\" and the new control has \"single\". Change a copy of the ",
    "sampler's own control instead: control <- sampler$control"
  ),
  fixed = TRUE
)
expect_silent(invisible(reloaded(linearSampler)$run(0L, 2L)))
rm(reloaded, storageSampler, withStorage, storage, original, other)
rm(sampler, edited, linearSampler)

rm(defaults, fitAt, growTrees, testFitWorkers, predictWorkers)


## each setting fixed at creation is refused with both values in words
fixedSampler <- dbarts(
  y ~ x,
  data.frame(x = seq(0, 1, length.out = 20L), y = rep(c(0, 1), 10L)),
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 2L
  ),
  n.trees = 2L
)
refusedSetting <- function(slot, value) {
  changed <- fixedSampler$control
  methods::slot(changed, slot, check = FALSE) <- value
  tryCatch(fixedSampler$setControl(changed), error = conditionMessage)
}
remedy <- paste0(
  ". Change a copy of the sampler's own control instead: ",
  "control <- sampler$control"
)
fixedSays <- function(name, has, new) {
  paste0(
    "'",
    name,
    "' is fixed when the sampler is created: this sampler has ",
    has,
    " and the new control has ",
    new,
    remedy
  )
}
expect_identical(refusedSetting("seed", 7L), fixedSays("seed", "no seed", "7"))
expect_identical(
  refusedSetting("n.chains", 3L),
  fixedSays("n.chains", "1", "3")
)
expect_identical(
  refusedSetting("sparseDensityThreshold", 0.3),
  fixedSays("sparseDensityThreshold", "0.2", "0.3")
)
expect_identical(
  refusedSetting("categoricalExhaustiveCap", 12L),
  fixedSays("categoricalExhaustiveCap", "10", "12")
)
# the remedy: a copy of the sampler's own control, changed, is taken
control <- fixedSampler$control
control@n.thin <- 2L
expect_silent(fixedSampler$setControl(control))
expect_identical(fixedSampler$control@n.thin, 2L)
rm(fixedSampler, refusedSetting, remedy, fixedSays, control)
