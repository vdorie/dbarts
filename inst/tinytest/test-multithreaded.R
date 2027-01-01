source(
  system.file("common", "multithreadData.R", package = "dbarts"),
  local = TRUE
)

# test that multithreaded within chains matches single threaded
## a slice of the source set: nthread doesn't change a single-chain fit's
## code path, so size doesn't affect what's tested; keep it just weak enough
## to run quickly
testData$x <- testData$x[1:5001L, , drop = FALSE]
testData$y <- testData$y[1:5001L]
n.sims <- 15L
n.burn <- 0L
n.tree <- 3L

set.seed(99L)
singleThreadedFit <- dbarts::bartBT(
  testData$x,
  testData$y,
  ndpost = n.sims,
  nskip = n.burn,
  ntree = n.tree,
  verbose = FALSE,
  nthread = 1L
)

set.seed(99L)
multiThreadedFit <- NULL
# the excess-threads warning is once per session
warnState <- dbarts:::onceWarnState
warnState[[dbarts:::excessThreadsKey]] <- NULL
rm(warnState)
expect_warning(
  multiThreadedFit <- dbarts::bartBT(
    testData$x,
    testData$y,
    ndpost = n.sims,
    nskip = n.burn,
    ntree = n.tree,
    verbose = FALSE,
    nthread = 2L
  ),
  "nthread \\(2\\) exceeds nchain \\(1\\)",
  strict = TRUE
)

expect_equal(singleThreadedFit$sigma, multiThreadedFit$sigma)
expect_equal(
  singleThreadedFit$yhat.train[n.sims, 1L:5L],
  multiThreadedFit$yhat.train[n.sims, 1L:5L]
)
expect_equal(
  singleThreadedFit$yhat.train.mean[1L:5L],
  multiThreadedFit$yhat.train.mean[1L:5L]
)
expect_null(multiThreadedFit$yhat.test)
expect_null(multiThreadedFit$yhat.test.mean)
expect_equal(
  singleThreadedFit$varcount[n.sims, ],
  multiThreadedFit$varcount[n.sims, ]
)

rm(testData)

source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# test that multiple chains single threads runs correctly
set.seed(99L)
oldSeed <- .Random.seed
fit <- dbarts::bartBT(
  testData$x,
  testData$y,
  ndpost = 120L,
  nskip = 100L,
  ntree = 50L,
  nthread = 1L,
  nchain = 2L,
  combinechains = FALSE,
  verbose = FALSE
)
expect_true(any(oldSeed != .Random.seed))

rm(fit, oldSeed)

# test that multiple chains multiple threads runs correctly
set.seed(99L)
oldSeed <- .Random.seed
fit <- dbarts::bartBT(
  testData$x,
  testData$y,
  ndpost = 120L,
  nskip = 100L,
  ntree = 50L,
  nthread = 2L,
  nchain = 2L,
  combinechains = FALSE,
  verbose = FALSE
)

expect_identical(dim(fit$yhat.train), c(2L, 120L, nrow(testData$x)))
# check that the random seeds didn't end up the same/the chains got different
# results
expect_true(
  mean(abs(fit$yhat.train[1L, , ] - fit$yhat.train[2L, , ])) > 1.0e-6
)
# chains seed from R's stream, so the fit advances it and set.seed alone
# makes multithreaded results reproducible
expect_false(identical(oldSeed, .Random.seed))
set.seed(99L)
fit2 <- dbarts::bartBT(
  testData$x,
  testData$y,
  ndpost = 120L,
  nskip = 100L,
  ntree = 50L,
  nthread = 2L,
  nchain = 2L,
  combinechains = FALSE,
  verbose = FALSE
)
expect_equal(fit$yhat.train, fit2$yhat.train)

rm(fit2, fit, oldSeed)

rm(testData)

# a fit's sampler, kept for as long as the fit is, holds none of the threads
# that it grew its first trees or ran on; one that a caller runs holds them
# until it goes, all but the caller's own
held <- function(sampler) dbarts:::releaseThreads(sampler)
set.seed(5L)
x <- matrix(runif(400L), 200L)
y <- x[, 1L] + rnorm(200L)
fit <- dbarts::bart(
  x,
  y,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 2L,
  n.threads = 2L,
  n.grow.sweeps = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_equal(held(fit$fit), 0L)
invisible(fit$fit$run(0L, 1L))
expect_equal(held(fit$fit), 1L)
expect_equal(held(fit$fit), 0L)

# nor where the fit's run is stopped
layout <- dbarts:::fitLayout(fit$fit, TRUE)
stopped <- tryCatch(
  {
    setTimeLimit(elapsed = 0.2, transient = TRUE)
    dbarts:::bartcoreSamplerRun(fit$fit, 10000000L, 1L, layout = layout)
  },
  error = conditionMessage
)
setTimeLimit()
expect_true(grepl("time limit", stopped))
expect_equal(held(fit$fit), 0L)

# the test rows' thread, beside the chain's own
xTest <- matrix(runif(2002L), 1001L)
fit <- suppressWarnings(dbarts::rbart_vi(
  y ~ x,
  data.frame(y = y, x = I(x)),
  test = data.frame(x = I(xTest)),
  group.by = gl(4L, 50L),
  group.by.test = gl(4L, 251L, length = 1001L),
  n.trees = 150L,
  n.samples = 2L,
  n.burn = 0L,
  n.thin = 1L,
  n.chains = 1L,
  n.threads = 2L,
  keepTrees = TRUE,
  verbose = FALSE
))
expect_equal(held(fit$fit[[1L]]), 0L)
invisible(fit$fit[[1L]]$run(0L, 1L))
expect_equal(held(fit$fit[[1L]]), 1L)

# a prediction is the same on the threads that a run left as on its own, and
# leaves the sampler with those it had
for (keepTrees in c(FALSE, TRUE)) {
  sampler <- dbarts::dbarts(
    x,
    y,
    control = dbarts::dbartsControl(
      n.chains = 2L,
      n.threads = 2L,
      n.samples = 2L,
      keepTrees = keepTrees,
      updateState = FALSE
    ),
    n.trees = 300L
  )
  invisible(sampler$run(0L, 2L))
  onKept <- sampler$predict(x)
  partition <- .Call(dbarts:::C_dbarts_bartcore_lastPredictPartition)
  expect_equal(partition[["n.workers"]], 2L)
  expect_equal(held(sampler), 1L)
  expect_identical(sampler$predict(x), onKept)
  expect_equal(held(sampler), 0L)
  expect_identical(sampler$predict(x, n.threads = 1L), onKept)
}
rm(held, layout, stopped, x, y, xTest, fit)
rm(keepTrees, sampler, onKept, partition)

# a sampler keeps the threads that its test rows are split over, and a forked child
# has the sampler without them: it draws there what the parent would and is freed
# there, whether it has run there or not
if (.Platform$OS.type != "windows") {
  set.seed(5L)
  x <- matrix(runif(400L), 200L)
  y <- x[, 1L] + rnorm(200L)
  control <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 2L,
    updateState = FALSE
  )
  sampler <- suppressWarnings(dbarts::dbarts(
    x,
    y,
    matrix(runif(2002L), 1001L),
    control = control,
    n.trees = 150L
  ))
  invisible(sampler$run(0L, 2L))
  partition <- .Call(dbarts:::C_dbarts_bartcore_lastTestFitPartition)
  expect_equal(partition[["n.workers"]], 2L)

  # the limit ends the wait for a child that never answers, and mclapply the
  # child
  setTimeLimit(elapsed = 60)
  forked <- tryCatch(
    parallel::mclapply(
      1L:2L,
      function(i) {
        fit <- if (i == 1L) sampler$run(0L, 2L)$test
        rm(sampler, inherits = TRUE)
        gc()
        list(fit)
      },
      mc.cores = 2L
    ),
    error = conditionMessage
  )
  setTimeLimit()
  expect_identical(forked, list(list(sampler$run(0L, 2L)$test), list(NULL)))

  # so are the threads that whole chains run on
  sampler <- dbarts::dbarts(
    x,
    y,
    control = dbarts::dbartsControl(
      n.chains = 2L,
      n.threads = 2L,
      updateState = FALSE
    ),
    n.trees = 5L
  )
  invisible(sampler$run(0L, 2L))
  setTimeLimit(elapsed = 60)
  forked <- tryCatch(
    parallel::mclapply(
      1L:2L,
      function(i) {
        fit <- if (i == 1L) sampler$run(0L, 2L)$train
        rm(sampler, inherits = TRUE)
        gc()
        list(fit)
      },
      mc.cores = 2L
    ),
    error = conditionMessage
  )
  setTimeLimit()
  expect_identical(forked, list(list(sampler$run(0L, 2L)$train), list(NULL)))
  rm(x, y, control, sampler, partition, forked)
}
