source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# the port's deprecation warning is pinned in test-rbart-port.R
onceState <- dbarts:::onceWarnState
onceState[["tombstone.rbart_vi"]] <- TRUE
rm(onceState)

n.g <- 5L
if (getRversion() >= "3.6.0") {
  oldSampleKind <- RNGkind()[3L]
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
}
g <- sample(n.g, length(testData$y), replace = TRUE)
if (getRversion() >= "3.6.0") {
  suppressWarnings(RNGkind(sample.kind = oldSampleKind))
  rm(oldSampleKind)
}

sigma.b <- 1.5
b <- rnorm(n.g, 0, sigma.b)

testData$y <- testData$y + b[g]
testData$g <- g
testData$b <- b
rm(b, sigma.b, g, n.g)

# test that works with multiple threads
x <- testData$x
y <- testData$y
g <- factor(testData$g)

set.seed(0)
expect_inherits(
  dbarts::rbart_vi(
    y ~ x,
    group.by = g,
    n.samples = 7L,
    n.burn = 0L,
    n.thin = 1L,
    n.chains = 2L,
    n.trees = 25L,
    n.threads = 2L,
    verbose = FALSE
  ),
  "rbart"
)


# set.seed reproduces a multithreaded run: without 'seed', each chain's seed is
# drawn from R's stream
x <- testData$x
y <- testData$y
g <- factor(testData$g)
rbartTwice <- function() {
  set.seed(11L)
  dbarts::rbart_vi(
    y ~ x,
    group.by = g,
    n.samples = 7L,
    n.burn = 0L,
    n.chains = 2L,
    n.trees = 10L,
    n.threads = 2L,
    verbose = FALSE
  )$yhat.train
}
expect_identical(rbartTwice(), rbartTwice())
rm(x, y, g, rbartTwice)

# a chain's own error on a worker is raised as it is, class and fields kept,
# with rbart_vi's call, rather than rerun on one thread
x <- testData$x
y <- testData$y
g <- factor(testData$g)
rbartCall <- quote(dbarts::rbart_vi(
  y ~ x,
  group.by = g,
  offset = rep(1e300, length(y)),
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 2L,
  n.trees = 5L,
  n.threads = 2L,
  verbose = FALSE
))
numFallbacks <- 0L
caught <- withCallingHandlers(
  tryCatch(eval(rbartCall), error = identity),
  dbartsFallbackWarning = function(w) {
    numFallbacks <<- numFallbacks + 1L
    invokeRestart("muffleWarning")
  }
)
expect_inherits(caught, "dbartsNonFiniteSweepError")
expect_identical(conditionCall(caught), rbartCall)
expect_identical(caught$quantity, "sigma")
expect_identical(numFallbacks, 0L)
rm(x, y, g, rbartCall, numFallbacks, caught)

# a worker hands back a chain's error as its condition, class and message kept
# and its call dropped, so rbart_vi raises it under its own call
noArgs <- list(1L, NA_integer_, list(), list())
original <- tryCatch(do.call(dbarts:::rbart_vi_fit, noArgs), error = identity)
caught <- do.call(dbarts:::rbartViFitCaught, noArgs)
expect_false(is.null(conditionCall(original)))
expect_identical(class(caught), class(original))
expect_identical(conditionMessage(caught), conditionMessage(original))
expect_null(conditionCall(caught))
rm(noArgs, original, caught)

# a socket worker started without this session's library paths loads the
# session's dbarts once given its library, as rbart_vi's and xbart's workers
# are, and not one its own default paths find first
sessionLibrary <- dbarts:::sessionDbartsLibrary()
expect_false(is.null(sessionLibrary))
oldLibs <- Sys.getenv("R_LIBS", unset = NA)
Sys.setenv(R_LIBS = "")
cluster <- tryCatch(
  parallel::makeCluster(1L, "PSOCK"),
  finally = if (is.na(oldLibs)) {
    Sys.unsetenv("R_LIBS")
  } else {
    Sys.setenv(R_LIBS = oldLibs)
  }
)
dbarts:::useSessionLibrary(cluster, sessionLibrary)
workerPath <- parallel::clusterEvalQ(
  cluster,
  getNamespaceInfo(loadNamespace("dbarts"), "path")
)[[1L]]
parallel::stopCluster(cluster)
expect_identical(
  normalizePath(workerPath),
  normalizePath(getNamespaceInfo("dbarts", "path"))
)
rm(sessionLibrary, oldLibs, cluster, workerPath)
rm(testData)
