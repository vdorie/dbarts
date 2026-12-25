source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

x <- testData$x
y <- testData$y

makeSamplerGrowFromRoot <- function(n.trees = 25L) {
  dbarts::dbarts(
    x,
    y,
    control = dbarts::dbartsControl(
      n.chains = 1L,
      updateState = FALSE,
      keepTrees = FALSE
    ),
    n.trees = n.trees
  )
}

## grow-from-root in place yields a well-formed forest with finite predictions
sampler <- makeSamplerGrowFromRoot()
sampler$growFromRoot(3L)
grownFit <- as.vector(sampler$predict(x))
expect_true(all(is.finite(grownFit)))

## the exact sampler continues from the grown forest with finite fits
res <- sampler$run(0L, 10L)
expect_true(all(is.finite(res$train)))

## seeded reproducibility: same seed -> identical grown fit
set.seed(42L)
s1 <- makeSamplerGrowFromRoot()
s1$growFromRoot(2L)
f1 <- as.vector(s1$predict(x))
set.seed(42L)
s2 <- makeSamplerGrowFromRoot()
s2$growFromRoot(2L)
f2 <- as.vector(s2$predict(x))
expect_equal(f1, f2)

## a different seed grows a different forest (grow consumes RNG)
set.seed(7L)
s3 <- makeSamplerGrowFromRoot()
s3$growFromRoot(2L)
f3 <- as.vector(s3$predict(x))
expect_false(isTRUE(all.equal(f1, f3)))

## n.sweeps is the number of grow sweeps the engine runs, not a token the
## method may discard: at one seed each count leaves its own forest
grownFor <- function(n.sweeps) {
  set.seed(101L)
  sampler <- makeSamplerGrowFromRoot()
  sampler$growFromRoot(n.sweeps)
  as.vector(sampler$predict(x))
}
expect_false(isTRUE(all.equal(grownFor(1L), grownFor(3L))))
expect_false(isTRUE(all.equal(grownFor(2L), grownFor(3L))))
rm(grownFor)

## cross-sampler workflow: donor$growFromRoot -> target$installTrees round trip
## reproduces the grown forest with no bespoke install code
donor <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    keepTrees = FALSE
  ),
  n.trees = 8L
)
donor$growFromRoot(2L)
target <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    keepTrees = FALSE
  ),
  n.trees = 8L
)
target$installTrees(donor)
expect_equal(as.vector(target$predict(x)), as.vector(donor$predict(x)))

## n.sweeps must be a single positive integer
expect_error(makeSamplerGrowFromRoot()$growFromRoot(0L), "positive integer")
expect_error(makeSamplerGrowFromRoot()$growFromRoot(-2L), "positive integer")
## a fractional n.sweeps is refused, naming the argument, rather than
## silently truncated (coerceOrError's integer branch)
expect_error(
  makeSamplerGrowFromRoot()$growFromRoot(2.5),
  "'n.sweeps' must be a whole number; got '2.5'",
  fixed = TRUE
)

## the linear-leaf model refuses grow-from-root with an informative error
linSampler <- dbarts::dbarts(
  x,
  y,
  leaf.prior = linear(1L),
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE
  ),
  n.trees = 8L
)
expect_error(linSampler$growFromRoot(2L), "constant-leaf")

## updateState = NULL (the default) respects control@updateState, matching the
## sibling initializers sampleTreesFromPrior/sampleLeafParametersFromPrior. An
## updateState = FALSE control stores nothing on the default, and only an
## explicit updateState = TRUE opts in; an updateState = TRUE control's default
## refreshes the cached state (the pre-fix default of FALSE would have skipped
## that store, leaving the realized cache stale).
source(
  system.file("common", "stateContinuation.R", package = "dbarts"),
  local = TRUE
)

nostore <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    keepTrees = FALSE
  ),
  n.trees = 10L
)
nostore$growFromRoot(2L) # default updateState = NULL, control FALSE -> no store
expect_null(nostore$state)

optin <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    keepTrees = FALSE
  ),
  n.trees = 10L
)
optin$growFromRoot(2L, updateState = TRUE) # explicit TRUE stores anyway
expect_false(is.null(optin$state))

store <- dbarts::dbarts(
  x,
  y,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = TRUE,
    keepTrees = FALSE
  ),
  n.trees = 10L
)
initialState <- store$state # realize the cache on the initial (stump) forest
store$growFromRoot(2L) # default NA, control TRUE -> stores, refreshing state
expect_false(is.null(store$state))
expect_false(statesAgree(store$state, initialState, expect = FALSE))

rm(nostore, optin, store, initialState)

## a heteroscedastic sampler grows against the variance-weighted precisions.
## Under a variance forest the global sigma is pinned at 1 on the working
## scale, so a scan reading unit precisions prices every split against a
## residual variance the data does not have. The homoscedastic control is
## the reference: its sigma carries the scale, so its own scan was always
## right, and it is fit to the same data by the same recipe. Reweighting by
## 1/s^2(x) is more efficient
## where the noise varies 900-fold in variance, so the heteroscedastic init
## must beat it. One init may not: the mean correlation of 20 does, by 0.05 to
## 0.10 over 40 seeds, sd 0.011. Without the pre-step one init's was 0.14.
set.seed(53, sample.kind = "Rejection")
nGrow <- 400L
xGrow <- cbind(runif(nGrow), runif(nGrow))
muGrow <- 4 * xGrow[, 1L]
yGrow <- muGrow + ifelse(xGrow[, 2L] < 0.5, 0.1, 3) * rnorm(nGrow)
growControl <- dbarts::dbartsControl(
  n.chains = 1L,
  n.burn = 0L,
  verbose = FALSE
)
growInits <- function(sampler) {
  replicate(20L, {
    invisible(sampler$run(10L, 0L)) # fit the scale surface the scan then reads
    sampler$growFromRoot(1L)
    fit <- sampler$predict(xGrow)
    as.vector(if (is.list(fit)) fit$mean else fit)
  })
}
fitsHeteroscedastic <- growInits(dbarts::dbarts(
  xGrow,
  yGrow,
  control = growControl,
  variance = varianceForest(n.trees = 10L),
  n.trees = 25L
))
fitsHomoscedastic <- growInits(dbarts::dbarts(
  xGrow,
  yGrow,
  control = growControl,
  n.trees = 25L
))
expect_true(
  mean(cor(fitsHeteroscedastic, muGrow)) > mean(cor(fitsHomoscedastic, muGrow))
)
## and the gain is where the weighting puts it: the low-noise half, which the
## precisions promote from a 900th of the weight to parity
quiet <- xGrow[, 2L] < 0.5
rmseQuiet <- function(fits) sqrt(mean((fits - muGrow)[quiet, ]^2))
expect_true(
  rmseQuiet(fitsHeteroscedastic) < 0.5 * rmseQuiet(fitsHomoscedastic)
)

rm(
  nGrow,
  xGrow,
  muGrow,
  yGrow,
  growControl,
  growInits,
  fitsHeteroscedastic,
  fitsHomoscedastic,
  quiet,
  rmseQuiet
)

## Missing ordinal predictors: the grow scan enumerates BOTH missing directions
## of every cut where a node holds missing rows and scores each with those rows
## in the child it sends them to, so a rule the initializer places on such a
## column carries a real routing decision and every row still lands in a leaf.
set.seed(20260824L)
nMissing <- 200L
xMissing <- matrix(runif(nMissing * 3L), nMissing, 3L)
missingRows <- seq.int(1L, nMissing, by = 5L)
## missingness that carries the signal: the routing decision has to be worth
## making for the scan to be exercised where it matters
missingSignal <- ifelse(seq_len(nMissing) %in% missingRows, 4, 0)
yMissing <- 3 * xMissing[, 1L] + missingSignal + rnorm(nMissing, 0, 0.2)
xMissing[missingRows, 1L] <- NA_real_

missingSampler <- dbarts::dbarts(
  xMissing,
  yMissing,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    updateState = FALSE,
    keepTrees = FALSE
  ),
  n.trees = 25L
)
missingSampler$growFromRoot(2L)
missingTrees <- missingSampler$getTrees()

## the initializer split on the NA-bearing column, and every such rule names a
## direction for its missing rows
onColumn1 <- missingTrees$var == 1L
expect_true(any(onColumn1))
expect_true(all(missingTrees$missing[onColumn1] %in% c("L", "R")))
## and the grown forest is a legal chain state on data the routing reaches:
## no empty leaf, every row predicted
expect_true(all(missingTrees$n[missingTrees$var == -1L] > 0L))
expect_true(all(is.finite(missingSampler$predict(xMissing))))

rm(
  nMissing,
  xMissing,
  missingRows,
  missingSignal,
  yMissing,
  missingSampler,
  missingTrees,
  onColumn1
)
