source(system.file("common", "hillData.R", package = "dbarts"), local = TRUE)

control <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 1L,
  n.thin = 5L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  verbose = FALSE,
)

# test that dbarts sampler updates predictors correctly
train <- data.frame(y = testData$y, x = testData$x, z = testData$z)
test <- data.frame(x = testData$x, z = 1 - testData$z)

sampler <- dbarts::dbarts(y ~ x + z, train, test, control = control)

n <- testData$n
z <- testData$z

sampler$setOffset(numeric(n))
expect_equal(model.offset(model.frame(sampler$data)), numeric(n))
sampler$setOffset(NULL)
expect_null(model.offset(model.frame(sampler$data)))

invisible(sampler$setPredictor(numeric(n), 2L))
expect_equal(
  as.numeric(dbarts:::dataPredictors(sampler$data)[, 2L]),
  numeric(n)
)

invisible(sampler$setPredictor(x = z, column = 2L))
expect_equal(as.numeric(dbarts:::dataPredictors(sampler$data)[, 2L]), z)

sampler$setTestPredictor(x = 1 - z, column = 2L)
expect_equal(as.numeric(sampler$data@x.test[, 2L]), 1 - z)

sampler$setTestPredictor(x = z, column = "z")
expect_equal(as.numeric(sampler$data@x.test[, "z"]), z)

sampler$setTestPredictor(NULL)
expect_null(sampler$data@x.test)

sampler$setTestPredictor(test)
expect_equal(sampler$data@x.test, as.matrix(test))

set.seed(0L)
new.x <- rnorm(n)
new.z <- as.double(rbinom(n, 1L, 0.5))
new.data <- cbind(x = new.x, z = new.z)
invisible(sampler$setPredictor(new.data))

expect_equal(
  as.numeric(dbarts:::dataPredictorMatrix(sampler$data)),
  as.numeric(new.data)
)

rm(new.data, new.z, new.x, z, n, sampler)


# whole-matrix setPredictor dimnames (setpredictor-dimnames fix): matrix()
# strips attributes, so the replacement used to lose column names even when
# the sampler was built with them; distinctive names catch a fallback that
# silently regressed to the sampler's own defaults
set.seed(11)
dimTrain <- data.frame(qux = testData$x, frob = testData$z, y = testData$y)
dimControl <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 1L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  verbose = FALSE
)
dimSampler <- dbarts::dbarts(
  y ~ qux + frob,
  dimTrain,
  control = dimControl,
  n.trees = 20L
)
invisible(dimSampler$run(50L, 1L)) # grow real splits, not just root leaves
n <- testData$n

# 1: a rejected transactional whole-matrix call (a degenerate, constant
# design empties every non-root leaf) leaves the original data, names
# included, untouched -- tried first, before any forced call below can
# collapse the splits this relies on
xBefore <- dbarts:::dataPredictors(dimSampler$data)
accepted <- dimSampler$setPredictor(matrix(0, n, 2L), forceUpdate = FALSE)
expect_false(isTRUE(accepted))
expect_equal(dbarts:::dataPredictors(dimSampler$data), xBefore)
expect_equal(
  colnames(dbarts:::dataPredictors(dimSampler$data)),
  c("qux", "frob")
)

# 2: a NAMED replacement installs its OWN names on a sampler that has none --
# pins that incoming names win rather than the fallback below silently always
# applying (a sampler with names takes only its own, dec-B478)
bareSampler <- dbarts::dbarts(
  unname(as.matrix(dimTrain[c("qux", "frob")])),
  dimTrain$y,
  control = dimControl,
  n.trees = 20L
)
invisible(bareSampler$run(50L, 1L))
namedX <- matrix(rnorm(2L * n), n, dimnames = list(NULL, c("zork", "gleep")))
invisible(bareSampler$setPredictor(namedX))
expect_equal(
  colnames(dbarts:::dataPredictors(bareSampler$data)),
  c("zork", "gleep")
)

# 3: an UNNAMED replacement falls back to the sampler's CURRENT names
# (zork/gleep, installed by 2 above, not the original ones) -- pins that the
# fallback reads the live matrix, not some cached original
unnamedX <- matrix(rnorm(2L * n), n)
invisible(bareSampler$setPredictor(unnamedX))
expect_equal(
  colnames(dbarts:::dataPredictors(bareSampler$data)),
  c("zork", "gleep")
)
# and on a sampler with names, an unnamed one keeps them
invisible(dimSampler$setPredictor(unnamedX))
expect_equal(
  colnames(dbarts:::dataPredictors(dimSampler$data)),
  c("qux", "frob")
)

# 4: by-name column resolution still works after both whole-matrix calls
# above; forced so the assertion is about name lookup, not tree acceptance
invisible(bareSampler$setPredictor(
  numeric(n),
  column = "gleep",
  forceUpdate = TRUE
))
expect_equal(
  as.numeric(dbarts:::dataPredictors(bareSampler$data)[, "gleep"]),
  numeric(n)
)

rm(
  dimTrain,
  dimControl,
  dimSampler,
  bareSampler,
  n,
  namedX,
  unnamedX,
  xBefore,
  accepted
)

# dec-B310: a forced update returns NULL invisibly, whole matrix or column, by
# position or by name; an unforced one says whether a valid update was made
forcedSampler <- dbarts::dbarts(y ~ x + z, train, test, control = control)
xHeld <- cbind(x = train$x, z = train$z)
forced <- withVisible(forcedSampler$setPredictor(xHeld, forceUpdate = TRUE))
expect_null(forced$value)
expect_false(forced$visible)
forced <- withVisible(forcedSampler$setPredictor(
  xHeld[, 1L],
  column = 1L,
  forceUpdate = TRUE
))
expect_null(forced$value)
expect_false(forced$visible)
forced <- withVisible(forcedSampler$setPredictor(
  xHeld[, "z"],
  column = "z",
  forceUpdate = TRUE
))
expect_null(forced$value)
expect_false(forced$visible)
unforced <- withVisible(forcedSampler$setPredictor(xHeld, forceUpdate = FALSE))
expect_identical(unforced$value, TRUE)
expect_true(unforced$visible)
# a forceUpdate that is neither TRUE, FALSE nor "partial" is refused by name
expect_error(
  forcedSampler$setPredictor(xHeld, forceUpdate = NA),
  "'forceUpdate' must be TRUE, FALSE or \"partial\"",
  fixed = TRUE
)
expect_error(
  forcedSampler$setPredictor(xHeld[, 1L], 1L, forceUpdate = NA),
  "'forceUpdate' must be TRUE, FALSE or \"partial\"",
  fixed = TRUE
)
rm(forcedSampler, xHeld, forced, unforced)


# test that dbarts sampler shallow/deep copies
## train, test defined above
sampler <- dbarts::dbarts(y ~ x + z, train, test, control = control)

shallowCopy <- sampler$copy(shallow = TRUE)

n <- testData$n

# a shallow copy shares the creation-time predictor object, but the engine
# keeps no matrix to write through: a mutation on one sampler is maintained
# R-side (copy-on-write) and no longer propagates to the copy
x.shared <- dbarts:::dataPredictors(shallowCopy$data)
invisible(sampler$setPredictor(numeric(n), 2L))
expect_equal(dbarts:::dataPredictors(shallowCopy$data), x.shared)
expect_equal(
  as.numeric(dbarts:::dataPredictors(sampler$data)[, 2L]),
  numeric(n)
)

# extract() is the on-demand materializer of the current data@x, on both
# the mutated original and the copy it no longer follows (the data@x
# contract)
expect_equal(
  dbarts:::dataPredictorMatrix(sampler$data),
  as.matrix(dbarts:::dataPredictors(sampler$data))
)
expect_equal(
  dbarts:::dataPredictorMatrix(shallowCopy$data),
  as.matrix(x.shared)
)
expect_false(isTRUE(all.equal(
  dbarts:::dataPredictorMatrix(sampler$data),
  dbarts:::dataPredictorMatrix(shallowCopy$data)
)))

rm(shallowCopy)
gc(verbose = FALSE)

deepCopy <- sampler$copy(shallow = FALSE)

invisible(sampler$setPredictor(1 - train$z, 2L))
expect_false(all(
  dbarts:::dataPredictors(sampler$data)[, 2L] ==
    dbarts:::dataPredictors(deepCopy$data)[, 2L]
))

invisible(sampler$setPredictor(
  dbarts:::dataPredictors(deepCopy$data)[, 2L],
  2L
))
expect_equal(
  dbarts:::dataPredictors(sampler$data),
  dbarts:::dataPredictors(deepCopy$data)
)

rm(deepCopy, n, sampler)


# extract() after a per-observation partial mutation, and a shallow copy
# taken before it: extends the full-column case above to the partial path
# (does not duplicate it - the divergence there is already covered)
set.seed(1L) # a seed under which the flip below declines at least one row
sampler <- dbarts::dbarts(y ~ x + z, train, test, control = control)
n <- testData$n

partialCopy <- sampler$copy(shallow = TRUE)
origZ <- as.numeric(dbarts:::dataPredictors(sampler$data)[, 2L])

# fitted trees first, so the flip below can genuinely decline a row (an empty
# leaf), not just report an install mask that is trivially all-TRUE on a
# freshly created sampler
invisible(sampler$run(50L, 1L))

installed <- sampler$setPredictor(1 - origZ, 2L, forceUpdate = "partial")
expect_true(any(!installed)) # not vacuous: some row is actually declined

predictors <- dbarts:::dataPredictorMatrix(sampler$data)
expect_equal(predictors, as.matrix(dbarts:::dataPredictors(sampler$data)))
# unname(): a single-row selection carries the column name as a names
# attribute, which the origZ side never has - a shape artifact of `[`, not a
# value difference
expect_equal(unname(predictors[installed, 2L]), (1 - origZ)[installed])
expect_equal(unname(predictors[!installed, 2L]), origZ[!installed])

expect_equal(dbarts:::dataPredictorMatrix(partialCopy$data)[, 2L], origZ)
expect_false(isTRUE(all.equal(
  dbarts:::dataPredictorMatrix(sampler$data),
  dbarts:::dataPredictorMatrix(partialCopy$data)
)))

rm(sampler, n, partialCopy, origZ, installed, predictors)
gc(verbose = FALSE)


# a deep copy of a sampler with a stored state preserves the fitted trees and is
# fully independent of the source (regression: copy() referenced removed state slots)
stateControl <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 1L,
  n.thin = 5L,
  n.chains = 2L,
  n.threads = 1L,
  updateState = TRUE,
  verbose = FALSE
)
sampler <- dbarts::dbarts(y ~ x + z, train, control = stateControl)
invisible(sampler$run(10L, 1L))

stateCopy <- sampler$copy(shallow = FALSE)
expect_equal(sampler$getTrees(), stateCopy$getTrees()) # trees carried over

treesBefore <- sampler$getTrees()
invisible(stateCopy$run(10L, 1L)) # mutate only the copy
expect_equal(sampler$getTrees(), treesBefore) # source unaffected
expect_false(isTRUE(all.equal(stateCopy$getTrees(), treesBefore))) # copy diverged

rm(stateControl, sampler, stateCopy, treesBefore)


# the same, with keepTrees = TRUE, to exercise the savedTrees deep-copy branch
keepControl <- dbarts::dbartsControl(
  n.burn = 0L,
  n.samples = 3L,
  n.thin = 1L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  updateState = TRUE,
  verbose = FALSE
)
sampler <- dbarts::dbarts(y ~ x + z, train, control = keepControl)
invisible(sampler$run(5L, 3L))

keepCopy <- sampler$copy(shallow = FALSE)
expect_equal(sampler$getTrees(), keepCopy$getTrees()) # saved trees carried over

rm(keepControl, sampler, keepCopy)


rm(test, train)


# test that setPredictor with matrix specification doesn't change variables in parent frame
x.train <- dbarts::makeModelMatrixFromDataFrame(data.frame(
  x = testData$x,
  z = testData$z
))
y.train <- testData$y

sampler <- dbarts::dbarts(x.train, y.train, control = control)

n <- testData$n
z <- testData$z

invisible(sampler$setPredictor(numeric(n), 2L))
expect_equal(
  as.numeric(dbarts:::dataPredictors(sampler$data)[, 2L]),
  numeric(n)
)
expect_equal(as.numeric(x.train[, 2L]), z)

rm(z, n, sampler, y.train, x.train)

# a logical or repeated 'column' is refused by each setter, the sampler left
# as it was; whole numbers, as treatSens passes, run
set.seed(5L)
colX <- cbind(p = runif(30L), q = runif(30L), r = runif(30L))
colSampler <- dbarts::dbarts(
  colX,
  colX[, 1L] + rnorm(30L, 0, 0.3),
  test = colX[1:4, ],
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE)
)
colSampler$run(5L, 1L)
before <- list(
  x = dbarts:::dataPredictors(colSampler$data),
  x.test = colSampler$data@x.test,
  cuts = colSampler$data@cutPoints
)
logicalWords <- "'column' takes column numbers or names, not TRUE/FALSE"
for (column in list(TRUE, c(TRUE, FALSE))) {
  expect_error(
    colSampler$setPredictor(rep(5, 30L), column),
    logicalWords,
    fixed = TRUE
  )
  expect_error(
    colSampler$setTestPredictor(rep(5, 4L), column),
    logicalWords,
    fixed = TRUE
  )
  expect_error(
    colSampler$setCutPoints(c(0.3, 0.6), column),
    logicalWords,
    fixed = TRUE
  )
}
for (column in list(c(2L, 2L), c("q", "q"))) {
  repeatedWords <- if (is.character(column)) {
    "'column' names column 'q' more than once"
  } else {
    "'column' names column 2 more than once"
  }
  expect_error(
    colSampler$setPredictor(cbind(rep(1, 30L), rep(2, 30L)), column),
    repeatedWords,
    fixed = TRUE
  )
  expect_error(
    colSampler$setTestPredictor(cbind(rep(1, 4L), rep(2, 4L)), column),
    repeatedWords,
    fixed = TRUE
  )
  expect_error(
    colSampler$setCutPoints(list(c(0.3, 0.6), c(0.4, 0.7)), column),
    repeatedWords,
    fixed = TRUE
  )
}
expect_identical(dbarts:::dataPredictors(colSampler$data), before$x)
expect_identical(colSampler$data@x.test, before$x.test)
expect_identical(colSampler$data@cutPoints, before$cuts)
colSampler$setTestPredictor(rep(0.5, 4L), 2L)
expect_identical(unname(colSampler$data@x.test[, 2L]), rep(0.5, 4L))
colSampler$setTestPredictor(before$x.test[, 2L], 2L)
expect_identical(colSampler$data@x.test, before$x.test)

rm(colX, colSampler, before, logicalWords, column, repeatedWords)

rm(testData)
