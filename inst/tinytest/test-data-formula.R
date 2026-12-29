source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)

# test that formula specification creates valid objects
trainData_df <- as.data.frame(testData)
set.seed(0)
trainData_df$weights <- runif(nrow(trainData_df))
trainData_df$offset <- rnorm(nrow(trainData_df))

modelFormula <- y ~ x.1 + x.2 + x.3 + x.4 + x.5 + x.6 + x.7 + x.8 + x.9 + x.10

expect_inherits(
  dbarts::dbartsData(modelFormula, trainData_df),
  "dbartsData"
)
# each channel named in 'data' must ARRIVE on the object, not merely be
# accepted by the call
dat <- dbarts::dbartsData(
  modelFormula,
  trainData_df,
  weights = weights,
  keep.data = FALSE
)
expect_equal(dat@weights, trainData_df$weights)
dat <- dbarts::dbartsData(
  modelFormula,
  trainData_df,
  offset = offset,
  keep.data = FALSE
)
expect_equal(dat@offset, trainData_df$offset)
dat <- dbarts::dbartsData(
  modelFormula,
  trainData_df,
  weights = weights,
  offset = offset,
  keep.data = FALSE
)
expect_equal(dat@weights, trainData_df$weights)
expect_equal(dat@offset, trainData_df$offset)
# and the subset applies to all three, in row order
dat <- dbarts::dbartsData(
  modelFormula,
  trainData_df,
  subset = 1:10,
  weights = weights,
  offset = offset,
  keep.data = FALSE
)
expect_equal(dat@y, trainData_df$y[1:10])
expect_equal(dat@weights, trainData_df$weights[1:10])
expect_equal(dat@offset, trainData_df$offset[1:10])
rm(dat)

testData_df <- trainData_df[1:20, ]
expect_inherits(
  dbarts::dbartsData(
    modelFormula,
    trainData_df,
    test = testData_df,
    weights = weights
  ),
  "dbartsData"
)

rm(testData_df, trainData_df)


# test that test argument creates valid objects
## test when is embedded in passed data
testRows <- testData$x[11:20, ]
colnames(testRows) <- paste0("x.", seq_len(ncol(testRows)))
testData$test <- testRows
expect_inherits(
  dbarts::dbartsData(y ~ x, testData, test),
  "dbartsData"
)
expect_inherits(
  dbarts::dbartsData(y ~ x, testData, testData$test),
  "dbartsData"
)

## test when is in environment of formula
test <- testData$test
testData$test <- NULL
expect_inherits(
  dbarts::dbartsData(y ~ x, testData, test),
  "dbartsData"
)
expect_inherits(
  dbarts::dbartsData(y ~ x, testData, testRows),
  "dbartsData"
)
rm(test, testRows)


# test that test weights are created correctly
trainData <- as.data.frame(testData)
trainData$weights <- runif(nrow(trainData))

modelFormula <- y ~ x.1 + x.2 + x.3 + x.4 + x.5 + x.6 + x.7 + x.8 + x.9 + x.10

testData_df <- trainData[1:20, ]
data <- dbarts::dbartsData(
  modelFormula,
  trainData,
  test = testData_df,
  weights = weights,
  keep.data = FALSE
)
expect_inherits(data, "dbartsData")
expect_equal(data@weights, trainData$weights)
expect_equal(data@weights.test, testData_df$weights)

# test weights are read whatever else 'test' holds: without the response
# column, and beside an offset given for the training rows
noResponse <- testData_df[names(testData_df) != "y"]
expect_silent(
  data <- dbarts::dbartsData(
    modelFormula,
    trainData,
    test = noResponse,
    weights = weights
  )
)
expect_equal(data@weights.test, testData_df$weights)
data <- dbarts::dbartsData(
  modelFormula,
  trainData,
  test = testData_df,
  weights = weights,
  offset = trainData$weights,
  offset.test = 0
)
expect_equal(data@weights.test, testData_df$weights)

# and a weights expression that 'test' cannot answer is not read, and is not
# warned of here: predictive draws at the test rows say so
trainData$cases <- trainData$weights + 1
expect_silent(
  data <- dbarts::dbartsData(
    modelFormula,
    trainData,
    test = noResponse,
    weights = cases
  )
)
expect_null(data@weights.test)

# a variable of the weights column's name outside the test frame is not the
# column, even with the test rows' count: they are read at weight 1, as predict
# reads them from the new data alone
lookalike <- rep(100, nrow(noResponse))
trainData$lookalike <- trainData$weights
# a warning ends an expression under expect_warning before its value is
# assigned, so the object is built with the warning caught
readWithWarning <- function(weightsExpr) {
  caught <- character()
  built <- withCallingHandlers(
    eval(bquote(
      dbarts::dbartsData(
        modelFormula,
        trainData,
        test = noResponse,
        weights = .(weightsExpr),
        keep.data = FALSE
      )
    )),
    warning = function(w) {
      caught <<- c(caught, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(data = built, warnings = caught)
}
read <- readWithWarning(quote(lookalike))
expect_identical(read$warnings, character())
expect_null(read$data@weights.test)
expect_equal(model.weights(model.frame(read$data)), trainData$lookalike)
# an expression naming a column of the data beside one that is not is judged on
# the columns it names
read <- readWithWarning(quote(lookalike * weights))
expect_identical(read$warnings, character())
expect_null(read$data@weights.test)
rm(lookalike, read, readWithWarning)

# nor is a variable of another length than the test rows
wrongLength <- trainData$weights
expect_silent(
  data <- dbarts::dbartsData(
    modelFormula,
    trainData,
    test = noResponse,
    weights = wrongLength
  )
)
expect_null(data@weights.test)

# a missing or negative test weight is refused at build, as a training weight
# is, the missing one in the words every door refuses the object in
naTest <- noResponse
naTest$weights[2L] <- NA_real_
expect_error(
  dbarts::dbartsData(
    modelFormula,
    trainData,
    test = naTest,
    weights = weights
  ),
  "the weight of the test row 2 is missing; fill it, or drop that row from 'test'",
  fixed = TRUE
)
# a bare dbartsData() has no fit to give predict's na.action to, so its
# refusal does not advise it; several rows read as a plural
naTest2 <- naTest
naTest2$weights[c(2L, 5L)] <- NA_real_
bareRefusal <- tryCatch(
  dbarts::dbartsData(
    modelFormula,
    trainData,
    test = naTest2,
    weights = weights
  ),
  error = conditionMessage
)
expect_identical(
  bareRefusal,
  "the weights of the test rows 2, 5 are missing; fill them, or drop those rows from 'test'"
)
rm(naTest2, bareRefusal)
negativeTest <- noResponse
negativeTest$weights[2L] <- -1
expect_error(
  dbarts::dbartsData(
    modelFormula,
    trainData,
    test = negativeTest,
    weights = weights
  ),
  "the fit's weights column in 'test' must all be non-negative",
  fixed = TRUE
)

# test weights get the training weights' checks and coding
charTest <- noResponse
charTest$weights <- as.character(charTest$weights)
expect_error(
  dbarts::dbartsData(
    modelFormula,
    trainData,
    test = charTest,
    weights = weights
  ),
  "weights column in 'test' must be numeric"
)
for (coerce in list(as.factor, function(w) w > 0)) {
  nonNumericTest <- noResponse
  nonNumericTest$weights <- coerce(nonNumericTest$weights)
  expect_error(
    dbarts::dbartsData(
      modelFormula,
      trainData,
      test = nonNumericTest,
      weights = weights
    ),
    "weights column in 'test' must be numeric"
  )
}
intTest <- noResponse
intTest$weights <- rep(2L, nrow(intTest))
data <- dbarts::dbartsData(
  modelFormula,
  trainData,
  test = intTest,
  weights = weights
)
expect_identical(data@weights.test, rep(2, nrow(intTest)))
matrixTest <- noResponse
matrixTest$weights <- matrix(noResponse$weights, ncol = 1L)
data <- dbarts::dbartsData(
  modelFormula,
  trainData,
  test = matrixTest,
  weights = weights
)
expect_equal(data@weights.test, noResponse$weights)
rm(noResponse, wrongLength, naTest, charTest, intTest, matrixTest)

# weights given as a name bound to NULL are none for the training rows, so
# there are none to look for in the test rows (here lacking the response) and
# nothing to warn of
noWeights <- NULL
expect_silent(
  data <- dbarts::dbartsData(
    modelFormula,
    trainData,
    test = testData_df[names(testData_df) != "y"],
    weights = noWeights
  )
)
expect_null(data@weights)
expect_null(data@weights.test)
xNames <- paste0("x.", 1:10)
expect_silent(
  dbarts::dbartsData(
    as.matrix(trainData[xNames]),
    trainData$y,
    as.matrix(testData_df[xNames]),
    weights = noWeights
  )
)
rm(data, xNames, noWeights, testData_df, modelFormula, trainData)

# a one-sided formula (no response) is a legitimate dbartsData() call - the
# composed-sampler response is set later - unlike the fitting entry points
# (bart/bart/xbart), which refuse it by name instead
oneSidedData <- dbarts::dbartsData(~x, testData, keep.data = FALSE)
expect_inherits(oneSidedData, "dbartsData")
expect_true(all(oneSidedData@y == 0))
rm(oneSidedData)

rm(testData)

# 'data' and 'subset' are each evaluated once for a fit, at every door. A
# 'data' that draws its rows is then one draw for 'subset', written over its
# columns, and for the response, the predictors, the weights and the offset:
# every kept row has x1 > 0.5 and is whole. An `id` predictor names the row
# of `onceData` each kept row is.
set.seed(11)
onceRows <- 60L
onceData <- data.frame(
  id = as.double(seq_len(onceRows)),
  x1 = runif(onceRows),
  w = runif(onceRows, 0.5, 2),
  o = rnorm(onceRows, sd = 0.1)
)
onceData$y <- onceData$x1 + rnorm(onceRows, sd = 0.1)
dataDraws <- list()
drawData <- function(size = onceRows, replace = FALSE) {
  rows <- sample(onceRows, size, replace)
  dataDraws[[length(dataDraws) + 1L]] <<- rows
  onceData[rows, ]
}
onceControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 2L,
  n.burn = 0L,
  updateState = FALSE,
  verbose = FALSE
)
onceDoors <- list(
  dbartsData = function(data) {
    eval(bquote(dbartsData(
      y ~ x1 + id,
      .(data),
      subset = x1 > 0.5,
      weights = w,
      offset = o,
      keep.data = FALSE
    )))
  },
  dbarts = function(data) {
    eval(bquote(dbarts(
      y ~ x1 + id,
      .(data),
      subset = x1 > 0.5,
      weights = w,
      offset = o,
      control = onceControl,
      n.trees = 3L
    )))$data
  },
  bart = function(data) {
    eval(bquote(bart(
      y ~ x1 + id,
      .(data),
      subset = x1 > 0.5,
      weights = w,
      offset = o,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 3L,
      n.samples = 2L,
      n.burn = 0L,
      verbose = FALSE,
      samplerOnly = TRUE
    )))$data
  }
)
onceDraws <- list(
  shuffled = quote(drawData()),
  subsample = quote(drawData(40L)),
  bootstrap = quote(drawData(replace = TRUE))
)
for (door in names(onceDoors)) {
  for (kind in names(onceDraws)) {
    info <- paste(door, kind)
    dataDraws <- list()
    built <- dbarts:::engineData(onceDoors[[door]](onceDraws[[kind]]))
    expect_identical(length(dataDraws), 1L, info = info)
    drawn <- dataDraws[[1L]]
    rows <- as.integer(built@x[, "id"])
    expect_identical(rows, drawn[onceData$x1[drawn] > 0.5], info = info)
    expect_identical(built@y, onceData$y[rows], info = info)
    expect_identical(built@weights, onceData$w[rows], info = info)
    expect_identical(built@offset, onceData$o[rows], info = info)
  }
}
# the legacy door and the cross-validation read 'data' once too
dataDraws <- list()
invisible(bartBT(
  y ~ x1 + id,
  drawData(),
  ntree = 3L,
  ndpost = 2L,
  nskip = 0L,
  verbose = FALSE
))
expect_identical(length(dataDraws), 1L)
dataDraws <- list()
invisible(xbart(
  y ~ x1 + id,
  drawData(),
  subset = x1 > 0.5,
  n.samples = 4L,
  n.reps = 2L,
  n.burn = c(2L, 1L),
  n.test = 2,
  n.trees = 3L,
  n.threads = 1L
))
expect_identical(length(dataDraws), 1L)
# and the call a fit keeps shows what the caller wrote, not the value read
keptCall <- dbarts(
  y ~ x1 + id,
  drawData(),
  control = onceControl,
  n.trees = 3L
)$control@call
expect_identical(keptCall$data, quote(drawData()))
keptCall <- bart(
  y ~ x1 + id,
  drawData(),
  subset = x1 > 0.5,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 3L,
  n.samples = 2L,
  n.burn = 0L,
  verbose = FALSE
)$call
expect_identical(keptCall$data, quote(drawData()))
expect_identical(keptCall$subset, quote(x1 > 0.5))
# 'weights' is evaluated once as well, where the data is a data frame
weightReadings <- 0L
readWeights <- function(w) {
  weightReadings <<- weightReadings + 1L
  w
}
weighted <- dbartsData(
  y ~ x1 + id,
  onceData,
  weights = readWeights(w),
  keep.data = FALSE
)
expect_identical(weightReadings, 1L)
expect_identical(weighted@weights, onceData$w)
readers <- list(read = readWeights, own = function() readWeights(onceData$w))
for (weights in list(
  quote(readWeights(onceData$w)),
  quote((function(w) readWeights(w))(w)),
  quote(readers$read(w)),
  quote(readers$own())
)) {
  weightReadings <- 0L
  weighted <- eval(
    bquote(dbartsData(
      y ~ x1 + id,
      onceData,
      weights = .(weights),
      keep.data = FALSE
    ))
  )
  expect_identical(weightReadings, 1L, info = deparse1(weights))
  expect_identical(weighted@weights, onceData$w)
}
# With the matrix interface the predictors and the response are each
# evaluated once, in the order written: a response that names the rows the
# predictors drew is the response of the rows the fit holds, at every door.
onceX <- as.matrix(onceData[c("x1", "id")])
xDraws <- list()
drawX <- function() {
  rows <- sample(onceRows, 40L)
  xDraws[[length(xDraws) + 1L]] <<- rows
  onceX[rows, ]
}
ofDrawn <- function(values) values[xDraws[[length(xDraws)]]]
onceCounts <- rpois(onceRows, 3)
onceLevels <- factor(rep_len(c("a", "b", "c"), onceRows))
matrixDoors <- list(
  dbartsData = function() dbartsData(drawX(), ofDrawn(onceData$y)),
  dbarts = function() {
    dbarts(
      drawX(),
      ofDrawn(onceData$y),
      control = onceControl,
      n.trees = 3L
    )$data
  },
  aft = function() {
    dbarts(
      drawX(),
      cbind(exp(ofDrawn(onceData$y)), 1),
      family = "aft",
      control = onceControl,
      n.trees = 3L
    )$data
  },
  bart = function() {
    # written in the call: an argument handed through a helper's dots is a
    # promise already forced, and a second reading inside bart() would not show
    bart(
      drawX(),
      ofDrawn(onceData$y),
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 3L,
      n.samples = 2L,
      n.burn = 0L,
      verbose = FALSE,
      samplerOnly = TRUE
    )$data
  },
  nbinom = function() {
    # written in the call: an argument handed through a helper's dots is a
    # promise already forced, and a second reading inside bart() would not show
    bart(
      drawX(),
      ofDrawn(onceCounts),
      family = "nbinom",
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 3L,
      n.samples = 2L,
      n.burn = 0L,
      verbose = FALSE,
      samplerOnly = TRUE
    )$data
  },
  multinomial = function() {
    # written in the call: an argument handed through a helper's dots is a
    # promise already forced, and a second reading inside bart() would not show
    bart(
      drawX(),
      ofDrawn(onceLevels),
      family = "multinomial",
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 3L,
      n.samples = 2L,
      n.burn = 0L,
      verbose = FALSE,
      samplerOnly = TRUE
    )$data
  },
  bartBT = function() {
    bartBT(
      drawX(),
      ofDrawn(onceData$y),
      ntree = 3L,
      ndpost = 2L,
      nskip = 0L,
      verbose = FALSE,
      sampleronly = TRUE
    )$data
  }
)
for (door in names(matrixDoors)) {
  xDraws <- list()
  built <- dbarts:::engineData(matrixDoors[[door]]())
  expect_identical(length(xDraws), 1L, info = door)
  rows <- as.integer(built@x[, "id"])
  expect_identical(rows, xDraws[[1L]], info = door)
  expect_identical(
    switch(
      door,
      multinomial = max.col(built@counts),
      nbinom = as.integer(built@y),
      built@y
    ),
    switch(
      door,
      multinomial = as.integer(onceLevels)[rows],
      nbinom = onceCounts[rows],
      aft = log(exp(onceData$y[rows])),
      onceData$y[rows]
    ),
    info = door
  )
}
xDraws <- list()
invisible(xbart(
  drawX(),
  ofDrawn(onceData$y),
  n.samples = 4L,
  n.reps = 2L,
  n.burn = c(2L, 1L),
  n.test = 2,
  n.trees = 3L,
  n.threads = 1L
))
expect_identical(length(xDraws), 1L)
# The values are handed on in calls that name no row: after an error inside
# a fit, the calls on the stack are no longer for 10000 rows than for 100
# only the frames below this one count: a caller's own (a parallel worker's
# job wrapper holds the whole file) is not the fit's
stackSize <- function(fit) {
  calls <- NULL
  base <- sys.nframe()
  tryCatch(
    withCallingHandlers(
      fit,
      error = function(e) calls <<- sys.calls()[-seq_len(base)]
    ),
    error = function(e) NULL
  )
  sum(nchar(unlist(lapply(calls, deparse))))
}
stackSizes <- vapply(
  c(100L, 10000L),
  function(numRows) {
    big <- data.frame(x1 = runif(numRows), x2 = runif(numRows))
    big$y <- rnorm(numRows)
    bigX <- as.matrix(big[c("x1", "x2")])
    c(
      formula = stackSize(dbarts(
        y ~ x1 + nosuch,
        big,
        subset = x1 > 0.2,
        weights = x2,
        offset = x2,
        control = onceControl,
        n.trees = 3L
      )),
      bart = stackSize(bart(y ~ x1 + nosuch, big, verbose = FALSE)),
      matrix = stackSize(dbarts(
        bigX,
        big$y,
        subset = seq_len(50L),
        weights = c(1, 2),
        control = onceControl,
        n.trees = 3L
      )),
      bartMatrix = stackSize(bart(bigX, big$y, weights = 1:2, verbose = FALSE))
    )
  },
  numeric(4L)
)
expect_true(all(stackSizes > 0))
expect_true(all(stackSizes < 20000))
expect_true(all(abs(stackSizes[, 2L] - stackSizes[, 1L]) < 100))
rm(
  weightReadings,
  readWeights,
  readers,
  weights,
  weighted,
  onceX,
  xDraws,
  drawX,
  ofDrawn
)
rm(onceCounts, onceLevels, matrixDoors, stackSize, stackSizes)
# 'subset' selects training rows and never rows of 'test'
onceTest <- onceData[1:25, ]
cutBeside <- dbartsData(
  y ~ x1 + id,
  onceData,
  test = onceTest,
  weights = w,
  subset = 25:1,
  keep.data = FALSE
)
expect_identical(as.integer(cutBeside@x[, "id"]), 25:1)
expect_identical(as.integer(cutBeside@x.test[, "id"]), 1:25)
expect_identical(cutBeside@weights.test, onceTest$w)
rm(onceRows, onceData, dataDraws, drawData, onceControl, onceDoors, onceDraws)
rm(door, kind, info, built, drawn, rows, keptCall, onceTest, cutBeside)
