# The calls of a user's own sampling loop read the sampler's fields directly,
# check a value a row in one pass and look for an interrupt only so often. What
# those shortcuts could miss: a sampler whose engine is gone, a copy, a field
# written by hand between two calls, several forests, a refused value, and an
# interrupt between short runs.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261226L)
n <- 60L
x <- matrix(runif(n * 3L), n, dimnames = list(NULL, c("a", "b", "c")))
z <- rep_len(c(0, 1), n)
y <- 2 * x[, 1L] + z * x[, 2L] + rnorm(n, sd = 0.2)
x.test <- x[1:5, ] / 2

build <- function(forests = 1L) {
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 4L,
    updateState = FALSE,
    seed = 11L
  )
  weights <- rep_len(c(1, 2), n)
  sampler <- if (forests == 1L) {
    dbarts(
      x,
      y,
      x.test,
      weights = weights,
      offset = rep_len(c(0, 0.5), n),
      offset.test = 1:5 / 5,
      n.trees = 8L,
      control = control
    )
  } else {
    dbarts(
      x,
      y,
      weights = weights,
      offset = rep_len(c(0, 0.5), n),
      forests = list(forest(), forest(basis = ~ factor(z))),
      n.trees = 8L,
      control = control
    )
  }
  sampler$run(5L, 1L)
  sampler
}

newModel <- function(sampler) {
  model <- sampler$model
  model@tree.prior@power <- 1.5
  model
}
newControl <- function(sampler) {
  control <- sampler$control
  control@n.samples <- 7L
  control@keepTrainingFits <- FALSE
  control
}

# each call of a loop, on one forest and, those of test rows aside, on two
calls <- list(
  setResponse = function(s) s$setResponse(rev(y)),
  setOffset = function(s) s$setOffset(rep_len(c(0.25, 0, 1), n)),
  setWeights = function(s) s$setWeights(rep_len(c(3, 1), n)),
  setSigma = function(s) s$setSigma(0.4),
  setPredictor = function(s) s$setPredictor(rev(x[, 3L]), 3L, TRUE),
  setPredictors = function(s) s$setPredictor(x[n:1, ]),
  setControl = function(s) s$setControl(newControl(s)),
  setModel = function(s) s$setModel(newModel(s))
)
calls1 <- c(
  calls,
  list(
    setTestPredictor = function(s) s$setTestPredictor(x.test / 2),
    setTestColumn = function(s) s$setTestPredictor(x.test[5:1, 2L], 2L),
    setTestOffset = function(s) s$setTestOffset(1:5 / 10),
    setTestBoth = function(s) {
      s$setTestPredictorAndOffset(x.test[1:3, ], 1:3 / 10)
    }
  )
)

# What a sampler is, and the draws it goes on to make.
readingOf <- function(sampler) {
  list(
    control = sampler$control,
    data = sampler$data,
    model = sampler$model,
    draws = sampler$run(0L, 2L)
  )
}

for (forests in 1:2) {
  for (name in names(if (forests == 1L) calls1 else calls)) {
    call <- calls1[[name]]
    sampler <- build(forests)
    sampler$storeState()

    # a restored sampler has no engine until a call makes one: made by this
    # call or by one before it, the same
    first <- reloadOf(sampler)
    first$control
    call(first)
    second <- reloadOf(sampler)
    second$getPointer()
    call(second)
    expect_equal(readingOf(first), readingOf(second), info = name)

    # a call on a copy leaves the sampler it was copied from
    before <- list(sampler$control, sampler$data, sampler$model)
    dupe <- sampler$copy()
    call(dupe)
    expect_identical(
      list(sampler$control, sampler$data, sampler$model),
      before,
      info = name
    )
    # and a copy taken after the call holds what the call gave
    call(sampler)
    after <- sampler$copy()
    expect_identical(after$data, sampler$data, info = name)
    expect_identical(after$model, sampler$model, info = name)
    expect_identical(after$control, sampler$control, info = name)
  }
}

# --- a field written by hand is what the next call reads ---

sampler <- build()
control <- sampler$control
control@n.samples <- 3L
sampler$control <- control
expect_equal(dim(sampler$run(0L)$train), c(n, 3L))
control@updateState <- TRUE
sampler$control <- control
sampler$state <- NULL
sampler$setSigma(0.3)
sampler$run(0L, 1L)
expect_false(is.null(sampler$state))

model <- sampler$model
model@tree.prior@power <- 1.25
sampler$model <- model
expect_equal(sampler$model@tree.prior@power, 1.25)
sampler$setModel(sampler$model)
expect_equal(sampler$model@tree.prior@power, 1.25)
expect_error(sampler$model <- 1, "'model' must inherit from dbartsModel")
# a leaf prior edited on the sampler's own model, and not what it resolves to,
# is refused though the model is the sampler's
model@leaf.prior@k <- 5
sampler$model <- model
expect_error(sampler$setModel(sampler$model), "does not resolve")

# --- a refused value leaves the data and the engine as they were ---

sampler <- build()
untouched <- build()
held <- sampler$data
refusals <- list(
  "response contains missing values" = function(v) sampler$setResponse(v(NA)),
  "response contains non-finite values" = function(v) {
    sampler$setResponse(v(-Inf))
  },
  "'offset' contains missing values" = function(v) sampler$setOffset(v(NaN)),
  "'offset' contains non-finite values" = function(v) sampler$setOffset(v(Inf)),
  "too far apart" = function(v) {
    largest <- .Machine$double.xmax
    sampler$setOffset(replace(v(largest), 2L, -largest))
  },
  "'weights' cannot be NA" = function(v) sampler$setWeights(v(NA)),
  "'weights' must all be non-negative" = function(v) sampler$setWeights(v(-1)),
  "'weights' must all be finite" = function(v) sampler$setWeights(v(Inf))
)
for (message in names(refusals)) {
  # wherever in the vector the value is
  for (at in c(1L, n - 2L, n)) {
    values <- function(bad) replace(rep(1, n), at, bad)
    expect_error(refusals[[message]](values), message, info = message)
  }
}
expect_error(sampler$setTestOffset(1:4), "same number of rows")
expect_error(sampler$setTestPredictor(x.test[, 1:2]), "number of columns")
expect_error(sampler$setTestPredictor(x.test[1:4, ]), "no longer match")
expect_error(sampler$setTestPredictor(1:4 / 5, 2L), "must have length")
expect_error(sampler$setTestPredictor(rep(NA_real_, 5L), 2L), "missing values")
expect_identical(sampler$data, held)
expect_equal(sampler$run(0L, 2L), untouched$run(0L, 2L))

# the largest double is a finite value, and whole numbers held as integers and
# TRUE and FALSE are values
allWithin <- dbarts:::allWithin
largest <- .Machine$double.xmax
for (size in 0:9) {
  expect_true(allWithin(rep_len(c(-largest, largest), size), -largest, largest))
  for (at in seq_len(size)) {
    for (bad in c(NA, NaN, Inf, -Inf, 1.5)) {
      expect_false(allWithin(replace(numeric(size), at, bad), 0, 1))
    }
  }
}
expect_true(allWithin(c(0L, 1L), 0, 1))
expect_false(allWithin(c(0L, NA), 0, 1))
expect_true(allWithin(c(TRUE, FALSE), 0, 1))

# --- every spelling of the same response is the same response ---

plain <- build()
plain$setResponse(as.double(seq_len(n)))
for (spelling in list(
  seq_len(n),
  stats::setNames(as.double(seq_len(n)), paste0("row", seq_len(n))),
  stats::ts(as.double(seq_len(n))),
  matrix(as.double(seq_len(n))),
  data.frame(y = as.double(seq_len(n)))
)) {
  spelled <- build()
  spelled$setResponse(spelling)
  expect_equal(spelled$data, plain$data)
}

# --- a data frame's rows are read against the predictors' record, and the
# training values only where a row is missing one ---

frame <- data.frame(y, x, f = factor(rep_len(c("u", "v", "w"), n)))
frame$b[2L] <- NA
framed <- dbarts(
  y ~ a + b + f,
  frame,
  na.action = stats::na.pass,
  n.trees = 8L,
  control = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 3L
  )
)
framed$run(5L, 1L)
rows <- frame[c(1L, 3L), ]
expect_equal(length(framed$predict(rows)), 2L)
rows$b[1L] <- NA
expect_equal(length(framed$predict(rows)), 2L)
rows$a[1L] <- NA
expect_error(framed$predict(rows), "missing values")

# --- an interrupt waits while the engine takes a value and R records it, so it
# never leaves one of them with the new value and the other with the old ---

# for each call of 'name' while 'code' runs, whether it came from inside a
# suspendInterrupts() that holds the engine's call too
heldBack <- function(name, code) {
  options(dbartsHeldBack = logical())
  suppressMessages(trace(
    name,
    tracer = quote(options(
      dbartsHeldBack = c(
        getOption("dbartsHeldBack"),
        any(vapply(
          sys.calls(),
          function(call) {
            identical(call[[1L]], quote(suspendInterrupts)) &&
              any(grepl("^C_dbarts_bartcore_(set|update)", all.names(call)))
          },
          NA
        ))
      )
    )),
    where = asNamespace("dbarts"),
    print = FALSE
  ))
  on.exit({
    suppressMessages(untrace(name, where = asNamespace("dbarts")))
    options(dbartsHeldBack = NULL)
  })
  force(code)
  getOption("dbartsHeldBack")
}
# the function each setter writes its record with
recorders <- c(
  setResponse = "putHeldData",
  setOffset = "putHeldData",
  setWeights = "dataWeights<-",
  setSigma = "recordFixedSigma",
  setPredictor = "putHeldData",
  setPredictors = "putHeldData",
  setControl = "bartcoreSetMoveSettings",
  setModel = "modelWithVarianceDepth",
  setTestPredictor = "putHeldData",
  setTestColumn = "putHeldData",
  setTestOffset = "dataWritten<-",
  setTestBoth = "putHeldData",
  setPartly = "putHeldData",
  setMask = "dataActive<-"
)
calls1$setPartly <- function(s) s$setPredictor(rev(x[, 3L]), 3L, "partial")
calls1$setMask <- function(s) s$setActiveRows(rep_len(c(1, 1, 0), n))
calls1$setControl <- function(s) {
  control <- s$control
  control@levelGibbs <- FALSE
  s$setControl(control)
}
for (name in names(recorders)) {
  sampler <- build()
  held <- heldBack(recorders[[name]], calls1[[name]](sampler))
  expect_true(length(held) > 0L && all(held), info = name)
}
sampler <- build(2L)
held <- heldBack("putBasis", sampler$setForestBasis(2L, factor(rev(z))))
expect_identical(held, TRUE)
held <- heldBack(
  "dataForestWeights<-",
  sampler$setForestWeights(2L, rep_len(c(1, 2), n))
)
expect_identical(held, TRUE)

# --- an interrupt that comes during a loop of short runs stops it ---

interruptAfter <- function(polls) {
  invisible(.Call(
    dbarts:::C_dbarts_bartcore_setMonotoneCountHooks,
    NA_real_,
    FALSE,
    polls
  ))
}
sampler <- build()
finished <- 0L
interruptAfter(3L)
outcome <- tryCatch(
  {
    for (i in 1:10) {
      sampler$run(0L, 1L)
      finished <- i
    }
    "finished"
  },
  interrupt = function(condition) "interrupted",
  finally = interruptAfter(0L)
)
expect_equal(outcome, "interrupted")
expect_equal(finished, 2L)
# the sampler runs on
expect_equal(dim(sampler$run(0L, 2L)$train), c(n, 2L))
