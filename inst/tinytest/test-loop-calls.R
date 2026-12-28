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

build <- function(forests = 1L, updateState = FALSE) {
  control <- dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 4L,
    updateState = updateState,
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

# --- a value that writes to the sampler as it is worked out loses nothing ---

# each call with 'write' run inside the value it is given
inValue <- list(
  setResponse = function(s, write) {
    s$setResponse({
      write(s)
      rev(y)
    })
  },
  setOffset = function(s, write) {
    s$setOffset({
      write(s)
      rep_len(c(0.25, 0, 1), n)
    })
  },
  setWeights = function(s, write) {
    s$setWeights({
      write(s)
      rep_len(c(3, 1), n)
    })
  },
  setMask = function(s, write) {
    s$setActiveRows({
      write(s)
      rep_len(c(1, 1, 0), n)
    })
  },
  setPredictor = function(s, write) {
    value <- function() {
      write(s)
      rev(x[, 3L])
    }
    s$setPredictor(value(), 3L, TRUE)
  },
  setPartly = function(s, write) {
    value <- function() {
      write(s)
      rev(x[, 3L])
    }
    s$setPredictor(value(), 3L, "partial")
  },
  setPredictors = function(s, write) {
    s$setPredictor({
      write(s)
      x[n:1, ]
    })
  },
  setTestPredictor = function(s, write) {
    s$setTestPredictor({
      write(s)
      x.test / 2
    })
  },
  setTestColumn = function(s, write) {
    value <- function() {
      write(s)
      x.test[5:1, 2L]
    }
    s$setTestPredictor(value(), 2L)
  },
  setTestColumnOf = function(s, write) {
    column <- function() {
      write(s)
      2L
    }
    s$setTestPredictor(x.test[5:1, 2L], column())
  },
  setTestOffset = function(s, write) {
    s$setTestOffset({
      write(s)
      1:5 / 10
    })
  },
  setTestBoth = function(s, write) {
    offset <- function() {
      write(s)
      1:3 / 10
    }
    s$setTestPredictorAndOffset(x.test[1:3, ], offset())
  }
)
writes <- list(
  offset = function(s) s$setOffset(rep_len(c(1, 0.5), n)),
  response = function(s) s$setResponse(2 * y),
  weights = function(s) s$setWeights(rep_len(c(1, 1, 2), n)),
  predictor = function(s) s$setPredictor(rev(x[, 1L]), 1L, TRUE)
)
nothing <- function(s) NULL
# a call given the value while it writes against the write and then the call,
# and against its own copy
expectNoneLost <- function(make, call, write, info) {
  within <- make()
  call(within, write)
  first <- make()
  write(first)
  call(first, nothing)
  dupe <- within$copy()
  expect_equal(within$data, first$data, info = info)
  draws <- within$run(0L, 2L)
  expect_equal(draws, first$run(0L, 2L), info = info)
  expect_equal(draws$train, dupe$run(0L, 2L)$train, info = info)
}
for (name in names(inValue)) {
  for (write in names(writes)) {
    info <- paste(write, "in", name)
    expectNoneLost(build, inValue[[name]], writes[[write]], info)
  }
}
censored <- function() {
  sampler <- dbarts(
    x,
    cbind(exp(y), rep_len(c(1, 0, 1), n)),
    family = "aft",
    n.trees = 8L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = FALSE,
      seed = 11L
    )
  )
  sampler$run(5L, 1L)
  sampler
}
setStatus <- function(s, write) {
  status <- function() {
    write(s)
    rep_len(c(1, 1, 0), n)
  }
  s$setResponse(y + 0.1, status = status())
}
for (write in c("offset", "predictor")) {
  expectNoneLost(
    censored,
    setStatus,
    writes[[write]],
    paste(write, "in status")
  )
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

fieldsOf <- function(sampler) {
  held <- as.environment(sampler)
  list(held$dataHeld, held$modelHeld, held$control, held$state)
}
# What is wrong with how 'call' holds interrupts on 'sampler', NULL where
# nothing is: the engine is called while they are held, and all that R records,
# the stored state among it, is written then too, none of it before they are
# held or after they are let go. The stored state is left a run behind the
# chain first, so that a call which stores it changes it.
faultsOfHold <- function(sampler, call) {
  sampler$storeState()
  sampler$run(0L, 1L, updateState = FALSE)
  atStart <- NULL
  atEnd <- NULL
  callsEngine <- FALSE
  started <- function() {
    if (is.null(atStart)) {
      atStart <<- fieldsOf(sampler)
    }
    for (frame in sys.calls()) {
      if (identical(frame[[1L]], quote(holdInterrupts))) {
        # the entry points that write, and the functions that call them
        entries <- grepl(
          paste0(
            "^(C_dbarts_bartcore_(set|update|install)|installStateOnto|",
            "writeLeafPrior|installForestDepth|bartcoreSetMoveSettings)"
          ),
          all.names(frame)
        )
        callsEngine <<- callsEngine || any(entries)
      }
    }
  }
  ended <- function() atEnd <<- fieldsOf(sampler)
  namespace <- asNamespace("dbarts")
  suppressMessages(trace(
    "holdInterrupts",
    tracer = as.call(list(started)),
    exit = as.call(list(ended)),
    where = namespace,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace("holdInterrupts", where = namespace)))
  before <- fieldsOf(sampler)
  call(sampler)
  if (is.null(atStart)) {
    return("interrupts not held")
  }
  c(
    if (!callsEngine) "engine called outside",
    if (!identical(before, atStart)) "recorded before",
    if (identical(atStart, atEnd)) "nothing recorded",
    if (!identical(atEnd, fieldsOf(sampler))) "recorded after"
  )
}

onOne <- c(
  calls1[names(calls1) != "setSigma"],
  list(
    setPartly = function(s) s$setPredictor(rev(x[, 3L]), 3L, "partial"),
    setCutsToo = function(s) {
      s$setPredictor(rev(x[, 3L]), 3L, TRUE, updateCutPoints = "position")
    },
    setMask = function(s) s$setActiveRows(rep_len(c(1, 1, 0), n)),
    setScaleOfResponse = function(s) s$setResponse(3 * y, updateScale = TRUE),
    setScaleOfOffset = function(s) s$setOffset(y / 2, updateScale = TRUE),
    setScaleOfWeights = function(s) {
      s$setWeights(rep_len(c(3, 1, 0), n), updateScale = TRUE)
    },
    setScaleOfMask = function(s) {
      s$setActiveRows(as.numeric(y < 1), updateScale = TRUE)
    },
    setMoves = function(s) {
      control <- s$control
      control@levelGibbs <- FALSE
      s$setControl(control)
    },
    setData = function(s) s$setData(dbartsData(x[n:1, ], rev(y))),
    setCutPoints = function(s) s$setCutPoints(c(0.25, 0.5, 0.75), 1L),
    setLeafPrior = function(s) s$setLeafPrior(normal(k = 3)),
    setTreePrior = function(s) s$setTreePrior(power = 1.5),
    setForestSd = function(s) s$setForest(sd = 0.5),
    setForestDepth = function(s) s$setForest(base = 0.5),
    setJointly = function(s) {
      updatePredictorPerObservationJointly(list(s, build()), rev(x[, 3L]), "c")
    }
  )
)
onTwo <- list(
  setModel = calls$setModel,
  setBasis = function(s) s$setForestBasis(2L, factor(rev(z))),
  setBasisWeights = function(s) s$setForestWeights(2L, rep_len(c(1, 2), n)),
  setLeafPrior = function(s) s$setLeafPrior(normal(k = 3)),
  setTreePrior = function(s) s$setTreePrior(power = 1.5),
  setForestSd = function(s) s$setForest(2L, sd = 0.5),
  setForestAmplitude = function(s) s$setForest(2L, amplitude = fixed())
)
counted <- function(family, counts) {
  sampler <- dbarts(
    x,
    counts,
    x.test,
    family = family,
    n.trees = 8L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = updateState,
      seed = 11L
    )
  )
  sampler$run(5L, 1L)
  sampler
}
counts <- unname(cbind(z, 1 - z, 1))
onCounts <- list(
  setCounts = function(s) s$setResponse(counts[, c(2L, 3L, 1L)]),
  setCategoryOffset = function(s) s$setCategoryOffset(counts / 5),
  setCategoryTestOffset = function(s) {
    s$setCategoryTestOffset(counts[1:5, ] / 5)
  }
)
for (updateState in c(FALSE, TRUE)) {
  for (name in names(onOne)) {
    expect_null(
      faultsOfHold(build(updateState = updateState), onOne[[name]]),
      info = paste(name, updateState)
    )
  }
  # a set sigma is in R's record where the sampler holds it fixed
  fixedSigma <- dbarts(
    x,
    y,
    family = gaussian(sigma = fixed(0.5)),
    n.trees = 8L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = updateState
    )
  )
  expect_null(faultsOfHold(fixedSigma, calls$setSigma))
  # a drawn sigma is in the stored state alone
  if (updateState) {
    expect_null(faultsOfHold(build(updateState = updateState), calls$setSigma))
  }
  for (name in names(onTwo)) {
    expect_null(
      faultsOfHold(build(2L, updateState), onTwo[[name]]),
      info = paste(name, updateState)
    )
  }

  # a state taken back, and another sampler's trees taken
  sampler <- build(updateState = updateState)
  sampler$storeState()
  earlier <- sampler$state
  sampler$run(0L, 1L)
  sampler$storeState()
  expect_null(faultsOfHold(sampler, function(s) s$setState(earlier)))
  donor <- build(updateState = updateState)
  donor$run(0L, 3L)
  expect_null(faultsOfHold(
    build(updateState = updateState),
    function(s) s$installTrees(donor, forceUpdate = TRUE)
  ))

  heteroscedastic <- dbarts(
    x,
    y,
    variance = varianceForest(n.trees = 3L),
    n.trees = 8L,
    control = dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      updateState = updateState
    )
  )
  expect_null(faultsOfHold(
    heteroscedastic,
    function(s) s$setVarianceForest(base = 0.5)
  ))

  for (name in names(onCounts)) {
    expect_null(
      faultsOfHold(counted("multinomial", counts), onCounts[[name]]),
      info = paste(name, updateState)
    )
  }
  expect_null(faultsOfHold(
    counted("binomial", counts[, 1:2] + 1),
    function(s) s$setResponse(counts[, 2:1] + 1)
  ))
}

# and what holds them does: they are let go again after, and an error raised
# while they are held shows its words and no call
frames <- function() sys.calls()
inside <- dbarts:::holdInterrupts(frames())
expect_true(any(vapply(
  inside,
  function(call) identical(call[[1L]], quote(suspendInterrupts)),
  NA
)))
caught <- tryCatch(dbarts:::holdInterrupts(stop("words")), error = identity)
expect_equal(conditionMessage(caught), "words")
expect_null(conditionCall(caught))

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
