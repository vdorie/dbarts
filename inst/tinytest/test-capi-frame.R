# The data a sampler shows are a current view of its response and its offsets,
# whichever setter changed them. Every shape the flat C API's setters of the
# response and the training rows' offset take is set through them, from the
# compiled consumer, and compared with a twin set through R with the same
# values: what s$data and its model frame hold, and what a copy and a reload go
# on to draw. The test rows' offset is compared so on one shape.

source(
  system.file("common", "capiConsumer.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

consumer <- compileCapiConsumer("capiFrame", "the C API consumer")
if (!is.null(consumer$skip)) {
  exit_file(consumer$skip)
}
CALL <- consumer$CALL

set.seed(1105)
n <- 60L
d <- data.frame(a = rnorm(n), b = rnorm(n), z = rep(0:1, n / 2L))
d$y <- d$a + rnorm(n)
d$event <- as.integer(d$y > 0)
d$side <- factor(ifelse(d$y > 0, "yes", "no"))
d$count <- rpois(n, 3)
d$grade <- factor(
  cut(d$y, quantile(d$y, 0:3 / 3), include.lowest = TRUE),
  labels = c("low", "mid", "high"),
  ordered = TRUE
)
d$time <- exp(d$y)
d$period <- rep(1:3, n / 3L)
d$wins <- rbinom(n, 5L, 0.4)
d$w <- rep(1:2, n / 2L)
x <- as.matrix(d[c("a", "b")])

make <- function(..., n.chains = 2L, updateState = FALSE) {
  dbarts(
    ...,
    control = dbartsControl(
      n.chains = n.chains,
      n.threads = 1L,
      updateState = updateState,
      seed = 3L
    ),
    n.trees = 6L
  )
}
hasSurvival <- requireNamespace("survival", quietly = TRUE)
makers <- list(
  gaussian = function() make(y ~ a + b, d, offset = z / 10),
  weighted = function() make(y ~ a + poly(b, 2), d, weights = w),
  matrix = function() make(x, d$y),
  student = function() make(y ~ a + b, d, family = "student"),
  variance = function() {
    make(y ~ a + b, d, variance = varianceForest(n.trees = 3L))
  },
  linear = function() make(y ~ a + b, d, leaf.prior = linear(columns = 1L)),
  forests = function() {
    make(y ~ a + b, d, forests = list(forest(), forest(basis = ~ factor(z))))
  },
  probit = function() make(event ~ a + b, d, family = "probit"),
  factor = function() make(side ~ a + b, d),
  logistic = function() make(event ~ a + b, d, family = "logistic"),
  binomial = function() {
    make(cbind(wins, 5 - wins) ~ a + b, d, family = "binomial")
  },
  ordinal = function() make(grade ~ a + b, d, family = "ordinal"),
  nbinom = function() make(count ~ a + b, d, family = "nbinom")
)
if (hasSurvival) {
  makers$aft <- function() make(survival::Surv(time, event) ~ a + b, d)
  makers$hazard <- function() {
    make(survival::Surv(period, event) ~ a + b, d, family = "hazard")
  }
}
hasScale <- setdiff(
  names(makers),
  c("forests", "probit", "factor", "logistic", "binomial", "ordinal", "hazard")
)

# one set on each of a pair, the first through the header, which counts an
# ordinal's categories from 0, the second through R
setBoth <- function(pair, shape, column, value, updateScale) {
  if (column == "response") {
    flat <- if (shape == "ordinal") value - 1 else value
    status <- CALL(
      "capi_set_response",
      pair$flat$getPointer(),
      flat,
      updateScale
    )
    pair$r$setResponse(value, updateScale = updateScale)
  } else {
    status <- CALL(
      "capi_set_offset",
      pair$flat$getPointer(),
      value,
      updateScale
    )
    pair$r$setOffset(value, updateScale = updateScale)
  }
  status
}
pairOf <- function(shape) {
  pair <- list(flat = makers[[shape]](), r = makers[[shape]]())
  for (sampler in pair) {
    invisible(sampler$run(2L, 1L))
  }
  pair
}
drawsOf <- function(sampler) sampler$run(0L, 2L)[c("train", "sigma")]
frameOf <- function(sampler) {
  tryCatch(model.frame(sampler$data), error = conditionMessage)
}
expectSameData <- function(pair, info) {
  expect_true(identical(pair$flat$data, pair$r$data), info = info)
  # the terms of each keep the functions they call in an environment of their own
  expect_equal(
    frameOf(pair$flat),
    frameOf(pair$r),
    tolerance = 0,
    info = info
  )
}

checkShape <- function(shape) {
  pair <- pairOf(shape)
  start <- dbarts:::dataResponse(pair$r$data)
  rows <- length(start)
  values <- switch(
    shape,
    probit = ,
    factor = ,
    logistic = ,
    hazard = ,
    ordinal = list(rev(start), c(start[-1L], start[1L])),
    nbinom = list(rev(start) + 2, start + 1),
    list(rev(start) * 1.5 + 0.5, start - 2)
  )
  values <- lapply(values, as.double)
  offsets <- list(seq(-0.4, 0.4, length.out = rows), rep(0.2, rows), NULL)
  scales <- shape %in% hasScale
  info <- function(what) paste(shape, what)

  # a stored state alone, then a save: nothing has read the data between
  if (shape == "binomial") {
    expect_identical(
      CALL("capi_set_response", pair$flat$getPointer(), start, FALSE),
      -1L
    )
    expect_true(grepl("count pair", CALL("capi_last_message")))
  } else {
    setBoth(pair, shape, "response", values[[1L]], FALSE)
  }
  setBoth(pair, shape, "offset", offsets[[1L]], scales)
  for (sampler in pair) {
    sampler$storeState()
  }
  loaded <- lapply(pair, reloadOf)
  expectSameData(loaded, info("reload"))
  expect_identical(
    drawsOf(loaded$flat),
    drawsOf(loaded$r),
    info = info("reload draws")
  )

  # a second set, the response's after the first was taken, read by a copy
  # with no store before it
  if (shape != "binomial") {
    status <- setBoth(pair, shape, "response", values[[2L]], scales)
    expect_identical(status, 0L, info = info("status"))
  }
  setBoth(pair, shape, "offset", offsets[[2L]], FALSE)
  copies <- lapply(pair, function(sampler) sampler$copy())
  expectSameData(copies, info("copy"))
  expect_identical(
    drawsOf(copies$flat),
    drawsOf(copies$r),
    info = info("copy draws")
  )

  # read off the data themselves, once per change, and the offset removed
  expectSameData(pair, info("data"))
  for (value in offsets) {
    setBoth(pair, shape, "offset", value, FALSE)
    expectSameData(pair, info("offset"))
  }
  expect_null(model.offset(model.frame(pair$flat$data)), info = info("none"))
  expect_identical(drawsOf(pair$flat), drawsOf(pair$r), info = info("live"))
  "checked"
}
for (shape in names(makers)) {
  expect_identical(
    tryCatch(checkShape(shape), error = conditionMessage),
    "checked",
    info = shape
  )
}

# an ordinal response shows its categories counted from 1, as R counts them
pair <- pairOf("ordinal")
setBoth(pair, "ordinal", "response", rev(as.double(d$grade)), FALSE)
expect_identical(
  dbarts:::dataResponse(pair$flat$data),
  rev(as.double(d$grade))
)

# the recorded range follows updateScale: a set that holds the scale leaves the
# record, and one that takes it again moves it, as either setter's R twin
for (shape in c("gaussian", "nbinom")) {
  for (column in c("response", "offset")) {
    pair <- pairOf(shape)
    value <- if (column == "response") {
      as.double(dbarts:::dataResponse(pair$r$data) * 2 + 1)
    } else {
      seq(0.1, 0.9, length.out = n)
    }
    range <- dbarts:::dataResponseRange(pair$flat$data)
    setBoth(pair, shape, column, value, FALSE)
    expect_identical(
      dbarts:::dataResponseRange(pair$flat$data),
      range,
      info = paste(shape, column)
    )
    setBoth(pair, shape, column, value, TRUE)
    moved <- dbarts:::dataResponseRange(pair$flat$data)
    expect_false(identical(moved, range), info = paste(shape, column))
    expect_identical(
      moved,
      dbarts:::dataResponseRange(pair$r$data),
      info = paste(shape, column)
    )
    # a later set that holds the scale does not lose one that moved it
    setBoth(pair, shape, column, value + 3, TRUE)
    setBoth(pair, shape, column, value, FALSE)
    expectSameData(pair, paste(shape, column, "held after"))
  }
}

# a set of the offset through the header moves the training rows' alone, as
# $setOffset does, and a copy's test draws are the sampler's
sampler <- make(x, d$y, x, offset = d$z / 10, offset.test = offset)
CALL(
  "capi_set_offset",
  sampler$getPointer(),
  seq(-0.4, 0.4, length.out = n),
  FALSE
)
expect_identical(sampler$data@offset.test, d$z / 10)
expect_identical(sampler$copy()$run(0L, 2L)$test, sampler$run(0L, 2L)$test)

# and a set of the test rows' moves theirs alone, and shows as $setTestOffset's
# does: in the data, a copy, a reload and after each R setter that reads or
# writes the test set
testDraws <- function(sampler) sampler$run(0L, 2L)[c("train", "test", "sigma")]
setTestBoth <- function(pair, value) {
  status <- CALL("capi_set_test_offset", pair$flat$getPointer(), value)
  pair$r$setTestOffset(value)
  status
}
testPair <- function(...) {
  pair <- lapply(c(flat = 1L, r = 2L), function(i) {
    make(x, d$y, x[1:7, ], ...)
  })
  for (sampler in pair) {
    invisible(sampler$run(2L, 1L))
  }
  pair
}
testOffsets <- list(seq(-0.3, 0.3, length.out = 7L), rep(0.2, 7L), NULL)
after <- list(
  copy = function(s) s$copy(),
  reload = function(s) {
    s$storeState()
    reloadOf(s)
  },
  offset = function(s) {
    s$setOffset(d$z / 5, updateScale = FALSE)
    s
  },
  response = function(s) {
    s$setResponse(rev(d$y), updateScale = FALSE)
    s
  },
  testColumn = function(s) {
    s$setTestPredictor(x[11:17, "a"], column = "a")
    s
  },
  testRows = function(s) {
    s$setTestPredictor(x[11:17, ])
    s
  },
  noTest = function(s) {
    s$setTestPredictor(NULL)
    s
  },
  data = function(s) {
    s$setData(dbartsData(x / 2, d$y, x[1:4, ], offset.test = 0.1))
    s
  },
  own = function(s) {
    s$setData(s$data)
    s
  }
)
for (door in names(after)) {
  for (value in testOffsets) {
    pair <- testPair(offset.test = 0.4)
    info <- paste(door, if (is.null(value)) "none" else value[1L])
    expect_identical(setTestBoth(pair, value), 0L, info = info)
    then <- lapply(pair, after[[door]])
    expectSameData(then, info)
    expect_identical(testDraws(then$flat), testDraws(then$r), info = info)
  }
}
# read off the data once per change, and refused where R refuses it
pair <- testPair()
testOwed <- function() {
  .Call(dbarts:::C_dbarts_bartcore_flatSets, pair$flat$getPointer())
}
for (value in testOffsets) {
  setTestBoth(pair, value)
  expect_identical(testOwed(), list(offset.test = value))
  expectSameData(pair, "test offset")
  expect_null(testOwed())
}
# a test offset the C side has set is no longer the training rows', the same
# values included, and is not said to be left behind by a set of theirs; one it
# has not set is, by a set that changes the training offset as it then is. The
# answer is the same whether or not the data were read in between
start <- d$z / 10
linked <- function() {
  dbarts(
    x,
    d$y,
    x,
    offset = start,
    offset.test = offset,
    n.trees = 6L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L)
  )
}
leavesBehind <- function(sampler, value) {
  dbarts:::bartcoreSamplerSetOffset(sampler, value, FALSE)$leftBehind
}
moved <- as.double(d$z)
for (read in c(FALSE, TRUE)) {
  for (value in list(moved, start, NULL)) {
    sampler <- linked()
    CALL("capi_set_test_offset", sampler$getPointer(), value)
    if (read) {
      invisible(sampler$data)
    }
    expect_false(leavesBehind(sampler, d$z / 5), info = read)
    expect_identical(sampler$data@offset.test, value, info = read)
  }
  for (case in list(
    list(value = moved, behind = FALSE),
    list(value = start, behind = TRUE)
  )) {
    sampler <- linked()
    CALL("capi_set_offset", sampler$getPointer(), moved, FALSE)
    if (read) {
      invisible(sampler$data)
    }
    expect_identical(
      leavesBehind(sampler, case$value),
      case$behind,
      info = read
    )
    expect_identical(sampler$data@offset.test, start, info = read)
  }
}
# data that bring a linked test offset of their own keep that record
sampler <- linked()
CALL("capi_set_test_offset", sampler$getPointer(), moved)
sampler$setData(dbartsData(x, d$y, x, offset = start, offset.test = offset))
expect_true(leavesBehind(sampler, moved))
# at() test rows, which are the training rows, follow a set of the training
# offset through the header as they follow $setOffset, until the header gives
# them an offset of their own
atRows <- function() {
  s <- make(x, d$y, at(a = 0), offset = start)
  invisible(s$run(2L, 1L))
  s
}
for (read in c(FALSE, TRUE)) {
  for (own in list(NULL, list(NULL), list(start))) {
    pair <- list(flat = atRows(), r = atRows())
    CALL("capi_set_offset", pair$flat$getPointer(), moved, FALSE)
    pair$r$setOffset(moved, updateScale = FALSE)
    if (read) {
      expect_identical(pair$flat$data@offset.test, moved)
    }
    if (!is.null(own)) {
      setTestBoth(pair, own[[1L]])
      CALL("capi_set_offset", pair$flat$getPointer(), NULL, FALSE)
      pair$r$setOffset(NULL, updateScale = FALSE)
    }
    expect_identical(testDraws(pair$flat), testDraws(pair$r), info = read)
    expectSameData(pair, "at() rows")
    expect_identical(
      pair$flat$data@offset.test,
      if (is.null(own)) moved else own[[1L]],
      info = read
    )
  }
}
# one set through the header, and not read since, stays theirs when the
# predictors change
for (own in list(NULL, start)) {
  pair <- list(flat = atRows(), r = atRows())
  setTestBoth(pair, own)
  for (s in pair) {
    s$setPredictor(rev(d$a), 1L, forceUpdate = TRUE)
  }
  expect_identical(testDraws(pair$flat), testDraws(pair$r))
  expect_identical(pair$flat$data@offset.test, own)
}
rm(testDraws, setTestBoth, testPair, testOffsets, after, door, value, info)
rm(then, testOwed, start, linked, leavesBehind, moved, read, case, atRows, own)

# a multinomial sampler has no response or offset this API sets
multinomial <- make(x, d$grade, family = "multinomial")
before <- multinomial$data
expect_identical(
  CALL("capi_set_response", multinomial$getPointer(), as.double(d$y), FALSE),
  -1L
)
expect_identical(
  CALL("capi_set_offset", multinomial$getPointer(), as.double(d$y), FALSE),
  -1L
)
expect_identical(
  CALL("capi_set_test_offset", multinomial$getPointer(), NULL),
  -1L
)
expect_identical(multinomial$data, before)
rm(multinomial, before)

# sets from both sides in either order leave the last, and the R setters that
# write other columns, predictors they leave pending among them, lose none; a
# column the frame did not have is added when it is first copied in, so only
# the places of the offset, the weights and the mask differ
value <- as.double(rev(d$y) * 1.5)
offset <- seq(-0.4, 0.4, length.out = n)
between <- list(
  response = function(s) s$setResponse(value / 2, updateScale = FALSE),
  offset = function(s) s$setOffset(NULL),
  scale = function(s) s$setOffset(offset / 2, updateScale = TRUE),
  weights = function(s) s$setWeights(rep(c(1, 0.5), n / 2L)),
  mask = function(s) s$setActiveRows(rep(c(1, 1, 0), n / 3L)),
  predictor = function(s) s$setPredictor(x[, "a"] / 2, column = "a"),
  predictors = function(s) {
    s$setPredictor(x[rev(seq_len(n)), ], forceUpdate = TRUE)
  },
  sigma = function(s) s$setSigma(0.8),
  data = function(s) s$setData(dbartsData(x / 2, d$y, offset = offset)),
  own = function(s) s$setData(s$data),
  # NULL for the new rows' offset, or the runs below would say they have none
  test = function(s) {
    s$setTestPredictor(x[1:5, ])
    s$setTestOffset(NULL)
  }
)
for (door in names(between)) {
  pair <- pairOf("matrix")
  setBoth(pair, "matrix", "response", value, TRUE)
  setBoth(pair, "matrix", "offset", offset, FALSE)
  for (sampler in pair) {
    between[[door]](sampler)
  }
  for (sampler in pair) {
    sampler$storeState()
  }
  loaded <- lapply(pair, reloadOf)
  for (samplers in list(loaded, pair)) {
    frames <- lapply(samplers, function(s) {
      lapply(model.frame(s$data), identity)
    })
    expect_identical(sort(names(frames$flat)), sort(names(frames$r)))
    expect_true(
      identical(frames$flat[names(frames$r)], frames$r),
      info = door
    )
    expect_identical(
      dbarts:::dataResponseRange(samplers$flat$data),
      dbarts:::dataResponseRange(samplers$r$data),
      info = door
    )
  }
  expect_identical(drawsOf(loaded$flat), drawsOf(loaded$r), info = door)
  expect_identical(drawsOf(pair$flat), drawsOf(pair$r), info = door)
}
rm(between, door)

# nor does an R setter lose one where the value it is given is worked out from
# the sampler's data, which are read while the setter runs
fromData <- list(
  offset = function(s) s$setOffset(dbarts:::dataResponse(s$data) / 10),
  weights = function(s) s$setWeights(1 + (dbarts:::dataResponse(s$data) > 0)),
  predictor = function(s) {
    s$setPredictor(dbarts:::dataPredictors(s$data)[, "a"] / 2, column = "a")
  },
  predictors = function(s) {
    s$setPredictor(dbarts:::dataPredictors(s$data) / 2, forceUpdate = TRUE)
  },
  partial = function(s) {
    s$setPredictor(dbarts:::dataPredictors(s$data)[, "a"] / 2, "a", "partial")
  },
  testColumn = function(s) {
    s$setTestPredictor(s$data@x.test[, "a"] / 2, column = "a")
  },
  testRows = function(s) s$setTestPredictor(s$data@x.test / 2)
)
for (door in names(fromData)) {
  sampler <- make(x, d$y, x[1:7, ])
  invisible(sampler$run(2L, 1L))
  CALL("capi_set_response", sampler$getPointer(), value, FALSE)
  fromData[[door]](sampler)
  expect_identical(dbarts:::dataResponse(sampler$data), value, info = door)
  dupe <- sampler$copy()
  expect_equal(drawsOf(dupe), drawsOf(sampler), info = door)
}
rm(fromData, door, dupe)

# the values are copied in once per change: a read takes them, and the next has
# nothing to take until another set
pair <- pairOf("matrix")
owedOf <- function() {
  .Call(dbarts:::C_dbarts_bartcore_flatSets, pair$flat$getPointer())
}
expect_null(owedOf())
for (i in 1:2) {
  setBoth(pair, "matrix", "response", value / i, TRUE)
  setBoth(pair, "matrix", "offset", NULL, FALSE)
  expect_identical(
    owedOf(),
    list(response = value / i, offset = NULL)
  )
  expectSameData(pair, "once")
  expect_null(owedOf())
}
CALL("capi_set_offset", pair$flat$getPointer(), offset, FALSE)
pair$flat$storeState()
expect_null(owedOf())

# an error, or an interrupt, at any step of the copy leaves it to the next read
stopAt <- function(name, code) {
  namespace <- asNamespace("dbarts")
  suppressMessages(trace(
    name,
    tracer = quote(stop("stopped here")),
    where = namespace,
    print = FALSE
  ))
  on.exit(suppressMessages(untrace(name, where = namespace)))
  code
}
for (step in c("putHeldData", "recordResponseRange")) {
  pair <- pairOf("matrix")
  setBoth(pair, "matrix", "response", value, TRUE)
  setBoth(pair, "matrix", "offset", offset, TRUE)
  expect_error(stopAt(step, pair$flat$data), "stopped here", info = step)
  expectSameData(pair, step)
}

# nor does a setter that stops part way through its record lose them
sampler <- dbarts(
  y ~ a + b,
  d,
  forests = list(forest(), forest(basis = ~z)),
  control = dbartsControl(n.chains = 1L, n.threads = 1L, updateState = FALSE),
  n.trees = 6L
)
CALL("capi_set_response", sampler$getPointer(), value, FALSE)
expect_error(
  stopAt(
    "dataBasisScale",
    sampler$setForestBasis(2L, d$z * 2 - 0.5, updateBasisScale = TRUE)
  ),
  "stopped here"
)
expect_identical(dbarts:::dataResponse(sampler$data), value)

# a set that asks for the scale where the rows in hold one value keeps the
# scale, which the header's status says, and shows as any other does
pair <- pairOf("matrix")
few <- seq_len(n) <= 3L
for (sampler in pair) {
  sampler$setActiveRows(as.numeric(few))
}
for (column in c("response", "offset")) {
  kept <- if (column == "response") {
    ifelse(few, 2, value)
  } else {
    ifelse(few, 1, offset)
  }
  expect_identical(
    suppressWarnings(setBoth(pair, "matrix", column, kept, TRUE)),
    1L,
    info = column
  )
  expectSameData(pair, paste(column, "scale kept"))
}

# storing the state leaves predictors an R setter has pending as they are, a
# column of a matrix or a whole matrix on a formula's columns
turned <- x[rev(seq_len(n)), ]
for (shape in c("matrix", "gaussian")) {
  pair <- pairOf(shape)
  for (sampler in pair) {
    if (shape == "matrix") {
      sampler$setPredictor(turned[, "a"], column = "a", forceUpdate = TRUE)
    } else {
      sampler$setPredictor(turned, forceUpdate = TRUE)
    }
  }
  setBoth(pair, shape, "response", value, FALSE)
  pair$flat$storeState()
  expect_false(is.null(pair$flat$dataHeld@pending), info = shape)
  expectSameData(pair, paste(shape, "pending"))
}

# the state a sampler captures at its first read goes with the data of then
sampler <- make(x, d$y, updateState = TRUE)
CALL("capi_set_response", sampler$getPointer(), value, TRUE)
invisible(sampler$state)
expect_identical(dbarts:::dataResponse(reloadOf(sampler)$data), value)

# a save that stores no state after the set keeps the data the state goes with
sampler <- makers$matrix()
sampler$storeState()
CALL("capi_set_response", sampler$getPointer(), value, FALSE)
stale <- reloadOf(sampler)
expect_identical(dbarts:::dataResponse(stale$data), d$y)
expect_identical(dbarts:::dataResponse(sampler$data), value)

# a sampler whose engine is gone has nothing left to show: it reads as last
# read or stored, and goes on from there as a reload does
pair <- list(flat = makers$matrix(), r = makers$matrix())
for (sampler in pair) {
  sampler$storeState()
}
CALL("capi_set_response", pair$flat$getPointer(), value, TRUE)
CALL("capi_destroy", pair$flat$pointer)
expectSameData(pair, "destroyed")
expect_identical(drawsOf(pair$flat), drawsOf(reloadOf(pair$r)))

# read from inside a run, where no set is taken: the values the run is on, and
# the read moves no draw; a closure run takes one chain
pair <- list(
  flat = make(x, d$y, n.chains = 1L),
  r = make(x, d$y, n.chains = 1L)
)
setBoth(pair, "matrix", "response", value, FALSE)
seen <- NULL
runWith <- function(sampler, closure) {
  .Call(
    dbarts:::C_dbarts_bartcore_runWithCallback,
    sampler$getPointer(),
    0L,
    2L,
    list(),
    closure,
    environment()
  )
}
runWith(pair$flat, function(i) {
  answer <- tryCatch(
    CALL("capi_set_response", pair$flat$pointer, value / 2, FALSE),
    error = conditionMessage
  )
  seen <<- c(
    seen,
    grepl("called during this sampler's run", answer) &&
      identical(dbarts:::dataResponse(pair$flat$data), value)
  )
  NULL
})
runWith(pair$r, function(i) NULL)
expect_identical(seen, c(TRUE, TRUE))
expectSameData(pair, "in a run")
expect_identical(drawsOf(pair$flat), drawsOf(pair$r))

# a set made from a sweep hook is refused and shows nowhere
for (entry in c("setResponse", "setOffset", "setTestOffset")) {
  pair <- pairOf("matrix")
  ptr <- pair$flat$getPointer()
  index <- match(
    paste0("dbarts_sampler_", entry),
    CALL("capi_entry_names")$in.run
  )
  CALL("capi_set_in_run", ptr, index - 1L, 1L)
  expect_identical(CALL("capi_run_plain", ptr, 0L, 2L), 0L)
  expect_identical(CALL("capi_in_run_answer"), -2L)
  CALL("capi_set_in_run", ptr, 0L, 0L)
  expectSameData(pair, entry)
}

# the offsets a sweep hook gives its chains are theirs alone: the data show the
# sampler-wide one, before and after a set of it
pair <- pairOf("matrix")
setBoth(pair, "matrix", "offset", offset, FALSE)
ptr <- pair$flat$getPointer()
CALL("capi_gibbs_reset", ptr, FALSE, -1L, -1L, 1L)
CALL("capi_set_gibbs_hooks", ptr, 2L)
invisible(CALL("capi_gibbs_run", ptr, 3L, FALSE))
expectSameData(pair, "chain offsets")
setBoth(pair, "matrix", "response", value, FALSE)
invisible(CALL("capi_gibbs_run", ptr, 3L, FALSE))
expectSameData(pair, "chain offsets, response set")
setBoth(pair, "matrix", "offset", NULL, FALSE)
invisible(CALL("capi_gibbs_run", ptr, 3L, FALSE))
expectSameData(pair, "chain offsets, none sampler-wide")
CALL("capi_set_gibbs_hooks", ptr, 0L)

# while at() test rows have, in each chain's draws, the offset the hook gave that
# chain: rows equal to the training rows have the same fits
sampler <- make(x, d$y, at(b = b), offset = offset, n.chains = 2L)
ptr <- sampler$getPointer()
CALL("capi_gibbs_reset", ptr, FALSE, -1L, -1L, 1L)
CALL("capi_set_gibbs_hooks", ptr, 2L)
draws <- sampler$run(0L, 4L)
expect_equal(as.vector(draws$test), as.vector(draws$train), tolerance = 1e-12)
CALL("capi_set_gibbs_hooks", ptr, 0L)

# a sigma the sampler holds fixed is part of its model: one set through the
# header is kept, as $setSigma's is, by a copy, by a state stored after it, by
# the sampler's own model given back to it, read before a change or not, and by
# the setters that rewrite the model
makeFixed <- function(..., n.chains = 1L, updateState = FALSE) {
  make(
    x,
    d$y,
    family = gaussian(sigma = fixed(1)),
    ...,
    n.chains = n.chains,
    updateState = updateState
  )
}
setFlatSigma <- function(sampler, sigma) {
  CALL("capi_set_sigma", sampler$getPointer(), sigma)
}
fixedSigmaOf <- function(sampler) sqrt(sampler$model@resid.prior@value)
setSigmas <- list(flat = setFlatSigma, r = function(s, sigma) s$setSigma(sigma))
routes <- list(
  copy = function(s) s$copy(),
  shallow = function(s) s$copy(shallow = TRUE),
  reload = function(s) {
    s$storeState()
    reloadOf(s)
  },
  model = function(s) {
    s$setModel(s$model)
    s
  },
  held = function(s) {
    m <- s$model
    m@tree.prior@power <- 3
    s$setModel(m)
    s
  },
  treePrior = function(s) {
    s$setTreePrior(power = 3)
    s$copy()
  },
  # the last set wins, whichever side it came from
  twice = function(s) {
    setFlatSigma(s, 3)
    setFlatSigma(s, 2.5)
    s$copy()
  },
  later = function(s) {
    s$setSigma(1.5)
    s$storeState()
    reloadOf(s)
  },
  # nor does a setter that rewrites the model between lose it
  leaf = function(s) {
    s$setLeafPrior(normal(k = 3))
    s$copy()
  },
  data = function(s) {
    s$setResponse(rev(d$y), updateScale = FALSE)
    s$data
    s$copy()
  }
)
for (route in names(routes)) {
  pair <- lapply(setSigmas, function(set) {
    sampler <- makeFixed()
    invisible(sampler$run(2L, 1L))
    sampler$storeState()
    set(sampler, 2)
    routes[[route]](sampler)
  })
  expected <- switch(route, twice = 2.5, later = 1.5, 2)
  for (sampler in pair) {
    expect_equal(fixedSigmaOf(sampler), expected, info = route)
    expect_equal(sampler$getSigmas(), expected, info = route)
  }
  expect_identical(drawsOf(pair$flat), drawsOf(pair$r), info = route)
}

# a model read before the set states its own value, as it does after $setSigma
sampler <- makeFixed()
own <- sampler$model
setFlatSigma(sampler, 2)
sampler$setModel(own)
expect_identical(sampler$getSigmas(), 1)
expect_identical(sampler$copy()$getSigmas(), 1)

# a set made while $setModel's model is worked out is replaced by the model,
# as one made before the call is
for (readFirst in c(TRUE, FALSE)) {
  sampler <- makeFixed()
  own <- sampler$model
  sampler$setModel({
    if (!readFirst) {
      own@tree.prior@power <- 3
    }
    setFlatSigma(sampler, 2)
    own
  })
  expect_identical(sampler$getSigmas(), 1)
  expect_identical(fixedSigmaOf(sampler), 1)
  expect_identical(sampler$copy()$getSigmas(), 1)
}
# and $setControl, which rewrites the model, keeps a set not yet read
sampler <- makeFixed()
control <- sampler$control
control@proposal.probs <- dbartsControl(
  proposal.probs = c(birth_death = 0.6, swap = 0.1, change = 0.3, birth = 0.5)
)@proposal.probs
setFlatSigma(sampler, 2)
sampler$setControl(control)
expect_identical(sampler$getSigmas(), 2)
expect_identical(fixedSigmaOf(sampler), 2)
expect_identical(sampler$copy()$getSigmas(), 2)

# the set does nothing in R: the model shows it from its next read, and a save
# made before any read holds what was last stored
sampler <- makeFixed()
sampler$storeState()
setFlatSigma(sampler, 2)
expect_identical(reloadOf(sampler)$getSigmas(), 1)
expect_identical(fixedSigmaOf(sampler), 2)
expect_identical(reloadOf(sampler)$getSigmas(), 2)
expect_identical(sampler$getSigmas(), 2)
# a model written to the field replaces the set, as it replaces $setSigma's
sampler <- makeFixed()
own <- sampler$model
setFlatSigma(sampler, 2)
sampler$model <- own
expect_identical(fixedSigmaOf(sampler), 1)
expect_identical(fixedSigmaOf(sampler$copy()), 1)

# an offset set through the header is not lost when the predictors change under
# test rows that follow them
for (how in list(TRUE, "partial")) {
  sampler <- make(y ~ a + b, d, offset = z / 10, test = at(a = a + 1))
  CALL("capi_set_offset", sampler$getPointer(), as.double(1:n), FALSE)
  invisible(sampler$setPredictor(rev(d$b), "b", forceUpdate = how))
  expect_identical(dbarts:::dataOffset(sampler$data), as.double(1:n))
}

# the state a sampler captures at its first read goes with the sigma of then
sampler <- makeFixed(updateState = TRUE)
setFlatSigma(sampler, 2)
invisible(sampler$state)
expect_identical(reloadOf(sampler)$getSigmas(), 2)

# an error before the model is written leaves the value to the next store
sampler <- makeFixed()
setFlatSigma(sampler, 2)
expect_error(stopAt("recordFixedSigma", sampler$storeState()), "stopped here")
expect_identical(sampler$copy()$getSigmas(), 2)

# a drawn sigma is the chains', which a state carries, and no part of the model
sampler <- make(x, d$y)
before <- sampler$model
setFlatSigma(sampler, 2)
expect_identical(sampler$copy()$getSigmas(), c(2, 2))
sampler$storeState()
expect_identical(sampler$model, before)
expect_identical(reloadOf(sampler)$getSigmas(), c(2, 2))

# the sigmas a sweep hook gives its chains are theirs alone, after a set of the
# sampler-wide one as before any: the model keeps the value the setter had
for (set in c(FALSE, TRUE)) {
  sampler <- makeFixed(n.chains = 2L)
  if (set) {
    setFlatSigma(sampler, 2)
  }
  ptr <- sampler$getPointer()
  CALL("capi_gibbs_reset", ptr, TRUE, -1L, -1L, 1L)
  CALL("capi_set_gibbs_hooks", ptr, 2L)
  invisible(CALL("capi_gibbs_run", ptr, 3L, FALSE))
  held <- if (set) 2 else 1
  expect_false(any(sampler$getSigmas() == held))
  expect_equal(sampler$copy()$getSigmas(), c(held, held))
  sampler$storeState()
  expect_equal(reloadOf(sampler)$getSigmas(), c(held, held))
  CALL("capi_set_gibbs_hooks", ptr, 0L)
}
