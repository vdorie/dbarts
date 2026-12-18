# A setter that would copy a whole matrix (a column of the matrix interface's
# matrix or of a matrix term) or split one (a whole new matrix on a formula
# sampler) records its values on the data the sampler holds, and the data fold
# them in when they are read, copied, saved or rebuilt. Every other setter
# writes its column at once.

set.seed(61)
n <- 60L
d <- data.frame(y = rnorm(n), w = rnorm(n), z = rnorm(n), q = rnorm(n))
ctl <- function(seed = 5L) {
  dbarts::dbartsControl(
    n.threads = 1L,
    n.chains = 1L,
    n.samples = 10L,
    n.burn = 5L,
    seed = seed,
    verbose = FALSE
  )
}
makeFormula <- function(f, ..., seed = 5L) {
  suppressWarnings(suppressMessages(dbarts::dbarts(
    f,
    d,
    control = ctl(seed),
    n.trees = 5L,
    ...
  )))
}
X <- cbind(a = d$w, b = d$z, c = d$q)
makeMatrix <- function(seed = 5L) {
  suppressWarnings(suppressMessages(dbarts::dbarts(
    X,
    d$y,
    control = ctl(seed),
    n.trees = 5L
  )))
}
draws <- function(sampler) sampler$run(2L, 3L)$train
pendingOf <- function(sampler) sampler$dataHeld@pending

# counts the calls of foldPending while `code` runs
countFolds <- function(code) {
  options(dbartsFoldCount = 0L)
  suppressMessages(trace(
    "foldPending",
    tracer = quote(options(
      dbartsFoldCount = getOption("dbartsFoldCount") + 1L
    )),
    where = asNamespace("dbarts"),
    print = FALSE
  ))
  on.exit({
    suppressMessages(untrace("foldPending", where = asNamespace("dbarts")))
    options(dbartsFoldCount = NULL)
  })
  force(code)
  getOption("dbartsFoldCount")
}

v1 <- rnorm(n)
v2 <- rnorm(n)

# a column of the matrix interface's matrix and of a poly() term: two setters
# and a run fold nothing; the data's read folds once and holds the last values
cases <- list(
  matrix = list(
    make = makeMatrix,
    column = 2L,
    read = function(s) unname(model.frame(s$data)$x[, 2L])
  ),
  poly = list(
    make = function() makeFormula(y ~ poly(w, 2) + z),
    column = 2L,
    read = function(s) unname(model.frame(s$data)[["poly(w, 2)"]][, 2L])
  )
)
for (name in names(cases)) {
  case <- cases[[name]]
  s <- case$make()
  expect_equal(
    countFolds({
      s$setPredictor(v1, case$column, forceUpdate = TRUE)
      s$setPredictor(v2, case$column, forceUpdate = TRUE)
      s$run(1L, 1L)
    }),
    0L,
    info = name
  )
  expect_identical(
    unname(pendingOf(s)$columns[[as.character(case$column)]]),
    v2,
    info = name
  )
  expect_equal(countFolds(s$data), 1L, info = name)
  expect_null(pendingOf(s), info = name)
  expect_identical(case$read(s), v2, info = name)
  expect_equal(countFolds(case$read(s)), 0L, info = name)
}

# the other setters write their column at once, a plain predictor's among them
s <- makeFormula(y ~ poly(w, 2) + z)
expect_equal(
  countFolds({
    s$setPredictor(v1, 3L, forceUpdate = TRUE)
    s$setResponse(d$y + 1)
    s$setOffset(rep(0.5, n))
    s$setWeights(rep(2, n))
  }),
  0L
)
expect_null(pendingOf(s))
frame <- model.frame(s$data)
expect_identical(frame$z, v1)
expect_identical(unname(model.response(frame)), d$y + 1)
expect_identical(model.weights(frame), rep(2, n))

# a whole new matrix on a formula sampler: recorded, the frame's predictor
# columns put aside, then folded in where they were
s <- makeFormula(y ~ w + z)
X2 <- cbind(w = rnorm(n), z = rnorm(n))
order0 <- names(s$dataHeld@model.frame)
expect_equal(countFolds(s$setPredictor(X2)), 0L)
expect_false(any(c("w", "z") %in% names(s$dataHeld@model.frame)))
expect_identical(unname(pendingOf(s)$whole[, 1L]), X2[, 1L])
expect_equal(countFolds(frame <- model.frame(s$data)), 1L)
expect_identical(names(s$dataHeld@model.frame), order0)
expect_identical(frame$w, X2[, 1L])
expect_identical(frame$z, X2[, 2L])

# a column the frame gains or loses while a whole matrix is pending, the mask
# and the weights, is kept, and the predictors go back before it
s <- makeFormula(y ~ w + z)
s$setPredictor(X2)
keep <- rep(1, n)
keep[c(2L, 7L)] <- 0
s$setActiveRows(keep)
s$setWeights(rep(2, n))
frame <- model.frame(s$data)
expect_identical(names(frame), c("y", "w", "z", "(weights)", "(active)"))
expect_identical(frame[["(active)"]], keep)
expect_identical(frame$w, X2[, 1L])

# a whole matrix then a column: the frame shows the whole matrix with the
# column; a column then a whole matrix: the whole matrix
for (f in c("w + z", "poly(w, 2) + z")) {
  info <- f
  form <- stats::as.formula(paste("y ~", f))
  s <- makeFormula(form)
  width <- length(dbarts:::predictorLayout(s$dataHeld)$source)
  X2 <- matrix(rnorm(n * width), n, width)
  colnames(X2) <- colnames(dbarts:::dataPredictors(s$dataHeld))
  s$setPredictor(X2)
  s$setPredictor(v1, 2L, forceUpdate = TRUE)
  expect_identical(
    unname(dbarts:::dataPredictors(s$data)[, 2L]),
    v1,
    info = info
  )
  expect_identical(
    unname(dbarts:::dataPredictors(s$data)[, 1L]),
    X2[, 1L],
    info = info
  )
  s <- makeFormula(form)
  s$setPredictor(v1, 2L, forceUpdate = TRUE)
  s$setPredictor(X2)
  expect_identical(
    unname(dbarts:::dataPredictors(s$data)[, 2L]),
    X2[, 2L],
    info = info
  )
  expect_null(pendingOf(s), info = info)
}

# every route that reads the data folds first: a twin whose data are read
# after each setter is the one that never defers, and draws, trees, counts and
# a copy match it
twinCases <- list(
  matrix = function(s, forcing) {
    s$setPredictor(v1, 2L, forceUpdate = TRUE)
    if (forcing) {
      s$data
    }
    s$setPredictor(v2, 3L, forceUpdate = TRUE)
    if (forcing) s$data
  },
  poly = function(s, forcing) {
    s$setPredictor(v1, 2L, forceUpdate = TRUE)
    if (forcing) {
      s$data
    }
    s$setPredictor(v2, 1L, forceUpdate = TRUE)
    if (forcing) s$data
  },
  whole = function(s, forcing) {
    s$setPredictor(
      matrix(v1, n, 2L) + rep(c(0, 1), each = n),
      forceUpdate = TRUE
    )
    if (forcing) {
      s$data
    }
    s$setPredictor(
      matrix(v2, n, 2L) * rep(c(1, 2), each = n),
      forceUpdate = TRUE
    )
    if (forcing) s$data
  }
)
builders <- list(
  matrix = makeMatrix,
  poly = function() makeFormula(y ~ poly(w, 2) + z),
  whole = function() makeFormula(y ~ w + z)
)
for (name in names(twinCases)) {
  use <- function(forcing) {
    s <- builders[[name]]()
    twinCases[[name]](s, forcing)
    s
  }
  # the trees are those the engine holds, whichever route reads them
  lazy <- use(FALSE)
  eager <- use(TRUE)
  expect_identical(
    lazy$getTrees(current = TRUE),
    eager$getTrees(current = TRUE),
    info = name
  )
  expect_identical(draws(lazy), draws(eager), info = name)

  # a copy and a reload bring the data up to date: the same draws
  lazy <- use(FALSE)
  eager <- use(TRUE)
  copied <- lazy$copy()
  expect_null(pendingOf(copied), info = name)
  expect_identical(draws(copied), draws(eager$copy()), info = name)

  lazy <- use(FALSE)
  eager <- use(TRUE)
  lazy$storeState()
  eager$storeState()
  file <- tempfile(fileext = ".rds")
  saveRDS(lazy, file)
  reloadedLazy <- readRDS(file)
  saveRDS(eager, file)
  reloadedEager <- readRDS(file)
  unlink(file)
  expect_false(is.null(pendingOf(reloadedLazy)), info = name)
  expect_identical(
    dbarts:::dataPredictors(reloadedLazy$data),
    dbarts:::dataPredictors(reloadedEager$data),
    info = name
  )
  expect_null(pendingOf(reloadedLazy), info = name)
  expect_identical(draws(reloadedLazy), draws(reloadedEager), info = name)

  # the data handed to a door and to a data handle
  lazy <- use(FALSE)
  eager <- use(TRUE)
  expect_identical(
    dbarts:::dataPredictors(lazy$data),
    dbarts:::dataPredictors(eager$data),
    info = name
  )
}

# a partial update of a pending column merges into the pending values
s <- makeMatrix()
t <- makeMatrix()
s$setPredictor(v1, 2L, forceUpdate = TRUE)
t$setPredictor(v1, 2L, forceUpdate = TRUE)
t$data
sNew <- v1
sNew[c(3L, 8L, 20L)] <- sNew[c(3L, 8L, 20L)] + 0.01
expect_identical(
  s$setPredictor(sNew, 2L, forceUpdate = "partial"),
  t$setPredictor(sNew, 2L, forceUpdate = "partial")
)
expect_identical(
  unname(model.frame(s$data)$x[, 2L]),
  unname(model.frame(t$data)$x[, 2L])
)
