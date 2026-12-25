# A setter that would copy a whole matrix (a column of the matrix interface's
# matrix or of a matrix term) or split one (a whole new matrix on a formula
# sampler) records its values on the data the sampler holds, and the data fold
# them in when they are read, copied, saved or rebuilt. Every other setter
# writes its column at once.

source(
  system.file("common", "runUntil.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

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
  width <- length(s$dataHeld@layout$source)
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
  reloadedLazy <- reloadOf(lazy)
  reloadedEager <- reloadOf(eager)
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

v3 <- rnorm(n)
polyMake <- function() makeFormula(y ~ poly(w, 2) + z)
X2m <- cbind(a = rnorm(n), b = rnorm(n), c = rnorm(n))

# (a) a reload draws on the pending values with nothing reading its data first
for (name in c("matrix", "poly", "whole")) {
  build <- list(matrix = makeMatrix, poly = polyMake, whole = function() {
    makeFormula(y ~ w + z)
  })[[name]]
  set <- list(
    matrix = function(s) s$setPredictor(v1, 2L, forceUpdate = TRUE),
    poly = function(s) s$setPredictor(v1, 2L, forceUpdate = TRUE),
    whole = function(s) {
      s$setPredictor(cbind(w = v1, z = v2), forceUpdate = TRUE)
    }
  )[[name]]
  lazy <- build()
  set(lazy)
  eager <- build()
  set(eager)
  eager$data
  lazy$storeState()
  eager$storeState()
  reloadedLazy <- reloadOf(lazy)
  reloadedEager <- reloadOf(eager)
  expect_identical(
    draws(reloadedLazy),
    draws(reloadedEager),
    info = paste("reload", name)
  )
}

# (b) saved trees replayed on the training predictors count the pending values
ctlKeep <- ctl()
ctlKeep@keepTrees <- TRUE
for (name in c("matrix", "poly")) {
  build <- function() {
    suppressWarnings(suppressMessages(
      if (name == "matrix") {
        dbarts::dbarts(X, d$y, control = ctlKeep, n.trees = 5L)
      } else {
        dbarts::dbarts(y ~ poly(w, 2) + z, d, control = ctlKeep, n.trees = 5L)
      }
    ))
  }
  lazy <- build()
  lazy$run()
  lazy$setPredictor(v1, 2L, forceUpdate = TRUE)
  eager <- build()
  eager$run()
  eager$setPredictor(v1, 2L, forceUpdate = TRUE)
  eager$data
  expect_identical(
    lazy$getTrees(),
    eager$getTrees(),
    info = paste("saved trees", name)
  )
}

# (c) a partial update of a pending term column keeps the rows it installs
s <- polyMake()
t <- polyMake()
s$setPredictor(v1, 2L, forceUpdate = TRUE)
t$setPredictor(v1, 2L, forceUpdate = TRUE)
t$data
new <- v1
new[c(3L, 8L, 20L)] <- new[c(3L, 8L, 20L)] + 0.01
s$setPredictor(new, 2L, forceUpdate = "partial")
t$setPredictor(new, 2L, forceUpdate = "partial")
expect_identical(
  unname(model.frame(s$data)[["poly(w, 2)"]][, 2L]),
  unname(model.frame(t$data)[["poly(w, 2)"]][, 2L])
)

# (d) a call mixing a term's column with a plain one replaces the pending value
s <- polyMake()
s$setPredictor(v1, 2L, forceUpdate = TRUE)
s$setPredictor(unname(cbind(v2, v3)), c(2L, 3L), forceUpdate = TRUE)
expect_identical(unname(model.frame(s$data)[["poly(w, 2)"]][, 2L]), v2)

# (e) a whole matrix on the matrix interface replaces a pending column
s <- makeMatrix()
s$setPredictor(v1, 2L, forceUpdate = TRUE)
s$setPredictor(X2m)
expect_identical(unname(model.frame(s$data)$x[, 2L]), unname(X2m[, 2L]))

# (f) the mask set while a whole matrix is pending: the response stays the frame's first column
s <- makeFormula(y ~ w + z)
s$setPredictor(cbind(w = v1, z = v2))
keep <- rep(1, n)
keep[c(2L, 7L)] <- 0
s$setActiveRows(keep)
s$data
expect_identical(names(s$dataHeld@model.frame)[1L], "y")

# (g) a copy after a whole matrix on a formula with a matrix term
lazy <- polyMake()
eager <- polyMake()
P <- cbind(v1, v2, v3)
colnames(P) <- c("poly(w, 2).1", "poly(w, 2).2", "z")
lazy$setPredictor(P)
eager$setPredictor(P)
eager$data
expect_identical(draws(lazy$copy()), draws(eager$copy()))

# (h) the other setters fold nothing while a term column is pending, and keep it
s <- polyMake()
s$setPredictor(v1, 2L, forceUpdate = TRUE)
expect_equal(
  countFolds({
    s$setResponse(d$y + 1)
    s$setOffset(rep(0.5, n))
    s$setWeights(rep(2, n))
    s$setActiveRows(rep(1, n))
    s$run(1L, 1L)
  }),
  0L
)
expect_false(is.null(pendingOf(s)))

# a second whole matrix replaces the pending one without folding, and the
# older one's values are gone
for (name in c("plain container", "poly container")) {
  s <- if (name == "plain container") makeFormula(y ~ w + z) else polyMake()
  P1 <- if (name == "plain container") {
    cbind(w = v1, z = v2)
  } else {
    cbind(v1, v2, v3)
  }
  P2 <- if (name == "plain container") {
    cbind(w = v3, z = v1)
  } else {
    cbind(v3, v1, v2)
  }
  if (name == "poly container") {
    colnames(P1) <- colnames(P2) <- c("poly(w, 2).1", "poly(w, 2).2", "z")
  }
  expect_equal(
    countFolds({
      s$setPredictor(P1)
      s$setPredictor(P2)
    }),
    0L,
    info = name
  )
  t <- if (name == "plain container") makeFormula(y ~ w + z) else polyMake()
  t$setPredictor(P2)
  expect_identical(draws(s), draws(t), info = name)
  expect_identical(
    model.frame(s$data)[, -1L, drop = FALSE],
    model.frame(t$data)[, -1L, drop = FALSE],
    info = name
  )
}
# and a column of the whole matrix pending is replaced as before
s <- makeFormula(y ~ w + z)
s$setPredictor(cbind(w = v1, z = v2))
s$setPredictor(v3, 2L, forceUpdate = TRUE)
expect_identical(unname(model.frame(s$data)$z), v3)
expect_identical(unname(model.frame(s$data)$w), v1)

# dropping the last pending column keeps a pending whole matrix
held <- dbarts:::deferWhole(
  makeFormula(y ~ w + z)$dataHeld,
  cbind(w = v1, z = v2)
)
expect_false(is.null(dbarts:::dropPending(held, 1L)@pending$whole))

# a sampler saved by 0.9-x holds its data in the field 'data', not 'dataHeld'
s <- makeFormula(y ~ w + z)
old <- unserialize(serialize(s, NULL))
oldEnv <- as.environment(old)
oldData <- get("dataHeld", envir = oldEnv)
attr(oldData, "counts") <- NULL
rm(list = c("dataHeld", "data"), envir = oldEnv)
assign("data", oldData, envir = oldEnv)
expect_error(old$run(1L, 1L), pattern = "saved by dbarts 0.9-x")
expect_error(dbarts:::heldData(old), pattern = "saved by dbarts 0.9-x")

# the stand-in for a pending whole matrix takes its names from the design,
# whatever the matrix carried
s <- makeFormula(y ~ w + z)
w <- cbind(w = v1, z = v2)
rownames(w) <- paste0("r", seq_len(n))
stand <- dbarts:::pendingStandIn(dbarts:::deferWhole(s$dataHeld, w))
expect_identical(dimnames(stand), list(NULL, c("w", "z")))
w <- cbind(p = v1, q = v2)
dimnames(w) <- list(paste0("r", seq_len(n)), c("p", "q"))
stand <- dbarts:::pendingStandIn(dbarts:::deferWhole(s$dataHeld, w))
expect_identical(dimnames(stand), list(NULL, c("w", "z")))

# and it drops an attribute the recorded matrix lacks
w <- cbind(w = v1, z = v2)
attr(w, "term.labels") <- c("a", "b")
stand <- dbarts:::pendingStandIn(dbarts:::deferWhole(s$dataHeld, w))
expect_identical(attr(stand, "term.labels"), c("w", "z"))

# a second whole matrix on a design held as columns (bart() on a data frame)
makeColumns <- function() {
  suppressWarnings(suppressMessages(dbarts::bart(
    d[c("w", "z")],
    d$y,
    ntree = 5L,
    ndpost = 2L,
    nskip = 1L,
    keeptrees = TRUE,
    verbose = FALSE,
    seed = 5L
  )))$fit
}
expect_identical(
  makeColumns()$dataHeld@layout$kind,
  "columns"
)
s <- makeColumns()
P1 <- cbind(w = v1, z = v2)
P2 <- cbind(z = v1, w = v3)
# at trees that take either matrix, so that the first merges no leaf
takesBoth <- function(sampler) {
  function() {
    probe <- sampler$copy()
    isTRUE(probe$setPredictor(P1, forceUpdate = FALSE)) &&
      isTRUE(probe$setPredictor(P2, forceUpdate = FALSE))
  }
}
expect_true(runUntil(s, takesBoth(s)))
expect_equal(
  countFolds({
    s$setPredictor(P1)
    s$setPredictor(P2)
  }),
  0L
)
t <- makeColumns()
expect_true(runUntil(t, takesBoth(t)))
t$setPredictor(P2)
expect_identical(draws(s), draws(t))
expect_identical(
  dbarts:::dataPredictors(s$data),
  dbarts:::dataPredictors(t$data)
)
