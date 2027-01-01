# at() test rows of a data object and a sampler. A sampler's follow its
# training rows. Each is held to the rows built by hand, value for value.

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)
source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(991L)
n <- 30L
d <- data.frame(
  x = rnorm(n),
  z = rbinom(n, 1L, 0.5),
  g = factor(sample(c("a", "b", "c"), n, TRUE)),
  h = factor(sample(c("lo", "hi"), n, TRUE), c("lo", "hi"), ordered = TRUE),
  # eighths, whose sums are exact
  o = round(8 * rnorm(n)) / 8,
  w = runif(n, 0.5, 2)
)
d$y <- d$x + d$z * (d$g == "a") + rnorm(n, 0, 0.3)
z0 <- function(r) transform(r, z = 0)
z1 <- function(r) transform(r, z = 1)
both <- stackSettings(d, z0, z1)

control <- function(...) {
  settings <- list(
    n.chains = 2L,
    n.threads = 1L,
    n.burn = 0L,
    n.samples = 4L,
    updateState = FALSE
  )
  do.call(dbartsControl, utils::modifyList(settings, list(...)))
}
sampler <- function(formula, test, ..., data = d, settings = control()) {
  suppressMessages(dbarts(
    formula,
    data,
    test = test,
    control = settings,
    n.trees = 5L,
    seed = 17L,
    ...
  ))
}
testRows <- function(sampler) {
  dbarts:::dataTestRows(
    if (is(sampler, "dbartsData")) sampler else sampler$data
  )
}
# the draws at rows x settings x samples x chains, the values where they were
sameDraws <- function(x, stacked, settings, tolerance = 0) {
  isTRUE(all.equal(as.vector(x), as.vector(stacked), tolerance)) &&
    identical(
      dim(x),
      as.integer(c(dim(stacked)[1L] / settings, settings, dim(stacked)[-1L]))
    )
}

# --- the data object ----------------------------------------------------------
formula <- y ~ x + z + g + h + offset(o + 5 * z)
byAt <- dbartsData(formula, d, test = at(z = list(0, 1)), weights = w)
byHand <- dbartsData(formula, d, test = both, weights = w)
expect_identical(byAt@x.test, byHand@x.test)
expect_identical(byAt@offset.test, byHand@offset.test)
expect_identical(byAt@weights.test, byHand@weights.test)
expect_identical(byAt@test.at$labels, c("0", "1"))
expect_null(byHand@test.at)

# at() held in a variable, and in a call's arguments
settings <- at(z = list(0, 1))
expect_identical(
  dbartsData(formula, d, test = settings)@x.test,
  byHand@x.test
)
viaDots <- function(...) dbartsData(formula, d, ...)
expect_identical(viaDots(test = at(z = list(0, 1)))@x.test, byHand@x.test)
# at() reads a variable of the caller's as any call does
level <- 7
expect_identical(
  dbartsData(formula, d, test = at(z = level))@x.test[, "z"],
  rep(7, n)
)

# the rows in: 'subset' and rows with missing values left out
gaps <- d
gaps$x[3L] <- NA
kept <- gaps[1:20, ][-3L, ]
expect_identical(
  dbartsData(
    formula,
    gaps,
    subset = 1:20,
    na.action = na.omit,
    test = at(z = list(0, 1))
  )@x.test,
  dbartsData(
    formula,
    kept,
    test = stackSettings(kept, z0, z1)
  )@x.test
)

# offsets: the argument, one for each base row, for each row, a grid
byAt <- dbartsData(y ~ x + z, d, offset = o, test = at(z = list(0, 1)))
expect_identical(byAt@offset.test, rep(d$o, 2L))
plain <- d$o
byAt <- dbartsData(y ~ x + z, d, offset = plain, test = at(z = list(0, 1)))
expect_identical(byAt@offset.test, rep(d$o, 2L))
for (given in list(1:n, 1:(2L * n), matrix(1:(2L * n), n))) {
  byAt <- dbartsData(
    y ~ x + z,
    d,
    test = at(z = list(0, 1)),
    offset.test = given
  )
  expect_identical(byAt@offset.test, as.double(rep_len(given, 2L * n)))
}
byAt <- dbartsData(
  y ~ x + z,
  d,
  test = at(z = list(0, 1)),
  offset.test = o + 2 * z
)
expect_identical(byAt@offset.test, both$o + 2 * both$z)
expect_error(
  dbartsData(y ~ x + z, d, test = at(z = 1), offset.test = 1:7),
  "offset.test"
)

# matrices
X <- cbind(x = d$x, z = d$z)
byAt <- dbartsData(X, d$y, test = at(z = 1 - z))
expect_identical(byAt@x.test, cbind(x = d$x, z = 1 - d$z))

# rows of its own
byAt <- dbartsData(formula, d, test = at(z = list(0, 1), data = d[1:4, ]))
byHand <- dbartsData(
  formula,
  d,
  test = stackSettings(d[1:4, ], z0, z1)
)
expect_identical(byAt@x.test, byHand@x.test)
expect_identical(byAt@offset.test, byHand@offset.test)

# what is refused
expect_error(
  dbartsData(y ~ x + z, d, test = at(w = 1)),
  "at() sets 'w'",
  fixed = TRUE
)

# --- a sampler's test rows ----------------------------------------------------
for (factors in c("categorical", "indicators")) {
  byAt <- sampler(formula, at(z = list(0, 1)), factors = factors)
  byHand <- sampler(formula, both, factors = factors)
  expect_identical(testRows(byAt), testRows(byHand))
  expect_identical(byAt$data@offset.test, byHand$data@offset.test)
  draws <- byAt$run()
  stacked <- byHand$run()
  expect_identical(draws$train, stacked$train)
  expect_true(sameDraws(draws$test, stacked$test, 2L))
  expect_identical(dimnames(draws$test)[[2L]], c("0", "1"))
}

# one setting keeps its margin, and one chain has none
one <- sampler(y ~ x + z, at(z = 1 - z), settings = control(n.chains = 1L))
expect_identical(dim(one$run()$test), c(n, 1L, 4L))

# --- they follow the training rows --------------------------------------------
# an expression runs again only where a variable it reads has changed
count <- new.env()
count$x <- count$z <- 0L
settings <- at(
  z = {
    count$z <- count$z + 1L
    1 - z
  },
  x = {
    count$x <- count$x + 1L
    x + 1
  }
)
byAt <- sampler(y ~ x + z + g, settings)
start <- c(count$x, count$z)
follows <- function(rows) {
  rows$z <- 1 - rows$z
  rows$x <- rows$x + 1
  identical(testRows(byAt), testRows(sampler(y ~ x + z + g, rows)))
}
now <- d
expect_true(follows(now))

now$z <- rev(now$z)
byAt$setPredictor(now$z, "z", forceUpdate = TRUE)
expect_true(follows(now))
expect_identical(c(count$x, count$z) - start, c(0L, 1L))

now$x <- now$x / 2
byAt$setPredictor(cbind(x = now$x), "x", forceUpdate = TRUE)
expect_true(follows(now))
expect_identical(c(count$x, count$z) - start, c(1L, 1L))

now$g <- factor(rev(as.character(now$g)))
byAt$setPredictor(now$g, "g", forceUpdate = TRUE)
expect_true(follows(now))
expect_identical(c(count$x, count$z) - start, c(1L, 1L))

# the engine has them: the draws are those of a sampler given them by hand
byHand <- byAt$copy()
rows <- now
rows$z <- 1 - rows$z
rows$x <- rows$x + 1
suppressWarnings(byHand$setTestPredictor(rows))
expect_true(sameDraws(byAt$run()$test, byHand$run()$test, 1L))

# a copy, a reload and a state restored, whose fits are summed anew, so equal
# to the last bits
byAt$storeState()
state <- reloadOf(byAt$state)
twin <- byAt$copy()
again <- reloadOf(byAt)
draws <- byAt$run()
expect_equal(twin$run(), draws, tolerance = 1e-10)
expect_equal(again$run(), draws, tolerance = 1e-10)
byAt$setState(state)
expect_equal(byAt$run(), draws, tolerance = 1e-10)
again$setPredictor(d$x, "x", forceUpdate = TRUE)
now$x <- d$x
byAt <- again
expect_true(follows(now))

# an update of one row at a time, some of which the trees may refuse
proposed <- now$x + rnorm(n)
byAt$setPredictor(proposed, "x", forceUpdate = "partial")
now$x <- as.vector(dbarts:::dataPredictors(byAt$data)[, "x"])
expect_true(follows(now))

# one column of two samplers together
other <- sampler(y ~ z + x, at(x = x * 2))
updatePredictorPerObservationJointly(list(byAt, other), rev(d$x), "x")
now$x <- as.vector(dbarts:::dataPredictors(byAt$data)[, "x"])
expect_true(follows(now))
expect_identical(
  as.vector(testRows(other)[, "x"]),
  2 * as.vector(dbarts:::dataPredictors(other$data)[, "x"])
)

# an update that is refused leaves them
before <- testRows(byAt)
constant <- byAt$setPredictor(rep(100, n), "x")
if (!all(constant)) {
  expect_identical(testRows(byAt), before)
}

# new data bring their own test rows, or none
fewer <- d[5:20, ]
byAt <- sampler(formula, at(z = list(0, 1)))
byAt$setData(dbartsData(formula, fewer))
expect_null(byAt$data@test.at)
expect_null(byAt$run()$test)
byAt$setData(dbartsData(formula, fewer, test = at(z = list(0, 1))))
byHand <- dbartsData(formula, fewer, test = stackSettings(fewer, z0, z1))
expect_identical(testRows(byAt), testRows(byHand))
expect_identical(byAt$data@offset.test, byHand@offset.test)
expect_identical(dim(byAt$run()$test), c(16L, 2L, 4L, 2L))
byAt$setPredictor(1 - fewer$z, "z", forceUpdate = TRUE)
expect_identical(testRows(byAt), testRows(byHand))
byAt$setData(dbartsData(formula, d, test = d[1:3, ]))
expect_identical(dim(byAt$run()$test), c(3L, 4L, 2L))

# predictors of which the rows cannot be made change nothing
fragile <- sampler(
  y ~ x + z,
  at(z = if (any(x > 50)) stop("too large") else 1 - z)
)
steady <- fragile$copy()
for (whole in c(FALSE, TRUE)) {
  before <- fragile$data
  expect_error(
    if (whole) {
      fragile$setPredictor(cbind(x = d$x + 100, z = d$z))
    } else {
      fragile$setPredictor(d$x + 100, "x", forceUpdate = TRUE)
    },
    "too large"
  )
  expect_identical(fragile$data, before)
}
expect_identical(fragile$run(), steady$run())
# row by row they are changed by then: there are no test rows, and the error says
# so
expect_error(
  fragile$setPredictor(d$x + 100, "x", forceUpdate = "partial"),
  "the predictors were changed, .* has none now: too large"
)
expect_null(testRows(fragile))
expect_null(fragile$run()$test)

# weights made of a variable that is set stay with the rows too
byAt <- sampler(y ~ x + z, at(z = list(0, 1)), weights = w * (1 + z))
expect_equal(byAt$data@weights.test, both$w * (1 + both$z))
byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE)
expect_equal(byAt$data@weights.test, both$w * (1 + both$z))
expect_identical(testRows(byAt)[, "x"], rep(rev(d$x), 2L))

# --- the setters --------------------------------------------------------------
byAt <- sampler(formula, NULL)
byAt$setTestPredictor(at(z = 1))
expect_equal(byAt$data@offset.test, d$o + 5)
expect_identical(
  sampler(formula, at(x = 1))$data@offset.test,
  d$o + 5 * d$z
)
formula <- y ~ x + z + g + offset(5 * z)
byAt <- sampler(formula, NULL)
byHand <- sampler(formula, NULL)
byAt$setTestPredictor(at(z = list(0, 1)))
byHand$setTestPredictorAndOffset(both, 5 * both$z)
expect_identical(byAt$data@offset.test, byHand$data@offset.test)
expect_true(sameDraws(byAt$run()$test, byHand$run()$test, 2L))

byAt$setTestPredictorAndOffset(at(z = list(0, 1)), seq_len(n))
expect_identical(byAt$data@offset.test, as.double(rep(seq_len(n), 2L)))
byAt$setTestOffset(matrix(seq_len(2L * n), n))
expect_identical(byAt$data@offset.test, as.double(seq_len(2L * n)))
byAt$setTestOffset(2)
expect_identical(byAt$data@offset.test, rep(2, 2L * n))
# an offset that was given stays with the rows
byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE)
expect_identical(byAt$data@offset.test, rep(2, 2L * n))

expect_error(
  byAt$setTestPredictor(d$z, "z"),
  "the test rows are at() settings",
  fixed = TRUE
)
expect_error(
  byAt$setTestPredictor(at(z = 1), "z"),
  "at() gives whole rows",
  fixed = TRUE
)
# a function of the user's is kept with the test rows, which follow the
# training rows
shift <- function(x) x + 1
byShift <- byAt$copy()
byShift$setTestPredictor(at(x = shift(x)))
byShift$setPredictor(d$x, "x", forceUpdate = TRUE)
expect_identical(unname(as.matrix(byShift$data@x.test)[, "x"]), d$x + 1)
expect_error(byAt$setTestPredictor(at(w = 1)), "at() sets 'w'", fixed = TRUE)
expect_error(
  byAt$setPredictor(at(z = 1)),
  "at() states test rows",
  fixed = TRUE
)
# a refusal leaves the rows
expect_identical(dim(byAt$run()$test), c(n, 2L, 4L, 2L))

# ordinary rows, and none
byAt$setTestPredictorAndOffset(both, 0)
expect_null(byAt$data@test.at)
expect_identical(dim(byAt$run()$test), c(2L * n, 4L, 2L))
byAt$setTestPredictor(at(z = list(0, 1)))
byAt$setTestPredictor(NULL)
expect_null(byAt$data@test.at)
expect_null(byAt$run()$test)

# --- $predict -----------------------------------------------------------------
byAt <- sampler(formula, NULL)
byAt$run()
expect_true(sameDraws(
  array(byAt$predict(at(z = list(0, 1))), c(n, 2L, 2L)),
  byAt$predict(both, 5 * both$z),
  2L,
  tolerance = atRounding
))
# used at once, so a function of one's own is no trouble
expect_identical(
  as.vector(byAt$predict(at(x = shift(x)), offset.test = 0)),
  as.vector(byAt$predict(transform(d, x = x + 1), offset.test = 0))
)

# draws from the prior, the settings last
priorAt <- function(s, rows = both, at = dbarts::at(z = list(0, 1)), ...) {
  for (type in c("ev", "ppd")) {
    set.seed(5L)
    byAt <- s$samplePriorPredictive(at, n.samples = 3L, type = type)
    set.seed(5L)
    byHand <- s$samplePriorPredictive(rows, n.samples = 3L, type = type, ...)
    expect_true(
      sameAsStacked(byAt, byHand, 2L, tolerance = atRounding),
      info = type
    )
  }
}
priorAt(sampler(y ~ x + z + g, NULL))
priorAt(byAt, offset.test = 5 * both$z)
priorAt(sampler(y ~ x + z, NULL, offset = o), offset.test = both$o)
priorAt(sampler(as.integer(y > 0) ~ x + z, NULL))
priorAt(sampler(factor(g, ordered = TRUE) ~ x + z, NULL, family = "ordinal"))
priorAt(sampler(rep(0:3, 10L)[seq_len(n)] ~ x + z, NULL, family = "nbinom"))
priorAt(sampler(y ~ x + z, NULL, variance = ~ x + z))
prior <- byAt$samplePriorPredictive(at(z = list(0, 1)), 3L, offset.test = 1)
expect_identical(dim(prior), c(3L, n, 2L))
expect_identical(dimnames(prior)[[3L]], c("0", "1"))

# the methods that take rows alone say so
for (alone in list(
  function(rows) byAt$predictForests(rows),
  function(rows) byAt$getTrees(newdata = rows)
)) {
  expect_error(
    alone(at(z = 1)),
    "takes the rows themselves here, not at()",
    fixed = TRUE
  )
}
expect_error(byAt$setData(at(z = 1)), "'newData' takes a data object")

# --- variables a sampler has no column of its own for --------------------------
transformed <- y ~ log(w) + x + z
byAt <- sampler(transformed, at(w = 2))
expect_equal(testRows(byAt)[, "log(w)"], rep(log(2), n))
byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE)
expect_identical(testRows(byAt)[, "x"], rev(d$x))
# at the data's own values it is made, and it stands until a column made of the
# variable changes, which stops
rowsBy <- function(data) {
  testRows(sampler(transformed, data[c("w", "x", "z")]))
}
present <- function(sampler) {
  as.vector(dbarts:::dataPredictors(sampler$data)[, "x"])
}
for (force in list(TRUE, "partial")) {
  byAt <- sampler(transformed, at(w = 2 * w))
  expect_equal(testRows(byAt)[, "log(w)"], log(2 * d$w))
  for (x in list(rev(d$x), d$x)) {
    byAt$setPredictor(x, "x", forceUpdate = force)
    now <- present(byAt)
    expect_equal(testRows(byAt), rowsBy(transform(d, w = 2 * w, x = now)))
  }
  rows <- testRows(byAt)
  held <- as.matrix(dbarts:::dataPredictors(byAt$data))
  expect_error(
    byAt$setPredictor(rev(log(d$w)), "log(w)", forceUpdate = force),
    paste(
      "'log(w)', so it cannot make the test rows from the new predictors;",
      "give them first as $setTestPredictor(at(..., data = ))"
    ),
    fixed = TRUE
  )
  expect_identical(as.matrix(dbarts:::dataPredictors(byAt$data)), held)
  expect_identical(testRows(byAt), rows)
}
expect_identical(dim(byAt$run()$test), c(n, 1L, 4L, 2L))
# one that nothing of the sampler's reads needs rows
expect_error(
  sampler(transformed, at(z = as.integer(o > 0))),
  "'o', which this fit does not hold; give the rows as at(..., data = )",
  fixed = TRUE
)
# one read elsewhere, by the offset, is not lost by a change of the predictors, nor
# one from outside the data while its column stays
byAt <- sampler(transformed, at(z = as.integer(o > 0)), offset = o)
byAt$setPredictor(rev(log(d$w)), "log(w)", forceUpdate = TRUE)
expect_equal(
  testRows(byAt),
  rowsBy(transform(d, w = rev(w), z = as.integer(o > 0)))
)
outside <- d$w
byAt <- sampler(y ~ log(outside) + x + z, at(outside = 2 * outside))
byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE)
expect_equal(testRows(byAt)[, 1L], log(2 * d$w), check.attributes = FALSE)
expect_identical(as.vector(testRows(byAt)[, "x"]), rev(d$x))
# and in two samplers together
byAt <- sampler(transformed, at(w = 2 * w))
other <- sampler(y ~ x + z, at(z = 1))
updatePredictorPerObservationJointly(list(byAt, other), rev(d$x), "x")
expect_equal(testRows(byAt), rowsBy(transform(d, w = 2 * w, x = present(byAt))))
other <- sampler(transformed, at(z = 1))
held <- lapply(list(byAt, other), function(s) as.matrix(testRows(s)))
expect_error(
  updatePredictorPerObservationJointly(list(other, byAt), rev(d$w), "log(w)"),
  "needs the values of 'w'"
)
expect_identical(
  lapply(list(byAt, other), function(s) as.matrix(testRows(s))),
  held
)
byAt <- sampler(transformed, at(w = 2 * w))
byAt$setTestPredictor(at(w = 2 * w, data = d))
expect_silent(byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE))
byAt <- sampler(transformed, NULL)
byAt$setTestPredictor(at(w = 2 * w))
expect_equal(testRows(byAt), rowsBy(transform(d, w = 2 * w)))
expect_equal(byAt$copy()$data@read.values, list(w = d$w))
expect_error(
  byAt$setTestPredictor(at(z = as.integer(o > 0))),
  "add 'o' to the formula as a term of its own"
)
expect_identical(
  dim(sampler(transformed, at(w = 2 * w, data = d))$run()$test),
  c(n, 1L, 4L, 2L)
)

# --- counts, categories and sparse columns -------------------------------------
d$k <- rbinom(n, 5L, 0.4)
d$trials <- 5L
counts <- cbind(k, trials - k) ~ x + z
byAt <- sampler(counts, at(z = list(0, 1)), family = "logistic")
byHand <- sampler(counts, both <- stackSettings(d, z0, z1), family = "logistic")
expect_true(sameDraws(byAt$run()$test, byHand$run()$test, 2L))
expect_identical(byAt$data@test.at$trials, rep(5, 2L * n))

d$cat <- factor(sample(c("r", "s", "t"), n, TRUE))
shifts <- matrix(rnorm(3L * n), n)
asMatrix <- function(rows) cbind(x = rows$x, z = rows$z)
category <- function(test) {
  suppressMessages(dbarts(
    asMatrix(d),
    d$cat,
    test = test,
    family = "multinomial",
    control = control(),
    n.trees = 5L,
    seed = 17L
  ))
}
byAt <- category(at(z = list(0, 1)))
byHand <- category(asMatrix(both))
draws <- byAt$run()$test
expect_true(sameDraws(draws, byHand$run()$test, 2L))
expect_identical(dim(draws)[1:3], c(n, 2L, 3L))
byAt$setCategoryTestOffset(shifts)
byHand$setCategoryTestOffset(rbind(shifts, shifts))
expect_true(sameDraws(byAt$run()$test, byHand$run()$test, 2L))
expect_true(sameDraws(
  byAt$predict(at(z = list(0, 1)), offset.test = shifts),
  byHand$predict(asMatrix(both), offset.test = rbind(shifts, shifts)),
  2L,
  tolerance = atRounding
))
byAt$setPredictor(rev(d$x), "x", forceUpdate = TRUE)
expect_identical(byAt$data@offset.category.test, rbind(shifts, shifts))
priorAt(category(NULL), asMatrix(both))
# the training rows' own
byAt <- category(NULL)
byAt$setCategoryOffset(shifts)
byAt$setTestPredictor(at(z = 1))
expect_identical(byAt$data@offset.category.test, shifts)

if (requireNamespace("Matrix", quietly = TRUE)) {
  S <- Matrix::Matrix(cbind(x = d$x, z = d$z), sparse = TRUE)
  S0 <- rbind(cbind(d$x, 0), cbind(d$x, 1))
  colnames(S0) <- c("x", "z")
  sparse <- function(test) {
    suppressMessages(dbarts(
      S,
      d$y,
      test = test,
      control = control(),
      seed = 1L
    ))
  }
  byAt <- sparse(at(z = list(0, 1)))
  byHand <- sparse(Matrix::Matrix(S0, sparse = TRUE))
  expect_true(sameDraws(byAt$run()$test, byHand$run()$test, 2L))
}

# --- a variable that only a computed column reads, as the predictors change -----
wide <- transform(d, x = 2 + sin(seq_len(n)), v = seq_len(n) / n)
S0 <- matrix(0, n, 3L, dimnames = list(NULL, c("s1", "s2", "s3")))
S0[cbind(seq_len(n), rep_len(1:3, n))] <- 1
if (requireNamespace("Matrix", quietly = TRUE)) {
  wide$S <- Matrix::Matrix(S0, sparse = TRUE)
} else {
  wide$S <- S0
}
plain <- function(x) matrix(as.matrix(x), nrow(x))
predictors <- function(sampler) {
  as.matrix(dbarts:::dataPredictors(sampler$data)) + 0
}
keeps <- function(sampler) names(sampler$data@read.values)
designs <- list(
  computed = list(y ~ log(x) + z + v),
  sparse = list(y ~ log(x) + z + S),
  matrices = list(y ~ S + poly(x, 2) + z),
  indicators = list(y ~ poly(x, 2) + g + z, factors = "indicators"),
  cut = list(y ~ cut(x, c(0, 1.5, 2.2, 4)) + z, factors = "indicators")
)
for (name in names(designs)) {
  made <- function(test = NULL) {
    do.call(sampler, c(designs[[name]], list(test = test, data = wide)))
  }
  columns <- colnames(predictors(made()))
  isComputed <- grepl("x", columns, fixed = TRUE)
  flip <- transform(wide, z = 1 - z)
  X <- predictors(made(at(z = 1 - z)))
  isZ <- columns == "z"
  flipped <- X
  flipped[, isZ] <- 1 - X[, isZ]
  changes <- list(
    frame = function(s) s$setPredictor(flip, forceUpdate = TRUE),
    matrix = function(s) s$setPredictor(flipped, forceUpdate = TRUE),
    column = function(s) s$setPredictor(1 - wide$z, "z", forceUpdate = TRUE),
    partial = function(s) {
      s$setPredictor(1 - wide$z, "z", forceUpdate = "partial")
    }
  )
  for (change in names(changes)) {
    info <- paste(name, change)
    for (rows in list(NULL, at(z = 1 - z), at(x = x))) {
      s <- made(rows)
      invisible(s$run(3L, 1L))
      invisible(changes[[change]](s))
      if (change != "partial") {
        expect_equal(predictors(s)[, isZ], 1 - wide$z, info = info)
      }
      expect_identical(keeps(s), "x", info = info)
      s$setTestPredictor(at(x = x))
      expect_equal(plain(testRows(s)), plain(predictors(s)), info = info)
      # the engine has the rows that the data hold
      fitted <- as.vector(s$run(0L, 1L)$train)
      expect_equal(fitted, as.vector(s$predict(at(x = x))), info = info)
    }
  }
  # a computed column that changes: refused where the rows need the variable,
  # and nothing is changed then
  first <- which(isComputed)[1L]
  for (how in list(TRUE, "partial")) {
    s <- made(at(x = x))
    twin <- made(at(x = x))
    expect_error(
      s$setPredictor(rev(X[, first]), first, forceUpdate = how),
      "which this sampler holds only in",
      info = name
    )
    expect_identical(s$data, twin$data, info = name)
    expect_identical(s$run(1L, 2L), twin$run(1L, 2L), info = name)
    s <- made()
    invisible(s$setPredictor(rev(X[, first]), first, forceUpdate = how))
    expect_null(keeps(s), info = name)
    s <- made()
    invisible(s$setPredictor(X[, first], first, forceUpdate = how))
    expect_identical(keeps(s), "x", info = name)
  }
}
# a predictor whose name needs backticks is a column like any other
odd <- transform(d, w = NULL)
odd[["odd name"]] <- d$w
above <- at(z = as.integer(`odd name` > 1))
for (standing in c(TRUE, FALSE)) {
  s <- sampler(y ~ `odd name` + z, if (standing) above, data = odd)
  expect_null(keeps(s))
  s$setPredictor(rev(d$w), "odd name", forceUpdate = TRUE)
  if (!standing) {
    s$setTestPredictor(above)
  }
  expect_equal(testRows(s)[, "odd name"], rev(d$w))
  expect_equal(testRows(s)[, "z"], as.numeric(rev(d$w) > 1))
}
# weights that are a variable are not that variable once they are set
for (weights in list(quote(w), quote(w * 1))) {
  s <- eval(bquote(dbarts(y ~ log(w) + z, d, weights = .(weights))))
  s$setWeights(rep(9, n))
  s$setTestPredictor(at(w = 2 * w))
  expect_equal(testRows(s)[, 1L], log(2 * d$w))
}
# a data frame says the variables, whole numbers as either type
d$k <- rep_len(1:3, n)
s <- sampler(y ~ log(k) + z, NULL)
s$setPredictor(transform(d, k = as.double(k), z = 1 - z), forceUpdate = TRUE)
expect_identical(keeps(s), "k")
# what the offset reads is kept once, however often the predictors change
outer.o <- seq_len(n) / n
s <- dbarts(y ~ x + z, d, offset = w * outer.o, control = control())
for (i in 1:3) {
  s$setPredictor(d$z, "z", forceUpdate = TRUE)
}
expect_identical(keeps(s), c("w", "outer.o"))

# --- a hazard sampler: settings of the subjects, at every period ----------------
if (requireNamespace("survival", quietly = TRUE)) {
  d$time <- rep(c(1, 2, 3), length.out = n)
  d$status <- rep(c(1, 0, 1, 1), length.out = n)
  hazard <- function(test, ..., data = d) {
    sampler(
      survival::Surv(time, status) ~ x + z,
      test,
      data = data,
      family = "hazard",
      ...
    )
  }
  bothHazard <- stackSettings(d, z0, z1)
  byAt <- hazard(at(z = list(0, 1)))
  byHand <- hazard(bothHazard)
  expect_identical(byAt$data@x.test, byHand$data@x.test)
  draws <- byAt$run()$test
  stacked <- byHand$run()$test
  expect_identical(dim(draws), c(3L * n, 2L, 4L, 2L))
  # the periods are the slowest of the rows, and here the settings go after them
  stacked <- array(stacked, c(n, 2L, 3L, 4L, 2L))
  expect_identical(
    as.vector(draws),
    as.vector(aperm(stacked, c(1, 3, 2, 4, 5)))
  )
  # a given offset has a value for each row of the draws, at each setting or at
  # one
  for (given in list(seq_len(3L * n), matrix(seq_len(6L * n), 3L * n))) {
    byAt$setTestOffset(given)
    every <- array(rep_len(given, 6L * n), c(n, 3L, 2L))
    byHand$setTestOffset(as.vector(aperm(every, c(1, 3, 2))))
    expect_identical(byAt$data@offset.test, byHand$data@offset.test)
  }
  stacked <- array(byHand$run()$test, c(n, 2L, 3L, 4L, 2L))
  expect_identical(
    as.vector(byAt$run()$test),
    as.vector(aperm(stacked, c(1, 3, 2, 4, 5)))
  )
  # they follow
  subject <- dbarts:::hazardRowSubjects(byAt$model, byAt$data)
  byAt$setPredictor(2 * d$x[subject], "x", forceUpdate = TRUE)
  twice <- transform(d, x = x * 2)
  expect_identical(
    testRows(byAt),
    testRows(hazard(stackSettings(twice, z0, z1), data = twice))
  )
  # subjects given as data
  expect_identical(
    testRows(hazard(at(z = list(0, 1), data = d[1:3, ]))),
    testRows(hazard(stackSettings(d[1:3, ], z0, z1)))
  )
  # the matrix interface
  X <- cbind(x = d$x, z = d$z)
  byMatrix <- function(...) {
    suppressMessages(dbarts(
      X,
      survival::Surv(d$time, d$status),
      family = "hazard",
      control = control(),
      n.trees = 5L,
      seed = 17L,
      ...
    ))
  }
  stackedX <- rbind(cbind(x = d$x, z = 0), cbind(x = d$x, z = 1))
  expect_identical(
    testRows(byMatrix(test = at(z = list(0, 1)))),
    testRows(byMatrix(test = stackedX))
  )
  shift <- seq_len(n) / n
  byAt <- byMatrix(test = at(z = list(0, 1)), offset = shift, subset = 1:20)
  expect_identical(byAt$data@offset.test, rep(shift[1:20], 6L))
  # a setter gives the rows that dbarts(test = ) gives, and predict is of them,
  # on a formula and a matrix sampler, at the sampler's subjects and at others
  testSet <- function(s) {
    list(testRows(s), s$data@offset.test, s$run()$test)
  }
  byFormula <- function(test = NULL, ...) hazard(test, ...)
  withBasis <- function(test = NULL, ...) {
    sampler(
      survival::Surv(time, status) ~ x + forest(x, basis = z),
      test,
      family = "hazard",
      ...
    )
  }
  for (build in list(byFormula, byMatrix, withBasis)) {
    newRows <- d[1:3, c("x", "z")]
    for (test in list(at(x = list(0, 1)), at(x = list(0, 1), data = newRows))) {
      made <- testSet(build(test = test))
      set <- build()
      set$setTestPredictor(test)
      expect_identical(testSet(set), made)
      m <- length(made[[1L]]) %/% ncol(made[[1L]]) %/% 6L
      made <- testSet(build(test = test, offset.test = seq_len(m) / m))
      set <- build()
      set$setTestPredictorAndOffset(test, seq_len(m) / m)
      expect_identical(testSet(set), made)
      # predict of the at() is predict of its rows, the periods after the
      # settings there and before them in the result
      set$run()
      rows <- set$predict(
        set$data@x.test,
        offset.test = set$data@offset.test,
        bases = set$data@bases.test
      )
      rows <- array(rows, c(m, 2L, 3L, length(rows) %/% (6L * m)))
      given <- set$predict(test, offset.test = seq_len(m) / m)
      expect_equal(as.vector(given), as.vector(aperm(rows, c(1L, 3L, 2L, 4L))))
    }
  }
  # new survival data
  byAt <- hazard(at(z = list(0, 1)))
  byAt$setData(dbartsData(
    survival::Surv(time, status) ~ x + z,
    d[1:12, ],
    test = at(z = list(0, 1))
  ))
  expect_identical(
    testRows(byAt),
    testRows(hazard(bothHazard))[
      c(outer(c(1:12, n + 1:12), 2L * n * (0:2), `+`)),
    ]
  )
}

# where new predictors change the number of settings, the test rows' weights are
# the training rows' again; while it stays, they are what they were
levelled <- transform(d, v = rep(1:2, n / 2L))
sampler <- dbarts::dbarts(
  y ~ x + v,
  levelled,
  dbarts::at(v = as.list(unique(v))),
  weights = w,
  control = control(),
  n.trees = 3L
)
sampler$setWeights(2 * d$w)
sampler$setPredictor(rev(levelled$v), column = "v")
expect_equal(sampler$data@weights.test, rep(d$w, 2L))
sampler$setPredictor(rep(1:3, n / 3L), column = "v")
expect_true(validObject(sampler$data))
expect_equal(sampler$data@weights.test, rep(2 * d$w, 3L))
# weights that a setting changes are made from its rows
sampler <- dbarts::dbarts(
  y ~ x + v,
  levelled,
  dbarts::at(w = 5, v = as.list(unique(v))),
  weights = w,
  control = control(),
  n.trees = 3L
)
sampler$setPredictor(rep(1:3, n / 3L), column = "v")
expect_equal(sampler$data@weights.test, rep(5, 3L * n))
