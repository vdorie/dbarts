# A column with one value in every row takes no split, so a fit with it is, bit
# for bit, the fit without it. sigest is given throughout, so that no
# difference in the last digits of lm's is read as one of the trees.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20)
n <- 100L
x <- data.frame(a = runif(n), b = round(runif(n), 1))
y <- 3 * x$a - x$b + rnorm(n, 0, 0.5)

splitsOf <- function(fit) {
  matrix(
    fit$varcount,
    ncol = dim(fit$varcount)[length(dim(fit$varcount))],
    dimnames = list(NULL, dimnames(fit$varcount)[[length(dim(fit$varcount))]])
  )
}
fitTo <- function(x, ...) {
  bart(
    x,
    y,
    sigest = 0.6,
    n.trees = 15L,
    n.burn = 50L,
    n.samples = 50L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    ...
  )
}
expect_same_fit <- function(with, without, info) {
  for (channel in c("yhat.train", "sigma", "s.train")) {
    expect_identical(with[[channel]], without[[channel]], info = info)
  }
  splits <- splitsOf(with)
  kept <- colnames(splits) %in% colnames(splitsOf(without))
  expect_identical(splits[, kept], splitsOf(without), info = info)
  expect_true(any(!kept) && all(splits[, !kept] == 0), info = info)
}

reference <- fitTo(x)
expect_true(all(colSums(splitsOf(reference)) > 0))

# a number, wherever it stands, and a factor of whose levels one occurs
placed <- list(
  first = cbind(k = 1, x),
  between = data.frame(a = x$a, k = 1, b = x$b),
  last = cbind(x, k = 1),
  several = cbind(k = 1, x, l = -2, m = 0),
  factor = cbind(k = factor(rep("u", n), levels = c("t", "u", "v")), x),
  ordered = cbind(x, k = factor(rep("u", n), c("t", "u", "v"), ordered = TRUE))
)
for (name in names(placed)) {
  expect_same_fit(fitTo(placed[[name]]), reference, name)
}
ofMatrix <- fitTo(as.matrix(x))
for (name in c("first", "between", "last", "several")) {
  expect_same_fit(
    fitTo(as.matrix(placed[[name]])),
    ofMatrix,
    paste(name, "in a matrix")
  )
}
expect_same_fit(
  fitTo(placed$first, useQuantiles = TRUE),
  fitTo(x, useQuantiles = TRUE),
  "cuts at quantiles"
)

# a column of zeros of which a sparse matrix stores nothing
if (requireNamespace("Matrix", quietly = TRUE)) {
  sparse <- function(x) as(as.matrix(x), "CsparseMatrix")
  expect_same_fit(
    fitTo(sparse(cbind(k = 0, x))),
    fitTo(sparse(x)),
    "a sparse column of zeros"
  )
}

# beside each part of the model that chooses columns; the split probabilities
# are sums of halves, whose ratios are exact
expect_same_fit(
  fitTo(placed$between, split.probs = c(a = 0.125, k = 0.5, b = 0.375)),
  fitTo(x, split.probs = c(a = 0.25, b = 0.75)),
  "split probabilities given"
)
expect_same_fit(
  fitTo(placed$first, variance = varianceForest(n.trees = 5L)),
  fitTo(x, variance = varianceForest(n.trees = 5L)),
  "a variance forest"
)
expect_same_fit(
  fitTo(placed$first, n.grow.sweeps = 5L),
  fitTo(x, n.grow.sweeps = 5L),
  "a start grown from the root"
)
twoForests <- function(x) {
  sampler <- dbarts(
    x,
    y,
    forests = list(forest(), forest(basis = z)),
    sigest = 0.6,
    n.trees = 10L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L, seed = 5L)
  )
  sampler$run(50L, 50L)
}
z <- rep(c(0, 1), length.out = n)
expect_identical(twoForests(placed$first)$train, twoForests(x)$train)
crossValidated <- function(x) {
  xbart(
    x,
    y,
    sigest = 0.6,
    n.samples = 20L,
    n.burn = c(20L, 10L),
    n.reps = 2L,
    n.trees = 10L,
    n.threads = 1L,
    seed = 5L
  )
}
expect_identical(crossValidated(placed$first), crossValidated(x))

# missing values are a value of their own, so that a column of one value beside
# them is split on where they matter
gaps <- cbind(x, k = ifelse(seq_len(n) %% 2L == 0L, NA, 1))
yOfGaps <- y + ifelse(is.na(gaps$k), 5, 0)
fit <- bart(
  gaps,
  yOfGaps,
  n.trees = 15L,
  n.burn = 50L,
  n.samples = 50L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 5L,
  verbose = FALSE
)
expect_true(all(splitsOf(fit)[, "k"] > 0))

# a column of one value takes splits once setPredictor gives it others, and
# new data in which it has one value again take them from it
sampler <- dbarts(
  as.matrix(cbind(x, k = 0)),
  y,
  n.trees = 15L,
  control = dbartsControl(n.chains = 1L, n.threads = 1L, seed = 5L)
)
expect_true(all(sampler$run(20L, 20L)$varcount[3L, ] == 0))
sampler$setPredictor(
  y,
  "k",
  forceUpdate = TRUE,
  updateCutPoints = "position"
)
expect_true(all(sampler$run(50L, 20L)$varcount[3L, ] > 0))
sampler$setData(dbartsData(as.matrix(cbind(x, k = 0)), y))
expect_true(all(sampler$run(0L, 20L)$varcount[3L, ] == 0))

# a column given one value after it had others stays open to splits, and its
# data object says so, whichever call gave it: a copy and a reload go on as the
# sampler does, to the last digits, which a sampler's sums carry from the calls
# before
wide <- as.matrix(cbind(x, k = rnorm(n)))
open <- function(...) {
  dbarts(
    ...,
    sigest = 0.6,
    n.trees = 15L,
    control = dbartsControl(n.chains = 1L, n.threads = 1L, seed = 5L)
  )
}
expect_continued <- function(sampler, info) {
  expect_identical(sampler$data@varied, c(TRUE, TRUE, TRUE), info = info)
  sampler$storeState()
  duplicate <- sampler$copy()
  reloaded <- reloadOf(sampler)
  draws <- duplicate$run(0L, 100L)
  expect_identical(reloaded$run(0L, 100L), draws, info = info)
  expect_equal(sampler$run(0L, 100L), draws, tolerance = 1e-10, info = info)
}
zeros <- rep(0, n)
sampler <- open(wide, y)
invisible(sampler$run(50L, 5L))
sampler$setPredictor(zeros, "k", forceUpdate = TRUE)
expect_continued(sampler, "setPredictor")
sampler <- open(wide, y, split.probs = dart())
invisible(sampler$run(50L, 5L))
sampler$setPredictor(zeros, "k", forceUpdate = TRUE)
expect_continued(sampler, "setPredictor under dart()")
# before any split is drawn no row is refused
sampler <- open(wide, y)
expect_true(all(
  sampler$setPredictor(zeros, "k", forceUpdate = "partial")
))
expect_continued(sampler, "setPredictor a row at a time")
samplers <- list(open(wide, y), open(wide, y, split.probs = dart()))
expect_true(all(updatePredictorPerObservationJointly(samplers, zeros, "k")))
expect_continued(samplers[[1L]], "a joint update")
expect_continued(samplers[[2L]], "a joint update under dart()")
# the values stand and the cuts no longer part them
sampler <- open(wide, y)
sampler$setCutPoints(max(wide[, "k"]) + 1, "k")
expect_continued(sampler, "setCutPoints")

# a sampler handed its own data goes on as one that is not, the record matched
# to the columns by name where they stand in another order
for (prior in list(NULL, quote(dart()))) {
  samplers <- list(
    eval(bquote(open(wide, y, split.probs = .(prior)))),
    eval(bquote(open(wide, y, split.probs = .(prior))))
  )
  for (sampler in samplers) {
    invisible(sampler$run(50L, 5L))
    sampler$setPredictor(zeros, "k", forceUpdate = TRUE)
  }
  samplers[[1L]]$setData(samplers[[1L]]$data)
  expect_identical(samplers[[1L]]$data@varied, c(TRUE, TRUE, TRUE))
  expect_equal(
    samplers[[1L]]$run(0L, 100L),
    samplers[[2L]]$run(0L, 100L),
    tolerance = 1e-10
  )
}
donor <- open(as.matrix(cbind(k = 0, l = x$a, x["b"])), y)
donor$setPredictor(zeros, "l", forceUpdate = TRUE)
expect_identical(donor$data@varied, c(FALSE, TRUE, TRUE))
sampler <- open(as.matrix(cbind(l = x$a, x["b"], k = 0)), y)
sampler$setData(donor$data)
expect_identical(sampler$data@varied, c(TRUE, TRUE, FALSE))

# an object that records nothing is read as its values are, one saved before
# there was a record among them
none <- dbartsData(as.matrix(cbind(x, k = 0)), y)
sampler <- open(wide, y)
sampler$setData(none)
expect_identical(sampler$data@varied, c(TRUE, TRUE, FALSE))
expect_true(all(sampler$run(0L, 20L)$varcount[3L, ] == 0))
draws <- open(none)$run(0L, 100L)
old <- none
attr(old, "varied") <- NULL
expect_false(methods::.hasSlot(old, "varied"))
expect_identical(open(old)$run(0L, 100L), draws)
old@varied <- c(TRUE, NA, TRUE)
expect_error(validObject(old), "'varied' must be NULL or a logical")
