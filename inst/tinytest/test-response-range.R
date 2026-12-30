# $setResponseRange: the response range as the caller states it. The oracle is
# the route it replaces, which reads the same range from a response that spans
# it: that response set with updateScale = TRUE, then the sampler's own set
# back. The offset and the ranges are on a grid of 1/64, so the range read back
# from response less offset is the stated one to the bit.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261230L)
n <- 80L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
y <- 2 * x[, 1L] + x[, 2L] + rnorm(n, 0, 0.3)
status <- as.double(seq_len(n) %% 4L != 0L)
offset <- round(64 * runif(n)) / 64
wide <- c(-8, 12.5)
narrow <- c(0.75, 1.5)

control <- dbartsControl(
  n.chains = 2L,
  n.threads = 1L,
  updateState = FALSE,
  n.samples = 10L,
  seed = 11L
)
controlKeep <- control
controlKeep@keepTrees <- TRUE
make <- function(..., keep = FALSE) {
  dbarts(
    x,
    y,
    ...,
    control = if (keep) controlKeep else control,
    n.trees = 10L
  )
}
stateOf <- function(s) {
  s$storeState()
  s$state
}
recorded <- function(s) s$data@response.range
expectRange <- function(s, range, info = "") {
  prior <- s$getLeafPrior()
  expect_identical(recorded(s), range, info = info)
  expect_identical(prior$response.scale, diff(range), info = info)
  expect_equal(
    prior$response.shift,
    mean(range),
    tolerance = 1e-14,
    info = info
  )
}
twoCalls <- function(s, range) {
  held <- dbarts:::dataResponse(s$data)
  span <- rep(range[2L], n)
  span[1L] <- range[1L]
  s$setResponse(span + dbarts:::dataOffset(s$data), updateScale = TRUE)
  s$setResponse(held)
}
expectSame <- function(a, b, info) {
  expect_identical(a$getLeafPrior(), b$getLeafPrior(), info = info)
  expect_identical(a$getSigmas(), b$getSigmas(), info = info)
  expect_identical(stateOf(a), stateOf(b), info = info)
  expect_identical(a$run(3L, 5L), b$run(3L, 5L), info = info)
}

# --- one call is the two-call route -----------------------------------------
cases <- list(
  gaussian = function(...) make(...),
  "test rows" = function(...) make(test = x[1:7, ], offset.test = 0.5, ...),
  "fixed sigma" = function(...) make(family = gaussian(sigma = fixed(1)), ...),
  "student-t" = function(...) {
    make(family = dbartsFamilies$student(df = 4), ...)
  },
  "variance forest" = function(...) {
    make(variance = varianceForest(n.trees = 5L), ...)
  },
  "linear leaves" = function(...) {
    make(leaf.prior = dbartsPriors$linear("x2"), ...)
  },
  "named sd" = function(...) make(leaf.prior = normal(sd = 0.65), ...),
  "drawn k" = function(...) make(leaf.prior = normal(k = chi(1.25, 3)), ...)
)
for (label in names(cases)) {
  for (range in list(wide, narrow)) {
    a <- cases[[label]](offset = offset, keep = TRUE)
    b <- cases[[label]](offset = offset, keep = TRUE)
    # a fresh sampler, and then one with live trees and saved draws
    for (moment in c("at creation", "after a run")) {
      info <- paste(label, paste(range, collapse = " to "), moment)
      expect_silent(a$setResponseRange(range), info = info)
      twoCalls(b, range)
      expectRange(a, range, info)
      expectSame(a, b, info)
      # another width and another middle, on the grid
      range <- rev(-2 * range)
    }
  }
}
# an aft sampler's range is one of log times; the two calls agree with the one
# while the censored rows hold their bounds, before any sweep
makeAft <- function() {
  dbarts(
    x,
    cbind(exp(y), status),
    family = "aft",
    offset = offset,
    control = control,
    n.trees = 10L
  )
}
a <- makeAft()
b <- makeAft()
a$setResponseRange(wide)
twoCalls(b, wide)
expectRange(a, wide, "aft")
expectSame(a, b, "aft")
# and it moves no drawn time
times <- a$getLatents()
a$setResponseRange(narrow)
expect_identical(a$getLatents(), times)

# --- what moves and what stays ----------------------------------------------
s <- make(keep = TRUE, leaf.prior = normal(sd = 0.65))
invisible(s$run(5L, 5L))
sigma <- s$getSigmas()
predicted <- s$predict(x)
fits <- s$getFitsWithoutOffset()
from <- s$getLeafPrior()
s$setResponseRange(wide)
to <- s$getLeafPrior()
expect_equal(s$getSigmas(), sigma, tolerance = 1e-14)
expect_equal(to$k.scale / s$getK(), from$k.scale / rep(from$k.scale / 0.65, 2L))
expect_equal(s$predict(x), predicted, tolerance = 1e-12)
expect_equal(
  s$getFitsWithoutOffset(),
  (fits - from$response.shift) /
    from$response.scale *
    to$response.scale +
    to$response.shift,
  tolerance = 1e-12
)
# the range is stated whatever rows are in the likelihood
one <- c(1, rep(0, n - 1L))
expect_silent({
  s <- make(weights = rep(1, n))
  s$setWeights(one)
  s$setResponseRange(wide)
})
expectRange(s, wide, "one row in")
# whole numbers are a range too
s$setResponseRange(0:1)
expectRange(s, c(0, 1), "integers")
s$setResponseRange(c(0, 2))
expectRange(s, c(0, 2), "the upper end alone")

# --- what keeps it and what takes it again ----------------------------------
s <- make(offset = offset)
s$setResponseRange(wide)
s$setResponse(y + 100)
s$setOffset(offset / 2)
s$setWeights(rep(2, n))
s$setActiveRows(one)
s$setActiveRows(NULL)
expectRange(s, wide, "the setters")
s$setData(dbartsData(x, y))
expectRange(s, wide, "setData")
s$setResponse(y, updateScale = TRUE)
expectRange(s, range(y), "updateScale = TRUE")
s$setResponseRange(narrow)
expectRange(s, narrow, "stated again")
s$setData(dbartsData(x, y), updateScale = TRUE)
expectRange(s, range(y), "setData(updateScale = TRUE)")

# --- a copy, a reload and a stored state ------------------------------------
s <- make(offset = offset, keep = TRUE)
s$setResponseRange(wide)
invisible(s$run(5L, 5L))
s$storeState()
copied <- s$copy()
reloaded <- reloadOf(s)
expectRange(copied, wide, "copy")
expectRange(reloaded, wide, "reload")
expect_identical(reloaded$predict(x, NULL), s$predict(x, NULL))
state <- s$state
# the fits are summed afresh when an engine is made again, so the draws agree
# to rounding
following <- s$run(0L, 5L)
expect_equal(copied$run(0L, 5L), following, tolerance = 1e-10)
expect_equal(reloaded$run(0L, 5L), following, tolerance = 1e-10)
# a state holds no range: it goes into a sampler that is on one
fresh <- make(offset = offset, keep = TRUE)
fresh$setResponseRange(wide)
expect_true(fresh$setState(state))
expect_equal(fresh$run(0L, 5L), following, tolerance = 1e-10)
# updateState = TRUE stores the state the call leaves
s <- make()
invisible(s$run(0L, 1L))
s$setResponseRange(narrow, updateState = TRUE)
expect_identical(s$state, stateOf(s$copy()))

# --- refusals ---------------------------------------------------------------
s <- make()
before <- stateOf(s)
for (bad in list(
  c(1, 1),
  c(2, 1),
  1,
  1:3,
  NULL,
  c(0, NA),
  c(0, Inf),
  c(-1, 1) * .Machine$double.xmax,
  c("0", "1"),
  list(0, 1)
)) {
  expect_error(
    s$setResponseRange(bad),
    "'range' must be c(lower, upper), lower below upper, with a finite width",
    fixed = TRUE
  )
}
expect_identical(stateOf(s), before)
expect_identical(recorded(s), range(y))

yBinary <- as.double(y > 1.5)
counts <- as.double(rpois(n, 3))
withoutRange <- list(
  probit = list(yBinary, "probit"),
  logistic = list(yBinary, "logistic"),
  ordinal = list(as.double(cut(y, 3L)), "ordinal"),
  nbinom = list(counts, "nbinom"),
  multinomial = list(factor(cut(y, 3L)), "multinomial"),
  hazard = list(cbind(sample(3L, n, TRUE), status), "hazard")
)
for (label in names(withoutRange)) {
  s <- dbarts(
    x,
    withoutRange[[label]][[1L]],
    family = withoutRange[[label]][[2L]],
    control = control,
    n.trees = 5L
  )
  expect_error(
    s$setResponseRange(wide),
    "only gaussian and aft (survival) samplers have a response range",
    fixed = TRUE,
    info = label
  )
}
frame <- data.frame(y, x)
for (formula in list(
  y ~ forest(x1) + forest(x1, basis = x2),
  y ~ forest(x1) + forest(x2)
)) {
  s <- dbarts(formula, frame, control = control)
  held <- recorded(s)
  expect_error(
    s$setResponseRange(wide),
    "$setResponseRange does not support a sampler that carries forest amplitudes",
    fixed = TRUE
  )
  expect_identical(recorded(s), held)
}
