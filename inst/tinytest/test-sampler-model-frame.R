# A sampler's data hold the model frame: model.frame(s$data) reads it like
# lm's frame, the setters write their own columns, and x, y, weights and
# offset are stand-ins that stop where a read would be of the old storage.

set.seed(81)
n <- 40L
d <- data.frame(
  y = rnorm(n),
  x2 = rnorm(n),
  w = rnorm(n),
  x = rnorm(n),
  f = factor(sample(letters[1:3], n, TRUE)),
  ch = sample(c("u", "v"), n, TRUE),
  stringsAsFactors = FALSE
)
X <- matrix(rnorm(n * 2L), n)
ctl <- dbarts::dbartsControl(n.threads = 1L, verbose = FALSE)
make <- function(...) {
  eval(substitute(
    dbarts::dbarts(..., control = ctl, n.trees = 5L),
    list(...)
  ))
}

# the frame is lm's frame, names, classes and values
for (f in list(
  y ~ X,
  y ~ scale(x2),
  y ~ cbind(q = x),
  y ~ poly(w, 2),
  y ~ f + ch + w
)) {
  mine <- model.frame(make(f, d)$data)
  theirs <- model.frame(lm(f, d))
  info <- paste(deparse(f), collapse = "")
  expect_identical(names(mine), names(theirs), info = info)
  expect_identical(lapply(mine, class), lapply(theirs, class), info = info)
  expect_equal(as.list(mine), as.list(theirs), info = info)
}

# the matrix interface: y and x, the matrix held whole as it was given
s <- make(X, d$y)
expect_identical(names(model.frame(s$data)), c("y", "x"))
expect_identical(model.frame(s$data)$x, X)
colnames(X) <- c("a", "b")
expect_identical(model.frame(make(X, d$y)$data)$x, X)
Xi <- matrix(sample(1:5, 2L * n, TRUE), n)
expect_identical(model.frame(make(Xi, d$y)$data)$x, Xi + 0)
Xs <- Matrix::Matrix(X * (abs(X) > 0.5), sparse = TRUE)
expect_identical(model.frame(make(Xs, d$y)$data)$x, Xs)
expect_identical(
  names(model.frame(make(d[c("x2", "f")], d$y)$data)),
  c("y", "x2", "f")
)

# a hazard fit: the person-period rows, the 0/1 events under the status's own
# name, the period last
d$t <- rexp(n) + 0.1
d$st <- rbinom(n, 1L, 0.7)
hz <- make(survival::Surv(t, st) ~ x2 + f, d, family = "hazard")
frame <- model.frame(hz$data)
expect_identical(names(frame), c("st", "x2", "f", "period"))
expect_identical(nrow(frame), length(dbarts:::dataResponse(hz$data)))
expect_identical(
  unname(model.response(frame)),
  dbarts:::dataResponse(hz$data)
)
expect_true(all(model.response(frame) %in% 0:1))
aft <- make(survival::Surv(t, st) ~ x2 + f, d, family = "aft")
expect_inherits(model.frame(aft$data)[[1L]], "Surv")
expect_equal(
  unclass(model.frame(aft$data)[[1L]])[, 1L],
  d$t,
  check.attributes = FALSE
)

# each setter writes its own column, and what a copy or a reload re-creates
# from is what it was given
s <- make(y ~ x2 + w, d, weights = rep(1, n))
newY <- rnorm(n)
s$setResponse(newY)
expect_equal(unname(model.response(model.frame(s$data))), newY)
newW <- runif(n, 1, 2)
s$setWeights(newW)
expect_equal(unname(model.weights(model.frame(s$data))), newW)
newO <- rnorm(n)
s$setOffset(newO)
expect_equal(unname(model.offset(model.frame(s$data))), newO)
s$setOffset(NULL)
expect_null(model.offset(model.frame(s$data)))
newP <- rnorm(n)
invisible(s$setPredictor(newP, 2L))
expect_equal(model.frame(s$data)$w, newP)
for (copied in list(s$copy(), unserialize(serialize(s, NULL)))) {
  expect_equal(unname(model.response(model.frame(copied$data))), newY)
  expect_equal(unname(model.weights(model.frame(copied$data))), newW)
  expect_equal(model.frame(copied$data)$w, newP)
}
# a matrix term's column writes into the term, whole
sp <- make(y ~ poly(w, 2), d)
column <- rnorm(n)
invisible(sp$setPredictor(column, 1L))
expect_equal(unname(model.frame(sp$data)[[2L]][, 1L]), column)
expect_identical(dim(model.frame(sp$data)[[2L]]), c(n, 2L))

# the stand-ins stop at an old read and answer a record's attributes
s <- make(y ~ x2 + f, d)
expect_error(nrow(s$data@x), "model.frame", fixed = TRUE)
expect_error(s$data@y[1L], "model.frame", fixed = TRUE)
expect_identical(attr(s$data@x, "term.labels"), c("x2", "f"))
expect_identical(attr(s$data@x, "factor.levels")[[2L]], c("a", "b", "c"))
expect_true(is.null(s$data@weights))

# the refusals worded from the sampler's data read as they did when the data
# held the matrix: a leaf covariate's column by name, or by position where the
# matrix has no names
refusal <- function(expr) tryCatch(expr, error = conditionMessage)
inf <- d$x2
inf[3L] <- Inf
named <- make(y ~ x2 + w, d, leaf.prior = dbarts::dbartsPriors$linear("x2"))
infinite <- paste0(
  " holds an infinite value (row 3), which a linear leaf cannot center and ",
  "scale; drop it from linear(), or replace its infinite values"
)
expect_identical(
  refusal(named$setPredictor(inf, "x2")),
  paste0("$setPredictor: the leaf covariate \"x2\"", infinite)
)
Xl <- cbind(a = d$x2, b = d$w)
byName <- make(Xl, d$y, leaf.prior = dbarts::dbartsPriors$linear(1L))
Xl[3L, 1L] <- Inf
expect_identical(
  refusal(byName$setPredictor(Xl)),
  paste0("$setPredictor: the leaf covariate \"a\"", infinite)
)
Xu <- unname(cbind(d$x2, d$w))
unnamedSampler <- make(Xu, d$y, leaf.prior = dbarts::dbartsPriors$linear(1L))
Xu[3L, 1L] <- Inf
expect_identical(
  refusal(unnamedSampler$setPredictor(Xu)),
  paste0("$setPredictor: the leaf covariate in column 1", infinite)
)

# model.response(), model.weights() and model.offset() read the frame of a
# formula sampler and of a matrix-interface sampler alike
wts <- runif(n, 1, 2)
off <- rnorm(n)
fs <- make(y ~ x2 + w, d, weights = wts, offset = off)
ms <- make(cbind(x2 = d$x2, w = d$w), d$y, weights = wts, offset = off)
for (s in list(fs, ms)) {
  frame <- model.frame(s$data)
  expect_equal(unname(model.response(frame)), d$y)
  expect_equal(unname(model.weights(frame)), wts)
  expect_equal(unname(model.offset(frame)), off)
}
expect_identical(attr(terms(model.frame(ms$data)), "response"), 1L)

# an object built from an environment holds the frame as a sampler's data do
e <- new.env()
e$y <- d$y
e$x <- d$x2
fromEnv <- dbarts::dbartsData(y ~ x, data = e)
expect_inherits(fromEnv@x, "dbartsStandIn")
expect_error(nrow(fromEnv@x), "model.frame", fixed = TRUE)
expect_equal(unname(model.response(model.frame(fromEnv))), d$y)
expect_equal(
  unname(make(fromEnv)$data@model.frame[["x"]]),
  d$x2
)
expect_false(inherits(
  dbarts::dbartsData(y ~ x, data = e, keep.data = FALSE)@x,
  "dbartsStandIn"
))
