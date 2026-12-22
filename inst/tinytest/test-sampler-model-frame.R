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
expect_null(attr(s$data@x, "factor.levels"))
expect_identical(levels(model.frame(s$data)$f), c("a", "b", "c"))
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

# the frame against lm's or glm's for the families that change the response or
# the offset: the response compared as it is held, a factor as a factor
d$o1 <- rnorm(n)
d$o2 <- rnorm(n)
d$cnt <- rpois(n, 3L)
d$yf <- factor(sample(c("lo", "hi"), n, TRUE))
d$yo <- factor(
  sample(c("L", "M", "H"), n, TRUE),
  levels = c("L", "M", "H"),
  ordered = TRUE
)
d$ym <- factor(sample(c("p", "q", "r"), n, TRUE))

# offset() terms leave the formula, and their sum is the (offset) column
frame <- model.frame(make(y ~ w + offset(o1) + offset(o2), d)$data)
theirs <- model.frame(lm(y ~ w + offset(o1) + offset(o2), d))
expect_identical(names(frame), c("y", "w", "(offset)"))
expect_equal(frame$y, theirs$y)
expect_equal(frame$w, theirs$w)
expect_equal(model.offset(frame), model.offset(theirs))

# a factor response under probit comes back a factor of its levels
frame <- model.frame(make(yf ~ w + x2, d, family = "probit")$data)
theirs <- model.frame(glm(yf ~ w + x2, binomial, d))
expect_identical(model.response(frame), model.response(theirs))
expect_identical(names(frame), names(theirs))

# an ordinal response comes back the factor it was, ordered, its levels in order
sampler <- make(yo ~ w + x2, d, family = "ordinal")
frame <- model.frame(sampler$data)
theirs <- model.frame(lm(as.numeric(yo) ~ w + x2, d))
expect_identical(unname(model.response(frame)), d$yo)
expect_equal(frame$w, theirs$w)
expect_equal(frame$x2, theirs$x2)
expect_identical(model.frame(sampler$copy()$data)[[1L]], frame[[1L]])
sampler$setResponse(rev(as.integer(d$yo)))
expect_identical(unname(model.response(model.frame(sampler$data))), rev(d$yo))

# a binomial cbind() response is the count matrix as the formula wrote it
frame <- model.frame(
  make(cbind(cnt, 10L - cnt) ~ w + x2, d, family = binomial)$data
)
theirs <- model.frame(glm(cbind(cnt, 10L - cnt) ~ w + x2, binomial, d))
expect_equal(unname(frame[[1L]]), unname(theirs[[1L]]))
expect_identical(dim(frame[[1L]]), dim(theirs[[1L]]))

# a multinomial factor is its one-hot matrix of levels
frame <- model.frame(
  make(
    as.matrix(d[c("w", "x2")]),
    d$ym,
    family = "multinomial"
  )$data
)
expect_equal(
  unname(frame[[1L]]),
  unname(model.matrix(~ 0 + ym, d)),
  check.attributes = FALSE
)

# a stand-in follows its setter: absent after NULL, present after a value
unweighted <- make(y ~ w + x2, d)
expect_true(is.null(unweighted$data@weights))
expect_true(is.null(unweighted$data@offset))
unweighted$setOffset(rnorm(n))
expect_inherits(unweighted$data@offset, "dbartsStandIn")
unweighted$setOffset(NULL)
expect_true(is.null(unweighted$data@offset))
unweighted$setWeights(runif(n, 1, 2))
expect_inherits(unweighted$data@weights, "dbartsStandIn")

# the indicators design is the one a separately built data object has, for the
# sampler, its copy, and after a column setter
indicators <- make(y ~ w + f, d, factors = "indicators")
built <- as.vector(
  dbartsData(y ~ w + f, d, factors = "indicators", keep.data = FALSE)@x
)
expect_identical(as.vector(dbarts:::engineData(indicators$data)@x), built)
expect_identical(
  as.vector(dbarts:::engineData(indicators$copy()$data)@x),
  built
)
newW <- rnorm(n)
invisible(indicators$setPredictor(newW, 1L))
dNew <- d
dNew$w <- newW
builtNew <- as.vector(
  dbartsData(y ~ w + f, dNew, factors = "indicators", keep.data = FALSE)@x
)
expect_identical(
  as.vector(dbarts:::engineData(indicators$copy()$data)@x),
  builtNew
)
expect_identical(ncol(dbarts:::engineData(indicators$data)@x), 4L)

# under indicators a character column reads as its factor does, whatever the
# number of its values: none leaves no column, two leave one, named for the
# second, and three a matrix; the block-holding object reads the same
coded <- data.frame(
  y = d$y,
  w = d$w,
  one = "u",
  two = rep_len(c("u", "v"), n),
  three = rep_len(c("u", "v", "z"), n),
  flag = rep_len(c(TRUE, FALSE), n),
  stringsAsFactors = FALSE
)
asFactors <- coded
for (name in c("one", "two", "three")) {
  asFactors[[name]] <- factor(coded[[name]])
}
asFactors$flag <- as.numeric(coded$flag)
frameColumns <- list(
  one = c("y", "w"),
  two = c("y", "w", "two.v"),
  three = c("y", "w", "three"),
  flag = c("y", "w", "flag")
)
columnsOf <- function(object) lapply(model.frame(object), identity)
for (name in names(frameColumns)) {
  f <- reformulate(c("w", name), "y")
  frames <- list()
  for (kind in c("coded", "asFactors")) {
    data <- list(coded = coded, asFactors = asFactors)[[kind]]
    s <- dbarts::dbarts(
      f,
      data,
      control = dbarts::dbartsControl(
        n.threads = 1L,
        n.chains = 1L,
        keepTrees = TRUE,
        n.samples = 3L
      ),
      n.trees = 5L,
      factors = "indicators",
      seed = 5L
    )
    info <- paste(name, kind)
    first <- columnsOf(s$data)
    expect_identical(names(first), frameColumns[[name]], info = info)
    expect_identical(
      columnsOf(dbartsData(f, data, factors = "indicators", keep.data = FALSE)),
      first,
      info = info
    )
    invisible(s$run(1L, 3L))
    predicted <- s$predict(data[1:7, ])
    s$setData(dbartsData(f, data[n:1, ], factors = "indicators"))
    frames[[kind]] <- list(
      first = first,
      predicted = predicted,
      reversed = columnsOf(s$data),
      again = s$predict(data[1:7, ])
    )
    expect_identical(
      lapply(frames[[kind]]$reversed, function(column) {
        if (is.matrix(column)) column[n:1, ] else column[n:1]
      }),
      first,
      info = info
    )
  }
  expect_identical(frames$coded, frames$asFactors, info = name)
}
expect_identical(
  model.frame(make(y ~ w + two, coded, factors = "indicators")$data)$two.v,
  as.numeric(coded$two == "v")
)
expect_identical(
  colnames(
    model.frame(make(y ~ w + three, coded, factors = "indicators")$data)$three
  ),
  c("u", "v", "z")
)

# an aft frame holds the times as given, and a status-only change keeps them
d$t <- rexp(n) + 0.1
d$st <- rbinom(n, 1L, 0.7)
aft <- make(survival::Surv(t, st) ~ w, d, family = "aft")
expect_identical(
  unclass(model.response(model.frame(aft$data))),
  unclass(model.response(model.frame(survival::survreg(
    survival::Surv(t, st) ~ w,
    d
  ))))
)
before <- dbarts:::dataResponse(aft$data)
y <- model.response(model.frame(aft$data))
aft$setResponse(survival::Surv(y[, "time"], 1 - d$st))
expect_identical(dbarts:::dataResponse(aft$data), before)
expect_identical(unname(dbarts:::dataStatus(aft$data)), as.double(1 - d$st))

# the frame's row names are the data's, as lm's frame has them
named <- d
rownames(named) <- paste0("r", seq_len(n))
expect_identical(
  rownames(model.frame(make(y ~ w + x2, named)$data)),
  rownames(model.frame(lm(y ~ w + x2, named)))
)

# a data frame given to the matrix interface has the terms of its own columns
frame <- model.frame(make(d[c("w", "x2")], d$y)$data)
expect_identical(names(frame), c("y", "w", "x2"))
expect_identical(attr(terms(frame), "term.labels"), c("w", "x2"))

# the matrix interface's aft times show as given
aftMatrix <- suppressMessages(dbarts(
  as.matrix(d[c("w", "x2")]),
  survival::Surv(d$t, d$st),
  control = dbartsControl(n.threads = 1L, verbose = FALSE),
  n.trees = 5L,
  family = "aft"
))
expect_identical(
  unname(unclass(model.response(model.frame(aftMatrix$data)))[, "time"]),
  d$t
)
