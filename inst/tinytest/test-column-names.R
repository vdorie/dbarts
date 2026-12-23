# A column may have any name: the fit reads it as it reads a plain one, so the
# draws under an odd name are the draws under "v".

library(dbarts)

set.seed(1)
n <- 60L
d <- data.frame(v = runif(n, 1, 2), w = runif(n), y = rnorm(n))
d$y <- d$y + d$v

odd <- c(space = "the x", tick = "a`b", slash = "a\\b", newline = "a\nb")
renamed <- function(name, data = d) {
  names(data)[names(data) == "v"] <- name
  data
}
two <- function(name) call("+", as.name(name), quote(w))
asFormula <- function(response, rhs) {
  as.formula(call("~", response, rhs), env = globalenv())
}

fit <- function(formula, data, ...) {
  bart(
    formula,
    data,
    ...,
    n.trees = 5L,
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 2L
  )
}
draws <- function(model, newdata) {
  unname(list(model$yhat.train, predict(model, newdata)))
}

# ---- a formula naming the column ----
formulaDraws <- function(name) {
  data <- renamed(name)
  draws(fit(asFormula(quote(y), two(name)), data), data)
}
dotDraws <- function(name) {
  data <- renamed(name)
  draws(fit(y ~ ., data), data)
}
monotoneDraws <- function(name) {
  data <- renamed(name)
  model <- fit(
    asFormula(quote(y), two(name)),
    data,
    monotone = stats::setNames(1, name)
  )
  draws(model, data)
}
forestDraws <- function(name) {
  data <- renamed(name)
  formula <- asFormula(
    quote(y),
    call("+", quote(w), call("forest", as.name(name), basis = quote(w)))
  )
  draws(fit(formula, data), data)
}
multinomialDraws <- function(name) {
  data <- renamed(name)
  data$y <- gl(3L, 1L, n)
  draws(fit(asFormula(quote(y), two(name)), data), data)
}
# a sparse column a formula writes, under an odd name as well
namedSparseDraws <- function(name) {
  data <- renamed(name)
  sparse <- paste(name, "s")
  data[[sparse]] <- Matrix::sparseVector(x = c(1, 2), i = c(3L, 9L), length = n)
  formula <- asFormula(quote(y), call("+", two(name), as.name(sparse)))
  draws(fit(formula, data), data)
}
sparseDraws <- function(name) {
  data <- renamed(name)
  data$s <- Matrix::sparseVector(x = c(1, 2), i = c(3L, 9L), length = n)
  draws(fit(y ~ ., data), data)
}
# a data frame given as 'x' has no terms: its columns are read by name
frameDraws <- function(name) {
  x <- renamed(name)[c(name, "w")]
  draws(fit(x, d$y), x)
}
for (read in list(
  formulaDraws,
  dotDraws,
  monotoneDraws,
  forestDraws,
  multinomialDraws,
  namedSparseDraws,
  sparseDraws,
  frameDraws
)) {
  plain <- read("v")
  for (name in odd) {
    expect_identical(read(name), plain, info = encodeString(name))
  }
}

# names that read as code are names on a data frame given as 'x'
for (name in c("(v)", "a:b", "a - b", "1")) {
  expect_identical(frameDraws(name), frameDraws("v"), info = name)
}

# ---- pdbart finds the column, by its name or as written ----
for (name in odd) {
  data <- renamed(name)
  model <- fit(asFormula(quote(y), two(name)), data)
  byName <- pdbart(model, xind = name)
  written <- eval(call("pdbart", quote(model), xind = as.name(name)))
  expect_identical(written$fd, byName$fd, info = encodeString(name))
  expect_identical(length(byName$fd), 1L)
}

# ---- the response's name, on a fit keeping no data ----
for (name in c("the y", "a`b", "a - b")) {
  data <- d
  names(data)[3L] <- name
  formula <- asFormula(as.name(name), quote(v + w))
  records <- lapply(c(TRUE, FALSE), function(keep) {
    frame <- model.frame(dbartsData(
      formula,
      data,
      keep.data = keep,
      factors = "categorical"
    ))
    list(names(frame), attr(frame, "terms"))
  })
  expect_identical(records[[2L]][[1L]], c(name, "v", "w"), info = name)
  # the record names the response as lm's does, not as code it might read as
  reference <- terms(lm(formula, data))
  expect_identical(
    attr(records[[2L]][[2L]], "variables"),
    attr(reference, "variables"),
    info = name
  )
  expect_identical(
    rownames(attr(records[[2L]][[2L]], "factors")),
    rownames(attr(reference, "factors")),
    info = name
  )
}

# ---- a hazard fit's response is its events column ----
data <- d
data$t <- rep_len(1:3, n)
data[["the s"]] <- rep_len(c(1, 0), n)
formula <- asFormula(call("Surv", quote(t), as.name("the s")), quote(v + w))
formula[[2L]][[1L]] <- quote(survival::Surv)
sampler <- dbarts(
  formula,
  data,
  family = "hazard",
  control = dbartsControl(n.chains = 1L, n.threads = 1L),
  n.trees = 5L,
  verbose = FALSE
)
frame <- model.frame(sampler$data)
expect_identical(names(frame)[1L], "the s")
expect_identical(
  attr(attr(frame, "terms"), "variables")[[2L]],
  as.name("the s")
)

# ---- pdbart: a predictor whose name is a function's, and a variable of the
# caller's that holds names still read for what it holds ----
for (name in c("t", "c", "if", "@")) {
  data <- renamed(name)
  model <- fit(asFormula(quote(y), two(name)), data)
  written <- eval(call("pdbart", quote(model), xind = as.name(name)))
  expect_identical(
    written$fd,
    pdbart(model, xind = name)$fd,
    info = name
  )
}
# fit()'s call names its data 'data', which pdbart reads again
data <- d
model <- fit(y ~ v + w, data)
held <- "w"
expect_identical(pdbart(model, xind = held)$fd, pdbart(model, xind = "w")$fd)
# the default is each variable the formula reads, not each term
model <- fit(y ~ log(v) + w, data)
expect_identical(pdbart(model)$xlbs, c("v", "w"))

# ---- a formula hazard fit's new rows carry the period beside its columns ----
data <- renamed("the x")
data$t <- rep_len(1:3, n)
data$s <- rep_len(c(1, 0), n)
written <- asFormula(
  call("Surv", quote(t), quote(s)),
  call("+", as.name("the x"), quote(w))
)
written[[2L]][[1L]] <- quote(survival::Surv)
hazard <- fit(written, data, family = "hazard")
newRows <- cbind(data[1:4, ], period = c(1, 2, 3, 1))
framed <- fit(
  data[c("the x", "w")],
  survival::Surv(data$t, data$s),
  family = "hazard"
)
expect_identical(predict(hazard, newRows), predict(framed, newRows))

# ---- a column of a data frame 'x' that holds dates is refused by its name,
# a factor of several columns too ----
x <- data.frame(v = d$v, f = gl(3L, 1L, n))
model <- bartBT(
  x,
  d$y,
  ntree = 3L,
  ndpost = 2L,
  nskip = 1L,
  keeptrees = TRUE,
  verbose = FALSE
)
x$f <- as.POSIXlt(as.POSIXct("2026-01-01") + seq_len(n))
expect_error(predict(model, x), "column 'f' is a POSIXlt", fixed = TRUE)

# ---- what a frame cannot hold is refused at the fit ----
data <- d
data[["log(v)"]] <- data$w
expect_error(
  fit(y ~ log(v) + `log(v)`, data),
  "two variables of 'formula' are both named 'log(v)'",
  fixed = TRUE
)
expect_error(
  fit(log(v) ~ ., data),
  "both named 'log(v)'",
  fixed = TRUE
)
for (name in c("", NA)) {
  x <- d[c("v", "w")]
  names(x)[1L] <- name
  expect_error(fit(x, d$y), "has no name", info = name)
}
data <- d
names(data)[3L] <- "(weights)"
expect_error(
  fit(`(weights)` ~ v + w, data, weights = d$w),
  "the response cannot be named '(weights)'",
  fixed = TRUE
)

# ---- a response named as model.frame() would not name it keeps its name ----
for (name in c("(v)", "(Intercept)")) {
  data <- d
  names(data)[3L] <- name
  frame <- model.frame(dbartsData(
    asFormula(as.name(name), quote(v + w)),
    data,
    keep.data = FALSE
  ))
  expect_identical(names(frame)[1L], name, info = name)
}
