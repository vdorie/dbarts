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
data <- d
names(data)[3L] <- "(weights)"
expect_error(
  fit(`(weights)` ~ v + w, data, weights = d$w),
  "the response cannot be named '(weights)'",
  fixed = TRUE
)

# ---- a response named '(offset)' is read where no offset is given ----
offsetNamed <- d
names(offsetNamed)[3L] <- "(offset)"
model <- fit(`(offset)` ~ v + w, offsetNamed, test = d[1:5, ])
plain <- fit(y ~ v + w, d, test = d[1:5, ])
expect_identical(model$yhat.train, plain$yhat.train)
expect_identical(model$yhat.test, plain$yhat.test)
expect_error(
  fit(`(offset)` ~ v + w, offsetNamed, offset = d$w),
  "the response cannot be named '(offset)'",
  fixed = TRUE
)
expect_error(
  fit(`(offset)` ~ v + offset(w), offsetNamed),
  "the response cannot be named '(offset)'",
  fixed = TRUE
)
# the sampler's own offset goes beside the response, not over it
s <- dbarts(
  `(offset)` ~ v + w,
  offsetNamed,
  control = dbartsControl(n.chains = 1L, n.threads = 1L),
  n.trees = 3L,
  verbose = FALSE
)
s$setOffset(rep(1, n))
s$setOffset(NULL)
expect_identical(unname(dbarts:::dataResponse(s$data)), d$y)

# ---- an x frame whose names are empty, missing or repeated ----
x <- d[c("v", "w")]
newRows <- x[c(3L, 1L, 2L), ]
xbartDraws <- function(x) {
  xbart(
    x,
    d$y,
    n.trees = 3L,
    n.reps = 2L,
    n.burn = c(2L, 1L),
    n.threads = 1L,
    seed = 2L,
    verbose = FALSE
  )
}
plain <- fit(x, d$y, test = newRows)
unclear <- list(c("", "w"), c(NA, "w"), c("v", ""), c("", ""), c("v", "v"))
for (names in unclear) {
  info <- paste(names, collapse = "/")
  odd <- setNames(x, names)
  model <- suppressWarnings(fit(odd, d$y, test = odd[c(3L, 1L, 2L), ]))
  expect_identical(model$yhat.train, plain$yhat.train, info = info)
  expect_identical(model$yhat.test, plain$yhat.test, info = info)
  expect_identical(
    suppressWarnings(predict(model, odd)),
    predict(plain, x),
    info = info
  )
  expect_identical(
    suppressWarnings(xbartDraws(odd)),
    xbartDraws(x),
    info = info
  )
  expect_error(
    predict(model, x),
    "needs the same column names in the same order",
    info = info
  )
}
# a factor column with no name
x <- data.frame(v = d$v, f = gl(3L, 1L, n))
plain <- fit(x, d$y)
odd <- setNames(x, c("v", ""))
model <- fit(odd, d$y)
expect_identical(predict(model, odd[1:5, ]), predict(plain, x[1:5, ]))

# ---- a predictor named as another column of the sampler's frame ----
x <- data.frame(v = d$v, f = gl(3L, 1L, n))
for (name in c("y", "(weights)", "(offset)")) {
  names(x)[1L] <- name
  s <- fit(x, d$y, keepSampler = TRUE)$fit
  expect_identical(
    unname(dbarts:::dataPredictors(s$data)[, 1L]),
    d$v,
    info = name
  )
}

# ---- partial dependence on the second of two columns of one name ----
x <- d[c("v", "w")]
levs <- list(c(1.2, 1.8))
plain <- pdbart(fit(x, d$y), xind = 2L, levs = levs, pl = FALSE)
odd <- setNames(x, c("v", "v"))
model <- suppressWarnings(fit(odd, d$y))
expect_identical(pdbart(model, xind = 2L, levs = levs, pl = FALSE)$fd, plain$fd)

# ---- a variable of the caller's names the column it holds, not itself ----
data <- d
model <- fit(y ~ v + w, data)
w <- "v"
expect_identical(pdbart(model, xind = w)$xlbs, "v")
rm(w)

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

# ---- model.frame() reads every column by place ----
# the response comes first and each predictor after it, whatever it is named
placed <- function(x, ...) {
  data <- dbartsData(x, d$y, ...)
  s <- dbarts(
    data,
    control = dbartsControl(n.chains = 1L, n.threads = 1L),
    n.trees = 3L,
    verbose = FALSE
  )
  list(model.frame(data), model.frame(s$data))
}
f <- gl(3L, 1L, n)
columns <- list(v = d$v, w = d$w)
for (names in list(
  c("y", "w"),
  c("v", "v"),
  c("", ""),
  c(NA, "w"),
  c("(weights)", "w"),
  c("(offset)", "w")
)) {
  info <- paste(names, collapse = "/")
  for (frame in placed(setNames(as.data.frame(columns), names))) {
    # the response's own name gives way to a predictor's
    expect_identical(
      names(frame),
      c(if ("y" %in% names) "y.1" else "y", names),
      info = info
    )
    expect_identical(unname(as.list(frame)[1L:3L]), list(d$y, d$v, d$w))
  }
  # a sampler's frame has the terms model.response() reads
  frame <- placed(setNames(as.data.frame(columns), names))[[2L]]
  expect_identical(unname(model.response(frame)), d$y, info = info)
}
for (frame in placed(setNames(data.frame(d$v, f), c("v", "")))) {
  expect_identical(names(frame), c("y", "v", ""))
  expect_identical(frame[[3L]], f)
}
for (frame in placed(setNames(data.frame(f, f), c("g", "g")))) {
  expect_identical(names(frame), c("y", "g", "g"))
  expect_identical(list(frame[[2L]], frame[[3L]]), list(f, f))
}
# a response named '(offset)' keeps its column beside the sampler's offset
s <- dbarts(
  `(offset)` ~ v + w,
  offsetNamed,
  control = dbartsControl(n.chains = 1L, n.threads = 1L),
  n.trees = 3L,
  verbose = FALSE
)
s$setOffset(d$w)
frame <- model.frame(s$data)
expect_identical(names(frame), c("(offset)", "v", "w", "(offset).1"))
expect_identical(unname(frame[[1L]]), d$y)
expect_identical(unname(frame[[4L]]), d$w)
