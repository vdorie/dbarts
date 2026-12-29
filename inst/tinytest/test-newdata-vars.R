# newdataVars says which columns new rows need for a formula's variables, what
# is kept from the fit, and what belongs to the training rows alone.

newdataVars <- dbarts:::newdataVars

set.seed(91L)
n <- 60L
d <- data.frame(
  x1 = rnorm(n),
  id = sample.int(n),
  g = rep_len(1:4, n),
  state = state.name[rep_len(1:20, n)]
)
d$y <- d$x1 + rnorm(n)
v <- rnorm(n)
k <- 2
sizes <- c(3, 1, 4, 1.5)
rows <- data.frame(
  x1 = rnorm(7L),
  id = 7:1,
  g = c(1, 1, 2, 3, 4, 4, 2),
  state = state.name[14:20]
)

# the answer for one expression: the columns it needs, or NA where it is held
needs <- function(expr, data = d, env = parent.frame()) {
  result <- newdataVars(list(term = expr), data, env)
  if (length(result$held) > 0L) NA else sort(result$columns$term)
}
# and its value on new rows
valueOn <- function(expr, newdata, data = d, env = parent.frame()) {
  eval(expr, newdata, newdataVars(list(term = expr), data, env)$env)
}

# a function of the user's is not run, nor is its code looked at
stops <- function(x) stop(v)
expect_identical(needs(quote(stops(x1))), "x1")
expect_identical(needs(quote(stops(x1) * v)), c("v", "x1"))
expect_identical(needs(quote(stops(x1 / mean(v)) * v[id])), c("id", "x1"))
expect_identical(needs(quote(stops(x1) * d$x1)), NA)
# what it is given is believed with it, however it is called, but not what is
# beside the call
for (expr in expression(
  stops(x1, v),
  stops(x1, d$x1),
  I(stops(x1, v) * k),
  sapply(x1, stops, v),
  mapply("stops", x1, v),
  do.call(stops, list(x1, v)),
  list(stops)[[1]](x1, v),
  (function(x, y) x * y)(x1, v),
  vapply(x1, function(x) stops(x) + v[1], 0)
)) {
  expect_identical(needs(expr), "x1", info = deparse1(expr))
}
expect_identical(needs(quote(sizes[[stops(g)]] * v)), c("g", "v"))
expect_identical(needs(quote(I(sapply(x1, stops) * v))), c("v", "x1"))
# a term of nothing else is of it
expect_identical(needs(quote(stops(v))), "v")

# the shape of the answer ------------------------------------------------------

result <- newdataVars(
  y ~ I(x1 * k) + sizes[g] + v + v:x1 + offset(log(abs(v))) + rates$v,
  d,
  env = list2env(list(rates = list(v = v)), parent = environment())
)
expect_identical(
  names(result),
  c("columns", "outside", "held", "unread", "env")
)
expect_identical(
  result$columns,
  list(
    `I(x1 * k)` = "x1",
    `sizes[g]` = "g",
    v = "v",
    x1 = "x1",
    `offset(log(abs(v)))` = "v",
    `rates$v` = "rates$v"
  )
)
expect_identical(result$outside, "v")
expect_identical(result$held, "rates$v")
expect_identical(result$env$k, 2)
expect_identical(result$env$sizes, sizes)
expect_false("v" %in% ls(result$env))

# a formula, its terms and the terms of a model frame are read alike, the last
# with what the frame made of poly()
frame <- model.frame(y ~ poly(x1, 2) + v, d)
for (formula in list(
  y ~ poly(x1, 2) + v,
  terms(frame),
  delete.response(terms(frame))
)) {
  result <- newdataVars(formula, d)
  expect_identical(
    result$columns,
    list(`poly(x1, 2)` = "x1", v = "v")
  )
}
expect_identical(names(newdataVars(~., d[c("x1", "g")])$columns), c("x1", "g"))
expect_identical(
  newdataVars(y ~ 1, d)$columns,
  structure(list(), names = character())
)

# without data every variable is outside it, and none is called so
x1 <- d$x1
result <- newdataVars(y ~ x1 + I(v * k))
expect_identical(result$columns, list(x1 = "x1", `I(v * k)` = "v"))
expect_identical(result$outside, character())
result <- newdataVars(~ stops(x1, v) + I(stops(x1) * v))
expect_identical(
  lapply(unname(result$columns), sort),
  rep(list(c("v", "x1")), 2L)
)
rm(x1)
# data may be a list or an environment, with a constant beside its columns
for (data in list(c(as.list(d), k = 5), list2env(c(as.list(d), k = 5)))) {
  expect_identical(needs(quote(I(x1 * k)), data), "x1")
  expect_equal(valueOn(quote(x1 * k), rows, data), rows$x1 * 5)
  expect_identical(newdataVars(~ x1 + v, data)$outside, "v")
}

# what is kept, asked for and held ---------------------------------------------

# a table with as many values as there are rows
abbreviations <- state.name[rev(1:50)]
areas <- state.area[rev(1:50)]
long <- rnorm(n)
scaled <- function(x, by = k) x * by
kept <- alist(
  x1 * k,
  sizes[g],
  long[g],
  scaled(x1),
  sapply(state, function(s) areas[abbreviations == s]),
  cumsum(x1) * k
)
for (expr in kept) {
  info <- deparse1(expr)
  expect_identical(
    needs(expr),
    intersect(names(d), all.vars(expr)),
    info = info
  )
  expect_equal(valueOn(expr, rows), eval(expr, rows), info = info)
}
layers <- array(rnorm(2 * n), c(n, 2L, 1L))
asked <- alist(
  v = v,
  v = t(v),
  v = ifelse(x1 > 0, get("v"), 0),
  v = cumsum(v),
  v = eval(str2lang("v * 2")),
  v = {
    v <- 2 * v
    v + x1
  },
  v = local({
    v <- v * 2
    x1 + v
  }),
  layers = layers[, 1, 1]
)
for (i in seq_along(asked)) {
  expect_identical(
    setdiff(needs(asked[[i]]), names(d)),
    names(asked)[i],
    info = deparse1(asked[[i]])
  )
}
assign("dbartsTestValues", v, envir = globalenv())
nested <- list(a = list(v = v))
held <- alist(
  ifelse(x1 > 0, globalenv()$dbartsTestValues, 0),
  x1 + rep(0:1, each = 30),
  nested$a$v,
  ifelse(x1 > 0, nested$a$v, 0),
  # what cannot be evaluated
  noSuchFunction(v)
)
for (expr in held) {
  expect_identical(needs(expr), NA, info = deparse1(expr))
}
rm("dbartsTestValues", envir = globalenv())
expect_identical(
  newdataVars(list(offset = quote(nested$a$v)), d, environment())$columns,
  list(offset = "offset")
)

# a column stored sparse, and a variable that is
if (requireNamespace("Matrix", quietly = TRUE)) {
  stored <- Matrix::Matrix(rep_len(c(0, 0, 3), n), sparse = TRUE)
  expect_identical(needs(quote(as.vector(stored))), "stored")
  expect_identical(needs(quote(x1 * as.vector(stored))), c("stored", "x1"))
}

# a column with a function's name is asked for where the values change with it
named <- cbind(d, mean = rnorm(n))
expect_identical(needs(quote(sapply(x1, mean)), named), "x1")
expect_identical(needs(quote(x1 * mean), named), c("mean", "x1"))

# a table's name is asked for where another place needs it of each row, so new
# rows that have it are read for both
expect_identical(needs(quote(v[id])), "id")
expect_identical(needs(quote(v + v[id])), c("id", "v"))
other <- cbind(rows, v = 1:7)
expect_equal(valueOn(quote(v + v[id]), other), 1:7 + 7:1)
result <- newdataVars(~ v + v[id], d)
expect_identical(result$columns, list(v = "v", `v[id]` = c("id", "v")))

# one that no training row makes a term read is not asked for: a constant or a
# table is kept, and one with a value for each row stops the evaluation that
# reads it, each time and once saved, never giving the training rows' values
gaps <- rbind(d, d)[seq_len(n), ]
gaps$x1[1:3] <- NA
for (expr in expression(
  ifelse(is.na(x1), v, x1),
  ifelse(is.na(x1), get("v"), x1)
)) {
  result <- newdataVars(list(term = expr), d, environment())
  expect_identical(result$columns$term, "x1")
  expect_identical(result$outside, character())
  expect_identical(result$unread, "v")
  again <- unserialize(serialize(result, NULL))
  for (env in list(result$env, result$env, again$env)) {
    expect_error(
      eval(expr, gaps, env),
      "'v' has one value for each training row"
    )
  }
  filled <- eval(expr, cbind(gaps, v = 0), result$env)
  expect_equal(filled, ifelse(is.na(gaps$x1), 0, gaps$x1))
  expect_equal(eval(expr, rows, result$env), rows$x1)
}
expect_equal(
  valueOn(quote(ifelse(is.na(x1), k, x1)), gaps)[1:4],
  c(2, 2, 2, d$x1[4L])
)
beside <- list(v = v)
expect_error(
  valueOn(quote(ifelse(is.na(x1), beside$v, x1)), gaps),
  "'beside' has values for the training rows"
)
# no column can stand for it
expect_identical(
  newdataVars(~ ifelse(is.na(x1), beside$v, x1), d)$unread,
  character()
)
named <- cbind(d, df = 1)
expect_identical(needs(quote(ifelse(is.na(x1), df, x1)), named), c("df", "x1"))
# a column of the data beside a constant
result <- newdataVars(~ ifelse(is.na(x1), g * k, x1), d)
expect_identical(result$columns[[1L]], "x1")
expect_identical(result$unread, "g")
# where the term calls a function of its name it is asked for
c <- v
expect_identical(needs(quote(ifelse(is.na(x1), c, c(2, 3)[1]))), c("c", "x1"))
rm(c)

# a list is data as a data frame is
expect_identical(
  newdataVars(y ~ ., as.list(d))$columns,
  newdataVars(y ~ ., d)$columns
)
# values for each row in one row of a wider array
expect_identical(needs(quote(array(v, c(1, length(v), 1)))), "v")

# the environment is the author's to change, whatever is kept in it
author <- function(formula, data) {
  needs <- newdataVars(formula, data)
  parent.env(needs$env) <- baseenv()
  needs
}
caller <- function() {
  inCaller <- 1
  result <- author(y ~ x1, d)
  # what the caller calls is found from its own frame still
  expect_identical(inCaller, 1)
  expect_true(exists("expect_true"))
  result
}
expect_false(exists("d", envir = caller()$env))
workspace <- y ~ x1
environment(workspace) <- globalenv()
beside <- parent.env(globalenv())
expect_false(exists("d", envir = author(workspace, d)$env))
expect_identical(parent.env(globalenv()), beside)

# a package's function that finds a variable of the workspace by a string
assign("ofWorkspace", rnorm(nrow(d)), envir = globalenv())
inPackage <- new.env(parent = asNamespace("stats"))
expect_identical(
  newdataVars(
    alist(a = ifelse(x1 > 0, get("ofWorkspace"), 0)),
    d,
    inPackage
  )$outside,
  "ofWorkspace"
)
rm("ofWorkspace", envir = globalenv())

# a column of a list or an environment that a function of the user's is given
# beside another is needed too, as of a data frame
twice <- function(x) 2 * x
columns <- data.frame(x1 = c(0.5, 1, 2), x2 = c(3, 5, 4))
for (data in list(columns, as.list(columns), list2env(as.list(columns)))) {
  result <- newdataVars(~ I(twice(x2) * x1), data)
  expect_identical(sort(result$columns[[1L]]), c("x1", "x2"))
}
# a table is none, whether shorter than the data, as long or longer, and a
# constant beside the columns does not say how many rows there are
popOf <- function(state, pops) pops[state]
states <- data.frame(state = c(2L, 1L, 2L, 2L), x1 = c(0.5, 1, 2, 3))
perState <- c(4, 1, 3, 2)
for (size in c(2L, 4L, 6L)) {
  pops <- seq_len(size) / 2
  for (data in list(states, as.list(states), list2env(as.list(states)))) {
    result <- newdataVars(~ popOf(state, pops), data)
    expect_identical(result$columns[[1L]], "state", info = size)
    result <- newdataVars(~ I(popOf(state, pops) * x1), data)
    expect_identical(sort(result$columns[[1L]]), c("state", "x1"), info = size)
  }
}
result <- newdataVars(~ I(twice(k) * perState), list2env(list(k = 2)))
expect_identical(result$outside, "perState")

# reading leaves the random stream as it was
set.seed(5L)
before <- .Random.seed
invisible(needs(quote(x1 + rnorm(length(x1)) + v)))
expect_identical(.Random.seed, before)

# what is refused --------------------------------------------------------------

expect_error(newdataVars("y ~ x1", d), "must be a formula or a named list")
expect_error(newdataVars(d, d), "must be a formula or a named list")
expect_error(newdataVars(alist(v), d, environment()), "must have a name")
expect_error(newdataVars(alist(a = v), d), "'env' must be given")
expect_error(newdataVars(alist(a = v), d, 1), "'env' must be an environment")
expect_error(newdataVars(y ~ x1, "d"), "'data' must be a data frame")
