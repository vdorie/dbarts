# a user's data frame of predictors is read one way by every call that takes
# one: the fit's variables by name, the formula's terms computed, factors by
# label, columns the fit does not use ignored, and each mistake refused in one
# wording that names the argument

set.seed(11)
n <- 40L
d <- data.frame(
  x = rnorm(n),
  z = rexp(n) + 0.1,
  g = factor(rep(c("a", "b", "c"), length.out = n)),
  o = factor(
    rep(c("lo", "mid", "hi", "mid"), 10L),
    c("lo", "mid", "hi"),
    ordered = TRUE
  ),
  dt = as.Date("2020-01-01") + sample(50L, n)
)
d$y <- d$x + d$z + (d$g == "b") + rnorm(n, 0, 0.2)
new <- d[rev(seq_len(n)), ]
control <- dbarts::dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.samples = 3L,
  keepTrees = TRUE,
  updateState = FALSE
)
build <- function(formula = y ~ x + g, data = d, ...) {
  sampler <- dbarts::dbarts(formula, data, control = control, n.trees = 3L, ...)
  invisible(sampler$run(2L, 3L))
  sampler
}
train <- function(sampler) {
  unname(as.matrix(dbarts:::dataPredictors(sampler$data)))
}
test <- function(sampler) unname(as.matrix(sampler$data@x.test))
fit <- dbarts::bart(
  y ~ x + g,
  d,
  n.trees = 3L,
  n.burn = 2L,
  n.samples = 3L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE
)

# what each call makes of a frame, as one value to compare; the name is that of
# its argument
calls <- list(
  x.test = function(rows) build()$predict(rows),
  x.test = function(rows) {
    sampler <- build()
    sampler$setTestPredictor(rows)
    test(sampler)
  },
  x.test = function(rows) {
    sampler <- build()
    sampler$setTestPredictorAndOffset(rows, NULL)
    test(sampler)
  },
  newdata = function(rows) build()$getTrees(newdata = rows)$n,
  newdata = function(rows) {
    unname(as.matrix(dbarts::makeTestModelMatrix(build()$data, rows)))
  },
  newdata = function(rows) unname(predict(fit, rows)),
  test = function(rows) test(build(test = rows)),
  x = function(rows) {
    sampler <- build()
    sampler$setPredictor(rows, forceUpdate = TRUE)
    train(sampler)
  }
)
seeded <- function(call, rows) {
  set.seed(4)
  call(rows)
}
used <- new[c("x", "g")]
extra <- new
extra$note <- "text"
extra$when <- NA
asText <- transform(used, g = as.character(g))
scaled <- used
scaled$x <- matrix(scaled$x, ncol = 1L)
for (i in seq_along(calls)) {
  argument <- names(calls)[i]
  info <- paste(argument, i)
  expected <- seeded(calls[[i]], used)
  for (rows in list(used[2:1], extra, asText, scaled, as.list(used))) {
    expect_equal(seeded(calls[[i]], rows), expected, info = info)
  }
  expect_error(
    calls[[i]](new["g"]),
    paste0(
      "'",
      argument,
      "' has no column 'x', which the model needs"
    ),
    fixed = TRUE,
    info = info
  )
  expect_error(
    calls[[i]](transform(used, g = as.integer(g))),
    paste0(
      "column 'g' is categorical; give its values in '",
      argument,
      "' as a factor or character vector of its labels, not numbers"
    ),
    fixed = TRUE,
    info = info
  )
  expect_error(
    calls[[i]](transform(used, x = as.character(x))),
    paste0(
      "column 'x' is numeric and cannot take labels; give its values in '",
      argument,
      "' as numbers, not labels"
    ),
    fixed = TRUE,
    info = info
  )
  unknown <- transform(used, g = "q")
  expect_error(
    calls[[i]](unknown),
    if (argument == "x") {
      "column 'g' has label 'q' not among its training levels. Recode it"
    } else {
      paste0(
        "factor 'g' in '",
        argument,
        "' has a level not present in the training data: 'q'"
      )
    },
    fixed = TRUE,
    info = info
  )
}

# with factors as indicators, text for a number is refused in the same words
indicators <- build(factors = "indicators")
expect_error(
  indicators$predict(transform(used, x = as.character(x))),
  "column 'x' is numeric and cannot take labels; give its values in 'x.test'",
  fixed = TRUE
)
expect_equal(
  indicators$predict(extra),
  indicators$predict(used)
)

# a formula that computes a term is evaluated for that term, with the fit's
# basis, by the setter of training rows as by predict()
computed <- build(y ~ x + log(z) + poly(x, 2))
twin <- build(y ~ x + log(z) + poly(x, 2))
computed$setTestPredictor(new)
twin$setPredictor(new, forceUpdate = TRUE)
expect_equal(train(twin), test(computed))
expect_equal(train(twin)[, 2L], log(new$z))
expect_equal(train(twin)[, 3:4], unname(predict(poly(d$x, 2), new$x))[, 1:2])
# a frame that holds the computed columns alone lacks their variables
held <- model.frame(twin$data)[-1L]
expect_error(
  twin$setPredictor(held[names(held) != "x"]),
  "'x' has no columns 'x' and 'z', which the model needs; .*not the columns"
)
# and a column addressed by its own name is set by itself
twin$setPredictor(log(d$z), column = "log(z)", forceUpdate = TRUE)
expect_equal(train(twin)[, 2L], log(d$z))

# a date is its number of days, in a whole frame and in a column
dates <- build(y ~ x + dt)
dates$setPredictor(new, forceUpdate = TRUE)
expect_equal(train(dates)[, 2L], as.numeric(new$dt))
dates$setPredictor(d, column = "dt", forceUpdate = TRUE)
expect_equal(train(dates)[, 2L], as.numeric(d$dt))

# 'column' takes its columns out of a frame of several, in both setters
sampler <- build(test = d)
sampler$setPredictor(new, column = "x", forceUpdate = TRUE)
sampler$setTestPredictor(new, column = "g")
expect_equal(train(sampler)[, 1L], new$x)
expect_equal(train(sampler)[, 2L], as.integer(d$g) - 1)
expect_equal(test(sampler)[, 1L], d$x)
expect_equal(test(sampler)[, 2L], as.integer(new$g) - 1)
expect_error(
  sampler$setPredictor(new[c("z", "g")], column = "x"),
  "'x' has no column 'x', which the model needs",
  fixed = TRUE
)
# those of a matrix column or of a factor's indicators among them, which come
# from the variable they are named for, whatever else the frame holds
wide <- transform(d, M = I(cbind(a = z, b = rev(z))))
wider <- transform(new, M = I(cbind(a = z, b = rev(z))))
matrices <- build(y ~ M + x, wide)
matrices$setPredictor(wider, column = c("M.b", "M.a"), forceUpdate = TRUE)
expect_equal(train(matrices), unname(cbind(new$z, rev(new$z), d$x)))
parts <- build(factors = "indicators")
labels <- c("g.a", "g.b", "g.c")
parts$setPredictor(new, column = labels, forceUpdate = TRUE)
expect_equal(
  unname(dbarts:::dataPredictors(parts$data)[, labels]),
  unname(outer(as.character(new$g), levels(d$g), "==")) + 0
)
for (part in list(list(matrices, "M.a", wider), list(parts, "g.b", new))) {
  expect_error(
    part[[1L]]$setPredictor(part[[3L]], column = part[[2L]]),
    "'x' must have 1 column(s)",
    fixed = TRUE
  )
}

# under indicators, a declared level that no training row has is told as that
declared <- transform(d, g = factor(g, c(levels(g), "never")))
expect_error(
  build(data = declared, factors = "indicators")$setPredictor(
    transform(declared, g = replace(g, 1L, "never"))
  ),
  paste(
    "column 'g' has label 'never', which no training row has. Recode it to a",
    "level that one has, or create the sampler with factors = \"categorical\""
  ),
  fixed = TRUE
)

# $setData keeps the sampler's kind of a factor, whatever kind is given
set.seed(12)
ordered <- build(y ~ x + o + g)
other <- new
other$o <- as.character(other$o)
other$g <- factor(other$g, c("c", "a", "b"), ordered = TRUE)
ordered$setData(dbarts::dbartsData(y ~ x + o + g, other))
set.seed(12)
twin <- build(y ~ x + o + g)
twin$setData(dbarts::dbartsData(y ~ x + o + g, new))
expect_equal(train(ordered), train(twin))
expect_identical(ordered$data@varTypes, twin$data@varTypes)
set.seed(8)
draws <- ordered$run(0L, 3L)
set.seed(8)
expect_identical(draws, twin$run(0L, 3L))
expect_true(all(is.finite(ordered$copy()$run(0L, 1L)$train)))

# no rows give an answer of no rows
none <- used[0L, ]
expect_identical(dim(build()$predict(none)), c(0L, 3L))
expect_identical(dim(indicators$predict(none)), c(0L, 3L))
expect_identical(dim(computed$predict(new[0L, ])), c(0L, 3L))
expect_identical(dim(predict(fit, none)), c(3L, 0L))
live <- dbarts::dbarts(
  y ~ x + g,
  d,
  n.trees = 3L,
  control = dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE
  )
)
expect_identical(live$predict(none), numeric())
variance <- build(variance = 1)
expect_identical(
  lapply(variance$predict(none), dim),
  list(mean = c(0L, 3L), variance = c(0L, 3L))
)
# whose offset is read as any other
expect_identical(dim(build()$predict(none, numeric())), c(0L, 3L))
for (offset in list(1:5, c(NA, 1))) {
  expect_error(build()$predict(none, offset), "'offset.test'")
}
categories <- dbarts::dbarts(
  d["x"],
  d$g,
  family = "multinomial",
  control = control,
  n.trees = 3L
)
categories$setCategoryOffset(matrix(0.5, n, 3L))
invisible(categories$run(2L, 3L))
expect_identical(
  dim(categories$predict(d[0L, "x", drop = FALSE], matrix(0, 0L, 3L))),
  c(0L, dim(categories$predict(d["x"], matrix(0, n, 3L)))[-1L])
)
expect_error(
  categories$predict(d[0L, "x", drop = FALSE], matrix(0, 0L, 2L)),
  "'offset.test' must be a per-category matrix"
)

# a fit made from a matrix reads its columns out of a frame, sparse ones too,
# and those of a matrix column beside others
x <- cbind(a = d$x, b = d$z)
matrixFit <- dbarts::dbarts(x, d$y, control = control, n.trees = 3L)
invisible(matrixFit$run(2L, 3L))
frame <- data.frame(note = "text", b = d$z, a = d$x)
expect_equal(matrixFit$predict(frame), matrixFit$predict(x))
partFit <- dbarts::dbarts(
  cbind(M.a = d$x, M.b = d$z),
  d$y,
  control = control,
  n.trees = 3L
)
invisible(partFit$run(2L, 3L))
expect_equal(
  partFit$predict(transform(frame, M = I(cbind(b = b, a = a)))),
  partFit$predict(cbind(M.a = d$x, M.b = d$z))
)
expect_error(
  matrixFit$predict(frame["a"]),
  "'x.test' has no column 'b', which the model needs",
  fixed = TRUE
)
# a column that is itself one of the fit's holds no other's part
repeated <- cbind(a = d$x, a.1 = d$z)
expect_error(
  dbarts::dbarts(repeated, d$y, control = control)$setPredictor(frame),
  "'x' has no column 'a.1', which the model needs",
  fixed = TRUE
)
expect_error(
  matrixFit$predict(transform(frame, a = "u")),
  "column 'a' is numeric and cannot take labels",
  fixed = TRUE
)

# $setPredictor() says once what columns of a data frame it leaves out, the
# response and the offset's variable among them
leftOut <- function(expr) {
  said <- character()
  withCallingHandlers(expr, dbartsIgnoredColumnsWarning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  said
}
ignoring <- function(names) {
  paste0(
    "'x' has columns that are not predictors of the sampler, which were ",
    "ignored: ",
    names,
    " (said once per sampler)"
  )
}
sampler <- build(y ~ x + log(z) + offset(o2), transform(d, o2 = x))
some <- transform(d, o2 = z)[c("x", "o2", "z", "y")]
expect_identical(leftOut(sampler$predict(some)), character())
expect_identical(leftOut(sampler$setTestPredictor(some)), character())
expect_identical(
  leftOut(sampler$setPredictor(some[c("x", "z")])),
  character()
)
# a call that names the columns it takes leaves out nothing unsaid
expect_identical(
  leftOut(sampler$setPredictor(some, column = "x")),
  character()
)
expect_identical(
  leftOut(sampler$setPredictor(some)),
  ignoring("'o2' and 'y'")
)
expect_identical(leftOut(sampler$setPredictor(d)), character())
# a frame with nothing left out does not end the wait for one that has
sampler <- build(y ~ x)
for (names in list("x", "x", c("x", "y"), c("x", "z"))) {
  expect_identical(
    leftOut(sampler$setPredictor(d[names])),
    if ("y" %in% names) ignoring("'y'") else character()
  )
}
expect_identical(
  leftOut(build(d[c("x", "g")], d$y)$setPredictor(d[c("y", "g", "x")])),
  ignoring("'y'")
)
# of a fit made from a matrix, a matrix column and a factor's indicators are read
sampler <- dbarts::dbarts(
  dbarts::makeModelMatrixFromDataFrame(d[c("x", "g")]),
  d$y,
  control = control,
  n.trees = 3L
)
expect_identical(
  leftOut(sampler$setPredictor(d[c("x", "g", "z")])),
  ignoring("'z'")
)
# as an error it is raised with the predictors changed
sampler <- build(y ~ x)
expect_error(
  withCallingHandlers(
    sampler$setPredictor(new[c("x", "y")]),
    warning = function(w) stop(conditionMessage(w))
  ),
  "ignored: 'y'",
  fixed = TRUE
)
expect_equal(train(sampler)[, 1L], new$x)

# a date-time given for a column of dates is its date, and a date for one of
# date-times is that day's start, as c() makes them one
dated <- transform(d, tm = as.POSIXct("2020-03-01", tz = "UTC") + 3600 * 1:n)
other <- transform(
  dated,
  dt = as.POSIXct(format(rev(dt)), tz = "UTC") + 3600,
  tm = as.Date(rev(tm))
)
alike <- transform(dated, dt = rev(dt), tm = as.POSIXct(other$tm))
wanted <- cbind(as.numeric(alike$dt), as.numeric(alike$tm))
for (factors in c("categorical", "indicators")) {
  for (sampler in list(
    build(y ~ dt + tm + g, dated, factors = factors),
    build(dated[c("dt", "tm", "g")], dated$y, factors = factors)
  )) {
    expect_identical(sampler$predict(other), sampler$predict(alike))
    sampler$setTestPredictor(other)
    expect_equal(test(sampler)[, 1:2], wanted)
    sampler$setPredictor(other[c("dt", "tm", "g")])
    expect_equal(train(sampler)[, 1:2], wanted)
    sampler$setPredictor(dated[c("dt", "tm", "g")])
    sampler$setPredictor(other$dt, column = "dt", forceUpdate = TRUE)
    sampler$setPredictor(other["tm"], column = "tm", forceUpdate = TRUE)
    expect_equal(train(sampler)[, 1:2], wanted)
    expect_error(
      sampler$setData(dbarts::dbartsData(
        y ~ dt + tm + g,
        transform(dated, dt = other$dt),
        factors = factors
      )),
      paste0(
        "column 'dt' holds date-times and the sampler's holds dates; convert ",
        "it with as.Date()"
      ),
      fixed = TRUE
    )
    expect_error(
      sampler$setData(dbarts::dbartsData(
        y ~ dt + tm + g,
        transform(dated, tm = other$tm),
        factors = factors
      )),
      paste0(
        "column 'tm' holds dates and the sampler's holds date-times; convert ",
        "it with as.POSIXct()"
      ),
      fixed = TRUE
    )
    expect_equal(train(sampler)[, 1:2], wanted)
  }
}

# labels are taken for the factor that the formula makes of them
lettered <- transform(d, g = as.character(g))
sampler <- build(y ~ x + factor(g), lettered)
for (given in list(new["g"], transform(new["g"], g = as.character(g)))) {
  sampler$setPredictor(lettered["g"], column = "factor(g)", forceUpdate = TRUE)
  expect_equal(train(sampler)[, 2L], as.integer(d$g) - 1)
  sampler$setPredictor(given, column = "factor(g)", forceUpdate = TRUE)
  expect_equal(train(sampler)[, 2L], as.integer(new$g) - 1)
  sampler$setTestPredictor(d[c("x", "g")])
  sampler$setTestPredictor(given, column = "factor(g)")
  expect_equal(test(sampler)[, 2L], as.integer(new$g) - 1)
}

# one column is taken for one whatever its name, but not the variable for what
# the formula computes from it
sampler <- build(y ~ x + log(z))
expect_error(
  sampler$setPredictor(new["z"], column = "log(z)"),
  "'x' has no column 'log(z)', which the model needs",
  fixed = TRUE
)
expect_equal(train(sampler)[, 2L], log(d$z))
sampler$setPredictor(
  data.frame(any = log(new$z)),
  column = "log(z)",
  forceUpdate = TRUE
)
expect_equal(train(sampler)[, 2L], log(new$z))
sampler$setPredictor(new["z"], column = "x", forceUpdate = TRUE)
expect_equal(train(sampler)[, 1L], new$z)
