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
build <- function(formula = y ~ x + g, ...) {
  sampler <- dbarts::dbarts(formula, d, control = control, n.trees = 3L, ...)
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
      "' data is missing variable required by the model: 'x'"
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
  "is missing variables required by the model: 'x, z'.*not the columns"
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
  "'x' data is missing variable required by the model: 'x'",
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

# a fit made from a matrix reads its columns out of a frame, sparse ones too
x <- cbind(a = d$x, b = d$z)
matrixFit <- dbarts::dbarts(x, d$y, control = control, n.trees = 3L)
invisible(matrixFit$run(2L, 3L))
frame <- data.frame(note = "text", b = d$z, a = d$x)
expect_equal(matrixFit$predict(frame), matrixFit$predict(x))
expect_error(
  matrixFit$predict(frame["a"]),
  "'x.test' data is missing variable required by the model: 'b'",
  fixed = TRUE
)
expect_error(
  matrixFit$predict(transform(frame, a = "u")),
  "column 'a' is numeric and cannot take labels",
  fixed = TRUE
)
