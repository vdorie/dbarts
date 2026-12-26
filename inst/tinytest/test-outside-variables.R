# A formula may use a variable that is not a column of the fit's data. New rows
# that have a column of its name are read there. Where they have none, a value
# for each training row is refused, and one value for all rows is the fit's.

set.seed(71L)
n <- 40L
d <- data.frame(x1 = rnorm(n), g = rep(1:4, 10L), h = gl(8L, 5L))
v <- rnorm(n)
k <- 2
d$y <- d$x1 + 2 * v + rnorm(n, 0, 0.2)
d$z <- as.integer(d$y > 0)
d$semi <- ifelse(d$z == 1L, exp(d$y / 4), 0)
d$count <- rep(1:3, length.out = n)
# the same fits with every variable a column, to compare with
whole <- cbind(d, v = v)

args <- list(
  n.trees = 5L,
  n.samples = 6L,
  n.burn = 4L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
)
settings <- c(args, list(keepTrees = TRUE, seed = 3L))
# the other arguments stay as they are written
fitTo <- function(formula, data = d, ...) {
  written <- as.list(substitute(list(...)))[-1L]
  call <- as.call(c(quote(bart), list(formula, data), written, settings))
  suppressMessages(suppressWarnings(eval(call, parent.frame())))
}
# as many new rows as training rows, and fewer: the number decides nothing
newRows <- list(
  data.frame(x1 = rnorm(n), g = rev(d$g), h = d$h, v = rnorm(n)),
  data.frame(x1 = rnorm(9L), g = d$g[1:9], h = d$h[1:9], v = rnorm(9L))
)
without <- function(rows) rows[setdiff(names(rows), "v")]
lacking <- "'v' is not a column of the fit's data .* add a column 'v'"

# every door -----------------------------------------------------------------

groups <- rep(1:4, each = 10L)
byGroup <- function(formula, data, ...) {
  suppressWarnings(do.call(
    rbart_vi,
    c(list(formula, data, group.by = groups, ...), settings)
  ))
}
doors <- list(
  gaussian = list(y ~ x1 + v, list()),
  term = list(y ~ x1 + poly(v, 2), list()),
  offset = list(y ~ x1 + offset(v), list()),
  hurdle = list(semi ~ x1 + v, list(family = "hurdle.lognormal")),
  multinomial = list(factor(count) ~ x1 + v, list(family = "multinomial")),
  ordinal = list(ordered(count) ~ x1 + v, list(family = "ordinal")),
  negbin = list(count ~ x1 + v, list(family = "nbinom"))
)
for (name in names(doors)) {
  door <- doors[[name]]
  outside <- do.call(fitTo, c(list(door[[1L]], d), door[[2L]]))
  inside <- do.call(fitTo, c(list(door[[1L]], whole), door[[2L]]))
  for (rows in newRows) {
    expect_equal(predict(outside, rows), predict(inside, rows), info = name)
    expect_error(predict(outside, without(rows)), lacking, info = name)
  }
}
for (rows in newRows) {
  tested <- function(data) fitTo(y ~ x1 + v, data, test = rows)$yhat.test
  expect_equal(tested(d), tested(whole))
  expect_error(fitTo(y ~ x1 + v, test = without(rows)), lacking)
  expect_error(
    fitTo(y ~ x1 + offset(v), test = without(rows)),
    lacking
  )
}

outside <- byGroup(y ~ x1 + v, d)
inside <- byGroup(y ~ x1 + v, whole)
for (rows in newRows) {
  of <- groups[seq_len(nrow(rows))]
  expect_equal(
    predict(outside, rows, group.by = of),
    predict(inside, rows, group.by = of)
  )
  expect_error(predict(outside, without(rows), group.by = of), lacking)
}

control <- dbartsControl(n.chains = 1L, n.threads = 1L)
samplerOf <- function(data) {
  dbarts(y ~ x1 + v, data, n.trees = 5L, control = control, sigest = 1)
}
outside <- samplerOf(d)
inside <- samplerOf(whole)
for (rows in newRows) {
  expect_equal(outside$predict(rows), inside$predict(rows))
  expect_error(outside$predict(without(rows)), lacking)
  outside$setTestPredictor(rows)
  expect_equal(unname(outside$data@x.test[, "v"]), rows$v)
  expect_error(outside$setTestPredictor(without(rows)), lacking)
}

if (requireNamespace("survival", quietly = TRUE)) {
  d$time <- rep(c(1, 2, 3, 3), 10L)
  d$status <- rep(c(1, 1, 0, 1, 1), 8L)
  hazardOf <- function(data) {
    fitTo(survival::Surv(time, status) ~ x1 + v, data)
  }
  outside <- hazardOf(d)
  inside <- hazardOf(cbind(d, v = v))
  for (rows in newRows) {
    expect_equal(
      survivalProbabilities(outside, 1:2, newdata = rows),
      survivalProbabilities(inside, 1:2, newdata = rows)
    )
    expect_error(
      survivalProbabilities(outside, 1:2, newdata = without(rows)),
      lacking
    )
  }
}

# the offset argument and the weights -----------------------------------------

outside <- fitTo(y ~ x1, offset = v / 2)
inside <- fitTo(y ~ x1, whole, offset = v / 2)
for (rows in newRows) {
  expect_equal(predict(outside, rows), predict(inside, rows))
  expect_error(
    predict(outside, without(rows)),
    "'v/2', which has one value for each training row"
  )
}
expect_error(
  fitTo(y ~ x1, offset = v / 2, test = without(newRows[[1L]])),
  "'v/2', which has one value for each training row"
)

# model.frame and model.matrix ------------------------------------------------

outside <- fitTo(y ~ x1 + v)
rows <- cbind(newRows[[2L]], y = 0)
expect_equal(model.frame(outside, data = rows)$v, rows$v)
expect_equal(unname(model.matrix(outside, data = rows)[, "v"]), rows$v)
expect_error(model.frame(outside, data = without(rows)), lacking)
expect_error(model.matrix(outside, data = without(rows)), lacking)
# the fit's own rows have the fit's values
expect_equal(model.frame(outside)$v, v)
expect_equal(model.frame(outside, subset = 1:5)$v, v[1:5])
outside <- fitTo(y ~ x1, weights = abs(v), offset = v)
expect_error(model.frame(outside, data = without(rows)), "one value|no value")
expect_equal(
  model.frame(outside, data = rows)[["(offset)"]],
  rows$v
)

# one value for all rows, or a table that a column indexes --------------------

knots <- c(-0.5, 0.5)
table <- c(3, 1, 4, 1.5)
state <- setNames(rnorm(8L), levels(d$h))
constant <- fitTo(
  y ~ I(x1 * k) + splines::ns(x1, knots = knots) + table[g] + state[h]
)
fixed <- fitTo(
  y ~
    I(x1 * 2) +
    splines::ns(x1, knots = c(-0.5, 0.5)) +
    table[g] +
    state[h]
)
for (rows in newRows) {
  expect_equal(predict(constant, rows), predict(fixed, rows))
}
# the table has as many values as the fit has rows
long <- rnorm(n)
expect_equal(
  predict(fitTo(y ~ x1, offset = long[g]), newRows[[2L]]),
  predict(fitTo(y ~ x1), newRows[[2L]]) *
    0 +
    predict(
      fitTo(y ~ x1, offset = c(long[1:4])[g]),
      newRows[[2L]]
    )
)
# a column of that name in the new rows is read, as lm reads it
rows <- cbind(newRows[[2L]], k = 5)
sampler <- dbarts(y ~ I(x1 * k), d, n.trees = 5L, control = control, sigest = 1)
sampler$setTestPredictor(rows)
expect_equal(as.vector(sampler$data@x.test), rows$x1 * 5)
sampler$setTestPredictor(newRows[[2L]])
expect_equal(as.vector(sampler$data@x.test), rows$x1 * 2)

# a term is evaluated as written, where it was written ------------------------

rates <- list(v = v)
settingsList <- list(k = 3)
inList <- function() {
  v <- numeric(n)
  k <- 100
  list(
    fitTo(y ~ x1 + with(rates, v)),
    dbarts(
      y ~ with(settingsList, x1 * k),
      d,
      n.trees = 5L,
      control = control,
      sigest = 1
    )
  )
}
fits <- inList()
expect_error(predict(fits[[1L]], newRows[[1L]]), "fit again")
fits[[2L]]$setTestPredictor(newRows[[2L]])
expect_equal(as.vector(fits[[2L]]$data@x.test), newRows[[2L]]$x1 * 3)

# rates$v has no name a column could have, on as many rows or on others
held <- "'rates\\$v' is not a column .* add it to the data .* fit again"
for (formula in list(y ~ x1 + rates$v, y ~ rates$v)) {
  outside <- fitTo(formula)
  for (rows in newRows) {
    expect_error(predict(outside, rows), held)
  }
}
expect_error(predict(fitTo(y ~ v), without(newRows[[2L]])), lacking)
expect_error(
  predict(fitTo(y ~ x1 + offset(rates$v)), newRows[[1L]]),
  "fit again"
)
# the training rows need nothing
expect_equal(predict(outside), extract(outside, sample = "train"))

# a list or an environment as the data may hold a constant --------------------

for (data in list(c(as.list(whole), k = 2), list2env(c(whole, k = 2)))) {
  expect_equal(
    predict(fitTo(y ~ x1 + I(v * k), data), newRows[[2L]]),
    predict(fitTo(y ~ x1 + I(v * 2), whole), newRows[[2L]])
  )
}

# a forest's basis ------------------------------------------------------------

b <- rep(c(-1, 1), length.out = n)
outside <- fitTo(y ~ forest(x1) + forest(x1, basis = b))
inside <- fitTo(y ~ forest(x1) + forest(x1, basis = b), cbind(d, b = b))
for (rows in newRows) {
  rows$b <- rep(c(1, 1, -1), length.out = nrow(rows))
  expect_equal(predict(outside, rows), predict(inside, rows))
  expect_error(
    predict(outside, rows[setdiff(names(rows), "b")]),
    "'b'"
  )
}

# partial dependence is of the fit's own rows, or of those given --------------

plotted <- function(data, xind) {
  curve <- pdbart(
    fitTo(y ~ x1 + v, data),
    xind = xind,
    levs = list(c(-1, 1)),
    pl = FALSE
  )
  curve$fd[[1L]]
}
expect_equal(plotted(d, "x1"), plotted(whole, "x1"))
expect_equal(plotted(d, "v"), plotted(whole, "v"))

# what a fit keeps ------------------------------------------------------------

termsSize <- function(formula, data) {
  terms <- dbarts:::predictorAttr(dbartsData(formula, data), "terms")
  length(serialize(terms, NULL))
}
wide <- function(rows) {
  data.frame(x1 = seq_len(rows) / rows, y = rep(0:1, length.out = rows))
}
u <- seq_len(5000L) / 5000
inData <- termsSize(y ~ x1 + v, cbind(wide(5000L), v = u))
expect_equal(inData, termsSize(y ~ x1 + v, cbind(wide(50L), v = 1:50 / 50)))
# nor the values of one that is not
expect_true(termsSize(y ~ x1 + u, wide(5000L)) < inData + 1000)
