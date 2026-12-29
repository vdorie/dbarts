# What at() reads: each part of a fit has its own variables, those that a formula
# reads only in what it computes are kept with the fit, and rows given have theirs
# alone. Each answer is held to the rows built by hand.

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)
source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(733L)
n <- 40L
d <- data.frame(
  x = runif(n, 0.1, 2),
  z = rbinom(n, 1L, 0.5),
  v = rnorm(n),
  o = rnorm(n),
  w = runif(n, 0.5, 2),
  id = sample(c("p", "q", "r"), n, TRUE),
  unused = rnorm(n)
)
d$y <- d$x + d$z + rnorm(n, 0, 0.3)
d$semi <- ifelse(d$y > 1, exp(d$y / 2), 0)
rownames(d) <- paste0("r", seq_len(n))
original <- d
fitTo <- function(formula, ..., fit = bart) {
  suppressWarnings(suppressMessages(do.call(
    fit,
    list(
      formula,
      ...,
      n.samples = 5L,
      n.burn = 5L,
      n.trees = 8L,
      n.chains = 1L,
      n.threads = 1L,
      n.thin = 1L,
      seed = 3L,
      keepTrees = TRUE,
      verbose = FALSE
    )
  )))
}
inFunction <- function(formula, dat) {
  bart(
    formula,
    dat,
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 8L,
    n.chains = 1L,
    n.threads = 1L,
    n.thin = 1L,
    seed = 3L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
settings <- list(
  z = list(at(z = list(0, 1)), function(r, value) transform(r, z = value)),
  v = list(at(v = list(0, 1)), function(r, value) transform(r, v = value)),
  o = list(at(o = list(0, 1)), function(r, value) transform(r, o = value))
)
byHandOf <- function(name) {
  change <- settings[[name]][[2L]]
  stackSettings(d, function(r) change(r, 0), function(r) change(r, 1))
}

# --- the two parts of a hurdle, each with an offset of its own ------------------
for (offset in expression(
  list(zero = o * z, positive = v),
  list(zero = v, positive = o * z),
  list(zero = v * z),
  list(positive = v * z),
  o * z + v
)) {
  family <- "hurdle.lognormal"
  fit <- fitTo(semi ~ x + z, family = family, offset = offset, data = quote(d))
  for (name in intersect(names(settings), all.vars(offset))) {
    rows <- byHandOf(name)
    at <- settings[[name]][[1L]]
    about <- paste(deparse(offset), name)
    for (type in c("ev", "prob", "bart")) {
      expect_true(
        sameAsStacked(
          predict(fit, at, type = type),
          predict(fit, rows, type = type),
          tolerance = 1e-12
        ),
        info = about
      )
    }
    tested <- function(test) {
      fit <- fitTo(
        semi ~ x + z,
        family = family,
        offset = offset,
        test = test,
        data = quote(d)
      )
      extract(fit, sample = "test")
    }
    expect_true(
      sameAsStacked(tested(at), tested(rows), tolerance = 1e-12),
      info = about
    )
  }
}
expect_error(
  fitTo(
    semi ~ x + z,
    family = "hurdle.lognormal",
    offset = quote(list(zero = o)),
    test = at(v = 1),
    data = quote(d)
  ),
  "at() sets 'v', which this fit does not use",
  fixed = TRUE
)

# --- the variables that a formula computes something of --------------------------
# the fit keeps them, whatever becomes of its data
since <- list(
  "a column changed" = function(d) transform(d, z = 0),
  rounded = function(d) transform(d, x = round(x, 1)),
  "in another order" = function(d) d[order(d$x), ],
  "and renumbered" = function(d) data.frame(d[order(d$x), ], row.names = NULL),
  "rows gone" = function(d) d[1:5, ],
  "a column gone" = function(d) d[names(d) != "x"],
  gone = function(d) 1
)
setTo <- function(...) {
  values <- substitute(list(...))
  function(r) {
    r[names(values)[-1L]] <- eval(values, r, baseenv())
    r
  }
}
hurdle <- "hurdle.lognormal"
offsets <- list(
  quote(list(zero = o * w, positive = exp(v))),
  quote(list(zero = o * z)),
  quote(list(positive = v * z))
)
for (case in list(
  list(y ~ log(x) + z, at(x = 2 * x), setTo(x = 2 * x)),
  list(y ~ log(x) + z, at(z = x), setTo(z = x)),
  list(
    y ~ log(x) + I(x * z),
    at(x = 1 / x, z = x),
    setTo(z = 1 / x, x = 1 / x)
  ),
  list(y ~ x + z + offset(o * z), at(z = 1), setTo(z = 1)),
  list(y ~ x + z, at(z = 1), setTo(z = 1), offset = quote(o * z)),
  list(y ~ x + z, at(o = 2 * o), setTo(o = 2 * o), offset = quote(o)),
  list(y ~ x + z, at(z = 1), setTo(z = 1), weights = quote(w * (1 + z))),
  list(y ~ x + z, at(w = 2 * w), setTo(w = 2 * w), weights = quote(w)),
  list(y ~ x + forest(x, basis = I(z * w)), at(z = 1), setTo(z = 1)),
  list(y ~ x + forest(log(x), basis = ~w), at(w = v), setTo(w = v + 0 * w)),
  list(semi ~ x + log(w), at(w = 1 / w), setTo(w = 1 / w), family = hurdle),
  list(
    semi ~ log(x) + z + offset(o * z),
    at(x = 2 * x, z = 1),
    setTo(x = 2 * x, z = 1),
    family = hurdle
  ),
  list(
    semi ~ x + z,
    at(o = 2 * o, v = o),
    setTo(o = 2 * o, v = 2 * o),
    family = hurdle,
    offset = offsets[[1L]]
  ),
  list(
    semi ~ log(x) + z,
    at(z = 1),
    setTo(z = 1),
    family = hurdle,
    offset = offsets[[2L]]
  ),
  list(
    semi ~ log(x) + z,
    at(x = 2 * x, z = 0.5),
    setTo(x = 2 * x, z = 0.5),
    family = hurdle,
    offset = offsets[[3L]]
  )
)) {
  arguments <- c(case[-(2:3)], list(data = quote(d)))
  about <- deparse1(arguments)
  readsUnused <- identical(case[[2L]]$exprs, at(w = v)$exprs)
  fit <- do.call(fitTo, arguments, quote = TRUE)
  type <- if (is.null(case$weights)) "ev" else "ppd"
  answer <- function(newdata) {
    set.seed(1L)
    predict(fit, newdata, type = type)
  }
  if (readsUnused) {
    # a variable that the fit did not read is not there
    expect_error(
      answer(case[[2L]]),
      "at() needs the values of 'v', which this fit does not hold; give the",
      fixed = TRUE,
      info = about
    )
    next
  }
  byHand <- answer(case[[3L]](d))
  expect_equal(c(answer(case[[2L]])), c(byHand), info = about)
  # a formula with forest() takes no test rows
  if (!"forest" %in% all.names(case[[1L]])) {
    onRows <- function(rows) {
      fit <- do.call(fitTo, c(arguments, list(test = rows)), quote = TRUE)
      c(extract(fit, sample = "test"))
    }
    expect_equal(onRows(case[[2L]]), onRows(case[[3L]](d)), info = about)
  }
  for (what in names(since)) {
    d <- since[[what]](original)
    expect_equal(c(answer(case[[2L]])), c(byHand), info = paste(about, what))
    d <- original
  }
}
# a column that the fit did not read, whatever the caller has of its name
unused <- 0.5
fit <- fitTo(y ~ log(x) + z, data = quote(d))
category <- "multinomial"
labels <- fitTo(factor(id) ~ log(x) + z, data = quote(d), family = category)
for (read in list(
  function() predict(fit, at(z = as.integer(unused > 0))),
  function() predict(labels, at(z = unused)),
  function() fitTo(y ~ x + z, data = quote(d), test = at(z = unused)),
  function() dbartsData(y ~ x + z, d, test = at(z = unused))
)) {
  expect_error(
    read(),
    "'unused', which this fit does not hold; give the rows as at(..., data = )",
    fixed = TRUE
  )
}
rm(unused)
expect_true(sameAsStacked(
  predict(fit, at(z = as.integer(unused > 0), data = d)),
  predict(fit, transform(d, z = as.integer(unused > 0)))
))
# only what no column of the fit's own has, for its rows
keeps <- function(...) names(fitTo(..., data = quote(d))$fit$data@read.values)
expect_null(keeps(y ~ x + z + id))
expect_identical(keeps(y ~ x + z, weights = quote(w)), "w")
expect_identical(
  keeps(y ~ x + log(x) + I(z * v), offset = quote(o)),
  c("z", "v", "o")
)
fit <- fitTo(y ~ log(x) + z, subset = quote(z == 1), data = quote(d))
expect_identical(fit$fit$data@read.values, list(x = d$x[d$z == 1]))
expect_true(sameAsStacked(
  predict(fit, at(x = 2 * x)),
  predict(fit, transform(d[d$z == 1, ], x = 2 * x))
))
# a fit made in a function and reloaded, one without its trees, a copy
again <- reloadOf(inFunction(y ~ log(x) + z, d))
expect_true(sameAsStacked(
  predict(again, at(x = 2 * x)),
  predict(fitTo(y ~ log(x) + z, data = quote(d)), transform(d, x = 2 * x))
))
bare <- suppressMessages(bart(
  y ~ log(x),
  d,
  n.trees = 5L,
  n.chains = 1L,
  keepTrees = FALSE,
  keepSampler = TRUE,
  verbose = FALSE,
  n.samples = 5L,
  n.burn = 5L,
  seed = 1L
))
expect_identical(bare$fit$data@read.values, list(x = d$x))
expect_identical(bare$fit$copy()$data@read.values, list(x = d$x))

# the fit's sampler given other predictors, of the variable or of another
fit <- fitTo(y ~ log(x) + I(x * w) + z, data = quote(d))
invisible(fit$fit$setPredictor(1 - d$z, "z", forceUpdate = TRUE))
expect_true(sameAsStacked(
  predict(fit, at(x = 2 * x)),
  predict(fit, transform(d, x = 2 * x, z = 1 - z))
))
invisible(fit$fit$setPredictor(rev(log(d$x)), "log(x)", forceUpdate = TRUE))
expect_error(
  predict(fit, at(x = 2 * x)),
  "at() needs the values of 'x', which this fit holds only in 'log(x)'; give",
  fixed = TRUE
)
expect_identical(names(fit$fit$data@read.values), "w")
# another variable whose column is what it was
fit <- fitTo(y ~ I(x > 0.5) + z, data = quote(d))
invisible(fit$fit$setPredictor(d, forceUpdate = TRUE))
expect_identical(names(fit$fit$data@read.values), "x")
other <- transform(d, x = ifelse(x > 0.5, x + 1, x - 1))
invisible(fit$fit$setPredictor(other, forceUpdate = TRUE))
expect_error(predict(fit, at(x = x + 1)), "which this fit holds only in")
# with no data they are variables
xg <- d$x
yg <- d$y
fit <- fitTo(yg ~ log(xg))
xg <- xg * 50
expect_equal(
  as.vector(predict(fit, at(xg = 2 * xg))),
  as.vector(predict(fit, data.frame(xg = 2 * d$x)))
)

# what is made of all the data's rows, before 'subset' cuts them, is not changed
fit <- fitTo(
  y ~ log(x) + I(v - mean(v)) + z,
  subset = quote(x > 0.5),
  offset = quote(o - mean(o)),
  weights = quote(w / mean(w)),
  data = quote(d)
)
curve <- function(fit, xind = "z", levs = list(c(0, 1)), ...) {
  pdbart(fit, xind = xind, levs = levs, pl = FALSE, ...)$fd
}
kept <- sum(d$x > 0.5)
expect_true(kept < n)
expect_identical(dim(predict(fit, at(x = 2 * x))), c(5L, kept, 1L))

# --- pdbart starts from the rows that the fit holds -----------------------------
# whatever has become of the data, the answer is the one before
for (formula in list(
  y ~ x + z,
  y ~ x + z + jitter(w),
  y ~ log(x) + z + rank(v),
  y ~ x + z + offset(o),
  y ~ x + z + forest(x, basis = I(w - mean(w)))
)) {
  fit <- fitTo(formula, data = quote(d))
  before <- curve(fit)
  for (what in names(since)) {
    d <- since[[what]](original)
    expect_identical(curve(fit), before, info = paste(deparse(formula), what))
    d <- original
  }
}
fit <- fitTo(y ~ x + z + jitter(w), data = quote(d))
expect_equal(
  curve(fit)[[1L]][, 2L],
  rowMeans(predict(fit, at(z = 1))[,, 1L])
)
expect_identical(
  curve(inFunction(y ~ x + z, d)),
  curve(fitTo(y ~ x + z, data = quote(d)))
)
# as predict() with at() does it has the sampler's present columns
fit <- fitTo(y ~ x + z, data = quote(d))
invisible(fit$fit$setPredictor(rev(d$x), "x", forceUpdate = TRUE))
expect_equal(
  curve(fit)[[1L]],
  cbind(
    rowMeans(predict(fit, transform(d, x = rev(x), z = 0))),
    rowMeans(predict(fit, transform(d, x = rev(x), z = 1)))
  ),
  check.attributes = FALSE
)
# a variable held in what is computed of it alone, for its grid and where a term
# reads it beside the variable set
fit <- fitTo(y ~ log(x) + z, data = quote(d))
before <- curve(fit, "x", NULL)
expect_equal(curve(fit, "x", NULL, newdata = original), before)
d$x <- d$x * 100
expect_identical(curve(fit, "x", NULL), before)
d <- original
fit <- fitTo(y ~ I(x * z) + z, data = quote(d))
expect_equal(
  curve(fit)[[1L]][, 2L],
  rowMeans(predict(fit, transform(d, z = 1)))
)
invisible(fit$fit$setPredictor(rev(d$x), "I(x * z)", forceUpdate = TRUE))
expect_error(
  curve(fit),
  paste(
    "'pdbart' needs the values of 'x', which this fit holds only in 'I(x * z)';",
    "give the rows as 'newdata'"
  ),
  fixed = TRUE
)
# an offset that reads the variable follows it
fit <- fitTo(y ~ x + z, offset = quote(o * z), data = quote(d))
expect_equal(
  curve(fit)[[1L]][, 2L],
  rowMeans(predict(fit, transform(d, z = 1)))
)
expect_error(
  curve(fit, newdata = at(z = 1)),
  "predict(fit, at(z = 1, x = as.list(grid)))",
  fixed = TRUE
)

# --- rows given have their own variables alone ----------------------------------
fit <- fitTo(y ~ x + z, group.by = quote(id), fit = rbart_vi, data = quote(d))
few <- d[1:6, ]
expect_true(sameAsStacked(
  predict(fit, at(z = list(0, 1), data = few)),
  predict(
    fit,
    stackSettings(few, function(r) transform(r, z = 0), function(r) {
      transform(r, z = 1)
    }),
    group.by = rep(few$id, 2L)
  )
))
id <- rep("p", 6L)
few$id <- NULL
expect_error(
  predict(fit, at(z = 1, data = few)),
  "the rows of at() have no groups; give 'group.by'",
  fixed = TRUE
)
# the caller's variable of a name the fit reads is not a column of theirs
fit <- fitTo(y ~ log(x) + z, data = quote(d))
x <- 5
few$x <- NULL
expect_error(
  predict(fit, at(x = 2 * x, data = few)),
  "'data' in at() has no column 'x', which at() reads",
  fixed = TRUE
)
expect_identical(
  dim(predict(fit, at(x = 3, data = few))),
  c(5L, 6L, 1L)
)
rm(x)

# a level that the rows given do not declare is still one of training
d$size <- cut(
  d$x,
  c(0, 0.7, 1.3, 3),
  c("lo", "mid", "hi"),
  ordered_result = TRUE
)
fit <- fitTo(y ~ z + I(size > "lo"), data = quote(d))
few <- droplevels(d[d$size != "mid", ][1:6, ])
sized <- function(label) {
  function(r) transform(r, size = factor(label, levels(d$size), ordered = TRUE))
}
expect_true(sameAsStacked(
  predict(fit, at(size = list("lo", "mid", "hi"), data = few)),
  predict(fit, stackSettings(few, sized("lo"), sized("mid"), sized("hi")))
))
