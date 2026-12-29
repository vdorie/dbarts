# What at() reads: each part of a fit has its own variables, those the fit does
# not hold are read again of its data and held to it, and rows given have theirs
# alone. Each answer is held to the rows built by hand.

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)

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

# --- data changed since the fit -------------------------------------------------
changed <- "no longer those it was made from"
# a change shows where what the fit holds of the variable has it
row <- which(d$z == 1)[1L]
for (case in list(
  list(y ~ log(x) + z, "x", at(x = 2 * x)),
  list(y ~ log(x) + z, "x", at(z = x)),
  list(y ~ I(x * z), "x", at(z = 1)),
  list(y ~ x + z + offset(o * z), "o", at(z = 1)),
  list(y ~ x + z, "o", at(z = 1), offset = quote(o * z)),
  list(y ~ x + z, "w", at(z = 1), weights = quote(w * (1 + z))),
  list(y ~ x + forest(x, basis = I(z * w)), "w", at(z = 1)),
  list(semi ~ x + log(w), "w", at(w = 1 / w), family = "hurdle.lognormal")
)) {
  fit <- do.call(fitTo, c(case[-(2:3)], list(data = quote(d))), quote = TRUE)
  type <- if (is.null(case$weights)) "ev" else "ppd"
  answer <- function() {
    set.seed(1L)
    predict(fit, case[[3L]], type = type)
  }
  before <- answer()
  # in another order they are the same rows
  d <- original[rev(seq_len(n)), ]
  expect_identical(answer(), before, info = deparse(case[[1L]]))
  d <- original
  d[[case[[2L]]]][row] <- d[[case[[2L]]]][row] + 1e-6
  expect_error(answer(), changed, info = deparse(case[[1L]]))
  # one of the names of the data is a variable here too, which is not theirs
  assign(case[[2L]], 1)
  expect_error(answer(), changed, info = deparse(case[[1L]]))
  rm(list = case[[2L]])
  d <- original[-1L, ]
  expect_error(answer(), "they lack some of its rows", info = "a row gone")
  d <- original
}
# the way out
fit <- fitTo(y ~ log(x) + z, data = quote(d))
rows <- transform(d, x = 2 * x)
d$x <- 1
expect_error(
  predict(fit, at(x = 2 * x)),
  "give the rows as at(..., data = )",
  fixed = TRUE
)
expect_true(sameAsStacked(
  predict(fit, at(x = 2 * x, data = original)),
  predict(fit, rows)
))
# what the fit holds is not read again
expect_true(sameAsStacked(
  predict(fit, at(z = 1)),
  predict(fit, transform(original, z = 1))
))
# nor can a column that it never used be checked: it is as it is now
d <- original
d$unused <- 0.5
expect_true(sameAsStacked(
  predict(fit, at(x = unused)),
  predict(fit, transform(original, x = 0.5))
))
d <- original
# data of the same name elsewhere
elsewhere <- function() {
  d <- transform(original, x = x * 2)
  bart(
    y ~ log(x) + z,
    data = d,
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
expect_error(predict(elsewhere(), at(x = 2 * x)), changed)
# the fit's sampler given other predictors
invisible(fit$fit$setPredictor(rev(log(d$x)), "log(x)", forceUpdate = TRUE))
expect_error(predict(fit, at(x = 2 * x)), changed)
# with no data they are variables, of which the same is asked
xg <- d$x
yg <- d$y
fit <- fitTo(yg ~ log(xg))
expect_equal(
  as.vector(predict(fit, at(xg = 2 * xg))),
  as.vector(predict(fit, data.frame(xg = 2 * d$x)))
)
xg <- xg * 50
expect_error(
  predict(fit, at(xg = 2 * xg)),
  "the variables of its formula are no longer those it was made from"
)

# pdbart reads the same rows
curve <- function(fit, ...) {
  pdbart(fit, xind = "z", levs = list(c(0, 1)), pl = FALSE, ...)$fd
}
# what is made of all the data's rows, before 'subset' cuts them, is not changed
fit <- fitTo(
  y ~ log(x) + I(v - mean(v)) + z,
  subset = quote(x > 0.5),
  offset = quote(o - mean(o)),
  weights = quote(w / mean(w)),
  data = quote(d)
)
kept <- sum(d$x > 0.5)
expect_true(kept < n)
expect_identical(dim(predict(fit, at(x = 2 * x))), c(5L, kept, 1L))
expect_silent(curve(fit))
d$v[1L] <- d$v[1L] + 1
expect_error(predict(fit, at(x = 2 * x)), changed)
expect_error(curve(fit), changed)
d <- original
fit <- fitTo(y ~ log(x) + z, data = quote(d))
before <- curve(fit)
d$x <- d$x * 100
expect_error(curve(fit), "no longer those .* give the rows as 'newdata'")
expect_equal(curve(fit, newdata = original), before)
d <- original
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
