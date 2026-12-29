# The test rows of a sampler and of a fit of several forests: each basis written
# as code is worked out there, the forests are summed there in a run, and a fit
# keeps the sum and each forest's part.

source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(12L)
n <- 60L
d <- data.frame(x1 = rnorm(n), x2 = runif(n, 1, 2), o = rnorm(n, 0, 0.3))
d$g <- factor(rep(c("a", "b"), length.out = n))
d$z <- rep(0:1, n / 2L)
d$y <- d$x1 * d$x2^2 + d$o + rnorm(n, 0, 0.2)
d$b <- as.integer(d$y > 0)
some <- c(9L, 3L, 3L, 40L)
rows <- d[some, ]

samplerOf <- function(..., keepTrees = FALSE, n.samples = 1L) {
  control <- dbartsControl(
    n.chains = 2L,
    n.threads = 1L,
    n.samples = n.samples,
    keepTrees = keepTrees,
    updateState = FALSE,
    seed = 5L
  )
  dbarts(..., control = control, n.trees = 8L, verbose = FALSE)
}
fitOf <- function(..., n.chains = 2L, keepTrees = TRUE) {
  bart(
    ...,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = n.chains,
    n.threads = 1L,
    n.trees = 8L,
    keepTrees = keepTrees,
    verbose = FALSE,
    seed = 7L
  )
}
expect_same <- function(current, target, info = NA_character_) {
  expect_equal(c(current), c(target), tolerance = 1e-10, info = info)
}
# one sweep
step <- function(s) s$run(0L, 1L)
# at a run's test rows, its fits of the training rows 'index'
expect_ownRows <- function(draws, index = some, info = NA_character_) {
  expect_same(draws$test, draws$train[index, , ], info = info)
}

# ---- a loop ------------------------------------------------------------------
# $run()$test is what $predict() gives and, at repeated training rows, what the
# run gives them; and the same loop with a basis that reads nothing at the test
# rows' data is the same chain
for (family in c("gaussian", "probit", "logistic")) {
  formula <- y ~ forest(x1) + forest(x1 + x2, basis = I(x2^k)) + offset(o)
  if (family != "gaussian") {
    formula[[2L]] <- quote(b)
  }
  k <- 1
  s <- samplerOf(formula, d, test = rows, family = family)
  atSettings <- samplerOf(
    formula,
    d,
    test = at(x2 = list(x2, 1)),
    family = family
  )
  outside <- samplerOf(formula, d, family = family)
  invisible(s$run(10L, 1L))
  invisible(atSettings$run(10L, 1L))
  invisible(outside$run(10L, 1L))
  gap <- matrix(0, 30L, 4L)
  same <- TRUE
  atOne <- transform(d, x2 = 1)
  for (i in seq_len(30L)) {
    k <- 1 + i / 15
    s$setForestBasis(2L, ~ I(x2^k))
    atSettings$setForestBasis(2L, ~ I(x2^k))
    outside$setForestBasis(2L, ~ I(d$x2^k))
    draw <- step(s)
    settings <- step(atSettings)
    same <- same &&
      identical(draw$train, step(outside)$train) &&
      identical(draw$train, settings$train)
    gap[i, ] <- c(
      max(abs(c(draw$test) - c(draw$train[some, , ]))),
      max(abs(c(draw$test) - c(s$predict(rows, rows$o)))),
      max(abs(settings$test[, 1L, , ] - settings$train[,,])),
      max(abs(
        c(settings$test[, 2L, , ]) - c(atSettings$predict(atOne, d$o))
      ))
    )
  }
  expect_true(all(gap < 1e-10), info = family)
  expect_true(same, info = family)
}

# the sum by hand
k <- 1.5
s <- samplerOf(
  y ~ forest(x1) + forest(x1 + x2, basis = I(x2^k)) + offset(o),
  d,
  test = rows
)
draw <- s$run(5L, 1L)
unit <- s$getLeafPrior(1L)
parts <- array(s$predictForests(rows), c(4L, 2L, 2L))
expect_same(draw$forestFits.test, parts)
amplitudes <- s$getForestAmplitudes()
byHand <- vapply(
  1:2,
  function(chain) {
    unit$response.shift +
      unit$response.scale *
        (amplitudes[1L, chain] *
          parts[, 1L, chain] +
          rows$x2^k * amplitudes[2L, chain] * parts[, 2L, chain]) +
      rows$o
  },
  numeric(4L)
)
expect_same(draw$test, byHand)

# a column of the rows by the name of a value the basis reads is used in its
# place, and the value again without one
s$setTestPredictorAndOffset(transform(rows, k = 2), rows$o)
draw <- step(s)
expect_same(draw$test, s$predict(transform(rows, k = 2), rows$o))
expect_false(isTRUE(all.equal(c(draw$test), c(s$predict(rows, rows$o)))))
s$setTestPredictorAndOffset(rows, rows$o)
expect_ownRows(step(s))

# ---- where the bases follow the data -----------------------------------------
# other rows, one column of them, and no rows
s <- samplerOf(y ~ forest(x1) + forest(x1 + x2, basis = I(z * x2)), d)
invisible(s$run(5L, 1L))
s$setTestPredictor(rows)
expect_ownRows(step(s))
s$setTestPredictor(d[1:7, ])
expect_ownRows(step(s), 1:7)
given <- seq(1, 1.6, 0.1)
s$setTestPredictor(given, "x2")
draw <- step(s)
expect_same(draw$test, s$predict(transform(d[1:7, ], x2 = given)))
s$setTestPredictor(NULL)
expect_null(step(s)$test)
expect_null(s$data@bases.test)
expect_null(s$data@read.values.test)
# a sampler of one forest keeps none of the columns beside its predictors
ofOne <- samplerOf(y ~ x1, d)
withRows <- dbartsData(y ~ x1, d, test = rows)
expect_false(is.null(withRows@read.values.test))
ofOne$setData(withRows)
expect_null(ofOne$data@read.values.test)
# a data frame of no rows is taken, as with one forest
s$setTestPredictor(rows)
s$setTestPredictor(rows[0L, ])
expect_null(step(s)$test)
s <- samplerOf(y ~ forest(x1) + forest(x2, basis = z), d, test = rows[0L, ])
expect_null(step(s)$test)
s$setForestBasis(2L, d$z + 1)
expect_null(step(s)$test)
s$setForestBasis(2L, ~ I(z + 1))
expect_null(step(s)$test)
s$setTestPredictor(rows)
expect_ownRows(step(s))

# a variable that a predictor is computed of is not known from the predictor
s <- samplerOf(y ~ forest(log(x2)) + forest(x1, basis = x2), d, test = rows)
expect_ownRows(s$run(2L, 1L))
expect_error(
  s$setTestPredictor(rep(0.5, 4L), "log(x2)"),
  "the test set is missing variable 'x2', required by forest 2's basis",
  fixed = TRUE
)
expect_ownRows(step(s))
expect_error(
  suppressWarnings(pdbart(s, xind = "log(x2)", pl = FALSE)),
  "sets 'log(x2)', but the basis of a forest uses 'x2' itself; set 'x2' with",
  fixed = TRUE
)
expect_ownRows(step(s))
# and one that is a column of a matrix is
wide <- d
wide$M <- cbind(a = d$x1, b = d$x2)
s <- samplerOf(
  y ~ forest(M) + forest(x1, basis = z),
  wide,
  test = wide[some, ]
)
invisible(s$run(5L, 1L))
s$setForestBasis(2L, ~ I(M[, "b"]))
expect_ownRows(step(s))
s$setTestPredictor(1:4 / 4, "M.b")
new <- wide[some, ]
new$M[, "b"] <- 1:4 / 4
draw <- step(s)
expect_same(draw$test, s$predict(new))

# a function of the user's is run on the test rows, and its value believed
curve <- function(x, k) x^k
k <- 1.5
s <- samplerOf(
  y ~ forest(x1) + forest(x1, basis = curve(x2, k)),
  d,
  test = rows
)
expect_ownRows(s$run(2L, 1L))
s$setForestBasis(2L, ~ I(curve(x2, 2) * x1))
expect_ownRows(step(s))
s$setTestPredictor(at(x2 = list(x2, 1)))
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
expect_same(draw$test[, 2L, , ], s$predict(transform(d, x2 = 1)))
# a table that it is given stays, with more places than there are rows too
popOf <- function(state, pops) pops[state]
states <- transform(d, state = rep(1:3, length.out = n))
for (size in c(3L, n, n + 10L)) {
  pops <- 1 + seq_len(size) / size
  s <- samplerOf(y ~ forest(x1 + state) + forest(x1, basis = z), states)
  invisible(s$run(3L, 1L))
  s$setForestBasis(2L, ~ popOf(state, pops))
  atTwo <- transform(states, state = 2L)
  byHand <- s$predict(atTwo, bases = list(NULL, rep(pops[2L], n)))
  expect_same(s$predict(at(state = 2L)), byHand)
  s$setTestPredictor(at(state = list(state, 2L)))
  draw <- step(s)
  expect_same(draw$test[, 2L, , ], s$predict(atTwo))
}

# new predictors at the training rows: at() rows follow at once, and the bases
# there wait, as those of the training rows do, for $setForestBasis()
s <- samplerOf(
  y ~ forest(x1) +
    forest(x1 + x2, basis = I(z * x2)) +
    forest(x1, basis = I(x2^2)),
  d,
  test = at(z = list(z, 0, 1))
)
invisible(s$run(5L, 1L))
changed <- transform(d, x2 = rev(x2))
s$setPredictor(changed$x2, "x2", forceUpdate = TRUE)
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
expect_same(draw$forestFits.test[, 1L, , , ], draw$forestFits)
# each forest's waits for its own
s$setForestBasis(2L, ~ I(z * x2))
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
s$setForestBasis(3L, ~ I(x2^2))
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
for (j in 1:2) {
  expect_same(
    draw$test[, 1L + j, , ],
    s$predict(transform(changed, z = c(0, 1)[j]))
  )
}

# and the test rows follow a new offset
s <- samplerOf(
  y ~ forest(x1) + forest(x1 + x2, basis = z) + offset(o),
  d,
  test = at(z = list(z, 0))
)
s$setOffset(2 * d$o)
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)

# where new predictors change the number of settings, the bases are worked out
# for the new settings
levelsOf <- quote(at(x2 = as.list(unique(x2))))
two <- transform(d, x2 = 1 + z)
three <- transform(two, x2 = c(1, 2, 3)[1L + seq_len(n) %% 3L])
s <- samplerOf(
  y ~ forest(x2) + forest(x1, basis = z) + forest(x1, basis = I(z * x2)),
  two,
  test = eval(levelsOf)
)
invisible(s$run(5L, 1L))
s$setPredictor(three$x2, "x2", forceUpdate = TRUE)
draw <- step(s)
expect_identical(dim(draw$test)[1:2], c(n, 3L))
for (j in 1:3) {
  value <- unique(three$x2)[j]
  expect_same(draw$test[, j, , ], s$predict(transform(three, x2 = value)))
}

# factors, a column of the data that no forest splits on, and matrix predictors
s <- samplerOf(
  y ~ forest(x1) + forest(x1 + log(x2), basis = z) + forest(x2, basis = g),
  d,
  test = rows
)
expect_ownRows(s$run(5L, 1L))
z <- d$z
s <- samplerOf(
  as.matrix(d[c("x1", "x2")]),
  d$y,
  test = rows[c("x1", "x2", "z")],
  forests = list(forest(), forest(basis = ~z))
)
expect_ownRows(s$run(5L, 1L))
made <- dbartsData(y ~ x1 + x2, d, test = rows)
s <- samplerOf(made, forests = list(forest(), forest(basis = ~ factor(z))))
expect_ownRows(s$run(5L, 1L))
# of what the rows had, the sampler keeps what a basis can read
expect_true("o" %in% names(made@read.values.test))
expect_identical(names(s$data@read.values.test), "z")

# a copy and a sampler saved and read again have the test rows' bases, and take
# another
k <- 1.5
s <- samplerOf(
  y ~ forest(x1) + forest(x1 + x2, basis = I(x2^k)) + offset(o),
  d,
  test = rows
)
invisible(s$run(5L, 1L))
s$storeState()
others <- list(copied = s$copy(), reloaded = reloadOf(s))
for (power in c(1.5, 0.5)) {
  k <- power
  for (sampler in c(others, s)) {
    sampler$setForestBasis(2L, ~ I(x2^k))
  }
  draw <- step(s)
  expect_ownRows(draw)
  for (name in names(others)) {
    other <- step(others[[name]])
    expect_same(other$test, draw$test, info = name)
    expect_same(other$forestFits.test, draw$forestFits.test, info = name)
  }
}

# ---- a basis given as values has none at test rows ---------------------------
ofValues <- "is given as values, one for each training row, so it has none for"
formula <- y ~ forest(x1) + forest(x1 + x2, basis = z)
# a stop leaves the sampler as it was: its next draws are those of another that
# was never asked
s <- samplerOf(formula, d, test = rows)
twin <- samplerOf(formula, d, test = rows)
expect_error(s$setForestBasis(2L, d$z + 1), ofValues, fixed = TRUE)
expect_identical(s$run(5L, 1L), twin$run(5L, 1L))
s <- samplerOf(formula, d)
twin <- samplerOf(formula, d)
s$setForestBasis(2L, d$z + 1)
twin$setForestBasis(2L, d$z + 1)
expect_error(s$setTestPredictor(rows), ofValues, fixed = TRUE)
expect_error(s$setTestPredictor(at(z = 1)), ofValues, fixed = TRUE)
expect_error(
  suppressWarnings(pdbart(s, xind = "x1", pl = FALSE)),
  ofValues,
  fixed = TRUE
)
expect_null(s$data@x.test)
expect_identical(s$run(5L, 1L), twin$run(5L, 1L))
values <- substitute(
  samplerOf(
    y ~ x1 + x2,
    d,
    test = rows,
    forests = list(forest(), forest(basis = VALUES))
  ),
  list(VALUES = d$z)
)
expect_error(eval(values), ofValues, fixed = TRUE)
# a variable that the rows do not have
expect_error(
  samplerOf(formula, d, test = rows[c("x1", "x2")]),
  paste0(
    "supply it, or leave out 'test' and give that basis afterwards: ",
    "$setTestPredictor(x.new, bases = ) for dbarts(), or ",
    "predict(fit, x.new, bases = ) for bart() with keepTrees = TRUE"
  ),
  fixed = TRUE
)
fit <- fitOf(formula, d)
expect_same(predict(fit, rows, bases = rows$z), predict(fit, rows))

# ---- and is given them with the rows, or with the basis ----------------------
# 20 steps that draw the basis: $run()$test is $predict()'s, and at repeated
# training rows the run's own, and no draw is another for the test rows
s <- samplerOf(formula, d)
twin <- samplerOf(formula, d)
s$setTestPredictor(rows, bases = list(NULL, rows$z))
expect_ownRows(s$run(5L, 1L))
invisible(twin$run(5L, 1L))
gap <- matrix(0, 20L, 2L)
same <- TRUE
for (i in seq_len(20L)) {
  drawn <- cos(i * seq_len(n))
  there <- if (i %% 2L == 0L) drawn[some] else sin(i * 1:4)
  s$setForestBasis(2L, drawn, basis.test = there)
  twin$setForestBasis(2L, drawn)
  draw <- step(s)
  gap[i, 1L] <- max(abs(c(draw$test) - c(s$predict(rows, bases = there))))
  if (i %% 2L == 0L) {
    gap[i, 2L] <- max(abs(draw$test - draw$train[some, , , drop = FALSE]))
  }
  same <- same && identical(draw$train, step(twin)$train)
}
expect_true(all(gap < 1e-10))
expect_true(same)
# left out they stop, as do too few, and what is there stays
expect_error(s$setForestBasis(2L, drawn), "test rows with 'basis.test ='")
expect_error(s$setForestBasis(2L, drawn, basis.test = 1:3), "for each test row")
expect_error(s$setTestPredictor(rows), "at the new rows with 'bases ='")
expect_error(s$setTestPredictor(1:4, "x1"), ofValues, fixed = TRUE)
expect_error(s$setTestPredictor(rows, bases = 1:3), "the same length as")
s$storeState()
others <- list(copied = s$copy(), reloaded = reloadOf(s))
draw <- step(s)
expect_same(draw$test, s$predict(rows, bases = there))
for (name in names(others)) {
  expect_same(step(others[[name]])$test, draw$test, info = name)
}
# a string is the name of a column of the rows
s$setTestPredictor(cbind(rows, w = 4:1), bases = "w")
draw <- step(s)
expect_same(draw$test, s$predict(rows, bases = 4:1))
s$setTestPredictor(rows, bases = there)
# one column, rows with an offset, and a formula, which gives way to values
s$setTestPredictor(1:4, "x1", bases = there)
draw <- step(s)
expect_same(draw$test, s$predict(transform(rows, x1 = 1:4), bases = there))
s$setTestPredictorAndOffset(rows, rows$o, bases = there)
draw <- step(s)
expect_same(draw$test, s$predict(rows, rows$o, bases = there))
s$setForestBasis(2L, ~z, basis.test = 1:4)
draw <- step(s)
expect_same(draw$test, s$predict(rows, rows$o, bases = 1:4))
# at at() rows one value for each training row stands in every setting
settings <- at(x2 = list(x2, 1))
s$setForestBasis(2L, drawn, basis.test = 1:4)
s$setTestPredictor(settings, bases = drawn)
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
expect_same(draw$test, s$predict(settings, bases = drawn))
s$setForestBasis(2L, drawn, basis.test = c(drawn, 2 * drawn))
draw <- step(s)
expect_same(draw$test, s$predict(settings, bases = c(drawn, 2 * drawn)))
s$setForestBasis(2L, drawn, basis.test = drawn)
draw <- step(s)
expect_same(draw$test[, 1L, , ], draw$train)
# they stay with new predictors, but with another number of settings nothing
# says what they are, and the call stops and changes nothing
perValue <- at(x2 = as.list(unique(round(x2))))
stay <- d$x2 * 1.0001
s$setTestPredictor(perValue, bases = drawn)
expect_true(s$setPredictor(stay, "x2"))
draw <- step(s)
expect_same(draw$test, s$predict(perValue, bases = drawn))
twin <- s$copy()
expect_error(
  s$setPredictor(rep(1, n), "x2", forceUpdate = TRUE),
  "remove the test rows first, with $setTestPredictor(NULL)",
  fixed = TRUE
)
expect_identical(model.frame(s$data)$x2, stay)
draw <- step(s)
other <- step(twin)
expect_same(draw$train, other$train)
expect_same(draw$test, other$test)
# beside a basis that is worked out, and by levels
s <- samplerOf(
  y ~ forest(x1) + forest(x1, basis = x2) + forest(x2, basis = g),
  d
)
invisible(s$run(5L, 1L))
s$setForestBasis(3L, rev(d$g))
s$setTestPredictor(rows, bases = list(NULL, NULL, rev(d$g)[some]))
expect_ownRows(step(s))
s$setForestBasis(2L, ~ I(x2^2))
expect_ownRows(step(s))
s$setForestBasis(3L, d$g, basis.test = as.character(d$g[some]))
expect_ownRows(step(s))
# a sampler that has no basis
expect_error(
  samplerOf(y ~ x1 + x2, d)$setTestPredictor(rows, bases = rows$z),
  "this one has none"
)

# ---- a fit -------------------------------------------------------------------
formulas <- list(
  numeric = y ~ forest(x1) + forest(x1 + x2, basis = I(x2^2)) + offset(o),
  factor = y ~ forest(x1) + forest(x1 + x2, basis = g),
  total = y ~ forest(x1) + forest(x2)
)
settings <- at(x2 = list(x2, 1, 1.5))
for (name in names(formulas)) {
  for (combineChains in c(TRUE, FALSE)) {
    info <- paste(name, combineChains)
    fit <- fitOf(
      formulas[[name]],
      d,
      test = rows,
      combineChains = combineChains
    )
    parts <- extract(
      fit,
      type = "forest",
      sample = "test",
      combineChains = combineChains
    )
    expect_identical(parts, fit$forestFits.test, info = info)
    expect_equal(
      fit$yhat.test,
      predict(fit, rows, combineChains = combineChains),
      check.attributes = FALSE,
      tolerance = 1e-10,
      info = info
    )
    expect_equal(
      parts,
      predict(fit, rows, type = "forest", combineChains = combineChains),
      check.attributes = FALSE,
      tolerance = 1e-10,
      info = info
    )
    # the shift, the offset and what each forest adds
    added <- extract(
      fit,
      type = "forest",
      sample = "test",
      contribution = TRUE,
      combineChains = combineChains
    )
    margins <- seq_len(length(dim(added)) - 1L)
    total <- apply(added, margins, sum) +
      fit$fit$getLeafPrior(1L)$response.shift
    if (name == "numeric") {
      total <- sweep(total, length(margins), rows$o, "+")
    }
    expect_same(total, fit$yhat.test, info = info)

    # three settings and two forests, the settings the last margin
    fit <- fitOf(
      formulas[[name]],
      d,
      test = settings,
      combineChains = combineChains
    )
    parts <- extract(
      fit,
      type = "forest",
      sample = "test",
      combineChains = combineChains
    )
    expect_identical(tail(dim(parts), 3L), c(n, 2L, 3L), info = info)
    expect_identical(
      tail(dimnames(parts), 1L),
      list(c("x2", "1", "1.5")),
      info = info
    )
    expect_equal(
      parts,
      predict(fit, settings, type = "forest", combineChains = combineChains),
      check.attributes = FALSE,
      tolerance = 1e-10,
      info = info
    )
    added <- extract(
      fit,
      type = "forest",
      sample = "test",
      contribution = TRUE,
      combineChains = combineChains
    )
    first <- length(added) / 3
    expect_same(
      c(added)[seq_len(first)],
      extract(
        fit,
        type = "forest",
        contribution = TRUE,
        combineChains = combineChains
      ),
      info = info
    )
    first <- length(fit$yhat.test) / 3
    expect_same(c(fit$yhat.test)[seq_len(first)], fit$yhat.train, info = info)
  }
}
# one forest of them, by name
expect_identical(
  c(extract(fit, type = "forest", sample = "test", forest = "forest2")),
  c(aperm(fit$forestFits.test, c(2L, 1L, 3:5))[,,, 2L, ])
)

# an offset given for the test rows, and one that at() rows take from the
# training rows
formula <- y ~ forest(x1) + forest(x1 + x2, basis = z)
fit <- fitOf(formula, d, test = rows, offset = d$o, offset.test = c(1, 0, 2, 0))
expect_same(
  fit$yhat.test,
  predict(fit, rows, offset = c(1, 0, 2, 0))
)
fit <- fitOf(formula, d, test = at(z = list(z, 1)), offset = d$o)
expect_same(fit$yhat.test[,, 1L], fit$yhat.train)

# a fit's own sampler has the values of what its bases read, for another basis
fit <- fitOf(formula, d, test = rows)
fit$fit$setForestBasis(2L, ~ I(z + 1))
expect_ownRows(step(fit$fit))

# a hazard fit's subjects at every period
survivalFormula <- survival::Surv(time, event) ~
  forest(x1) + forest(x1 + x2, basis = z)
d$time <- rep(c(0.5, 1.5, 2.5), length.out = n)
d$event <- rep(c(1L, 1L, 0L, 1L), length.out = n)
for (test in list(rows, at(z = list(z, 1)))) {
  fit <- fitOf(
    survivalFormula,
    d,
    test = if (is.data.frame(test)) d[some, ] else test,
    family = hazard(breaks = 0:3)
  )
  info <- class(test)[1L]
  test <- if (is.data.frame(test)) d[some, ] else test
  expect_same(
    extract(fit, type = "survival", sample = "test"),
    predict(fit, test, type = "survival"),
    info = info
  )
  expect_identical(
    dim(fit$forestFits.test)[2:3],
    c(dim(fit$yhat.test)[2L], 2L),
    info = info
  )
  # its sampler takes another basis; a subject's rows are the training rows' at
  # the periods it is at risk
  fit$fit$setForestBasis(2L, ~ I(z + 1))
  draw <- step(fit$fit)
  subjects <- if (info == "data.frame") some else seq_len(n)
  row <- match(rep(seq_len(n), d$time + 0.5), subjects) +
    (sequence(d$time + 0.5) - 1) * length(subjects)
  isTest <- !is.na(row)
  first <- matrix(draw$test, ncol = 2L)[row[isTest], ]
  expect_same(first, draw$train[isTest, , ], info = info)
}

# ---- what a fit keeps --------------------------------------------------------
formula <- y ~ forest(x1) + forest(x1 + x2, basis = g)
switches <- expand.grid(
  keepFits = c(TRUE, FALSE),
  keepTrainingFits = c(TRUE, FALSE),
  keepForestFits = c(TRUE, FALSE)
)
channels <- c("yhat.train", "forestFits", "yhat.test", "forestFits.test")
whole <- fitOf(formula, d, test = rows)
wholeOne <- fitOf(y ~ x1 + x2, d, test = rows)
for (i in seq_len(nrow(switches))) {
  flags <- as.list(switches[i, ])
  info <- paste(names(flags), flags, collapse = " ")
  kept <- with(
    flags,
    c(
      yhat.train = keepFits && keepTrainingFits,
      forestFits = keepFits && keepTrainingFits && keepForestFits,
      yhat.test = keepFits,
      forestFits.test = keepFits && keepForestFits
    )
  )
  has <- function(fit) {
    vapply(channels, function(name) !is.null(fit[[name]]), NA)
  }
  fit <- do.call(fitOf, c(list(formula, d, test = rows), flags))
  expect_identical(has(fit), kept, info = info)
  for (name in channels[kept]) {
    expect_identical(fit[[name]], whole[[name]], info = paste(name, info))
  }
  # each forest's basis is there with its fits
  expect_identical(!is.null(fit[["bases"]]), kept[["forestFits"]], info = info)
  expect_identical(
    !is.null(fit[["bases.test"]]),
    kept[["forestFits.test"]],
    info = info
  )
  expect_same(predict(fit, rows), whole$yhat.test, info = info)
  if (!kept[["forestFits"]]) {
    expect_error(
      extract(fit, type = "forest"),
      "'keepFits', 'keepTrainingFits' or 'keepForestFits' was FALSE",
      fixed = TRUE,
      info = info
    )
  }
  if (!kept[["forestFits.test"]]) {
    expect_error(
      extract(fit, type = "forest", sample = "test"),
      "'keepFits' or 'keepForestFits' was FALSE",
      fixed = TRUE,
      info = info
    )
  }
  fit <- do.call(fitOf, c(list(formula, d, keepTrees = FALSE), flags))
  kept[c("yhat.test", "forestFits.test")] <- FALSE
  expect_identical(has(fit), kept, info = info)
  # keepForestFits says nothing of one forest
  fit <- do.call(fitOf, c(list(y ~ x1 + x2, d, test = rows), flags))
  kept <- with(
    flags,
    c(
      yhat.train = keepFits && keepTrainingFits,
      forestFits = FALSE,
      yhat.test = keepFits,
      forestFits.test = FALSE
    )
  )
  expect_identical(has(fit), kept, info = info)
  expect_identical(
    fit[["yhat.test"]],
    if (kept[["yhat.test"]]) wholeOne$yhat.test,
    info = info
  )
}
expect_identical(whole$bases.test$g, d$g[some])
expect_error(
  extract(fitOf(formula, d), type = "forest", sample = "test"),
  "either it was given no test rows",
  fixed = TRUE
)
expect_error(
  dbartsControl(keepForestFits = NA),
  "'keepForestFits' must be TRUE or FALSE"
)

# the memory a hazard fit is warned of has every forest's fits
bytes <- function(...) {
  run <- dbarts:::hazardRunSettings(
    dbartsControl(n.chains = 4L, n.threads = 1L, n.samples = 500L, ...),
    75L,
    2L
  )
  c(
    dbarts:::hazardFitBytes(1, 0, 3L, run),
    dbarts:::hazardFitBytes(0, 1, 3L, run)
  )
}
draws <- 16 * 4 * 500
fixedPart <- c(200 + 34 * 3 + 4 * (20 + 75), 30 + 36 * 3 + 4 * 75)
expect_equal(bytes(), fixedPart + 3 * draws)
expect_equal(bytes(keepForestFits = FALSE), fixedPart + draws)
expect_equal(bytes(keepTrainingFits = FALSE), fixedPart + c(0, 3 * draws))
expect_equal(bytes(keepFits = FALSE), fixedPart)

# ---- pdbart ------------------------------------------------------------------
# a sampler's curve is the mean of $predict() over its rows, each with its basis
# at the value set
formula <- y ~ forest(x1) + forest(x1 + x2, basis = I(z * x2)) + offset(o)
values <- c(1, 1.5)
s <- samplerOf(formula, d, keepTrees = TRUE, n.samples = 4L)
invisible(s$run(5L, 4L))
curve <- pdbart(s, xind = "x2", levs = list(values), pl = FALSE)$fd[[1L]]
byHand <- vapply(
  values,
  function(v) c(apply(s$predict(transform(d, x2 = v), d$o), 2:3, mean)),
  numeric(8L)
)
expect_same(curve, byHand)
s <- samplerOf(formula, d)
invisible(s$run(5L, 1L))
atValue <- function(x1 = d$x1, x2 = d$x2) {
  changed <- d
  changed$x1 <- x1
  changed$x2 <- x2
  colMeans(s$predict(changed, d$o))
}
runsAgain <- "will cause new samples to be generated"
expect_warning(
  curve <- pdbart(s, xind = "x2", levs = list(values), pl = FALSE),
  runsAgain
)
expect_same(
  curve$fd[[1L]],
  vapply(values, function(v) atValue(x2 = v), c(0, 0))
)
expect_warning(
  surface <- pd2bart(
    s,
    xind = c("x1", "x2"),
    levs = list(0:1, values),
    pl = FALSE
  ),
  runsAgain
)
byHand <- cbind(
  atValue(x1 = 0, x2 = 1),
  atValue(x1 = 1, x2 = 1),
  atValue(x1 = 0, x2 = 1.5),
  atValue(x1 = 1, x2 = 1.5)
)
expect_same(surface$fd, byHand)
