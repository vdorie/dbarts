# The offset of a sampler's at() test rows, which are its training rows with
# values set, follows the training rows' own. Each sampler is held to one with
# the same rows built by hand, whose test offset is set by hand after each
# change of the training one. The offsets are eighths, whose sums are exact, so
# that the draws are the same to the last bit.

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)
source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

set.seed(3307L)
n <- 24L
eighths <- function(n) round(8 * rnorm(n)) / 8
d <- data.frame(
  x = rnorm(n),
  z = rep(c(0, 1, 1), length.out = n),
  o = eighths(n)
)
d$y <- d$x + d$z + rnorm(n, 0, 0.3)
d$b <- as.integer(d$y > 0.5)
d$count <- rpois(n, exp(d$x / 2))
d$k <- rbinom(n, 5L, 0.4)
d$level <- factor(rep(c("a", "b", "c"), length.out = n), ordered = TRUE)
d$time <- exp(d$y)
d$status <- rep(c(1, 1, 0), length.out = n)
positive <- transform(d, w = 1 + seq_len(n) / 8)
one <- function(r) transform(r, z = 1)
flipped <- function(r) transform(r, z = 1 - z)
settings <- at(z = list(1, 1 - z))
moved <- eighths(n)

sampler <- function(
  formula,
  test = settings,
  ...,
  data = d,
  n.chains = 2L,
  n.threads = 1L
) {
  suppressMessages(dbarts(
    formula,
    data,
    test = test,
    control = dbartsControl(
      n.chains = n.chains,
      n.threads = n.threads,
      n.burn = 0L,
      n.samples = 3L,
      updateState = FALSE
    ),
    n.trees = 5L,
    seed = 29L,
    ...
  ))
}
# what the settings change of the offset o + 2 * z of the rows 'r'
offsetOf <- function(r) r$o + 2 * r$z
changeOf <- function(r) {
  offsetOf(stackSettings(r, one, flipped)) - rep(offsetOf(r), 2L)
}
expectSame <- function(byAt, byHand, info = "") {
  expect_identical(
    byAt$data@offset.test,
    byHand$data@offset.test,
    info = info
  )
  a <- byAt$run()
  b <- byHand$run()
  expect_identical(a$train, b$train, info = info)
  expect_true(
    identical(as.vector(a$test), as.vector(b$test)) && !anyNA(a$test),
    info = info
  )
}
# a new training offset for both, and for the rows by hand the test offset; NULL
# leaves no offset, nor anything that the settings change in one
moveBoth <- function(byAt, byHand, offset, change, ...) {
  expect_silent(byAt$setOffset(offset, ...))
  byHand$setOffset(offset, ...)
  byHand$setTestOffset(if (!is.null(offset)) offset + change)
}

# --- the families -------------------------------------------------------------
formulas <- list(
  gaussian = list(y ~ x + z + offset(o + 2 * z)),
  probit = list(b ~ x + z + offset(o + 2 * z)),
  counts = list(cbind(k, 5 - k) ~ x + z, family = "logistic"),
  nbinom = list(count ~ x + z, family = "nbinom"),
  ordinal = list(level ~ x + z, family = "ordinal"),
  variance = list(y ~ x + z, variance = ~x)
)
if (requireNamespace("survival", quietly = TRUE)) {
  formulas$aft <- list(survival::Surv(time, status) ~ x + z, family = "aft")
}
for (name in names(formulas)) {
  arguments <- formulas[[name]]
  byRows <- arguments
  byRows$test <- stackSettings(d, one, flipped)
  if (!name %in% c("gaussian", "probit")) {
    arguments$offset <- byRows$offset <- quote(o + 2 * z)
    byRows$offset.test <- offsetOf(byRows$test)
  }
  byAt <- do.call(sampler, arguments)
  byHand <- do.call(sampler, byRows)
  expectSame(byAt, byHand, info = name)
  for (offset in list(moved, 0.5, d$o)) {
    moveBoth(byAt, byHand, offset, changeOf(d))
    expectSame(byAt, byHand, info = name)
  }
  for (offset in list(NULL, moved)) {
    moveBoth(byAt, byHand, offset, numeric(2L * n))
    expectSame(byAt, byHand, info = name)
  }
}

# --- after each other change --------------------------------------------------
formula <- y ~ x + z + offset(o + 2 * z)
pairOf <- function(...) {
  list(
    byAt = sampler(formula, ...),
    byHand = sampler(formula, stackSettings(d, one, flipped), ...)
  )
}
again <- list(
  copy = function(s) s$copy(),
  reload = function(s) {
    s$storeState()
    reloadOf(s)
  },
  state = function(s) {
    s$storeState()
    state <- s$state
    s$run()
    s$setState(state)
    s
  },
  response = function(s) {
    s$setResponse(rev(d$y))
    s
  },
  control = function(s) {
    control <- s$control
    control@n.threads <- 2L
    s$setControl(control)
    s
  }
)
for (door in names(again)) {
  pair <- pairOf()
  moveBoth(pair$byAt, pair$byHand, moved, changeOf(d))
  pair <- lapply(pair, again[[door]])
  expectSame(pair$byAt, pair$byHand, info = door)
  moveBoth(pair$byAt, pair$byHand, rev(moved), changeOf(d))
  expectSame(pair$byAt, pair$byHand, info = door)
}

# a copy and its sampler each follow their own
pair <- pairOf()
copy <- pair$byAt$copy()
copy$setOffset(moved)
expect_identical(pair$byAt$data@offset.test, pair$byHand$data@offset.test)
expect_identical(copy$data@offset.test, rep(moved, 2L) + changeOf(d))

# new predictors: what the settings change is worked out at the new rows
pair <- pairOf()
now <- transform(d, z = rev(z), x = rev(x))
for (s in pair) {
  s$setPredictor(as.matrix(now[c("x", "z")]), forceUpdate = TRUE)
}
pair$byHand$setTestPredictor(stackSettings(now, one, flipped)[c("x", "z")])
moveBoth(pair$byAt, pair$byHand, offsetOf(now), changeOf(now))
expect_identical(
  pair$byAt$data@offset.test,
  offsetOf(stackSettings(now, one, flipped))
)
expectSame(pair$byAt, pair$byHand)
expect_equal(
  as.vector(pair$byAt$predict(settings)),
  as.vector(pair$byAt$predict(
    stackSettings(now, one, flipped),
    offset.test = offsetOf(stackSettings(now, one, flipped))
  )),
  tolerance = atRounding
)
# in the other order as well
pair <- pairOf()
moveBoth(pair$byAt, pair$byHand, offsetOf(now), changeOf(now))
for (s in pair) {
  s$setPredictor(as.matrix(now[c("x", "z")]), forceUpdate = TRUE)
}
pair$byHand$setTestPredictor(stackSettings(now, one, flipped)[c("x", "z")])
expectSame(pair$byAt, pair$byHand)

# an offset that needs a variable the new predictors lose stops them
byAt <- sampler(y ~ log(w) + z, at(z = 1), data = positive, offset = w * z)
before <- byAt$data
expect_error(
  byAt$setPredictor(rev(log(positive$w)), "log(w)", forceUpdate = TRUE),
  "needs the values of 'w'"
)
expect_identical(byAt$data, before)

# settings whose number the new predictors change: the offset follows to the new
# rows
levelsSet <- at(z = as.list(sort(unique(z))))
three <- rep(c(0, 1, 2), length.out = n)
levelRows <- function(z) {
  rows <- lapply(sort(unique(z)), function(value) cbind(x = d$x, z = value))
  do.call(rbind, rows)
}
for (offset in list(NULL, d$o)) {
  byAt <- sampler(y ~ x + z, levelsSet, offset = offset)
  byHand <- sampler(
    y ~ x + z,
    as.data.frame(levelRows(d$z)),
    offset = offset,
    offset.test = 0
  )
  for (z in list(three, d$z)) {
    for (s in list(byAt, byHand)) {
      s$setPredictor(z, "z", forceUpdate = TRUE)
    }
    V <- length(unique(z))
    byHand$setTestPredictorAndOffset(
      levelRows(z),
      if (!is.null(offset)) rep(offset, V)
    )
    expect_equal(dim(byAt$copy()$run()$test), c(n, V, 3L, 2L))
    expectSame(byAt, byHand)
  }
  for (s in list(byAt, byHand)) {
    s$setPredictor(three, "z", forceUpdate = TRUE)
  }
  byHand$setTestPredictor(NULL)
  byHand$setTestPredictor(levelRows(three))
  moveBoth(byAt, byHand, moved, numeric(3L * n))
  expectSame(byAt, byHand)
}
# one that is theirs is used for the new settings where every setting has it: a
# rate, the training rows' own as it was, and one for each base row
expectUsed <- function(byAt, held) {
  for (z in list(three, rep(0, n), d$z)) {
    byAt$setPredictor(z, "z", forceUpdate = TRUE)
    V <- length(unique(z))
    expect_identical(byAt$data@offset.test, rep(held, V))
    byHand <- byAt$copy()
    byHand$setTestPredictorAndOffset(levelRows(z), rep(held, V))
    a <- byAt$copy()$run()
    expect_identical(as.vector(a$test), as.vector(byHand$run()$test))
    expect_equal(dim(a$test)[1:2], c(n, V))
  }
}
d$exposure <- exp(d$o)
expectUsed(
  sampler(
    count ~ x + z,
    levelsSet,
    family = "nbinom",
    offset = log(exposure),
    offset.test = 0
  ),
  numeric(n)
)
byAt <- sampler(y ~ x + z, levelsSet, offset = o, offset.test = offset)
expectUsed(byAt, d$o)
# and is still known to have been the training rows'
state <- dbarts:::onceWarnState
state[["testOffsetKept"]] <- NULL
expect_warning(
  byAt$setOffset(moved),
  "the test rows keep theirs",
  class = "dbartsTestOffsetKeptWarning"
)
expectUsed(sampler(y ~ x + z, levelsSet, offset.test = moved), moved)
# after a stop the sampler is as one that was not asked
expectUnchanged <- function(make, pattern) {
  asked <- make()
  before <- asked$data
  expect_error(asked$setPredictor(three, "z", forceUpdate = TRUE), pattern)
  expect_identical(asked$data, before)
  expect_identical(asked$run(), make()$run())
}
expectUnchanged(
  function() sampler(y ~ x + z, levelsSet, offset.test = seq_len(2L * n)),
  "settings from 2 to 3, and the test rows' offset is not the same in each"
)
# the order that the error names
byAt <- sampler(y ~ x + z, levelsSet, offset.test = seq_len(2L * n))
expect_error(
  byAt$setPredictor(three, "z", forceUpdate = TRUE),
  "first, with $setTestOffset(NULL), and give it again after, with $setTestOffset(offset)",
  fixed = TRUE
)
byAt$setTestOffset(NULL)
byAt$setPredictor(three, "z", forceUpdate = TRUE)
byAt$setTestOffset(seq_len(3L * n))
expect_equal(dim(byAt$run()$test)[1:2], c(n, 3L))
expect_identical(byAt$data@offset.test, as.double(seq_len(3L * n)))
expectUnchanged(
  function() sampler(formula, at(z = if (any(z > 1)) stop("not two") else 1)),
  "not two"
)

# new data, of fewer rows
pair <- pairOf()
fewer <- d[4:20, ]
pair$byAt$setData(dbartsData(formula, fewer, test = settings))
pair$byHand$setData(
  dbartsData(formula, fewer, test = stackSettings(fewer, one, flipped))
)
expectSame(pair$byAt, pair$byHand)
moveBoth(pair$byAt, pair$byHand, moved[4:20], changeOf(fewer))
expectSame(pair$byAt, pair$byHand)

# an offset that is no sum of eighths is right to rounding
fine <- transform(d, o = o / 3)
byAt <- sampler(formula, data = fine)
fine$o <- moved / 7
byAt$setOffset(offsetOf(fine))
expect_equal(
  byAt$data@offset.test,
  offsetOf(stackSettings(fine, one, flipped)),
  tolerance = 1e-14
)

# test rows given to a sampler later, and with an offset that reads no variable
# set
byAt <- sampler(y ~ x + z, NULL, offset = o)
byAt$setTestPredictor(settings)
byHand <- sampler(y ~ x + z, NULL, offset = o)
byHand$setTestPredictorAndOffset(
  stackSettings(d, one, flipped)[c("x", "z")],
  rep(d$o, 2L)
)
moveBoth(byAt, byHand, moved, numeric(2L * n))
expectSame(byAt, byHand)
# no offset at first
byAt <- sampler(y ~ x + z)
expect_null(byAt$data@offset.test)
byAt$setOffset(moved)
expect_identical(byAt$data@offset.test, rep(moved, 2L))
byAt$setOffset(NULL)
expect_null(byAt$data@offset.test)

# --- a fit's sampler -----------------------------------------------------------
fitted <- function(fit, ...) {
  suppressMessages(fit(
    ...,
    data = d,
    test = settings,
    n.trees = 5L,
    n.burn = 2L,
    n.samples = 3L,
    n.threads = 1L,
    keepTrees = TRUE,
    seed = 5L,
    verbose = FALSE
  ))
}
expectFollows <- function(sampler) {
  sampler$setOffset(moved)
  held <- sampler$data@offset.test
  expect_identical(held, rep(moved, 2L) + changeOf(d))
  byHand <- sampler$copy()
  byHand$setTestOffset(held)
  # the copy's fits are summed anew
  expect_equal(sampler$run(0L, 2L), byHand$run(0L, 2L), tolerance = 1e-10)
}
expectFollows(fitted(bart, formula, n.chains = 2L)$fit)

# --- where it does not follow ---------------------------------------------------
# an offset given for the test rows is theirs, and the first change of the
# training rows' that leaves behind one taken from it says so
expectKept <- function(expr) {
  state <- dbarts:::onceWarnState
  state[["testOffsetKept"]] <- NULL
  expect_warning(
    expr,
    "the test rows keep theirs",
    class = "dbartsTestOffsetKeptWarning"
  )
}
byAt <- sampler(formula)
for (given in list(moved, 2, NULL)) {
  byAt$setTestPredictor(settings)
  byAt$setTestOffset(given)
  byAt$setOffset(rev(moved))
  held <- if (!is.null(given)) as.double(rep_len(given, 2L * n))
  expect_identical(byAt$data@offset.test, held)
  expect_identical(byAt$copy()$run()$test, byAt$copy()$run()$test)
  # and new rows whose offset is not given follow again
  byAt$setTestPredictor(settings)
  byAt$setOffset(moved)
  expect_identical(byAt$data@offset.test, rep(moved, 2L) + changeOf(d))
}
byAt <- sampler(y ~ x + z, offset = o, offset.test = offset)
expectKept(byAt$setOffset(moved))
expect_identical(byAt$data@offset.test, rep(d$o, 2L))
# rows that are not the training rows
byAt <- sampler(formula, at(z = 1, data = d[1:5, ]))
before <- byAt$data@offset.test
byAt$setOffset(moved)
expect_identical(byAt$data@offset.test, before)
if (requireNamespace("survival", quietly = TRUE)) {
  d$period <- rep(1:3, length.out = n)
  byAt <- sampler(
    survival::Surv(period, status) ~ x + z,
    offset = o,
    family = "hazard"
  )
  before <- byAt$data@offset.test
  expectKept(byAt$setOffset(dbarts:::dataOffset(byAt$data) + 1))
  expect_identical(byAt$data@offset.test, before)
  # new settings have the subjects' offset at each period
  byAt <- sampler(
    survival::Surv(period, status) ~ x + z,
    levelsSet,
    offset = o,
    family = "hazard"
  )
  held <- byAt$data@offset.test
  K <- length(held) / (2L * n)
  z <- model.frame(byAt$data)$z
  byAt$setPredictor(
    ifelse(z == 1 & model.frame(byAt$data)$x > 0, 2, z),
    "z",
    forceUpdate = TRUE
  )
  expect_identical(
    byAt$data@offset.test,
    as.vector(array(held, c(n, 2L, K))[, c(1L, 1L, 1L), ])
  )
  expect_false(anyNA(byAt$run()$test))
}

# --- an offset for each category ------------------------------------------------
shifts <- function() matrix(eighths(3L * n), n)
category <- function(test) {
  suppressMessages(dbarts(
    cbind(x = d$x, z = d$z),
    factor(d$level, ordered = FALSE),
    test = test,
    family = "multinomial",
    control = dbartsControl(
      n.chains = 2L,
      n.threads = 1L,
      n.burn = 0L,
      n.samples = 3L,
      updateState = FALSE
    ),
    n.trees = 5L,
    seed = 17L
  ))
}
byAt <- category(settings)
byHand <- category(as.matrix(stackSettings(d[c("x", "z")], one, flipped)))
expectCategories <- function(offset) {
  expect_silent(byAt$setCategoryOffset(offset))
  byHand$setCategoryOffset(offset)
  byHand$setCategoryTestOffset(if (!is.null(offset)) rbind(offset, offset))
  expect_identical(
    byAt$data@offset.category.test,
    byHand$data@offset.category.test
  )
  a <- byAt$run()
  b <- byHand$run()
  expect_identical(a$train, b$train)
  expect_identical(as.vector(a$test), as.vector(b$test))
}
expectCategories(shifts())
byAt <- byAt$copy()
byHand <- byHand$copy()
expectCategories(shifts())
expectCategories(NULL)
# the settings' number changed by new predictors
byAt <- category(at(z = as.list(sort(unique(z)))))
shift <- shifts()
byAt$setCategoryOffset(shift)
byAt$setPredictor(three, "z", forceUpdate = TRUE)
expect_identical(byAt$data@offset.category.test, rbind(shift, shift, shift))
expect_equal(dim(byAt$run()$test)[1:2], c(n, 3L))
byAt$setCategoryTestOffset(shift)
byAt$setPredictor(d$z, "z", forceUpdate = TRUE)
expect_identical(byAt$data@offset.category.test, rbind(shift, shift))
expect_equal(dim(byAt$run()$test)[1:2], c(n, 2L))
byAt$setCategoryTestOffset(rbind(shift, shift + 1))
before <- byAt$data
expect_error(
  byAt$setPredictor(three, "z", forceUpdate = TRUE),
  "first, with $setCategoryTestOffset(NULL), and give it again after, with $setCategoryTestOffset(offset)",
  fixed = TRUE
)
expect_identical(byAt$data, before)
byAt$setCategoryTestOffset(NULL)
byAt$setPredictor(three, "z", forceUpdate = TRUE)
given <- rbind(shift, shift + 1, shift)
byAt$setCategoryTestOffset(given)
expect_identical(byAt$data@offset.category.test, given)
expect_equal(dim(byAt$run()$test)[1:2], c(n, 3L))
byAt <- category(settings)
given <- shifts()
byAt$setCategoryTestOffset(given)
byAt$setCategoryOffset(shifts())
expect_identical(byAt$data@offset.category.test, rbind(given, given))
# in a fit
shift <- shifts()
categories <- function(...) {
  fitted(
    bart,
    level ~ x + z,
    family = "multinomial",
    offset = shift,
    n.chains = 1L,
    ...
  )
}
d$level <- factor(d$level, ordered = FALSE)
fit <- categories()
expect_identical(fit$fit$data@offset.category.test, rbind(shift, shift))
fit$fit$setCategoryOffset(given)
expect_identical(fit$fit$data@offset.category.test, rbind(given, given))
fit <- categories(offset.test = NULL)
expect_null(fit$fit$data@offset.category.test)
fit$fit$setCategoryOffset(given)
expect_null(fit$fit$data@offset.category.test)

# --- a varying intercept --------------------------------------------------------
# the draws hold the test rows' own offset while the groups' intercepts move the
# training rows'
d$group <- rep(c("p", "q", "r", "s"), length.out = n)
grouped <- function(test, group.by.test) {
  suppressWarnings(do.call(
    rbart_vi,
    list(
      formula,
      d,
      test = test,
      group.by = quote(group),
      group.by.test = group.by.test,
      n.trees = 5L,
      n.thin = 1L,
      n.burn = 2L,
      n.samples = 3L,
      n.chains = 1L,
      n.threads = 1L,
      keepTrees = TRUE,
      seed = 5L,
      verbose = FALSE
    )
  ))
}
byAt <- grouped(settings, d$group)
byHand <- grouped(stackSettings(d, one, flipped), rep(d$group, 2L))
expect_identical(as.vector(byAt$yhat.test), as.vector(byHand$yhat.test))
expect_identical(
  byAt$fit[[1L]]$data@offset.test,
  offsetOf(stackSettings(d, one, flipped))
)

# --- an offset or weights that belong to the training rows ----------------------
# stay with them where at() sets nothing that they read, and stop, or for weights
# warn, where it does
aside <- list(v = eighths(n))
fitWith <- function(formula, ...) {
  bart(
    formula,
    positive,
    ...,
    n.trees = 5L,
    n.samples = 2L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    keepTrees = TRUE,
    seed = 1L,
    verbose = FALSE
  )
}
none <- "none for the rows of 'at\\(\\)'"
for (fit in list(
  fitWith(y ~ x + z + o, offset = o - mean(o)),
  fitWith(y ~ x + z, offset = o - mean(o)),
  fitWith(y ~ x + z + o, offset = o + aside$v)
)) {
  expect_error(predict(fit, at(o = 1)), none)
  expect_equal(
    predict(fit, at(o = 1), offset = 0.5)[,, 1L],
    predict(fit, transform(positive, o = 1), offset = 0.5)
  )
  expect_equal(dim(predict(fit, at(z = list(0, 1)))), c(2L, n, 2L))
}
expect_error(
  fitWith(y ~ x + z + o, offset = o - mean(o), test = at(o = 1)),
  none
)
expect_error(
  pdbart(
    fitWith(y ~ x + z + o, offset = o - mean(o)),
    xind = "o",
    levs = list(c(0, 1)),
    pl = FALSE
  ),
  none
)
# an offset() term and a predictor say that they have none for new rows
for (formula in list(
  y ~ x + o + offset(o - mean(o)),
  y ~ x + o + mapply(function(a, b) a + b, o, aside$v)
)) {
  fit <- fitWith(formula)
  expect_error(predict(fit, at(o = 1)), "none for new rows")
  expect_error(predict(fit, transform(positive, o = 1)), "none for new rows")
  expect_equal(dim(predict(fit, at(x = list(0, 1)))), c(2L, n, 2L))
}
fit <- fitWith(y ~ x + z + w, weights = w / mean(w))
expect_warning(predict(fit, at(w = 1), type = "ppd"), "assume weight 1")
expect_silent(predict(fit, at(z = 1), type = "ppd"))
