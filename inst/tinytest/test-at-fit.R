# test = at() of the fits: each result is held to the one for the rows built by
# hand, value for value.

source(system.file("common", "atRows.R", package = "dbarts"), local = TRUE)
source(system.file("common", "reload.R", package = "dbarts"), local = TRUE)

fitArgs <- list(
  n.samples = 5L,
  n.burn = 2L,
  n.trees = 5L,
  n.chains = 2L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 11L
)
# an argument given as quote(o * z) reaches the fit as if it were written there
fitBart <- function(..., fit = bart) {
  given <- list(...)
  others <- fitArgs[setdiff(names(fitArgs), names(given))]
  suppressMessages(do.call(fit, c(given, others)))
}

set.seed(8812L)
n <- 40L
d <- data.frame(
  x = runif(n),
  z = rbinom(n, 1L, 0.5),
  g = factor(sample(c("a", "b", "c"), n, TRUE)),
  # eighths, whose sums are exact
  o = round(8 * rnorm(n)) / 8,
  w = runif(n, 0.5, 2),
  id = sample(c("p", "q", "r"), n, TRUE)
)
d$y <- d$x + d$z * (d$g == "a") + rnorm(n, 0, 0.3)
d$b <- as.integer(d$y > median(d$y))
d$count <- rpois(n, exp(d$x))
d$cat <- factor(sample(c("r", "s", "t"), n, TRUE))
d$ord <- factor(d$cat, ordered = TRUE)
d$semi <- ifelse(d$b == 1L, exp(d$y), 0)
d$time <- rep(c(1, 2, 3, 2.5), length.out = n)
d$status <- rep(c(1, 1, 0), length.out = n)
d$trials <- 5L
d$k <- rbinom(n, 5L, 0.4)
rownames(d) <- paste0("row", seq_len(n))
both <- stackSettings(
  d,
  function(r) transform(r, z = 0),
  function(r) transform(r, z = 1)
)
settings <- at(z = list(0, 1))

# the two fits of one call, their stored test elements and what is read of them
sameFit <- function(..., types = "ev", fitted = types, trailing = 0L) {
  byAt <- fitBart(..., test = settings)
  byHand <- fitBart(..., test = both)
  expect_identical(byAt$yhat.train, byHand$yhat.train)
  rows <- function(x, trailing) length(dim(x)) - trailing
  expect_true(sameAsStacked(
    byAt$yhat.test,
    byHand$yhat.test,
    rows(byHand$yhat.test, trailing)
  ))
  last <- length(dim(byAt$yhat.test))
  expect_identical(dimnames(byAt$yhat.test)[[last]], c("0", "1"))
  expect_identical(
    dimnames(byAt$yhat.test)[[last - 1L - trailing]],
    rownames(d)
  )
  for (name in c("s.test", "latent.test")) {
    if (!is.null(byHand[[name]])) {
      expect_true(sameAsStacked(byAt[[name]], byHand[[name]]))
    }
  }
  for (name in c(
    "yhat.test.mean",
    "offset.test",
    "weights.test",
    "trials.test"
  )) {
    expect_identical(is.null(byAt[[name]]), is.null(byHand[[name]]))
    if (!is.null(byHand[[name]])) {
      expect_true(sameAsStacked(byAt[[name]], byHand[[name]], 1L))
    }
  }
  for (type in types) {
    for (combine in c(TRUE, FALSE)) {
      set.seed(1L)
      x <- extract(byAt, type, "test", combineChains = combine)
      set.seed(1L)
      stacked <- extract(byHand, type, "test", combineChains = combine)
      k <- length(dim(stacked)) - 2L - !combine
      expect_true(sameAsStacked(x, stacked, rows(stacked, k)))
    }
  }
  for (type in fitted) {
    for (level in list(NULL, 0.9)) {
      set.seed(1L)
      x <- fitted(byAt, type, "test", ci.level = level)
      set.seed(1L)
      stacked <- fitted(byHand, type, "test", ci.level = level)
      expect_true(sameAsStacked(x, stacked, 1L))
      expect_identical(dimnames(x)[[1L]], rownames(d))
    }
  }
  invisible(byAt)
}

draws <- c("ev", "ppd", "bart")
fit <- sameFit(y ~ x + z + g, data = d, types = draws)
expect_identical(dim(fit$yhat.test), c(10L, n, 2L))
expect_identical(dim(fit$yhat.test.mean), c(n, 2L))
expect_identical(fit$row.names.test, rownames(d))
expect_stdout(print(fit$at.test$at), "at(z = list(0, 1))", fixed = TRUE)
# what is stored is what predict gives
saved <- fitBart(y ~ x + z + g, data = d, test = settings, keepTrees = TRUE)
expect_equal(
  saved$yhat.test,
  predict(saved, settings),
  tolerance = atRounding
)
again <- reloadOf(saved)
expect_identical(
  extract(again, sample = "test"),
  extract(saved, sample = "test")
)
# the training rows are read as ever
expect_identical(dim(fitted(fit)), NULL)
expect_identical(dim(extract(fit)), c(10L, n))

# one setting, no burn-in, one chain, separate chains
one <- fitBart(
  y ~ x + z,
  data = d,
  test = at(z = 1 - z),
  n.burn = 0L,
  n.chains = 1L
)
expect_identical(dim(one$yhat.test), c(5L, n, 1L))
expect_identical(dimnames(one$yhat.test)[[3L]], "z = 1 - z")
apart <- fitBart(y ~ x + z, data = d, test = settings, combineChains = FALSE)
expect_identical(dim(apart$yhat.test), c(2L, 5L, n, 2L))

# offsets, weights and a scale for each row
sameFit(y ~ x + z + offset(o + 5 * z), data = d, types = draws)
sameFit(
  y ~ x + z,
  data = d,
  offset = quote(o * z),
  weights = quote(w * (1 + z)),
  types = draws
)
sameFit(
  y ~ x + z,
  data = d,
  variance = quote(varianceForest(n.trees = 4L)),
  types = c(draws, "sigma"),
  fitted = draws
)
given <- fitBart(y ~ x + z, data = d, test = settings, offset.test = 1:n)
expect_identical(unname(given$offset.test), matrix(as.double(1:n), n, 2L))
given <- fitBart(
  y ~ x + z,
  data = d,
  test = settings,
  offset.test = quote(o * z)
)
expect_identical(unname(given$offset.test), cbind(0, d$o))

# the families
sameFit(b ~ x + z, data = d, types = draws)
sameFit(y ~ x + z, data = d, family = "student", types = draws)
sameFit(
  cbind(k, trials - k) ~ x + z,
  data = d,
  family = "logistic",
  types = draws
)
sameFit(count ~ x + z, data = d, family = "nbinom", types = draws)
sameFit(
  ord ~ x + z,
  data = d,
  family = "ordinal",
  types = c("ev", "ppd"),
  fitted = c("ev", "bart"),
  trailing = 1L
)
sameFit(
  cat ~ x + z,
  data = d,
  family = "multinomial",
  types = c("ev", "ppd"),
  fitted = "ev",
  trailing = 1L
)
sameFit(
  cbind(k, trials - k, count) ~ x + z,
  data = d,
  family = "multinomial",
  types = c("ev", "ppd"),
  fitted = "ev",
  trailing = 1L
)
category <- fitBart(
  cat ~ x + z,
  data = d,
  family = "multinomial",
  test = settings
)
expect_identical(dim(fitted(category, "class", "test")), c(n, 2L))
expect_stdout(print(category), "test rows: 40 at 2 settings", fixed = TRUE)
shifts <- matrix(rnorm(3L * n), n, dimnames = list(NULL, levels(d$cat)))
expect_true(sameAsStacked(
  fitBart(
    cat ~ x + z,
    data = d,
    family = "multinomial",
    offset = shifts,
    test = settings
  )$yhat.test,
  fitBart(
    cat ~ x + z,
    data = d,
    family = "multinomial",
    offset = shifts,
    test = both,
    offset.test = rbind(shifts, shifts)
  )$yhat.test,
  2L
))

# two parts, each with an offset
hurdle <- function(test, arguments) {
  settled <- list(semi ~ x + z, data = d, family = "hurdle.lognormal")
  do.call(bart, c(settled, list(test = test), arguments, fitArgs))
}
for (arguments in list(
  list(),
  list(offset = quote(o * z)),
  list(offset = quote(list(zero = z, positive = o * z))),
  list(
    offset = quote(list(zero = z, positive = o)),
    offset.test = quote(list(zero = o * z, positive = o))
  )
)) {
  byAt <- hurdle(settings, arguments)
  byHand <- hurdle(both, arguments)
  for (type in c("ev", "ppd", "prob")) {
    set.seed(1L)
    x <- extract(byAt, type, "test")
    set.seed(1L)
    expect_true(sameAsStacked(x, extract(byHand, type, "test")))
    expect_identical(dim(fitted(byAt, type, "test")), c(n, 2L))
  }
}
expect_identical(dimnames(x)[[2L]], rownames(d))

# survival
if (requireNamespace("survival", quietly = TRUE)) {
  aft <- list(survival::Surv(time, status) ~ x + z, data = d, family = "aft")
  byAt <- do.call(fitBart, c(aft, list(test = settings)))
  byHand <- do.call(fitBart, c(aft, list(test = both)))
  curves <- function(fit, ...) {
    extract(fit, "survival", "test", times = c(1, 2), ...)
  }
  expect_true(sameAsStacked(byAt$yhat.test, byHand$yhat.test))
  expect_true(sameAsStacked(curves(byAt), curves(byHand)))
  expect_true(sameAsStacked(
    curves(byAt, offset = d$o),
    curves(byHand, offset = c(d$o, d$o))
  ))
  hazard <- list(
    survival::Surv(time, status) ~ x + z,
    data = d,
    family = "hazard"
  )
  byAt <- do.call(fitBart, c(hazard, list(test = settings)))
  byHand <- do.call(fitBart, c(hazard, list(test = both)))
  expect_true(sameAsStacked(curves(byAt), curves(byHand)))
  expect_true(sameAsStacked(
    curves(byAt, offset = d$o),
    curves(byHand, offset = c(d$o, d$o))
  ))
  expect_identical(dimnames(curves(byAt))[[3L]], rownames(d))
  # a row for each subject at each period
  K <- length(byAt$periods)
  expect_identical(dim(byAt$yhat.test), c(10L, n * K, 2L))
  expect_identical(
    as.vector(byAt$yhat.test),
    as.vector(aperm(
      array(byHand$yhat.test, c(10L, n, 2L, K)),
      c(1L, 2L, 4L, 3L)
    ))
  )
  expect_identical(dim(extract(byAt, "ev", "test")), c(10L, n * K, 2L))
}

# matrices, and rows of its own
X <- cbind(x = d$x, z = d$z)
byAt <- fitBart(X, data = d$y, test = at(z = 1 - z))
byHand <- fitBart(X, data = d$y, test = cbind(x = d$x, z = 1 - d$z))
expect_true(sameAsStacked(byAt$yhat.test, byHand$yhat.test))
fit <- fitBart(y ~ x + z, data = d, test = at(z = list(0, 1), data = d[1:3, ]))
expect_identical(dimnames(fit$yhat.test)[[2L]], rownames(d)[1:3])

# a value the fit holds only as computed is had from the data of the call
logged <- fitBart(y ~ log(w) + z, data = d, test = at(w = 2 * w))
byHand <- fitBart(y ~ log(w) + z, data = d, test = transform(d, w = 2 * w))
expect_true(sameAsStacked(logged$yhat.test, byHand$yhat.test))
logged <- fitBart(
  cat ~ log(w) + z,
  data = d,
  family = "multinomial",
  test = at(w = 2 * w)
)
expect_identical(dim(logged$yhat.test), c(10L, n, 3L, 1L))

# --- a random intercept --------------------------------------------------------
grouped <- function(...) {
  suppressWarnings(fitBart(
    y ~ x + z,
    data = d,
    group.by = quote(id),
    n.thin = 1L,
    ...,
    fit = rbart_vi
  ))
}
byAt <- grouped(test = settings)
byHand <- grouped(test = both, group.by.test = c(d$id, d$id))
for (type in c("ev", "ppd", "bart")) {
  set.seed(1L)
  x <- extract(byAt, type, "test")
  set.seed(1L)
  expect_true(sameAsStacked(x, extract(byHand, type, "test")))
  expect_identical(dim(fitted(byAt, "ev", "test")), c(n, 2L))
}
expect_identical(dim(byAt$yhat.test), c(2L, 5L, n, 2L))
expect_identical(dim(byAt$yhat.test.mean), c(n, 2L))
expect_identical(dim(byAt$group.by.test), c(n, 2L))
# another group, by setting what the groups are read from
byAt <- grouped(test = at(id = list("p", "new")))
byHand <- grouped(
  test = rbind(d, d),
  group.by.test = rep(c("p", "new"), each = n)
)
expect_equal(
  as.vector(byAt$group.by.test[1L, ]),
  c("p", "new")
)
expect_identical(as.vector(byAt$yhat.test), as.vector(byHand$yhat.test))
# the callback has the test fits as rows x settings
sizes <- NULL
byAt <- grouped(
  test = settings,
  n.chains = 1L,
  callback = function(trainFits, testFits, ranef, sigma, tau) {
    sizes <<- dim(testFits)
    mean(testFits[, 2L] - testFits[, 1L])
  }
)
expect_identical(sizes, c(n, 2L))
expect_equal(
  as.vector(byAt$callback),
  rowMeans(byAt$yhat.test[,, 2L] - byAt$yhat.test[,, 1L])
)

# the fit has the class it has without at(), and the sample is read the same way
byAt <- fitBart(y ~ x + z, data = d, test = settings)
expect_identical(class(byAt), class(fitBart(y ~ x + z, data = d)))
expect_warning(nobs(byAt, extra = 1), "nobs on a bart fit")
expect_identical(
  extract(byAt, type = "ev", sample = c("test", "train")),
  extract(byAt, type = "ev", sample = "test")
)

# a function of the user's is kept with the fit
shift <- function(x) x + 1
byAt <- fitBart(y ~ x + z, data = d, test = at(x = shift(x)))
byHand <- fitBart(y ~ x + z, data = d, test = at(x = x + 1))
expect_identical(as.vector(byAt$yhat.test), as.vector(byHand$yhat.test))

# --- what is refused ----------------------------------------------------------
expect_error(
  fitBart(y ~ x + z, data = d, test = at(w = 1)),
  "at() sets 'w', which this fit does not use",
  fixed = TRUE
)
expect_error(
  suppressMessages(bartBT(X, d$y, at(z = 1), verbose = FALSE)),
  "at()",
  fixed = TRUE
)
expect_error(fitBart(at(z = 1), data = d), "at()", fixed = TRUE)
expect_error(fitBart(y ~ x + z, data = at(z = 1)), "at()", fixed = TRUE)
