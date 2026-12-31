# A binary fit takes a response that is neither 0 nor 1 in a row of weight 0 as
# 0, as glm() does, with the family named or not. A sampler that the caller
# gets unrun refuses it, since its weights can bring the row in.

set.seed(31L)
n <- 60L
x <- cbind(a = rnorm(n), b = runif(n))
out <- 1:12
w <- replace(rep(1, n), out, 0)
y <- replace(rbinom(n, 1L, pnorm(x[, 1L])), out, 0)
y999 <- replace(y, out, 999)

fitWith <- function(y, ...) {
  dbarts::bart(
    x,
    y,
    weights = w,
    n.trees = 5L,
    n.samples = 10L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE,
    ...
  )
}
for (family in c("auto", "probit", "logistic")) {
  fit <- fitWith(y999, family = family)
  reference <- fitWith(y, family = family)
  expect_identical(fit$yhat.train, reference$yhat.train, info = family)
  expect_equal(fit$y, y, info = family)
  expect_equal(residuals(fit), residuals(reference), info = family)
}
expect_null(fitWith(y999)$sigma)
# a 1 given there stays
expect_equal(fitWith(replace(y999, 1L, 1))$y, replace(y, 1L, 1))
# a gaussian fit that is asked for reads the response as it is
gaussian <- fitWith(y999, family = "gaussian")
expect_false(is.null(gaussian$sigma))
expect_equal(gaussian$y, y999)
# a row of positive weight is held to 0 and 1
expect_error(
  fitWith(replace(y999, 20L, 2), family = "probit"),
  "requires a response coded 0/1"
)
continuous <- fitWith(replace(y999, 20L, 2))
expect_false(is.null(continuous$sigma))
expect_equal(continuous$y, replace(y999, 20L, 2))
# a third level of a factor is a category, wherever it is
expect_inherits(
  fitWith(factor(replace(y, out, 2), labels = c("a", "b", "c"))),
  "bartMultinomial"
)

# the other fitting functions
legacy <- function(y) {
  dbarts::bartBT(
    x,
    y,
    weights = w,
    ntree = 5L,
    ndpost = 5L,
    nskip = 2L,
    seed = 3L,
    verbose = FALSE
  )
}
expect_identical(legacy(y999)$yhat.train, legacy(y)$yhat.train)
grouped <- function(y) {
  suppressWarnings(dbarts::rbart_vi(
    y ~ a + b,
    data.frame(x, y = y),
    weights = w,
    group.by = rep(1:6, 10L),
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  ))
}
fit <- grouped(y999)
expect_identical(fit$yhat.train, grouped(y)$yhat.train)
expect_equal(as.double(fit$y), y)
crossValidated <- function(y, ...) {
  set.seed(5L)
  dbarts::xbart(
    x,
    y,
    weights = w,
    n.trees = 5L,
    n.reps = 2L,
    n.samples = 10L,
    n.burn = c(5L, 3L),
    n.threads = 1L,
    verbose = FALSE,
    ...
  )
}
expect_identical(crossValidated(y999), crossValidated(y))
expect_identical(
  crossValidated(y999, family = "logistic", loss = "log"),
  crossValidated(y, family = "logistic", loss = "log")
)

# a fit with no kept sampler reads its data again, and takes what the fit took
# (it was read as a sampler for the caller, which refused the 999)
filled <- data.frame(x, y = y999, w = w)
unkept <- suppressMessages(dbarts::bart(
  y ~ a + b,
  filled,
  weights = w,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE
))
expect_equal(as.double(model.frame(unkept)$y), as.double(unkept$y))
expect_equal(as.double(unkept$y), y)
expect_equal(deparse(formula(terms(unkept))), "y ~ a + b")
expect_equal(nrow(model.matrix(unkept)), n)
expect_equal(
  as.double(model.frame(unkept, data = filled[1:20, ])$y),
  y999[1:20]
)

# a sampler, whose weights can change
samplerOn <- function(y, ...) {
  dbarts::dbarts(x, y, weights = w, n.trees = 5L, ...)
}
for (family in c("auto", "probit", "logistic")) {
  expect_error(
    samplerOn(y999, family = family),
    "requires a response coded 0/1",
    info = family
  )
  expect_error(
    fitWith(y999, family = family, samplerOnly = TRUE),
    "requires a response coded 0/1",
    info = family
  )
}
expect_error(
  dbarts::bartBT(x, y999, weights = w, sampleronly = TRUE, verbose = FALSE),
  "requires a response coded 0/1"
)
expect_inherits(samplerOn(y), "dbartsSampler")
expect_inherits(samplerOn(y999, family = "gaussian"), "dbartsSampler")

# the pieces of a sampler take it as a fit does
spec <- dbarts::dbartsSpec(
  dbarts::dbartsData(x, y999, weights = w),
  family = "probit"
)
expect_equal(as.double(stats::model.response(model.frame(spec$data))), y)
