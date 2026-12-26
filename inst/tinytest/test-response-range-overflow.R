# a response whose largest value less its smallest, after the offset, overflows
# a double is refused by every call that takes a response or an offset, before
# a sweep is run, and leaves a sampler as it was

n <- 30L
set.seed(1L)
x <- cbind(a = rnorm(n), b = rnorm(n))
y <- rnorm(n)
wide <- replace(y, 1:2, c(1e308, -1e308))
apart <- "^the response or offset values are too far apart: the range of the "
samplerOf <- function(y, ...) {
  set.seed(3L)
  dbarts::dbarts(
    x,
    y,
    n.trees = 5L,
    control = dbarts::dbartsControl(
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 3L,
      verbose = FALSE,
      updateState = FALSE
    ),
    ...
  )
}

expect_error(samplerOf(wide), apart)
expect_error(samplerOf(y, offset = wide), apart)
expect_error(
  samplerOf(replace(y, 1L, -1e308), offset = replace(y, 1L, 1e308)),
  apart
)
# where a stated sd was refused as having no spread to be stated against
expect_error(samplerOf(wide, leaf.prior = normal(sd = 1)), apart)
expect_error(
  dbarts::bart(x, wide, n.chains = 1L, n.threads = 1L, verbose = FALSE),
  apart
)
for (call in list(list(wide), list(y, offset = wide))) {
  expect_error(
    do.call(
      dbarts::xbart,
      c(list(x), call, n.reps = 1L, n.threads = 1L, verbose = FALSE)
    ),
    apart
  )
}

sampler <- samplerOf(y)
untouched <- samplerOf(y)
for (updateScale in c(FALSE, TRUE)) {
  expect_error(sampler$setResponse(wide, updateScale = updateScale), apart)
  expect_error(sampler$setOffset(wide, updateScale = updateScale), apart)
}
expect_error(sampler$setData(dbarts::dbartsData(x, wide)), apart)
expect_error(sampler$setData(dbarts::dbartsData(x, y, offset = wide)), apart)
expect_identical(sampler$run(1L, 2L)$train, untouched$run(1L, 2L)$train)

# an offset taken away can leave a response too wide
sampler <- samplerOf(wide, offset = wide)
expect_error(sampler$setOffset(NULL), apart)
expect_equal(as.vector(model.offset(model.frame(sampler$data))), wide)
expect_true(all(is.finite(sampler$run(1L, 1L)$train)))
# a missing and an infinite value keep their own refusals
expect_error(sampler$setOffset(replace(y, 3L, NA)), "contains missing values")
expect_error(sampler$setOffset(replace(y, 3L, NaN)), "contains missing values")
for (value in c(Inf, -Inf)) {
  expect_error(
    sampler$setOffset(replace(y, 3L, value)),
    "contains non-finite values"
  )
}

# every other family refuses the offset alike: survival times, on the log scale,
# counts, and those with a latent of their own
if (requireNamespace("survival", quietly = TRUE)) {
  times <- survival::Surv(exp(y), rep(1, n))
  expect_error(samplerOf(times, family = "aft", offset = wide), apart)
  sampler <- samplerOf(times, family = "aft")
  expect_error(sampler$setOffset(wide), apart)
}
responses <- list(
  nbinom = rep(0:4, length.out = n),
  probit = as.integer(y > 0),
  logistic = as.integer(y > 0),
  ordinal = rep(1:3, length.out = n),
  hazard = cbind(rep(1:3, length.out = n), 1)
)
for (family in names(responses)) {
  response <- responses[[family]]
  expect_error(
    samplerOf(response, family = family, offset = wide),
    apart,
    info = family
  )
  sampler <- samplerOf(response, family = family)
  periods <- length(dbarts:::dataResponse(sampler$data))
  expect_error(
    sampler$setOffset(c(-1e308, 1e308, numeric(periods - 2L))),
    apart,
    info = family
  )
  expect_true(all(is.finite(sampler$run(1L, 1L)$train)), info = family)
}
sampler <- dbarts::dbarts(
  cbind(rep(1:2, length.out = n), 1L) ~ x,
  family = "logistic",
  control = dbarts::dbartsControl(n.chains = 1L, n.threads = 1L)
)
expect_error(sampler$setOffset(wide), apart)

# a multinomial offset has a column for each category, and its range is over
# all of them
kinds <- factor(rep(1:3, length.out = n))
shift <- unname(cbind(wide, 0, 0))
across <- cbind(
  replace(numeric(n), 1L, 1e308),
  replace(numeric(n), 2L, -1e308),
  0
)
for (offset in list(shift, across)) {
  expect_error(
    samplerOf(kinds, family = "multinomial", offset = offset),
    apart
  )
}
sampler <- samplerOf(kinds, family = "multinomial")
expect_error(sampler$setCategoryOffset(shift), apart)
expect_null(dbarts:::dataCategoryOffset(sampler$data))
sampler$setActiveRows(rep(c(FALSE, TRUE), c(2L, n - 2L)))
sampler$setCategoryOffset(shift)
expect_identical(
  unname(dbarts:::dataCategoryOffset(sampler$data)),
  unname(shift)
)

# -- what is not refused

runs <- function(sampler) all(is.finite(sampler$run(1L, 1L)$train))
# a range a double holds, and an offset the response follows
expect_true(runs(samplerOf(wide * 0.8)))
expect_true(runs(samplerOf(wide, offset = wide)))
# rows out of the likelihood, by a weight of 0 or a mask
weights <- replace(rep(1, n), 1:2, 0)
expect_true(runs(samplerOf(wide, weights = weights)))
sampler <- samplerOf(y, weights = weights)
sampler$setResponse(wide)
expect_true(runs(sampler))
sampler <- samplerOf(y)
sampler$setActiveRows(weights > 0)
sampler$setResponse(wide)
expect_true(runs(sampler))
# in every family
sampler <- samplerOf(
  as.integer(y > 0),
  family = "logistic",
  weights = weights,
  offset = wide
)
expect_true(all(is.finite(sampler$run(1L, 1L)$train[-(1:2), ])))
# a replaced response keeps its own refusals of a missing and an infinite value,
# and of another length
sampler <- samplerOf(y)
for (value in c(NA, NaN)) {
  expect_error(
    sampler$setResponse(replace(y, 3L, value)),
    "response contains missing values"
  )
}
for (value in c(Inf, -Inf)) {
  expect_error(
    sampler$setResponse(replace(y, 3L, value)),
    "response contains non-finite values"
  )
}
expect_error(sampler$setResponse(numeric(0)), "must be of length equal to")
