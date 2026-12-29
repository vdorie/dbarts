# type = "survival" of predict and extract: which fits have curves, what goes
# with the type and what is refused beside it, and the curves against ones
# worked out here from the stored draws.

source(
  system.file("common", "captureWarnings.R", package = "dbarts"),
  local = TRUE
)

set.seed(4)
n <- 40L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("a", "b")))
x.test <- x[1:3, ] + 0.01
x.new <- x[4:7, ] + 0.01
time <- exp(x[, 1L] + 0.4 * rnorm(n))
status <- rep(c(1, 1, 0, 1), n / 4L)
offset <- seq(-0.3, 0.3, length.out = n)
args <- list(
  n.trees = 5L,
  n.burn = 5L,
  n.samples = 6L,
  n.chains = 2L,
  n.threads = 1L,
  verbose = FALSE,
  keepTrees = TRUE,
  seed = 5L
)
fitOf <- function(...) do.call(dbarts::bart, c(list(...), args))
aft <- fitOf(
  x,
  cbind(time, status),
  x.test,
  family = "aft",
  offset = offset,
  offset.test = 0.1
)
hazard <- fitOf(
  x,
  cbind(rep(1:4, length.out = n), status),
  x.test,
  family = "hazard"
)
gaussian <- fitOf(x, time)

# ---- none of the three is exported, under any name
expect_equal(
  grep(
    "survivalProbabilities|samplePriorPredictive|plotTree",
    getNamespaceExports("dbarts"),
    value = TRUE
  ),
  character(0L)
)

# ---- the arguments: 'times' follows every argument there was, save predict's
# n.threads, which stays last
expect_identical(
  tail(names(formals(dbarts:::predict.bart)), 3L),
  c("times", "n.threads", "...")
)
expect_identical(
  tail(names(formals(dbarts:::extract.bart)), 2L),
  c("times", "...")
)

# ---- an aft fit's curves are the normal tail at each draw's f and sigma
times <- c(0.5, 1, 2)
curvesOf <- function(f, sigma) {
  result <- array(0, c(nrow(f), length(times), ncol(f)))
  for (j in seq_along(times)) {
    result[, j, ] <- pnorm((log(times[j]) - f) / sigma, lower.tail = FALSE)
  }
  result
}
sigma <- extract(aft, "sigma")
f.train <- extract(aft, "bart")
f.test <- extract(aft, "bart", sample = "test")
f.new <- predict(aft, x.new, type = "bart", offset = 0.2)
curves <- extract(aft, "survival", times = times)
expect_equal(dim(curves), c(12L, 3L, n))
expect_equal(curves, curvesOf(f.train, sigma), tolerance = 1e-12)
expect_identical(predict(aft, type = "survival", times = times), curves)
expect_equal(
  extract(aft, "survival", "test", times = times),
  curvesOf(f.test, sigma),
  tolerance = 1e-12
)
expect_equal(
  predict(aft, x.new, "survival", offset = 0.2, times = times),
  curvesOf(f.new, sigma),
  tolerance = 1e-12
)
# one time keeps its margin
expect_equal(
  extract(aft, "survival", times = 1),
  curves[, 2L, , drop = FALSE]
)

# an offset given for the stored rows replaces theirs, in either method, and
# na.action answers a missing value in it
shifted <- curvesOf(sweep(f.train, 2L, 1 - offset, "+"), sigma)
for (given in list(
  predict(aft, type = "survival", times = times, offset = 1),
  extract(aft, "survival", times = times, offset = 1)
)) {
  expect_equal(given, shifted, tolerance = 1e-12)
}
holed <- c(1, NA, 1)
moved <- curvesOf(f.test + 0.9, sigma)
expect_error(
  extract(aft, "survival", "test", times = times, offset = holed),
  "'offset' has missing values",
  fixed = TRUE
)
expect_equal(
  extract(
    aft,
    "survival",
    "test",
    times = times,
    offset = holed,
    na.action = na.omit
  ),
  moved[,, c(1L, 3L)],
  tolerance = 1e-12,
  check.attributes = FALSE
)

# ---- a hazard fit's are the products of 1 - h over the periods to each time,
# ---- its rows subjects, where type = "ev" takes a row for each period
subjectPeriods <- cbind(
  x.new[rep(1:4, times = 4L), ],
  period = rep(1:4, each = 4L)
)
h <- predict(hazard, subjectPeriods)
dim(h) <- c(12L, 4L, 4L)
expected <- aperm(apply(1 - h, 1:2, cumprod), c(2L, 1L, 3L))
expect_equal(
  predict(hazard, x.new, type = "survival"),
  expected,
  tolerance = 1e-12
)
expect_equal(
  predict(hazard, x.new, type = "survival", times = c(0.5, 2.5)),
  aperm(simplify2array(list(expected[, 2L, ]^0, expected[, 2L, ])), c(1, 3, 2)),
  tolerance = 1e-12
)
expect_equal(
  predict(hazard, x.new, type = "survival", combineChains = FALSE)[2L, , , ],
  expected[7:12, , ],
  tolerance = 1e-12
)
# the count of threads moves nothing
expect_identical(
  predict(hazard, x.new, type = "survival", n.threads = 2L),
  predict(hazard, x.new, type = "survival")
)

# ---- times: an aft fit has no grid to stand in for them
for (call in list(
  quote(predict(aft, x.new, type = "survival", offset = 0)),
  quote(predict(aft, type = "survival")),
  quote(extract(aft, "survival"))
)) {
  expect_error(
    eval(call),
    "type = \"survival\" on an aft fit needs 'times'",
    fixed = TRUE
  )
}
for (bad in list(0, -1, NA, Inf, numeric(0L), "2", factor(c(5, 7)))) {
  expect_error(
    extract(aft, "survival", times = bad),
    "'times' must be numbers, finite and positive",
    fixed = TRUE
  )
  expect_error(
    predict(hazard, x.new, type = "survival", times = bad),
    "'times' must be numbers, finite and positive",
    fixed = TRUE
  )
}

# 'times' beside another type is refused, as 'forest' is
for (fit in list(aft, gaussian)) {
  for (type in c("ev", "ppd", "bart")) {
    expected <- paste0("type = \"", type, "\" does not support 'times'")
    expect_error(
      predict(fit, type = type, times = 1),
      expected,
      fixed = TRUE
    )
    expect_error(extract(fit, type, times = 1), expected, fixed = TRUE)
  }
}
expect_error(
  extract(aft, "trees", times = 1),
  "'times' is not used when type = \"trees\"",
  fixed = TRUE
)
expect_error(fitted(aft, times = 1), "'times' is not used by fitted")
expect_error(residuals(aft, times = 1), "'times' is not used by residuals")

# ---- what else the type takes no part in
expect_error(
  predict(aft, type = "survival", times = 1, ci.level = 0.9),
  "type = \"survival\" does not support 'ci.level'",
  fixed = TRUE
)
expect_error(
  predict(aft, type = "survival", times = 1, weights = rep(1, n)),
  "type = \"survival\" does not support 'weights'",
  fixed = TRUE
)
expect_error(
  predict(aft, type = "survival", times = 1, forest = 1L),
  "type = \"survival\" does not support 'forest'",
  fixed = TRUE
)
expect_error(
  extract(aft, "survival", times = 1, contribution = TRUE),
  "type = \"survival\" does not support 'contribution'",
  fixed = TRUE
)
expect_error(
  extract(aft, "survival", times = 1, newdata = x.new),
  "predict(object, newdata) is the read at new rows",
  fixed = TRUE
)
expect_error(
  predict(aft, type = "survival", times = 1, sample = "test"),
  "extract's 'sample'"
)
expect_error(
  predict(hazard, x.new, type = "survival", n.threads = 0L),
  "'n.threads' must be a single positive integer"
)

# ---- a column 'period' of the new rows, which the other types take, is not
# ---- used: a curve for each row, under one warning
notUsed <- paste0(
  "the column 'period' of 'newdata' is not used: type = \"survival\" gives a ",
  "curve for each row"
)
given <- cbind(x.new, period = 1)
curves <- predict(hazard, x.new, type = "survival")
for (rows in list(given, as.data.frame(given))) {
  warned <- captureWarnings(
    observed <- predict(hazard, rows, type = "survival")
  )
  expect_identical(vapply(warned, conditionMessage, ""), notUsed)
  expect_equal(observed, curves, check.attributes = FALSE)
}
expect_warning(
  observed <- predict(hazard, subjectPeriods, type = "survival"),
  notUsed,
  fixed = TRUE
)
expect_equal(dim(observed), c(12L, 4L, nrow(subjectPeriods)))
expect_equal(dim(curves), c(12L, 4L, 4L))
# a predictor of that name never reaches a fit; an offset written on one does,
# and its rows have to hold it
if (requireNamespace("survival", quietly = TRUE)) {
  d <- data.frame(
    x1 = x[, 1L],
    time = rep(1:4, length.out = n),
    status = status,
    period = rep(1:3, length.out = n)
  )
  hazardOf <- function(formula) fitOf(formula, d, family = "hazard")
  for (formula in list(
    survival::Surv(time, status) ~ x1 + period,
    survival::Surv(time, status) ~ x1 + log(period)
  )) {
    expect_error(hazardOf(formula), "rename the predictor 'period'")
  }
  onColumn <- hazardOf(survival::Surv(time, status) ~ x1)
  expect_warning(
    observed <- predict(onColumn, d[1:3, ], type = "survival"),
    notUsed,
    fixed = TRUE
  )
  expect_identical(
    observed,
    predict(onColumn, d[1:3, "x1", drop = FALSE], type = "survival")
  )
  onOffset <- hazardOf(survival::Surv(time, status) ~ x1 + offset(period / 10))
  expect_equal(
    predict(onOffset, d[1:3, ], type = "survival"),
    extract(onOffset, "survival")[,, 1:3],
    check.attributes = FALSE
  )
  onBasis <- hazardOf(
    survival::Surv(time, status) ~ forest(x1) +
      forest(x1, basis = I(period / 3))
  )
  expect_equal(
    predict(onBasis, d[1:3, ], type = "survival"),
    extract(onBasis, "survival")[,, 1:3],
    check.attributes = FALSE
  )
  rm(d, hazardOf, onColumn, onOffset, onBasis)
}

expect_warning(
  extract(aft, "survival", times = 1, wrong = 1),
  "wrong"
)

# ---- a fit with no curves refuses the type as it does any wrong one, and so
# ---- do fitted and residuals on every fit
for (call in list(
  quote(predict(gaussian, x.new, type = "survival", times = 1)),
  quote(predict(gaussian, type = "survival", times = 1)),
  quote(extract(gaussian, "survival", times = 1)),
  quote(fitted(gaussian, "survival")),
  quote(fitted(aft, "survival")),
  quote(residuals(aft, "survival"))
)) {
  message <- tryCatch(eval(call), error = conditionMessage)
  expect_true(startsWith(message, "type must be in 'ev', 'ppd', 'bart'"))
  expect_false(grepl("survival", message, fixed = TRUE))
}
