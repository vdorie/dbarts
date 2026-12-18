source(
  system.file("common", "almostLinearBinaryData.R", package = "dbarts"),
  local = TRUE
)

# test that bart creates viable sampler with formula, data specification"
data <- data.frame(y = testData$y, x = testData$x)
modelFormula <- y ~ x.1 + x.2 + x.3

expect_inherits(
  dbarts::bartBT(modelFormula, data, nskip = 0L, ndpost = 1L, verbose = FALSE),
  "bart"
)
expect_inherits(
  dbarts::bartBT(
    modelFormula,
    data[1L:100L, ],
    data[101L:200L, ],
    nskip = 0L,
    ndpost = 1L,
    verbose = FALSE
  ),
  "bart"
)
rm(modelFormula)

# a one-sided formula (~ x.1 + x.2) names no response: dbartsData() defaults
# it to zeros for a composed sampler, but a fitting entry point used to
# return that all-zero fit silently instead of refusing it by name
expect_error(
  dbarts::bartBT(~ x.1 + x.2, data, nskip = 0L, ndpost = 1L, verbose = FALSE),
  "bartBT() requires a two-sided formula",
  fixed = TRUE
)
expect_error(
  dbarts::bart(
    ~ x.1 + x.2,
    data,
    n.samples = 3L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "bart() requires a two-sided formula",
  fixed = TRUE
)
expect_error(
  dbarts::xbart(~ x.1 + x.2, data, n.samples = 3L, verbose = FALSE),
  "xbart() requires a two-sided formula",
  fixed = TRUE
)
# a ':'/'*' term expands to a term.labels entry the model frame never
# carries, dying inside makeModelMatrix with R's own "undefined columns
# selected"; refused by name instead, naming what IS supported
interactionReason <- "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported in 'formula'"
expect_error(
  dbarts::bart(
    y ~ x.1 * x.2,
    data,
    n.samples = 3L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  interactionReason,
  fixed = TRUE
)
expect_error(
  dbarts::bart(
    y ~ x.1:x.2 + x.3,
    data,
    n.samples = 3L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  interactionReason,
  fixed = TRUE
)
# a ':' inside a subset's brackets is a range, not an interaction (0.9-34
# took these), while an interaction of subsets is still refused
subsetX <- matrix(rnorm(40L * 10L), 40L, 10L)
subsetY <- rnorm(40L)
expect_identical(
  ncol(dbarts::dbartsData(subsetY ~ subsetX[, 1:3], keep.data = FALSE)@x),
  3L
)
expect_identical(
  ncol(
    dbarts::dbartsData(
      subsetY ~ subsetX[, c(1:3, 6:10)],
      keep.data = FALSE
    )@x
  ),
  8L
)
expect_error(
  dbarts::dbartsData(subsetY ~ subsetX[, 1:2]:subsetX[, 3]),
  interactionReason,
  fixed = TRUE
)
expect_error(
  dbarts::dbartsData(subsetY ~ subsetX[, 1] * subsetX[, 2]),
  interactionReason,
  fixed = TRUE
)
rm(subsetX, subsetY)

# the terms' order is the test, so a term the character scan read otherwise
# follows it: an escaped quote inside a string is no interaction, and '%in%'
# and '/' are interactions of terms
escapedData <- data.frame(y = rnorm(30L), a = rnorm(30L), b = rnorm(30L))
escapedData$g <- sample(letters[1:3], 30L, TRUE)
expect_identical(
  colnames(
    dbarts::dbartsData(
      y ~ g == "a\":b",
      escapedData,
      keep.data = FALSE
    )@x
  ),
  "g == \"a\\\":b\""
)
expect_error(
  dbarts::dbartsData(y ~ a %in% b, escapedData),
  interactionReason,
  fixed = TRUE
)
expect_error(
  dbarts::dbartsData(y ~ a / b, escapedData),
  interactionReason,
  fixed = TRUE
)
rm(escapedData)

# non-syntactic names: the backticks quote a ':' inside one name, and an
# interaction of two such names is still refused
quotedData <- data.frame(
  y = rnorm(30L),
  z = rnorm(30L),
  check.names = FALSE
)
quotedData[["a b"]] <- rnorm(30L)
quotedData[["c d"]] <- rnorm(30L)
quotedData[["e f:g"]] <- rnorm(30L)
expect_error(
  dbarts::dbartsData(y ~ `a b`:`c d`, quotedData),
  "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported",
  fixed = TRUE
)
expect_error(
  dbarts::dbartsData(y ~ `a b` * `c d`, quotedData),
  "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported",
  fixed = TRUE
)
expect_error(
  dbarts::dbartsData(y ~ z:`e f:g`, quotedData),
  "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported",
  fixed = TRUE
)
expect_identical(
  colnames(
    dbarts::dbartsData(y ~ `a b` + `c d`, quotedData, keep.data = FALSE)@x
  ),
  c("a b", "c d")
)
expect_identical(
  colnames(
    dbarts::dbartsData(y ~ `e f:g` + z, quotedData, keep.data = FALSE)@x
  ),
  c("e f:g", "z")
)
# the multinomial formula path reads the same terms
quotedData$f <- factor(sample(letters[1:3], 30L, TRUE))
multinomialInteraction <- function(formula) {
  dbarts::bart(
    formula,
    quotedData,
    n.samples = 3L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
}
expect_error(
  multinomialInteraction(f ~ z:`a b`),
  "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported",
  fixed = TRUE
)
expect_error(
  multinomialInteraction(f ~ z * `a b`),
  "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not supported",
  fixed = TRUE
)
expect_inherits(multinomialInteraction(f ~ z + `a b`), "bartMultinomial")
rm(quotedData, multinomialInteraction)
rm(interactionReason)

# poly()/log()/offset() terms are unaffected - each still fits
expect_inherits(
  dbarts::bart(
    y ~ poly(x.1, 2) + log(abs(x.2) + 1) + offset(x.3),
    data,
    n.samples = 3L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ),
  "bart"
)

# the fit keeps its call as written: no factors stamp, so update() refits the
# same model, and draws the same under one seed
callFit <- dbarts::bart(
  y ~ x.1 + x.2,
  data,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 3L,
  verbose = FALSE
)
expect_null(callFit$call$factors)
expect_identical(update(callFit)$yhat.train, callFit$yhat.train)
expect_identical(
  dbarts::bart(
    y ~ x.1 + x.2,
    data,
    factors = "indicators",
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )$call$factors,
  "indicators"
)
rm(callFit)

rm(data)

rm(testData)

# update() reads an updated formula where it was written, as lm's does: a
# function the caller holds in a local frame is found
local({
  set.seed(2L)
  n <- 40L
  d <- data.frame(a = runif(n), b = runif(n))
  d$y <- d$a + rnorm(n)
  d$t <- exp(rnorm(n))
  d$s <- rbinom(n, 1L, 0.8)
  fit <- bart(
    y ~ a + b,
    d,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 3L
  )
  Surv <- survival::Surv
  hazard <- update(fit, Surv(t, s) ~ a + b, family = "hazard")
  expect_identical(hazard$family, "hazard.probit")
  direct <- bart(
    Surv(t, s) ~ a + b,
    d,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 3L,
    family = "hazard"
  )
  expect_identical(hazard$yhat.train, direct$yhat.train)
  # a dot in the new formula reads the fit's
  expect_identical(format(formula(update(fit, . ~ . - b))), "y ~ a")
})
