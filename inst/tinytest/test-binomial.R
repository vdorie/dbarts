# The binomial response's R surface: cbind(successes, failures) under family =
# binomial and "logistic" on both interfaces and xbart; the two scales a fit
# reports on, as glm's; the log-likelihood with its binomial coefficient; the
# predictive draws' trials at training and new rows; the zero-trial row; the
# sampler's doors; and Refusals 11 to 18 by their words. The bridge's reading
# of the counts slot is test-binomial-bridge.R's.

set.seed(20261107L)
n <- 40L
bnm <- data.frame(x1 = runif(n), x2 = runif(n))
trials <- rep_len(c(0L, 1L, 3L, 5L, 2L), n)
bnm$k <- rbinom(n, trials, plogis(2 * bnm$x1 - 1))
bnm$f <- trials - bnm$k
X <- as.matrix(bnm[c("x1", "x2")])
counts <- cbind(k = bnm$k, f = bnm$f)
fitArgs <- list(
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 10L,
  verbose = FALSE,
  seed = 3L
)
quietly <- function(expr) suppressWarnings(suppressMessages(expr))
fitBinomial <- function(...) {
  quietly(do.call(dbarts::bart, c(list(...), fitArgs)))
}

# --- the routes: formula and matrix interfaces, family spellings ---

fit <- fitBinomial(
  cbind(k, f) ~ x1 + x2,
  bnm,
  family = binomial,
  keepTrees = TRUE
)
expect_inherits(fit, "bart")
expect_identical(fit$family, "logistic")
# fit$y keeps the two columns as written
expect_identical(unname(fit$y), unname(cbind(bnm$k, bnm$f)))
expect_identical(colnames(fit$y), c("k", "f"))
for (family in list(stats::binomial(), "logistic")) {
  other <- fitBinomial(
    cbind(k, f) ~ x1 + x2,
    bnm,
    family = family,
    keepTrees = TRUE
  )
  expect_identical(other$yhat.train, fit$yhat.train)
}
onMatrix <- fitBinomial(X, counts, family = binomial, keepTrees = TRUE)
expect_identical(unname(onMatrix$yhat.train), unname(fit$yhat.train))
onData <- quietly(dbarts::dbarts(
  dbarts::dbartsData(X, counts = counts),
  family = "logistic"
))
expect_true(dbarts:::samplerHoldsTrials(onData))
rm(family, other, onMatrix, onData)

# the zero-trial warning names the binomial's rows, once a session
onceState <- dbarts:::onceWarnState
onceState[["binomialZeroTrials"]] <- NULL
expect_warning(
  suppressMessages(do.call(
    dbarts::bart,
    c(list(cbind(k, f) ~ x1 + x2, bnm, family = binomial), fitArgs)
  )),
  paste0(
    "binomial rows with zero trials (8 of 40) contribute nothing to the ",
    "likelihood and still receive fitted probabilities"
  ),
  fixed = TRUE
)
rm(onceState)

# all trials 1 is the binary fit, draw for draw
y01 <- as.double(runif(n) < plogis(2 * bnm$x1 - 1))
binary <- fitBinomial(X, y01, family = binomial)
asPair <- fitBinomial(X, cbind(y01, 1 - y01), family = binomial)
expect_identical(unname(asPair$yhat.train), unname(binary$yhat.train))
rm(y01, binary, asPair)

# --- the two scales: probabilities, and counts for the draws ---

p <- dbarts::extract(fit, type = "ev")
expect_identical(dim(p), c(fitArgs$n.samples, n))
expect_true(all(p > 0 & p < 1))
expect_equal(p, plogis(dbarts::extract(fit, type = "bart")))
observed <- ifelse(trials > 0L, bnm$k / trials, 0)
expect_equal(
  unname(residuals(fit)),
  unname(observed - fitted(fit))
)
set.seed(5L)
residualsPpd <- residuals(fit, type = "ppd")
set.seed(5L)
fittedPpd <- fitted(fit, type = "ppd")
expect_equal(unname(residualsPpd), unname(bnm$k - fittedPpd))
# the predictive draws are Binomial(n, p) at a training row: whole counts no
# larger than its trials, 0 at a row of no trials
set.seed(6L)
ppd <- dbarts::extract(fit, type = "ppd")
expect_true(all(ppd == round(ppd)))
expect_true(all(sweep(ppd, 2L, trials, "<=")))
expect_true(all(ppd[, trials == 0L] == 0))
# and their mean estimates n p
set.seed(7L)
many <- replicate(200L, colMeans(dbarts::extract(fit, type = "ppd")))
expect_true(max(abs(rowMeans(many) - trials * colMeans(p))) < 0.15)
rm(p, observed, residualsPpd, fittedPpd, ppd, many)

# the zero-trial row: fitted, its residual -p, its draws 0
zeroRows <- which(trials == 0L)
expect_equal(
  unname(residuals(fit)[zeroRows]),
  unname(-fitted(fit)[zeroRows])
)

# --- the log-likelihood: dbinom's, binomial coefficient included ---

logLikelihood <- dbarts::extract(fit, type = "loglik")
p <- dbarts::extract(fit, type = "ev")
byDbinom <- dbinom(
  matrix(bnm$k, nrow(p), n, byrow = TRUE),
  matrix(trials, nrow(p), n, byrow = TRUE),
  p,
  log = TRUE
)
expect_equal(unname(logLikelihood), unname(byDbinom))
expect_true(all(logLikelihood[, zeroRows] == 0))
# a frequency weight w counts copies of the row: w times the row's term
weights <- rep_len(c(1, 2, 3), n)
weighted <- fitBinomial(
  cbind(k, f) ~ x1 + x2,
  bnm,
  family = binomial,
  weights = weights
)
pWeighted <- dbarts::extract(weighted, type = "ev")
expect_equal(
  unname(dbarts::extract(weighted, type = "loglik")),
  unname(sweep(
    dbinom(
      matrix(bnm$k, nrow(pWeighted), n, byrow = TRUE),
      matrix(trials, nrow(pWeighted), n, byrow = TRUE),
      pWeighted,
      log = TRUE
    ),
    2L,
    weights,
    "*"
  ))
)
# and its predictive draw is still one row's, Binomial(n, p)
set.seed(8L)
ppdWeighted <- dbarts::extract(weighted, type = "ppd")
expect_true(all(sweep(ppdWeighted, 2L, trials, "<=")))
rm(logLikelihood, p, byDbinom, weights, weighted, pWeighted, ppdWeighted)

# --- new rows: their trials from predict's weights, one where none given and
# the rows carry no successes and failures (those are dec-B638's, below) ---

newData <- data.frame(x1 = c(0.1, 0.5, 0.9), x2 = 0.5)
set.seed(9L)
single <- predict(fit, newData, type = "ppd")
expect_true(all(single %in% c(0, 1)))
set.seed(9L)
tenTrials <- predict(fit, newData, type = "ppd", weights = c(10, 10, 10))
expect_true(all(tenTrials == round(tenTrials) & tenTrials <= 10))
expect_true(max(tenTrials) > 1)
expect_true(all(
  predict(fit, newData, type = "ev") > 0 &
    predict(fit, newData, type = "ev") < 1
))
# a row of the test sample draws one trial likewise
withTest <- fitBinomial(
  cbind(k, f) ~ x1 + x2,
  bnm,
  family = binomial,
  test = newData
)
set.seed(10L)
expect_true(all(
  dbarts::extract(withTest, type = "ppd", sample = "test") %in% c(0, 1)
))
rm(newData, single, tenTrials, withTest)

# --- glm: the posterior mean probability near glm's on a large design ---

set.seed(11L)
nLarge <- 600L
large <- data.frame(x1 = runif(nLarge))
largeTrials <- rep_len(c(2L, 6L, 10L), nLarge)
large$k <- rbinom(nLarge, largeTrials, plogis(2 * large$x1 - 1))
large$f <- largeTrials - large$k
glmFit <- glm(cbind(k, f) ~ x1, family = binomial, data = large)
bartFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  large,
  family = binomial,
  n.samples = 200L,
  n.burn = 100L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 12L
))
expect_true(mean(abs(fitted(bartFit) - fitted(glmFit))) < 0.03)
rm(nLarge, large, largeTrials, glmFit, bartFit)

# a hazard family's (time, status) pair is not a binomial's, under either link
for (family in c("hazard", "hazard.logistic")) {
  hazardSampler <- quietly(dbarts::dbarts(
    X,
    cbind(rep_len(1:3, n), rep_len(0:1, n)),
    family = family
  ))
  expect_false(dbarts:::samplerHoldsTrials(hazardSampler), info = family)
}
rm(family, hazardSampler)

# --- "auto" on a counts data object: two columns are refused, three or more
# stay multinomial ---

expect_error(
  quietly(dbarts::dbarts(dbarts::dbartsData(X, counts = counts))),
  "family = \"auto\" leaves ambiguous",
  fixed = TRUE
)
autoSampler <- quietly(dbarts::dbarts(dbarts::dbartsData(
  X,
  counts = cbind(counts, counts[, 1L])
)))
expect_identical(autoSampler$model@family, "multinomial")
rm(autoSampler)

# --- the sampler's doors ---

control <- dbarts::dbartsControl(
  n.samples = 5L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 1L
)
sampler <- quietly(dbarts::dbarts(
  cbind(k, f) ~ x1 + x2,
  bnm,
  family = binomial,
  control = control,
  n.trees = 5L
))
expect_true(dbarts:::samplerHoldsTrials(sampler))
expect_false(dbarts:::samplerCarriesCounts(sampler))
# the formula route's data object holds the trials as its y, the pair as its
# counts
expect_identical(
  dbarts:::dataResponse(sampler$data),
  as.double(trials)
)
expect_identical(unname(dbarts:::dataCounts(sampler$data)), unname(counts))
invisible(sampler$run())
# a successes vector against the trials held, or the pair
fewer <- pmin(bnm$k, 1L)
sampler$setResponse(fewer)
expect_identical(
  unname(dbarts:::dataCounts(sampler$data)[, 1L]),
  as.integer(fewer)
)
expect_identical(
  as.double(dbarts:::dataResponse(sampler$data)),
  as.double(trials)
)
sampler$setResponse(cbind(bnm$k, bnm$f))
expect_identical(unname(dbarts:::dataCounts(sampler$data)), unname(counts))
expect_error(
  sampler$setResponse(trials + 1L),
  "hold more successes than trials"
)
sampler$setWeights(rep(2, n))
sampler$setWeights(rep(1.5, n))
expect_identical(dbarts:::dataWeights(sampler$data), rep(1.5, n))
sampler$setWeights(rep(1, n))
sampler$setOffset(rep(0.1, n))
sampler$setOffset(NULL)
sampler$setPredictor(X * 0.9)
sampler$setTestPredictor(X[1:3, , drop = FALSE])
# at the current trees, one value per row
expect_identical(length(sampler$predict(X[1:3, , drop = FALSE])), 3L)
# setData takes the successes and failures, the number of rows free
sampler$setData(dbarts::dbartsData(X[1:20, ], counts = counts[1:20, ]))
expect_identical(nrow(dbarts:::dataCounts(sampler$data)), 20L)
expect_error(
  sampler$setData(dbarts::dbartsData(X, as.double(bnm$k > 0))),
  "a binomial sampler's data carry its response as the n x 2 counts"
)
expect_error(
  sampler$setCategoryOffset(matrix(0, 20L, 2L)),
  "only a multinomial \\(softmax\\) sampler has one"
)
invisible(sampler$run())
# a binary sampler does not take successes and failures by setData
binarySampler <- quietly(dbarts::dbarts(
  X,
  as.double(bnm$k > 0),
  family = binomial,
  control = control,
  n.trees = 5L
))
expect_error(
  binarySampler$setData(dbarts::dbartsData(X, counts = counts)),
  "'newData' carries counts of successes and failures"
)
rm(fewer, sampler, binarySampler, control)

# --- the setters warn of zero-trial rows after returning, under the
# binomial's own key ---

zeroWarnings <- function(expr) {
  seen <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen
}
onceKeys <- dbarts:::onceWarnState
zeroControl <- dbarts::dbartsControl(
  n.samples = 5L,
  n.burn = 0L,
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  seed = 1L
)
full <- trials > 0L
setterOf <- function() {
  quietly(dbarts::dbarts(
    cbind(k, f) ~ x1 + x2,
    bnm[full, ],
    family = binomial,
    control = zeroControl,
    n.trees = 5L
  ))
}
fullCounts <- counts[full, ]
emptied <- fullCounts
emptied[1:3, ] <- 0L
message <- "binomial rows with zero trials (3 of "

onceKeys[["binomialZeroTrials"]] <- NULL
onceKeys[["multinomialZeroTrials"]] <- TRUE
setter <- setterOf()
# a response the rows of which all have trials is silent
expect_identical(zeroWarnings(setter$setResponse(fullCounts)), character())
expect_null(onceKeys[["binomialZeroTrials"]])
# $setResponse warns once, after returning, with the multinomial's key spent
seen <- zeroWarnings(setter$setResponse(emptied))
expect_identical(length(seen), 1L)
expect_true(grepl(message, seen, fixed = TRUE))
expect_identical(unname(dbarts:::dataCounts(setter$data)), unname(emptied))
expect_identical(zeroWarnings(setter$setResponse(emptied)), character())

# $setData, from a key not yet spent
onceKeys[["binomialZeroTrials"]] <- NULL
seen <- zeroWarnings(setter$setData(
  dbarts::dbartsData(X[full, ], counts = emptied)
))
expect_identical(length(seen), 1L)
expect_true(grepl(message, seen, fixed = TRUE))
# and the multinomial's own key stays its own
expect_true(isTRUE(onceKeys[["multinomialZeroTrials"]]))
rm(zeroWarnings, zeroControl, full, setterOf, fullCounts, emptied, message)
rm(setter, seen)

# a factor or text names the rows that hold more than one trial, as a
# multinomial sampler's refusal does, and the count forms
full <- trials > 0L
setter <- quietly(dbarts::dbarts(
  cbind(k, f) ~ x1 + x2,
  bnm[full, ],
  family = binomial,
  control = dbarts::dbartsControl(
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 1L,
    n.threads = 1L,
    updateState = FALSE,
    seed = 1L
  ),
  n.trees = 5L
))
manyTrials <- which(rowSums(counts[full, ]) != 1L)
for (labels in list(
  factor(rep(c("a", "b"), length.out = sum(full))),
  rep(c("a", "b"), length.out = sum(full))
)) {
  expect_error(
    setter$setResponse(labels),
    paste0(
      "$setResponse: a binomial sampler's response is counts, not labels; a ",
      "factor gives one trial to each row, and this sampler's row(s) ",
      paste(utils::head(manyTrials, 5L), collapse = ", "),
      ", ... hold "
    ),
    fixed = TRUE
  )
  expect_error(
    setter$setResponse(labels),
    "give an n x 2 matrix of successes and failures, or a vector of successes",
    fixed = TRUE
  )
}
rm(setter, manyTrials, labels, full)

# --- the fallback text: a binomial row read at its trials times its weight ---

fallbackText <- character()
withCallingHandlers(
  dbarts::dbarts(
    cbind(k, f) ~ x1 + x2,
    bnm,
    family = binomial,
    weights = c(0, 2, rep(0, n - 2L)),
    n.trees = 5L,
    leaf.prior = dbarts::dbartsPriors$linear("x1"),
    control = dbarts::dbartsControl(
      n.samples = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  ),
  warning = function(condition) {
    if (inherits(condition, "dbartsScaleFallbackWarning")) {
      fallbackText <<- c(fallbackText, conditionMessage(condition))
    }
    invokeRestart("muffleWarning")
  }
)
expect_identical(
  fallbackText,
  paste0(
    "one observation is in the likelihood (1 of 40 has a positive weight), ",
    "so the center and scale of \"x1\" are taken from all 40 at their ",
    "trials times their weights, a count of 0 read as 1"
  )
)
rm(fallbackText)

# --- the refusals, by their words ---

refusal <- function(expr) {
  tryCatch(
    {
      quietly(expr)
      NA_character_
    },
    error = conditionMessage
  )
}
# 11: the proportion spelling
for (family in list(binomial, stats::binomial(), "logistic")) {
  expect_identical(
    refusal(fitBinomial(
      k / pmax(trials, 1L) ~ x1,
      cbind(bnm, trials),
      family = family,
      weights = pmax(trials, 1L)
    )),
    paste0(
      "under family = binomial the response is 0/1 or cbind(successes, ",
      "failures): a proportion with the trials as weights is written ",
      "cbind(k, n - k), with k = round(p * n) from a proportion p and its ",
      "trials n"
    )
  )
}
# 12: the probit binomial, on both interfaces, xbart's and a data object
probitText <- paste0(
  "family = binomial(\"probit\") does not take a cbind(successes, failures) ",
  "response: the probit binomial is not fitted; use family = binomial, the ",
  "logit link, or a 0/1 response"
)
expect_identical(
  refusal(fitBinomial(cbind(k, f) ~ x1, bnm, family = binomial("probit"))),
  probitText
)
expect_identical(
  refusal(fitBinomial(X, counts, family = "probit")),
  probitText
)
expect_identical(
  refusal(dbarts::dbarts(
    dbarts::dbartsData(X, counts = counts),
    family = "probit"
  )),
  probitText
)
xbartArgs <- list(
  n.reps = 1L,
  n.samples = 5L,
  n.burn = 2L,
  n.trees = 5L,
  n.threads = 1L,
  verbose = FALSE
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(
      list(cbind(k, f) ~ x1, bnm, family = binomial("probit")),
      xbartArgs
    )
  )),
  probitText
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(list(X, counts, family = "probit"), xbartArgs)
  )),
  probitText
)
# 13: a count negative or fractional, the first five rows named
negativeRows <- which(bnm$k < 3L)
expect_true(length(negativeRows) > 5L)
expect_identical(
  refusal(fitBinomial(cbind(k - 3, f) ~ x1, bnm, family = binomial)),
  paste0(
    "a binomial response's successes and failures must be non-negative ",
    "whole numbers; row(s) ",
    paste(negativeRows[1:5], collapse = ", "),
    ", ..."
  )
)
expect_identical(
  refusal(fitBinomial(X, counts + c(0.5, rep(0, n - 1L)), family = binomial)),
  paste0(
    "a binomial response's successes and failures must be non-negative ",
    "whole numbers; row(s) 1"
  )
)
# an infinite count, or one past the integer range, is refused, not read as
# missing
for (bad in c(Inf, 3e9)) {
  outOfRange <- bnm
  outOfRange$k[4L] <- bad
  expect_identical(
    refusal(fitBinomial(cbind(k, f) ~ x1, outOfRange, family = binomial)),
    paste0(
      "a binomial response's successes and failures must be non-negative ",
      "whole numbers of at most 2147483647; row(s) 4"
    ),
    info = format(bad)
  )
  expect_identical(
    refusal(fitBinomial(
      X,
      cbind(outOfRange$k, outOfRange$f),
      family = binomial
    )),
    paste0(
      "a binomial response's successes and failures must be non-negative ",
      "whole numbers of at most 2147483647; row(s) 4"
    ),
    info = format(bad)
  )
}
rm(bad, outOfRange)
# a missing count goes to na.action
withMissing <- bnm
withMissing$k[3L] <- NA
expect_identical(
  NROW(fitBinomial(cbind(k, f) ~ x1, withMissing, family = binomial)$y),
  n - 1L
)
# 14: "auto" names the binomial first
expect_identical(
  refusal(fitBinomial(cbind(k, f) ~ x1, bnm)),
  paste0(
    "'y' is an n x 2 matrix, which family = \"auto\" leaves ambiguous - ",
    "successes and failures need family = binomial; per-category counts ",
    "need family = \"multinomial\"; a (time, status) pair needs a ",
    "survival::Surv response (which \"auto\" reads as survival) or family = ",
    "\"aft\" / \"hazard\""
  )
)
# 16: dbartsData's two-column y
expect_identical(
  refusal(dbarts::dbartsData(X, counts)),
  paste0(
    "'y' is an n x 2 matrix; dbartsData() takes a single-column response - ",
    "successes and failures and per-category counts go to dbartsData(counts ",
    "= ), a (time, status) pair to dbarts()/bart() with family = ",
    "\"aft\"/\"hazard\""
  )
)
# 17: logistic on three count columns, a data object's and a response's
threeColumns <- cbind(counts, 1L)
expect_identical(
  refusal(dbarts::dbarts(
    dbarts::dbartsData(X, counts = threeColumns),
    family = "logistic"
  )),
  paste0(
    "the data carry an n x 3 count matrix: family \"logistic\" takes two ",
    "columns, successes and failures, and family \"multinomial\" fits 3 ",
    "categories"
  )
)
expect_identical(
  refusal(fitBinomial(cbind(k, f, f) ~ x1, bnm, family = binomial)),
  paste0(
    "the response is an n x 3 count matrix: family \"logistic\" takes two ",
    "columns, successes and failures, and family \"multinomial\" fits 3 ",
    "categories"
  )
)
# 12 and 17 on a data object at bart and xbart, as at dbarts
probitData <- dbarts::dbartsData(X, counts = counts)
threeData <- dbarts::dbartsData(X, counts = threeColumns)
threeText <- paste0(
  "the data carry an n x 3 count matrix: family \"logistic\" takes two ",
  "columns, successes and failures, and family \"multinomial\" fits 3 ",
  "categories"
)
expect_identical(
  refusal(fitBinomial(probitData, family = binomial("probit"))),
  probitText
)
expect_identical(
  refusal(fitBinomial(threeData, family = binomial)),
  threeText
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(list(probitData, family = "probit"), xbartArgs)
  )),
  probitText
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(list(threeData, family = "logistic"), xbartArgs)
  )),
  threeText
)
rm(probitData, threeData, threeText)
# 18: xbart with a matrix response other than a binomial pair, both routes
xbartText <- paste0(
  "xbart() takes a single-column response or, under family = binomial, ",
  "cbind(successes, failures); 'y' is an n x 3 matrix, and it ",
  "cross-validates neither multinomial counts nor a survival response; use ",
  "bart() instead - per-category counts need family = \"multinomial\"; a ",
  "(time, status) pair needs a survival::Surv response (which \"auto\" ",
  "reads as survival) or family = \"aft\" / \"hazard\""
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(
      list(cbind(k, f, f) ~ x1, bnm, family = binomial),
      xbartArgs
    )
  )),
  xbartText
)
expect_identical(
  refusal(do.call(
    dbarts::xbart,
    c(
      list(X, threeColumns, family = binomial),
      xbartArgs
    )
  )),
  xbartText
)
# a pair refused by a single-column family or a BayesTree-style door names the
# binomial reading too
pairText <- "successes and failures need family = binomial; per-category counts"
expect_true(
  grepl(
    pairText,
    refusal(dbarts::dbarts(cbind(k, f) ~ x1, bnm, family = gaussian)),
    fixed = TRUE
  )
)
expect_true(
  grepl(
    pairText,
    refusal(dbarts::bartBT(X, counts, ndpost = 2L, nskip = 2L, ntree = 5L)),
    fixed = TRUE
  )
)
rm(pairText)
# a one-column matrix of labels is read as its vector of labels, here under an
# ordinal family, where both are refused, as text has no order
labelVector <- rep(c("a", "b", "c"), length.out = n)
for (labels in list(labelVector, matrix(labelVector, n, 1L))) {
  expect_error(
    dbarts::dbarts(X, labels, family = "ordinal", n.trees = 3L),
    "is text, so its categories have no order",
    fixed = TRUE
  )
}
ordinalMessage <- function(labels) {
  tryCatch(
    dbarts::dbarts(X, labels, family = "ordinal", n.trees = 3L),
    error = conditionMessage
  )
}
expect_identical(
  ordinalMessage(labelVector),
  ordinalMessage(matrix(labelVector, n, 1L))
)
# xbart takes the pair on both routes, alike
xbartFormula <- quietly(do.call(
  dbarts::xbart,
  c(
    list(
      cbind(k, f) ~ x1 + x2,
      bnm,
      family = binomial,
      loss = "log",
      seed = 2L
    ),
    xbartArgs
  )
))
xbartMatrix <- quietly(do.call(
  dbarts::xbart,
  c(
    list(X, counts, family = binomial, loss = "log", seed = 2L),
    xbartArgs
  )
))
expect_identical(as.vector(xbartMatrix), as.vector(xbartFormula))
rm(
  family,
  probitText,
  negativeRows,
  xbartArgs,
  withMissing,
  threeColumns
)
rm(xbartText, xbartFormula, xbartMatrix)

# --- call 73: one class, every success or every failure 0, warns ---

singleText <- paste0(
  "family \"logistic\" is fitted to a response with a single class; the ",
  "prior alone drives the fitted probabilities toward 0 or 1"
)
noSuccesses <- transform(bnm, k = 0L, f = trials)
noFailures <- transform(bnm, k = trials, f = 0L)
singleWarnings <- function(expr) {
  texts <- character()
  withCallingHandlers(
    suppressMessages(expr),
    warning = function(condition) {
      texts <<- c(texts, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  texts
}
for (single in list(noSuccesses, noFailures)) {
  expect_true(
    singleText %in%
      singleWarnings(do.call(
        dbarts::bart,
        c(list(cbind(k, f) ~ x1, single, family = binomial), fitArgs)
      ))
  )
  expect_true(
    singleText %in%
      singleWarnings(dbarts::dbarts(
        cbind(k, f) ~ x1,
        single,
        family = binomial,
        n.trees = 5L
      ))
  )
}
# and a fit holding both is not warned
expect_false(
  singleText %in%
    singleWarnings(do.call(
      dbarts::bart,
      c(list(cbind(k, f) ~ x1, bnm, family = binomial), fitArgs)
    ))
)
rm(singleText, noSuccesses, noFailures, singleWarnings, single)

# --- dec-B638: new rows carrying both columns, and no weights, draw at them ---

set.seed(13L)
nRows <- 200L
rowsData <- data.frame(x1 = runif(nRows))
rowsData$k <- rbinom(nRows, 10L, 0.75)
rowsData$f <- 10L - rowsData$k
newRows <- data.frame(x1 = c(0.2, 0.5, 0.8), k = 30L, f = 70L)
rowsFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  rowsData,
  family = binomial,
  test = newRows,
  keepTrees = TRUE,
  n.samples = 200L,
  n.burn = 100L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
set.seed(15L)
atTrials <- predict(rowsFit, newRows, type = "ppd")
expect_true(all(atTrials == round(atTrials) & atTrials <= 100))
expect_true(abs(mean(atTrials) - 75) < 3)
# stated weights win over the columns
set.seed(15L)
stated <- predict(rowsFit, newRows, type = "ppd", weights = 5)
expect_true(all(stated <= 5) && max(stated) > 1)
# one column missing gives one trial, the column not looked for outside
# newdata, as does a pair missing in every row (dec-B641)
f <- c(70L, 70L, 70L)
for (partial in list(
  newRows[c("x1", "k")],
  newRows[c("x1", "f")],
  transform(newRows, k = NA_integer_),
  transform(newRows, k = c(30L, NA, NA), f = c(NA, 70L, 70L))
)) {
  set.seed(15L)
  oneTrial <- predict(rowsFit, partial, type = "ppd")
  expect_true(all(oneTrial %in% c(0, 1)))
}
rm(f)
# a pair with some values missing is refused by default, naming the columns
# and the remedies, as a missing weight is (dec-B641)
gapRows <- transform(newRows, k = c(30L, NA, 30L))
expect_identical(
  refusal(predict(rowsFit, gapRows, type = "ppd")),
  paste0(
    "the response columns 'k' and 'f' have missing values; use na.action = ",
    "na.pass to return NA for them, or na.omit to drop them, or state the ",
    "trials in 'weights'"
  )
)
expect_identical(
  refusal(predict(
    rowsFit,
    transform(newRows, f = c(70L, 70L, NA)),
    type = "ppd",
    na.action = na.fail
  )),
  paste0(
    "the response columns 'k' and 'f' have missing values, which ",
    "na.action = na.fail refuses"
  )
)
# na.pass gives the row NA draws and na.omit drops it, the other rows drawing
# at their trials, as both treat a missing weight and a predictor without a
# route: a row missing x1, which had no missing values when the trees were
# grown, takes the same answer beside it
set.seed(15L)
passed <- predict(rowsFit, gapRows, type = "ppd", na.action = na.pass)
expect_identical(dim(passed), c(200L, 3L))
expect_true(all(is.na(passed[, 2L])))
expect_true(abs(mean(passed[, -2L]) - 75) < 3)
set.seed(15L)
weightGap <- predict(
  rowsFit,
  newRows,
  type = "ppd",
  weights = c(100, NA, 100),
  na.action = na.pass
)
expect_identical(is.na(passed), is.na(weightGap))
set.seed(15L)
omitted <- predict(rowsFit, gapRows, type = "ppd", na.action = na.omit)
expect_identical(dim(omitted), c(200L, 2L))
expect_true(abs(mean(omitted) - 75) < 3)
bothGaps <- transform(gapRows, x1 = c(NA, 0.5, 0.8))
expect_identical(
  dim(predict(rowsFit, bothGaps, type = "ppd", na.action = na.omit)),
  c(200L, 1L)
)
expect_identical(
  colSums(is.na(predict(rowsFit, bothGaps, type = "ppd", na.action = na.pass))),
  c(`1` = 200, `2` = 200, `3` = 0)
)
# stated weights stand in for a missing count, and a type that draws nothing
# reads no counts
set.seed(15L)
expect_true(all(
  predict(rowsFit, gapRows, type = "ppd", weights = 5) <= 5
))
expect_identical(
  predict(rowsFit, gapRows),
  predict(rowsFit, newRows["x1"])
)
# the probabilities do not move
expect_identical(
  predict(rowsFit, newRows),
  predict(rowsFit, newRows["x1"])
)
# the same at a fit-time test frame
set.seed(16L)
testDraws <- dbarts::extract(rowsFit, type = "ppd", sample = "test")
expect_true(abs(mean(testDraws) - 75) < 3)
partialFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  rowsData,
  family = binomial,
  test = newRows[c("x1", "k")],
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
set.seed(16L)
expect_true(all(
  dbarts::extract(partialFit, type = "ppd", sample = "test") %in% c(0, 1)
))
# a test frame's pair missing in every row reads as absent, and one with some
# values missing is refused before the run (dec-B641)
absentFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  rowsData,
  family = binomial,
  test = transform(newRows, k = NA_integer_),
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
expect_null(absentFit$trials.test)
gapRefusal <- paste0(
  "'test': the response columns 'k' and 'f' have missing values; fill them, ",
  "or drop those rows from 'test', or fit with keepTrees = TRUE and call ",
  "predict(fit, newdata, na.action = na.pass), which gives NA for them only ",
  "with type = \"ppd\""
)
set.seed(16L)
expect_true(all(
  dbarts::extract(absentFit, type = "ppd", sample = "test") %in% c(0, 1)
))
expect_identical(
  refusal(dbarts::bart(
    cbind(k, f) ~ x1,
    rowsData,
    family = binomial,
    test = gapRows,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  gapRefusal
)
# a weighted fit's test rows draw at their own trials, a test weight of 0
# holding the row out and the others not changing the trials (dec-B690)
weightedFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  transform(rowsData, w = 1),
  family = binomial,
  test = transform(newRows, w = c(0, 1, 3)),
  weights = w,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
expect_identical(weightedFit$weights.test, c(0, 1, 3))
expect_identical(weightedFit$trials.test, c(100, 100, 100))
set.seed(16L)
weightedDraws <- dbarts::extract(weightedFit, type = "ppd", sample = "test")
unweighted <- weightedFit
unweighted$weights.test <- NULL
set.seed(16L)
unweightedDraws <- dbarts::extract(unweighted, type = "ppd", sample = "test")
expect_true(all(is.na(weightedDraws[, 1L])))
expect_identical(weightedDraws[, 2:3], unweightedDraws[, 2:3])
expect_true(abs(mean(weightedDraws[, 2:3]) - 75) < 3)
# a weighted fit's test frame missing a count is refused in the same words,
# and one without the count columns draws one trial, its 0 row NA
expect_identical(
  refusal(dbarts::bart(
    cbind(k, f) ~ x1,
    transform(rowsData, w = 1),
    family = binomial,
    test = transform(gapRows, w = c(0, 1, 3)),
    weights = w,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  gapRefusal
)
noCountsFit <- quietly(dbarts::bart(
  cbind(k, f) ~ x1,
  transform(rowsData, w = 1),
  family = binomial,
  test = data.frame(x1 = newRows$x1, w = c(0, 1, 3)),
  weights = w,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
expect_null(noCountsFit$trials.test)
set.seed(16L)
noCountsDraws <- dbarts::extract(noCountsFit, type = "ppd", sample = "test")
expect_true(all(is.na(noCountsDraws[, 1L])))
expect_true(all(noCountsDraws[, 2:3] %in% c(0, 1)))
# columns that are not counts are refused in Refusal 13's words, at predict
# and at a test frame
expect_identical(
  refusal(predict(rowsFit, transform(newRows, k = -1L), type = "ppd")),
  paste0(
    "'newdata': a binomial response's successes and failures must be ",
    "non-negative whole numbers; row(s) 1, 2, 3"
  )
)
expect_identical(
  refusal(dbarts::bart(
    cbind(k, f) ~ x1,
    rowsData,
    family = binomial,
    test = transform(newRows, f = 0.5),
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  paste0(
    "'test': a binomial response's successes and failures must be ",
    "non-negative whole numbers; row(s) 1, 2, 3"
  )
)
# a character or factor column among them is refused as not numeric, at
# predict and at a test frame, not read as absent
notNumeric <- paste0(
  "a binomial response's successes and failures must be numeric"
)
expect_identical(
  refusal(predict(
    rowsFit,
    transform(newRows, k = as.character(k)),
    type = "ppd"
  )),
  paste0("'newdata': ", notNumeric)
)
expect_identical(
  refusal(predict(rowsFit, transform(newRows, f = factor(f)), type = "ppd")),
  paste0("'newdata': ", notNumeric)
)
expect_identical(
  refusal(dbarts::bart(
    cbind(k, f) ~ x1,
    rowsData,
    family = binomial,
    test = transform(newRows, k = as.character(k)),
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )),
  paste0("'test': ", notNumeric)
)
# at fit time a factor or character column the expression reads is refused in
# the same words (dec-B649), at bart, dbarts and xbart, and so is a factor
# the expression converts itself: cbind would read a factor by its codes
factorRows <- transform(rowsData, k = factor(k))
characterRows <- transform(rowsData, f = as.character(f))
for (rows in list(factorRows, characterRows)) {
  expect_identical(
    refusal(do.call(
      dbarts::bart,
      c(list(cbind(k, f) ~ x1, rows, family = binomial), fitArgs)
    )),
    notNumeric
  )
  expect_identical(
    refusal(dbarts::dbarts(cbind(k, f) ~ x1, rows, family = binomial)),
    notNumeric
  )
  expect_identical(
    refusal(do.call(
      dbarts::xbart,
      list(
        cbind(k, f) ~ x1,
        rows,
        family = binomial,
        n.reps = 1L,
        n.samples = 5L,
        n.burn = 2L,
        n.trees = 5L,
        n.threads = 1L,
        verbose = FALSE
      )
    )),
    notNumeric
  )
}
expect_identical(
  refusal(do.call(
    dbarts::bart,
    c(
      list(cbind(as.integer(as.character(k)), f) ~ x1, factorRows),
      list(family = binomial),
      fitArgs
    )
  )),
  notNumeric
)
# a factor among the predictors stays a predictor
expect_true(is.na(refusal(do.call(
  dbarts::bart,
  c(
    list(cbind(k, f) ~ x1 + g, transform(rowsData, g = factor(k > 7L))),
    list(family = binomial),
    fitArgs
  )
))))
rm(factorRows, characterRows, rows, notNumeric)
# a binary fit's newdata is untouched, whatever columns it carries
binaryRows <- transform(rowsData, y = as.double(k > 7L))
binaryFit <- quietly(dbarts::bart(
  y ~ x1,
  binaryRows,
  family = binomial,
  keepTrees = TRUE,
  n.samples = 20L,
  n.burn = 10L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 14L
))
set.seed(17L)
expect_true(all(
  predict(binaryFit, transform(newRows, y = 5), type = "ppd") %in% c(0, 1)
))
rm(nRows, rowsData, newRows, rowsFit, atTrials, stated, partial, oneTrial)
rm(gapRows, passed, weightGap, omitted, bothGaps, absentFit)
rm(testDraws, partialFit, weightedFit, binaryRows, binaryFit, gapRefusal)
rm(weightedDraws, unweighted, unweightedDraws, noCountsFit, noCountsDraws)

# --- a data frame of numbers as the matrix interface's response is its
# matrix: the pair of successes and failures under a binomial family ---

for (entry in list(dbarts::bart, dbarts::dbarts)) {
  expect_identical(
    refusal(entry(X, data.frame(k = bnm$k, f = bnm$f), family = binomial)),
    NA_character_
  )
}
# xbart takes both too, and one seed gives them the same losses
lossesOf <- function(response) {
  tryCatch(
    quietly(dbarts::xbart(
      X,
      response,
      family = binomial,
      n.reps = 2L,
      n.samples = 5L,
      n.burn = c(5L, 5L),
      n.trees = 5L,
      n.threads = 1L,
      seed = 5L
    )),
    error = conditionMessage
  )
}
pair <- cbind(k = bnm$k, f = bnm$f)
matrixLosses <- lossesOf(pair)
expect_true(is.numeric(matrixLosses) && all(is.finite(matrixLosses)))
expect_identical(length(unique(matrixLosses)), 2L)
expect_identical(lossesOf(as.data.frame(pair)), matrixLosses)
rm(lossesOf, pair, matrixLosses)
framed <- quietly(dbarts::dbarts(
  X,
  data.frame(k = bnm$k, f = bnm$f),
  family = binomial,
  n.trees = 5L
))
matrixed <- quietly(dbarts::dbarts(
  X,
  as.matrix(data.frame(k = bnm$k, f = bnm$f)),
  family = binomial,
  n.trees = 5L
))
expect_identical(
  dbarts:::dataCounts(framed$data),
  dbarts:::dataCounts(matrixed$data)
)
rm(framed, matrixed)
rm(entry, refusal)

rm(fit, zeroRows, fitBinomial, quietly, fitArgs, counts, X, trials, bnm, n)
