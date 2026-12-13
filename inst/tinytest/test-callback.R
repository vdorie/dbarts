# The compiled fit callback: 'callback', 'n.callback.values' and
# 'callback.channels' on bart() and the sampler's run method, the pointer's
# check, where the values land, the failures a callback reports, the paired
# 'keepFits' control slot and its default, and what a keepFits = FALSE fit
# costs the returned object. The callbacks are dbarts' own test callbacks,
# compiled into the package, so nothing here compiles code.

testCallback <- function(kind) .Call(dbarts:::C_dbarts_testFitCallback, kind)

set.seed(7, sample.kind = "Rejection")
n <- 24L
x <- matrix(runif(n * 2L), n, 2L)
y <- x[, 1L] + rnorm(n, 0, 0.2)

y.multi <- factor(sample(letters[1:3], n, replace = TRUE))
y.ordinal <- factor(sample(1:3, n, replace = TRUE), ordered = TRUE)
y.count <- rpois(n, 4)
y.hurdle <- c(rep(0, n %/% 2L), abs(rnorm(n - n %/% 2L)) + 0.1)

# a small fit at 2 chains, its draws seeded, with the arguments given
smallFit <- function(response, ..., threads = 2L, samples = 5L) {
  bart(
    x,
    response,
    ...,
    n.chains = 2L,
    n.threads = threads,
    n.trees = 5L,
    n.burn = 3L,
    n.samples = samples,
    seed = 11L,
    verbose = FALSE
  )
}
errorOf <- function(expr) {
  tryCatch(expr, error = function(e) {
    list(message = conditionMessage(e), call = conditionCall(e))
  })
}

# ---- refusals, on bart() and on the sampler's run ----

notPointer <- "'callback' must be an external pointer to a compiled function"
cannotCall <- "external pointer that dbarts cannot call"
compiledAs <- paste0(
  "and dbarts calls ",
  "'int f(const dbarts_draw& draw, dbarts_draw_result& result)'"
)
contextRefusal <- paste0(
  "the context of 'callback' must be an external pointer or NULL; it is "
)
refusals <- list(
  list(callback = "a function", pattern = notPointer),
  list(callback = list(fn = testCallback("mean")), pattern = notPointer),
  list(callback = dbarts(x, y)$getPointer(), pattern = cannotCall),
  list(callback = testCallback("foreign"), pattern = cannotCall),
  list(callback = testCallback("bare"), pattern = cannotCall),
  list(
    callback = testCallback("text"),
    pattern = paste0(
      "was compiled as 'int f(void* context, const dbarts_draw* draw)', ",
      compiledAs
    )
  ),
  list(
    callback = testCallback("recorded-double"),
    pattern = paste0(
      "was compiled as ",
      "'double f(const dbarts_draw& draw, dbarts_draw_result& result)', ",
      compiledAs
    )
  ),
  list(
    callback = testCallback("recorded-three"),
    pattern = compiledAs
  ),
  list(
    callback = testCallback("major"),
    pattern = "'callback' was built against version 2 of dbarts.h, and this "
  ),
  list(
    callback = testCallback("context-numeric"),
    pattern = paste0(contextRefusal, "a numeric vector")
  ),
  list(
    callback = testCallback("context-character"),
    pattern = paste0(contextRefusal, "a character vector")
  ),
  list(
    callback = testCallback("context-list"),
    pattern = paste0(contextRefusal, "a list")
  ),
  list(
    callback = testCallback("context-data-frame"),
    pattern = paste0(contextRefusal, "a data frame")
  ),
  list(
    callback = testCallback("context-function"),
    pattern = paste0(contextRefusal, "a function")
  ),
  list(
    callback = unserialize(serialize(testCallback("mean"), NULL)),
    pattern = "'callback' points to no function"
  )
)
sampler <- dbarts(x, y, control = dbartsControl(n.chains = 1L, n.threads = 1L))
for (refusal in refusals) {
  fitError <- errorOf(
    bart(x, y, callback = refusal$callback, n.callback.values = 1L)
  )
  expect_true(
    grepl(refusal$pattern, fitError$message, fixed = TRUE),
    info = refusal$pattern
  )
  expect_null(fitError$call)
  expect_error(
    sampler$run(0L, 1L, callback = refusal$callback, n.callback.values = 1L),
    refusal$pattern,
    fixed = TRUE
  )
}

meanCallback <- testCallback("mean")
expect_error(
  bart(x, y, callback = meanCallback),
  "a compiled callback requires 'n.callback.values'",
  fixed = TRUE
)
for (count in list(0, -1L, 1.5, NA_real_, "1", c(1, 2), 2^31)) {
  expect_error(
    bart(x, y, callback = meanCallback, n.callback.values = count),
    "'n.callback.values' must be one positive whole number",
    fixed = TRUE,
    info = deparse(count)
  )
  expect_error(
    sampler$run(0L, 1L, callback = meanCallback, n.callback.values = count),
    "'n.callback.values' must be one positive whole number",
    fixed = TRUE,
    info = deparse(count)
  )
}
for (channels in list("trains", c("train", NA))) {
  expect_error(
    bart(
      x,
      y,
      callback = meanCallback,
      n.callback.values = 1L,
      callback.channels = channels
    ),
    "which is not a channel; the channels are train, test,",
    fixed = TRUE
  )
}
expect_error(
  bart(
    x,
    y,
    callback = meanCallback,
    n.callback.values = 1L,
    callback.channels = 1L
  ),
  "'callback.channels' must be NULL or a character vector of channel names",
  fixed = TRUE
)
expect_error(
  bart(x, y, n.callback.values = 1L),
  "'n.callback.values' is given with no callback",
  fixed = TRUE
)
expect_error(
  bart(x, y, callback.channels = "train"),
  "'callback.channels' is given with no callback",
  fixed = TRUE
)
expect_error(
  sampler$run(0L, 1L, n.callback.values = 1L),
  "'n.callback.values' is given with no callback",
  fixed = TRUE
)
# dbarts() runs nothing, so it takes no callback
expect_error(dbarts(x, y, callback = meanCallback), "'callback'")

# the hurdle fit is two models, and refuses a callback before it fits either:
# nothing is printed
printed <- capture.output(
  hurdleError <- errorOf(bart(
    x,
    y.hurdle,
    family = "hurdle.lognormal",
    callback = testCallback("index"),
    n.callback.values = 2L,
    keepFits = TRUE,
    n.trees = 5L,
    n.burn = 2L,
    n.samples = 2L,
    verbose = TRUE
  ))
)
expect_identical(
  hurdleError$message,
  paste0(
    "family = \"hurdle.lognormal\" does not take a 'callback': the fit is ",
    "two models, and a callback sees the draws of one"
  )
)
expect_identical(printed, character())

# ---- the control slot: validity ----

expect_true(methods::new("dbartsControl")@keepFits)
expect_error(dbartsControl(keepFits = NA), "'keepFits'")
expect_error(dbartsControl(keepFits = c(TRUE, FALSE)), "'keepFits'")
expect_false(dbartsControl(keepFits = FALSE)@keepFits)

# ---- the automatic default: callback supplied, keepFits unnamed -> FALSE;
# an explicit keepFits always wins; no callback -> TRUE regardless ----

specNoCallback <- bart(x, y, samplerOnly = TRUE)
expect_true(specNoCallback$control@keepFits)

specAuto <- bart(
  x,
  y,
  callback = meanCallback,
  n.callback.values = 1L,
  samplerOnly = TRUE
)
expect_false(specAuto$control@keepFits)

specExplicitTrue <- bart(
  x,
  y,
  callback = meanCallback,
  n.callback.values = 1L,
  keepFits = TRUE,
  samplerOnly = TRUE
)
expect_true(specExplicitTrue$control@keepFits)

specExplicitFalse <- bart(x, y, keepFits = FALSE, samplerOnly = TRUE)
expect_false(specExplicitFalse$control@keepFits)

# dbartsControl()'s own default is unaffected by anything - it has no
# 'callback' to react to
expect_true(dbartsControl()@keepFits)

# ---- the four family refusals: automatic and explicit alike ----

expect_error(
  bart(
    x,
    y.multi,
    family = "multinomial",
    keepFits = FALSE,
    samplerOnly = TRUE
  ),
  "keepFits"
)
expect_error(
  bart(x, y.ordinal, family = "ordinal", keepFits = FALSE, samplerOnly = TRUE),
  "keepFits"
)
expect_error(
  bart(x, y.count, family = "nbinom", keepFits = FALSE, samplerOnly = TRUE),
  "keepFits"
)
expect_error(
  bart(
    x,
    y.hurdle,
    family = "hurdle.lognormal",
    keepFits = FALSE,
    verbose = FALSE
  ),
  "keepFits"
)
# the automatic path, not just the explicit one, is named: a callback on these
# families needs keepFits = TRUE written
for (family in c("multinomial", "ordinal", "nbinom")) {
  response <- switch(
    family,
    multinomial = y.multi,
    ordinal = y.ordinal,
    nbinom = y.count
  )
  expect_error(
    bart(
      x,
      response,
      family = family,
      callback = meanCallback,
      n.callback.values = 1L,
      samplerOnly = TRUE
    ),
    "callback",
    info = family
  )
}

# ---- where the values land ----

# each slot holds its own chain's and draw's values, the draw counted over the
# 5 kept draws alone (10 at n.thin 2), and a value the callback does not
# write stays NA; a callback fit draws as the same fit without one
indexArms <- list(
  gaussian = list(response = y, family = "gaussian"),
  multinomial = list(response = y.multi, family = "multinomial"),
  multinomial.counts = list(
    response = cbind(a = rpois(n, 2), b = rpois(n, 2), c = rpois(n, 2) + 1),
    family = "multinomial"
  ),
  ordinal = list(response = y.ordinal, family = "ordinal"),
  nbinom = list(response = y.count, family = "nbinom")
)
expectedIndex <- array(NA_real_, c(2L, 5L, 3L))
expectedIndex[,, 1L] <- 0:1
expectedIndex[,, 2L] <- rep(0:4, each = 2L)
for (armName in names(indexArms)) {
  arm <- indexArms[[armName]]
  withIndex <- smallFit(
    arm$response,
    family = arm$family,
    samples = 10L,
    n.thin = 2L,
    keepFits = TRUE,
    combineChains = FALSE,
    callback = testCallback("index"),
    n.callback.values = 3L
  )
  expect_identical(withIndex$callback, expectedIndex, info = armName)
  plain <- smallFit(
    arm$response,
    family = arm$family,
    samples = 10L,
    n.thin = 2L,
    combineChains = FALSE
  )
  expect_identical(withIndex$yhat.train, plain$yhat.train, info = armName)
  expect_identical(withIndex$varcount, plain$varcount, info = armName)
  # combined, the chains stack chain-major, as yhat.train's draws do
  combinedIndex <- smallFit(
    arm$response,
    family = arm$family,
    keepFits = TRUE,
    callback = testCallback("index"),
    n.callback.values = 3L
  )
  expect_identical(
    combinedIndex$callback,
    cbind(rep(0:1, each = 5L), rep(0:4, 2L), NA) + 0,
    info = armName
  )
}
# combined, the chains stack chain-major, as yhat.train's draws do
combined <- smallFit(
  y,
  callback = testCallback("index"),
  n.callback.values = 2L
)
expect_identical(
  combined$callback,
  cbind(rep(0:1, each = 5L), rep(0:4, 2L)) + 0
)
expect_null(combined$yhat.train)
# at one chain, a draw for each row
oneChain <- bart(
  x,
  y,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 3L,
  n.samples = 5L,
  callback = testCallback("index"),
  n.callback.values = 2L,
  verbose = FALSE
)
expect_identical(oneChain$callback, cbind(0, 0:4) + 0)

# the channels named are the ones the draw carries: each name alone adds its
# own field to the ones the fit fills anyway, and no other. The fields the
# "channels" callback reports, in the header's order:
drawFields <- c(
  "train",
  "test",
  "varianceFits",
  "varianceTestFits",
  "forestFits",
  "glue",
  "splitProbabilities",
  "logLikelihood",
  "ordinalThresholds",
  "varcount",
  "latents"
)
xTest <- matrix(runif(6L * 2L), 6L, 2L)
dfCoupled <- data.frame(
  y = y,
  x1 = x[, 1L],
  x2 = x[, 2L],
  z = rbinom(n, 1L, 0.5)
)
# a fit of each model, keepFits = FALSE where the family allows it
channelArms <- list(
  gaussian = quote(bart(x, y, test = xTest, keepFits = FALSE)),
  probit = quote(bart(x, as.integer(y > 0.5), keepFits = FALSE)),
  ordinal = quote(bart(x, y.ordinal, family = "ordinal", keepFits = TRUE)),
  variance = quote(bart(x, y, test = xTest, variance = TRUE, keepFits = FALSE)),
  coupled = quote(bart(
    y ~ x1 + x2 + forest(x1 + x2, basis = ~z),
    data = dfCoupled,
    keepFits = FALSE
  )),
  dart = quote(bart(x, y, split.probs = dart(), keepFits = FALSE))
)
fieldsSeen <- function(arm, channels) {
  fit <- eval(as.call(c(
    as.list(arm),
    list(
      callback = testCallback("channels"),
      n.callback.values = 11L,
      callback.channels = channels,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 5L,
      n.burn = 2L,
      n.samples = 2L,
      verbose = FALSE
    )
  )))
  drawFields[fit$callback[1L, ] == 1]
}
# the fields a name reaches: the variance pair shares one flag
namedFields <- function(name) {
  if (startsWith(name, "variance")) {
    c("varianceFits", "varianceTestFits")
  } else {
    name
  }
}
for (armName in names(channelArms)) {
  arm <- channelArms[[armName]]
  filled <- fieldsSeen(arm, character())
  every <- fieldsSeen(arm, NULL)
  for (name in drawFields) {
    expect_identical(
      fieldsSeen(arm, name),
      intersect(drawFields, union(filled, intersect(namedFields(name), every))),
      info = paste(armName, name)
    )
  }
}
# a name the fit does not fill is one it carries only when named
expect_true("logLikelihood" %in% fieldsSeen(channelArms$gaussian, NULL))
expect_false(
  "logLikelihood" %in% fieldsSeen(channelArms$gaussian, character())
)
expect_true("latents" %in% fieldsSeen(channelArms$probit, NULL))
expect_false("latents" %in% fieldsSeen(channelArms$probit, character()))
# under keepFits = FALSE a draw carries no per-observation channel it does not
# name, and each name adds its own; a fit that keeps its fits carries them
perObservation <- c(
  "train",
  "test",
  "varianceFits",
  "varianceTestFits",
  "forestFits"
)
for (armName in setdiff(names(channelArms), "ordinal")) {
  expect_identical(
    intersect(fieldsSeen(channelArms[[armName]], character()), perObservation),
    character(),
    info = armName
  )
}
expect_true("test" %in% fieldsSeen(channelArms$gaussian, "test"))
expect_true("train" %in% fieldsSeen(channelArms$ordinal, character()))

# keepFits = FALSE with test rows and no callback predicts nothing there and
# says nothing about it
warned <- 0L
noTest <- withCallingHandlers(
  bart(
    x,
    y,
    test = xTest,
    keepFits = FALSE,
    n.chains = 1L,
    n.trees = 5L,
    n.burn = 2L,
    n.samples = 2L,
    verbose = FALSE
  ),
  warning = function(w) {
    warned <<- warned + 1L
    invokeRestart("muffleWarning")
  }
)
expect_identical(warned, 0L)
expect_null(noTest$yhat.test)

# test rows change nothing a callback reads of the training fits: the mean of
# each draw's fits is the same with them and without, for a constant, a linear
# and a Gaussian-process leaf
dfTest <- data.frame(x1 = xTest[, 1L], x2 = xTest[, 2L])
for (prior in list(
  NULL,
  dbartsPriors$linear(columns = "x1"),
  dbartsPriors$gp("x1")
)) {
  info <- if (is.null(prior)) "constant" else class(prior)[1L]
  meanFit <- function(test) {
    arguments <- list(
      y ~ x1 + x2,
      dfCoupled,
      leaf.prior = prior,
      callback = meanCallback,
      n.callback.values = 1L,
      callback.channels = "train",
      n.chains = 1L,
      n.trees = 5L,
      n.burn = 3L,
      n.samples = 4L,
      seed = 21L,
      verbose = FALSE
    )
    if (!is.null(test)) {
      arguments$test <- test
    }
    do.call(bart, arguments)$callback
  }
  expect_identical(meanFit(dfTest), meanFit(NULL), info = info)
}

# a heteroscedastic fit under keepFits = FALSE still reads as one: its
# predictive draws take the per-observation scale
heteroscedastic <- bart(
  y ~ x1 + x2,
  dfCoupled,
  variance = TRUE,
  callback = meanCallback,
  n.callback.values = 1L,
  callback.channels = "train",
  keepTrees = TRUE,
  n.chains = 1L,
  n.trees = 5L,
  n.burn = 3L,
  n.samples = 4L,
  verbose = FALSE
)
expect_true(is.array(predict(heteroscedastic, dfCoupled, type = "sigma")))
expect_identical(
  dim(predict(heteroscedastic, dfCoupled, type = "ppd")),
  c(4L, n)
)
homoscedastic <- bart(
  y ~ x1 + x2,
  dfCoupled,
  callback = meanCallback,
  n.callback.values = 1L,
  callback.channels = "train",
  keepTrees = TRUE,
  n.chains = 1L,
  n.trees = 5L,
  n.burn = 3L,
  n.samples = 4L,
  verbose = FALSE
)
expect_error(
  predict(homoscedastic, dfCoupled, type = "sigma"),
  "this fit's sigma is one scalar per draw"
)
rm(noTest, warned, dfTest, heteroscedastic, homoscedastic, perObservation)

# the sampler's run returns the values in the run's own shape, count x draws x
# chains, and a fit's are the same values in yhat.train's layout
fit <- smallFit(
  y,
  keepFits = TRUE,
  combineChains = FALSE,
  callback = meanCallback,
  n.callback.values = 3L
)
sampler <- smallFit(y, samplerOnly = TRUE)
dbarts:::initializeForests(sampler, NULL, 0L)
invisible(sampler$run(0L, 3L, updateState = FALSE))
run <- sampler$run(
  0L,
  5L,
  updateState = FALSE,
  callback = meanCallback,
  n.callback.values = 3L
)
expect_identical(dim(run$callback), c(3L, 5L, 2L))
expect_identical(aperm(run$callback, c(3L, 2L, 1L)), fit$callback)
# the mean callback sums in a double in row order, as Reduce does; colMeans
# sums in a long double, which on some platforms rounds differently
expect_identical(
  run$callback[1L, , ],
  apply(run$train, c(2L, 3L), function(fits) {
    Reduce(`+`, fits, 0) / length(fits)
  })
)

# ---- failures ----

# a callback's failure is one error, naming the chain and draw from 1, raised
# with no call, inline and on a worker; the sampler then runs again
failures <- c(
  negative = "the compiled callback returned -1 at chain 2, draw 3",
  positive = paste(
    "the compiled callback returned 3 at chain 2, draw 3",
    "(positive values are reserved)"
  ),
  throw = paste(
    "the compiled callback threw at chain 2, draw 3:",
    "a failure thrown for testing"
  )
)
for (kind in names(failures)) {
  for (threads in 1:2) {
    info <- paste(kind, "threads", threads)
    failure <- errorOf(
      smallFit(
        y,
        threads = threads,
        callback = testCallback(kind),
        n.callback.values = 1L
      )
    )
    expect_identical(failure$message, failures[[kind]], info = info)
    expect_null(failure$call, info = info)

    sampler <- dbarts(
      x,
      y,
      control = dbartsControl(n.chains = 2L, n.threads = threads)
    )
    expect_error(
      sampler$run(
        0L,
        4L,
        callback = testCallback(kind),
        n.callback.values = 1L
      ),
      failures[[kind]],
      fixed = TRUE,
      info = info
    )
    after <- sampler$run(
      0L,
      2L,
      callback = testCallback("index"),
      n.callback.values = 2L
    )
    expect_identical(
      after$callback,
      array(c(0, 0, 0, 1, 1, 0, 1, 1), c(2L, 2L, 2L)),
      info = info
    )
  }
}
# where both chains fail, the error names the lower: a run of the callback
# whose calls fail on chain 2 and then on chain 1
expect_identical(
  .Call(dbarts:::C_dbarts_testFitCallbackFailure),
  "the compiled callback returned -1 at chain 1, draw 3"
)
# the negative binomial fit runs a draw at a time, and still counts its draws
# over the fit
expect_identical(
  errorOf(smallFit(
    y.count,
    family = "nbinom",
    keepFits = TRUE,
    callback = testCallback("negative"),
    n.callback.values = 1L
  ))$message,
  failures[["negative"]]
)

# ---- the returned object under keepFits = FALSE, no callback: a REAL run ----

fitDropped <- bart(
  x,
  y,
  keepFits = FALSE,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 4L,
  verbose = FALSE
)
# absent, not NULL-within-the-list, which is the stronger of the two claims
expect_false("yhat.train" %in% names(fitDropped))
expect_false("yhat.train.mean" %in% names(fitDropped))
# and a fit without a callback has no values
expect_false("callback" %in% names(fitDropped))

expect_error(plot(fitDropped), "keepFits")
expect_error(extract(fitDropped, sample = "train"), "keepFits")
expect_error(fitted(fitDropped), "keepFits")
expect_error(residuals(fitDropped), "keepFits")

# a keepFits = FALSE fit with test data also loses yhat.test/yhat.test.mean,
# unlike keepTrainingFits = FALSE, which never touched the test channel
fitDroppedWithTest <- bart(
  x,
  y,
  test = xTest,
  keepFits = FALSE,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 4L,
  verbose = FALSE
)
expect_false("yhat.test" %in% names(fitDroppedWithTest))
expect_error(
  extract(fitDroppedWithTest, type = "ev", sample = "test"),
  "keepFits"
)

# keepTrainingFits = FALSE alone (no keepFits involved) still gives its
# longstanding message, unaffected by any of the above
fitTrainingFitsOnly <- bart(
  x,
  y,
  keepTrainingFits = FALSE,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 4L,
  verbose = FALSE
)
expect_null(fitTrainingFitsOnly$yhat.train)
expect_error(plot(fitTrainingFitsOnly), "keepTrainingFits")

# heteroscedastic + keepFits = FALSE: predict(type = "ppd") cannot tell this
# fit apart from a homoscedastic one once s.train is dropped and keepTrees
# is FALSE (its live replay carries no variance surface either) - refused
# by name rather than silently sampling without s(x). The resid.scale
# descriptor is the fix: it survives keepFits = FALSE where s.train does not.
fitHetero <- bart(
  x,
  y,
  variance = TRUE,
  keepFits = FALSE,
  keepSampler = TRUE,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 4L,
  verbose = FALSE
)
expect_identical(fitHetero$resid.scale, "forest")
expect_null(fitHetero$s.train)
expect_error(
  predict(fitHetero, x, type = "ppd"),
  "keepFits"
)

# amplitude-coupled + keepFits = FALSE: forestFits and bases go and the glue
# stays, and every arm that reads the training rows - extract and predict
# alike - names keepFits rather than reporting "this fit has none" (it had
# one).
fitCoupled <- bart(
  y ~ x1 + x2 + forest(x1 + x2, basis = ~z),
  data = dfCoupled,
  keepFits = FALSE,
  keepTrees = TRUE,
  keepSampler = TRUE,
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  n.burn = 2L,
  n.samples = 4L,
  verbose = FALSE
)
expect_equal(fitCoupled$n.forests, 2L)
expect_null(fitCoupled$forestFits)
expect_error(extract(fitCoupled, type = "forest"), "keepFits")
expect_error(predict(fitCoupled, type = "forest"), "keepFits")
expect_error(predict(fitCoupled), "keepFits")
# new rows replay the saved trees, which keepFits does not drop
expect_identical(
  dim(predict(fitCoupled, dfCoupled[1:3, ], type = "forest")),
  c(4L, 3L, 2L)
)
