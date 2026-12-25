# What the response gives a prior - its range, a count fit's center, the unit
# of a forest's default sd, sigest's stand-in and a hazard fit's periods - is
# taken from the rows in the likelihood when a sampler is created: weight
# positive and no mask switching the row off. The fixtures put the rows out
# far from the rows in, and hold no missing predictor value, so an install
# draws no direction and states compare bit for bit.

source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

set.seed(20261011L)
n <- 120L
x <- matrix(runif(n * 2L), n, 2L, dimnames = list(NULL, c("x1", "x2")))
# a 0/1 column that crosses the rows out, so that a factor of it has both
# levels among the rows in
z <- as.double(seq_len(n) %% 4L %in% c(1L, 2L))
out <- seq_len(n) %% 2L == 0L
rows.in <- !out
w01 <- as.double(rows.in)
y <- as.double(x[, 1L] + 2 * x[, 2L] + rnorm(n, 0, 0.3))
yA <- y
yA[out] <- y[out] + 50
yB <- y
yB[out] <- y[out] - 30
off <- runif(n, 0, 0.5)
df <- function(response) {
  data.frame(y = response, x, z = z, dose = 1 + seq_len(n) / n)
}

control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  n.samples = 10L,
  seed = 7L
)
sampler <- function(response, ..., ctl = control) {
  dbarts(y ~ x1 + x2, df(response), control = ctl, n.trees = 10L, ...)
}
verboseControl <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = FALSE,
  verbose = TRUE,
  seed = 7L
)
readers <- function(s) s$getLeafPrior()
recordedRange <- function(s) s$data@response.range

# Every warning and every message-free condition of a call, by class.
caught <- function(expr) {
  warnings <- list()
  sigmaFallbacks <- 0L
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    },
    dbartsSigmaFallback = function(condition) {
      sigmaFallbacks <<- sigmaFallbacks + 1L
    }
  )
  scale <- vapply(
    warnings,
    function(w) inherits(w, "dbartsScaleFallbackWarning"),
    NA
  )
  list(
    value = value,
    warnings = warnings,
    scale = warnings[scale],
    others = warnings[!scale],
    sigmaFallbacks = sigmaFallbacks
  )
}
noValuesPattern <- "fewer than two distinct values of the response are in the likelihood"

w <- w01

counts <- as.double(rpois(n, 3))
countsA <- counts
countsA[out] <- counts[out] + 30
countsB <- counts
countsB[out] <- 0

# a constant offset keeps the rows in at one value
offKeep <- rep(0.25, n)
keepRows <- list(
  none = rep(0, n),
  one = c(1, rep(0, n - 1L)),
  same = c(rep(1, 4L), rep(0, n - 4L))
)
# the response a case reads: the rows in at one value for "same"
responseFor <- function(case, response, value) {
  if (case == "same") {
    response[1:4] <- value
  }
  response
}
# a sampler created in rule 4's case; its one creation warning is asserted
# where creation is under test
createQuietly <- function(...) {
  made <- caught(sampler(...))
  expect_equal(length(made$scale), 1L)
  expect_equal(length(made$others), 0L)
  made$value
}
rederive <- function(s, via, response, offset, updateScale = TRUE) {
  if (via == "setResponse") {
    s$setResponse(response, updateScale = updateScale)
  } else {
    s$setOffset(offset, updateScale = updateScale)
  }
}
keepText <- paste0(
  noValuesPattern,
  ", so the response's scale and the prior's "
)

creationText <- function(m, n, sigma = FALSE) {
  paste0(
    noValuesPattern,
    " (",
    m,
    " of ",
    n,
    if (m == 1L) {
      " observations is in it), so the "
    } else {
      " observations are in it), so the "
    },
    if (sigma) {
      "response's scale, the prior's center and the starting sigma "
    } else {
      "response's scale and the prior's center "
    },
    "are taken from all ",
    n
  )
}
creationCases <- list(
  none = list(w = rep(0, n), m = 0L, n = n),
  one = list(w = c(1, rep(0, n - 1L)), m = 1L, n = n),
  same = list(w = c(rep(1, 60L), rep(0, n - 60L)), m = 60L, n = n)
)

startingLines <- function(expr) {
  lines <- character()
  utils::capture.output(withCallingHandlers(
    caught(expr),
    message = function(m) {
      lines <<- c(lines, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ))
  lines
}

three <- c(rep(1, 3L), rep(0, n - 3L))

# a forest on a numeric column stating its size, which reads no row's response

bcf <- function(...) {
  dbarts(
    y ~ forest(x1 + x2) + forest(x1 + x2, basis = dose, sd = 1),
    control = control,
    n.trees = 10L,
    ...
  )
}

# --- inert: the response of a row out reaches nothing -----------------------
# Two fits that differ only in the response of the rows out at creation are
# identical at the rows in, in sigma and in every reader, and agree at the rows
# out to rounding.
expectInert <- function(build, label, outTolerance = 1e-12) {
  a <- build(yA)
  b <- build(yB)
  expect_identical(readers(a), readers(b), info = label)
  expect_identical(recordedRange(a), recordedRange(b), info = label)
  da <- a$run(10L, 8L)
  db <- b$run(10L, 8L)
  expect_identical(da$train[rows.in, ], db$train[rows.in, ], info = label)
  expect_equal(da$train, db$train, tolerance = outTolerance, info = label)
  if (!is.null(da$sigma)) {
    expect_identical(da$sigma, db$sigma, info = label)
  }
}
expectInert(function(r) sampler(r, weights = w), "gaussian")
expectInert(
  function(r) sampler(r, weights = w, family = gaussian(sigma = fixed(1))),
  "fixed sigma"
)
expectInert(
  function(r) sampler(r, weights = w, family = dbarts:::student(df = 4)),
  "student-t"
)
expectInert(
  function(r) sampler(r, weights = w, variance = varianceForest(n.trees = 10L)),
  "variance forest"
)
expectInert(
  function(r) {
    sampler(r, weights = w, leaf.prior = dbartsPriors$linear("x2"))
  },
  "linear leaves"
)
expectInert(
  function(r) sampler(r, weights = w, leaf.prior = gp("x1", k = 2)),
  "gp leaves"
)
expectInert(
  function(r) sampler(r, weights = w, leaf.prior = normal(sd = 0.65)),
  "named sd"
)
expectInert(function(r) sampler(r, weights = w, offset = off), "offset")
expectInert(
  function(r) {
    dbarts(
      y ~ forest(x1 + x2) + forest(x1 + x2, basis = factor(z)),
      df(r),
      weights = w,
      control = control,
      n.trees = 10L
    )
  },
  "two forests, a factor basis",
  # a fit at a row out is read back through a residual the size of the response
  # out, which moves by 50: it agrees to that rounding, 6e-11 here, and the
  # rows in are identical
  outTolerance = 1e-9
)
expectInert(
  function(r) {
    dbarts(
      y ~ forest(x1 + x2) + forest(x1 + x2, basis = x2),
      df(r),
      weights = w,
      control = control,
      n.trees = 10L
    )
  },
  "two forests, a numeric basis"
)
# the count arm takes its responses from the counts
expectCountInert <- function() {
  build <- function(r) sampler(r, weights = w, family = "nbinom")
  a <- build(countsA)
  b <- build(countsB)
  expect_identical(readers(a), readers(b))
  da <- a$run(10L, 8L)
  db <- b$run(10L, 8L)
  expect_identical(da$train[rows.in, ], db$train[rows.in, ])
}
expectCountInert()

fitBart <- function(r, ...) {
  bart(
    x,
    r,
    weights = w,
    n.trees = 10L,
    n.samples = 8L,
    n.burn = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE,
    ...
  )
}
a <- fitBart(yA)
b <- fitBart(yB)
expect_identical(a$yhat.train[, rows.in], b$yhat.train[, rows.in])
expect_identical(a$sigma, b$sigma)
fitBartBT <- function(r) {
  bartBT(
    x,
    r,
    weights = w,
    ntree = 10L,
    ndpost = 8L,
    nskip = 10L,
    nchain = 1L,
    nthread = 1L,
    seed = 7L,
    verbose = FALSE
  )
}
a <- fitBartBT(yA)
b <- fitBartBT(yB)
expect_identical(a$yhat.train[, rows.in], b$yhat.train[, rows.in])
expect_identical(a$sigma, b$sigma)
fitXbart <- function(r) {
  xbart(
    x,
    r,
    weights = w,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.reps = 2L,
    n.test = 4,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  )
}
expect_identical(fitXbart(yA), fitXbart(yB))

# --- literals, with 0/1 weights ---------------------------------------------
# The range, the center, the leaf scale and sigest are those of the rows in,
# and those of the fit on the subset.
inRange <- range(yA[rows.in])
s <- sampler(yA, weights = w)
sub <- dbarts(
  y ~ x1 + x2,
  df(yA)[rows.in, ],
  control = control,
  n.trees = 10L
)
expect_equal(recordedRange(s), inRange, tolerance = 1e-14)
lp <- readers(s)
expect_equal(lp$response.shift, mean(inRange), tolerance = 1e-14)
expect_equal(lp$response.scale, diff(inRange), tolerance = 1e-14)
expect_equal(lp$prior.mean, mean(inRange), tolerance = 1e-14)
expect_equal(lp$k.scale, lp$response.scale / 2, tolerance = 1e-14)
expect_equal(lp, readers(sub), tolerance = 1e-14)
expect_equal(
  s$data@sigma,
  summary(lm(y ~ x1 + x2, df(yA), weights = w))$sigma,
  tolerance = 1e-12
)
expect_equal(s$data@sigma, sub$data@sigma, tolerance = 1e-12)
# an sd spelling: k is k.scale over the named sd
sd.s <- sampler(yA, weights = w, leaf.prior = normal(sd = 0.65))
expect_equal(
  readers(sd.s)$k.scale,
  readers(
    dbarts(
      y ~ x1 + x2,
      df(yA)[rows.in, ],
      control = control,
      n.trees = 10L,
      leaf.prior = normal(sd = 0.65)
    )
  )$k.scale,
  tolerance = 1e-14
)
expect_equal(
  as.numeric(sd.s$getK()),
  readers(sd.s)$k.scale / 0.65,
  tolerance = 1e-12
)
# the unit of two forests' default sd
expect_equal(
  readers(bcf(data = df(yA), weights = w)),
  readers(bcf(data = df(yA)[rows.in, ])),
  tolerance = 1e-14
)
# the center of a count fit
cs <- sampler(countsA, weights = w, family = "nbinom")
expect_equal(
  readers(cs)$response.shift,
  log(sum(countsA[rows.in]) / sum(rows.in)),
  tolerance = 1e-14
)
# fractional weights in: the range, the center and the unit only; sigest is
# the weighted fit
wf <- ifelse(rows.in, 0.5 + runif(n), 0)
fr <- caught(sampler(yA, weights = wf))
expect_equal(recordedRange(fr$value), inRange, tolerance = 1e-14)
expect_equal(
  fr$value$data@sigma,
  summary(lm(y ~ x1 + x2, df(yA), weights = wf))$sigma,
  tolerance = 1e-12
)
expect_equal(length(fr$scale), 0L)
expect_equal(length(fr$others), 1L)
expect_true(grepl(
  "rows with 'weights' of 0 are left out of the likelihood",
  conditionMessage(fr$others[[1L]])
))

# --- held: no later call moves the numbers ----------------------------------
# Read from the engine (getLeafPrior), not from the record alone.
held <- sampler(yA, weights = w)
before <- readers(held)
held$setWeights(w * 0.5)
held$setActiveRows(as.double(seq_len(n) %% 3L != 0L))
expect_identical(readers(held), before)
copied <- held$copy()
expect_identical(readers(copied), before)
expect_equal(
  copied$run(2L, 5L)$train,
  held$run(2L, 5L)$train,
  tolerance = 1e-10
)
held$storeState()
expect_identical(readers(reloadOf(held)), before)
rm(held, copied)

# --- updateScale = TRUE reads the rows in -----------------------------------
for (via in c("setResponse", "setOffset")) {
  for (rows in c("weights", "mask")) {
    s <- sampler(yA)
    if (rows == "weights") {
      s$setWeights(w)
    } else {
      s$setActiveRows(w)
    }
    reference <- sampler(yA, weights = w)
    result <- caught(
      if (via == "setResponse") {
        s$setResponse(yA, updateScale = TRUE)
      } else {
        s$setOffset(rep(0, n), updateScale = TRUE)
      }
    )
    expect_equal(length(result$warnings), 0L, info = paste(via, rows))
    expect_equal(
      recordedRange(s),
      range(yA[rows.in]),
      tolerance = 1e-14,
      info = paste(via, rows)
    )
    expect_equal(readers(s), readers(reference), info = paste(via, rows))
    expect_equal(
      recordedRange(s),
      recordedRange(reference),
      info = paste(via, rows)
    )
  }
}
two <- bcf(data = df(yA), weights = w)
expect_error(two$setOffset(rep(0, n), updateScale = TRUE), "forest amplitudes")
expect_error(two$setResponse(yA, updateScale = TRUE), "forest amplitudes")

# --- the keep: too little to read at a re-derivation ------------------------
# The transform and the center in force stay, the call completes as
# updateScale = FALSE does, and the R methods warn once per sampler.
expectKeep <- function(family, case, via, label, ctl = control) {
  info <- paste(label, case, via)
  wk <- keepRows[[case]]
  yk <- if (identical(family, "nbinom")) {
    responseFor(case, countsA, 2)
  } else {
    responseFor(case, yA, 1.5)
  }
  kept <- createQuietly(yk, weights = wk, family = family, ctl = ctl)
  twin <- createQuietly(yk, weights = wk, family = family, ctl = ctl)
  before <- readers(kept)
  first <- caught(rederive(kept, via, yk, offKeep))
  second <- caught(rederive(kept, via, yk, offKeep))
  for (call in 1:2) {
    rederive(twin, via, yk, offKeep, updateScale = FALSE)
  }
  expect_equal(length(first$scale), 1L, info = info)
  expect_equal(length(first$others), 0L, info = info)
  if (length(first$scale) == 1L) {
    expect_true(
      grepl(keepText, conditionMessage(first$scale[[1L]]), fixed = TRUE),
      info = info
    )
    expect_true(
      grepl(
        "kept as they were (said once per sampler)",
        conditionMessage(first$scale[[1L]]),
        fixed = TRUE
      ),
      info = info
    )
    expect_true(inherits(first$scale[[1L]], "dbartsWarning"), info = info)
  }
  expect_equal(length(second$warnings), 0L, info = info)
  expect_identical(readers(kept), before, info = info)
  expect_identical(readers(kept), readers(twin), info = info)
  expect_identical(recordedRange(kept), recordedRange(twin), info = info)
  expect_identical(
    kept$run(3L, 5L)$train,
    twin$run(3L, 5L)$train,
    info = info
  )
  # the other setter does not warn again either
  other <- caught(rederive(
    kept,
    if (via == "setResponse") "setOffset" else "setResponse",
    yk,
    offKeep
  ))
  expect_equal(length(other$warnings), 0L, info = info)
}
for (family in c("gaussian", "nbinom")) {
  for (case in names(keepRows)) {
    for (via in c("setResponse", "setOffset")) {
      expectKeep(family, case, via, family)
    }
  }
}
# Student-t counts its rows in by its own marks, and every chain keeps alike
for (chains in 1:2) {
  for (case in names(keepRows)) {
    for (via in c("setResponse", "setOffset")) {
      expectKeep(
        dbarts:::student(df = 4),
        case,
        via,
        paste("student-t,", chains, "chains"),
        ctl = dbartsControl(
          n.chains = chains,
          n.threads = 1L,
          updateState = FALSE,
          n.samples = 10L,
          seed = 7L
        )
      )
    }
  }
}
# a call that re-derives, or that does not ask to, spends nothing: the first
# keep after them still warns, once
spent <- sampler(yA, weights = w)
expect_equal(
  length(caught(spent$setResponse(yA, updateScale = TRUE))$warnings),
  0L
)
expect_equal(
  length(caught(spent$setOffset(rep(0, n), updateScale = TRUE))$warnings),
  0L
)
expect_equal(length(caught(spent$setOffset(rep(0, n)))$warnings), 0L)
spent$setWeights(keepRows$same)
yk <- responseFor("same", yA, 1.5)
expect_equal(
  length(caught(spent$setResponse(yk, updateScale = TRUE))$scale),
  1L
)
expect_equal(
  length(caught(spent$setResponse(yk, updateScale = TRUE))$warnings),
  0L
)

# the flag survives setData, which with updateScale = TRUE derives as
# creation does and says so; a copy and a reload are new samplers and warn on
# their own first keep
yk <- responseFor("same", yA, 1.5)
kept <- createQuietly(yk, weights = keepRows$same)
expect_equal(
  length(caught(kept$setOffset(offKeep, updateScale = TRUE))$scale),
  1L
)
replacement <- dbarts:::engineData(kept$data)
expect_equal(
  length(caught(kept$setData(replacement, updateScale = TRUE))$scale),
  1L
)
expect_equal(
  length(caught(kept$setOffset(offKeep, updateScale = TRUE))$warnings),
  0L
)
fresh <- createQuietly(yk, weights = keepRows$same)
duplicate <- fresh$copy()
expect_equal(
  length(caught(duplicate$setOffset(offKeep, updateScale = TRUE))$scale),
  1L
)
expect_equal(
  length(caught(duplicate$setOffset(offKeep, updateScale = TRUE))$warnings),
  0L
)
fresh$storeState()
reloaded <- reloadOf(fresh)
expect_equal(
  length(caught(reloaded$setResponse(yk, updateScale = TRUE))$scale),
  1L
)
# a constant response with every row in is a window, not a keep
constant <- caught(sampler(rep(3, n)))
expect_equal(length(constant$scale), 0L)
expect_equal(readers(constant$value)$response.shift, 3)
expect_equal(readers(constant$value)$response.scale, 1)
expect_equal(
  length(caught(constant$value$setOffset(offKeep, updateScale = TRUE))$scale),
  0L
)
expect_equal(
  length(
    caught(constant$value$setResponse(rep(3, n), updateScale = TRUE))$scale
  ),
  0L
)

# a warning turned into an error leaves the object and its stored state
# agreeing with the engine
strict <- caught(sampler(
  yk,
  weights = keepRows$same,
  ctl = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = TRUE,
    n.samples = 10L,
    seed = 7L
  )
))$value
old <- options(warn = 2L)
result <- tryCatch(
  strict$setOffset(offKeep, updateScale = TRUE),
  error = function(e) e
)
options(old)
expect_true(inherits(result, "error"))
expect_identical(model.offset(model.frame(strict$data)), offKeep)
engineState <- strict$state
strict$storeState()
expect_identical(strict$state, engineState)
# and where the stored state is behind the engine, so that the call's own
# store is what brings it level: sweeps not stored, then the keep, by each
# setter, on a continuous and on a count sampler
for (family in c("gaussian", "nbinom")) {
  for (via in c("setResponse", "setOffset")) {
    info <- paste(family, via)
    yk <- if (family == "gaussian") {
      responseFor("same", yA, 1.5)
    } else {
      responseFor("same", countsA, 2)
    }
    behind <- createQuietly(yk, weights = keepRows$same, family = family)
    behind$storeState()
    stored <- behind$state
    invisible(behind$run(0L, 3L, updateState = FALSE))
    old <- options(warn = 2L)
    result <- tryCatch(
      if (via == "setResponse") {
        behind$setResponse(yk, updateScale = TRUE, updateState = TRUE)
      } else {
        behind$setOffset(offKeep, updateScale = TRUE, updateState = TRUE)
      },
      error = function(e) e
    )
    options(old)
    expect_true(inherits(result, "error"), info = info)
    expect_true(grepl(keepText, conditionMessage(result), fixed = TRUE))
    engineState <- behind$state
    expect_false(identical(engineState, stored), info = info)
    behind$storeState()
    expect_identical(behind$state, engineState, info = info)
  }
}

# --- rule 4 at creation -----------------------------------------------------
# The numbers are taken over every row, one warning, and the starting sigma is
# the regression on every row with no stand-in announced.
for (case in names(creationCases)) {
  cc <- creationCases[[case]]
  yc <- if (case == "same") responseFor("same", yA, 1.5) else yA
  if (case == "same") {
    yc[1:60] <- 1.5
  }
  made <- caught(sampler(yc, weights = cc$w))
  info <- paste("gaussian", case)
  expect_equal(length(made$scale), 1L, info = info)
  expect_equal(length(made$others), 0L, info = info)
  expect_identical(
    conditionMessage(made$scale[[1L]]),
    creationText(cc$m, cc$n, sigma = TRUE),
    info = info
  )
  unweighted <- sampler(yc)
  expect_equal(readers(made$value), readers(unweighted), info = info)
  expect_equal(made$value$data@sigma, unweighted$data@sigma, info = info)
  expect_equal(recordedRange(made$value), range(yc), info = info)
  expect_equal(made$sigmaFallbacks, 0L, info = info)
  # a count fit under a mask of the same rows
  yk <- if (case == "same") responseFor("same", countsA, 2) else countsA
  if (case == "same") {
    yk[1:60] <- 2
  }
  madeCount <- caught(sampler(yk, weights = cc$w, family = "nbinom"))
  expect_equal(length(madeCount$scale), 1L, info = info)
  expect_identical(
    conditionMessage(madeCount$scale[[1L]]),
    creationText(cc$m, cc$n),
    info = info
  )
  expect_equal(
    readers(madeCount$value),
    readers(sampler(yk, family = "nbinom")),
    info = info
  )
}
# a basis whose scale is read from every row too is named in the one text
# beside the response's, and so is the starting sigma
basisMade <- caught(sampler(
  yA,
  weights = creationCases$none$w,
  forests = list(
    dbartsForests$forest(),
    dbartsForests$forest(basis = ~dose)
  )
))
expect_equal(length(basisMade$scale), 1L)
expect_true(grepl(
  "the prior's center, the starting sigma and the scale of forest",
  conditionMessage(basisMade$scale[[1L]]),
  fixed = TRUE
))
# a bart fit records no stand-in, and a verbose fit counts every row
fit <- caught(bart(
  x,
  yA,
  weights = creationCases$none$w,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 7L,
  verbose = FALSE
))
expect_equal(length(fit$scale), 1L)
expect_equal(fit$sigmaFallbacks, 0L)
expect_null(fit$value$sigest.fallback)
lines <- startingLines(sampler(
  yA,
  weights = creationCases$none$w,
  ctl = verboseControl
))
estimating <- grep("estimating the starting sigma", lines, value = TRUE)
expect_equal(length(estimating), 1L)
expect_true(grepl(paste0("on ", n, " rows"), estimating, fixed = TRUE))
expect_false(any(grepl("starting sigma is the sd of the response", lines)))
# nothing out, nothing warned: a constant response with every row in, and a
# probit under a mask of zeros
expect_equal(length(caught(sampler(rep(3, n)))$scale), 0L)
expect_equal(
  length(caught(sampler(rep(3, n), family = "nbinom"))$scale),
  0L
)
binary <- as.double(y > median(y))
probit <- caught(sampler(binary, weights = rep(0, n), family = "probit"))
expect_equal(length(probit$scale), 0L)
# a survival fit takes no weights, so no row of one is ever out at creation:
# the refusal, and no warning ahead of it
refused <- caught(tryCatch(
  dbarts(
    x,
    cbind(exp(y), 1),
    weights = creationCases$one$w,
    family = "aft",
    control = control,
    n.trees = 10L
  ),
  error = function(e) e
))
expect_true(inherits(refused$value, "error"))
expect_true(grepl(
  "do not support case weights",
  conditionMessage(refused$value),
  fixed = TRUE
))
expect_equal(length(refused$warnings), 0L)
# fractional weights with a zero among them: the data object's own warning
# as well
fractional <- caught(sampler(yA, weights = c(0.5, rep(0, n - 1L))))
expect_equal(length(fractional$scale), 1L)
expect_equal(length(fractional$others), 1L)
expect_true(grepl(
  "rows with 'weights' of 0 are left out of the likelihood",
  conditionMessage(fractional$others[[1L]]),
  fixed = TRUE
))
# setData to such rows: every row, the same one warning
target <- sampler(y)
replacement <- dbarts:::engineData(target$data)
replacement@weights <- creationCases$one$w
setDataCaught <- caught(target$setData(replacement, updateScale = TRUE))
expect_equal(length(setDataCaught$scale), 1L)
expect_identical(
  conditionMessage(setDataCaught$scale[[1L]]),
  creationText(1L, n)
)
expect_equal(recordedRange(target), range(y))
# an nbinom sampler's setData to data whose 0/1 weights keep rows holding one
# count: the fall back is judged over the rows kept, and said once
ySameCount <- responseFor("same", countsA, 2)
countTarget <- sampler(countsA, family = "nbinom")
countReplacement <- dbarts:::engineData(countTarget$data)
countReplacement@y <- ySameCount
countReplacement@weights <- keepRows$same
countCaught <- caught(
  countTarget$setData(countReplacement, updateScale = TRUE)
)
expect_equal(length(countCaught$scale), 1L)
# dbartsSpec with one row in: the one warning, from the spec
specCaught <- caught(dbartsSpec(
  dbartsData(y ~ x1 + x2, df(yA), weights = creationCases$one$w)
))
expect_equal(length(specCaught$scale), 1L)
# the value tested is the response less its offset. Rows in at one response
# and several offsets hold a range, read with no warning; rows in whose
# responses differ by their offsets alone hold none. Quarters, so the
# difference is exact
ySame <- yA
ySame[1:60] <- 1.5
sameIn <- creationCases$same$w
offQuarters <- (seq_len(n) %% 4L) / 4
made <- caught(sampler(ySame, weights = sameIn, offset = offQuarters))
expect_equal(length(made$warnings), 0L)
expect_equal(recordedRange(made$value), c(0.75, 1.5))
made <- caught(sampler(
  ySame + offQuarters,
  weights = sameIn,
  offset = offQuarters
))
expect_equal(length(made$scale), 1L)
expect_equal(length(made$others), 0L)
if (length(made$scale) == 1L) {
  expect_identical(
    conditionMessage(made$scale[[1L]]),
    creationText(60L, n, sigma = TRUE)
  )
}
expect_equal(
  recordedRange(made$value),
  range(ySame + offQuarters - offQuarters)
)
# a warning turned into an error. At creation nothing is handed back, by
# every door; at setData the engine has the replacement by then, and the
# record, the stored state and a copy have it too
strictly <- function(expr) {
  old <- options(warn = 2L)
  on.exit(options(old))
  tryCatch(expr, error = function(e) e)
}
oneIn <- creationCases$one$w
doors <- list(
  dbarts = function() sampler(yA, weights = oneIn),
  bart = function() {
    bart(x, yA, weights = oneIn, n.chains = 1L, n.threads = 1L, verbose = FALSE)
  },
  bartBT = function() {
    bartBT(x, yA, weights = oneIn, nchain = 1L, nthread = 1L, verbose = FALSE)
  },
  xbart = function() {
    xbart(x, ySame, weights = sameIn, n.threads = 1L, verbose = FALSE)
  }
)
for (door in names(doors)) {
  result <- strictly(doors[[door]]())
  expect_true(inherits(result, "error"), info = door)
  expect_true(
    grepl(noValuesPattern, conditionMessage(result), fixed = TRUE),
    info = door
  )
}
target <- sampler(
  y,
  ctl = dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    updateState = TRUE,
    n.samples = 10L,
    seed = 7L
  )
)
stored <- target$state
replacement <- dbarts:::engineData(target$data)
replacement@y <- 10 * y + 100
replacement@weights <- oneIn
result <- strictly(target$setData(replacement, updateScale = TRUE))
expect_true(inherits(result, "error"))
expect_identical(
  conditionMessage(result),
  paste0("(converted from warning) ", creationText(1L, n))
)
expect_equal(recordedRange(target), range(10 * y + 100))
expect_equal(
  readers(target)$response.shift,
  mean(range(10 * y + 100)),
  tolerance = 1e-14
)
engineState <- target$state
expect_false(identical(engineState, stored))
target$storeState()
expect_identical(target$state, engineState)
expect_identical(readers(target$copy()), readers(target))
expect_identical(recordedRange(target$copy()), recordedRange(target))

# --- sigest -----------------------------------------------------------------
sigestCases <- function(build, label) {
  made <- caught(build())
  expect_equal(length(made$scale), 0L, info = label)
  expect_equal(made$sigmaFallbacks, 1L, info = label)
  expect_equal(
    made$value$data@sigma,
    sd(yA[1:3]),
    tolerance = 1e-12,
    info = label
  )
}
sigestCases(function() sampler(yA, weights = three), "auto")
sigestCases(function() sampler(yA, weights = three, sigest = "dense"), "dense")
sigestCases(
  function() sampler(yA, weights = three, sigest = "sparse"),
  "sparse"
)
if (requireNamespace("Matrix", quietly = TRUE)) {
  sparseX <- Matrix::Matrix(x, sparse = TRUE)
  sigestCases(
    function() {
      dbarts(sparseX, yA, weights = three, control = control, n.trees = 10L)
    },
    "dgCMatrix"
  )
  sigestCases(
    function() {
      dbarts(
        data.frame(f = factor(rep(letters[1:3], length.out = n)), x1 = x[, 1L]),
        yA,
        weights = three,
        control = control,
        n.trees = 10L,
        sigest = "sparse"
      )
    },
    "indicators"
  )
}
fit <- caught(bart(
  x,
  yA,
  weights = three,
  n.trees = 5L,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 7L,
  verbose = FALSE
))
expect_true(isTRUE(fit$value$sigest.fallback))
lines <- startingLines(sampler(yA, weights = three, ctl = verboseControl))
expect_true(any(grepl("in 3 rows", lines, fixed = TRUE)))
# what stands in is weighted over the rows of positive weight, as the
# regression is, one of weight below 1 included: lm(y ~ 1, weights = w)'s
# sigma at 1, 2 and 4 weighted 0.5, 2 and 3, about the weighted mean 3,
# sqrt(7 / 2), written out
yLiteral <- yA
yLiteral[1:3] <- c(1, 2, 4)
wLiteral <- c(0.5, 2, 3, rep(0, n - 3L))
made <- caught(sampler(yLiteral, weights = wLiteral))
expect_equal(made$sigmaFallbacks, 1L)
expect_equal(made$value$data@sigma, 1.8708286933869707, tolerance = 1e-14)
expect_equal(length(made$scale), 0L)
expect_equal(length(made$others), 1L)
expect_true(grepl(
  "rows with 'weights' of 0 are left out of the likelihood",
  conditionMessage(made$others[[1L]]),
  fixed = TRUE
))
# by each routine and with an offset the stand-in is the intercept-only
# regression's on the response less its offset, lm's own over the rows of
# positive weight
interceptSigma <- function(response, weights, offset = NULL) {
  summary(lm(response ~ 1, weights = weights, offset = offset))$sigma
}
for (rule in c("dense", "sparse")) {
  made <- caught(sampler(yLiteral, weights = wLiteral, sigest = rule))
  expect_equal(made$sigmaFallbacks, 1L, info = rule)
  expect_equal(
    made$value$data@sigma,
    interceptSigma(yLiteral, wLiteral),
    tolerance = 1e-14,
    info = rule
  )
  made <- caught(
    sampler(yLiteral, weights = wLiteral, offset = off, sigest = rule)
  )
  expect_equal(made$sigmaFallbacks, 1L, info = rule)
  expect_equal(
    made$value$data@sigma,
    interceptSigma(yLiteral, wLiteral, off),
    tolerance = 1e-14,
    info = rule
  )
}
if (requireNamespace("Matrix", quietly = TRUE)) {
  made <- caught(dbarts(
    Matrix::Matrix(x, sparse = TRUE),
    yLiteral,
    weights = wLiteral,
    control = control,
    n.trees = 10L
  ))
  expect_equal(made$sigmaFallbacks, 1L)
  expect_equal(
    made$value$data@sigma,
    interceptSigma(yLiteral, wLiteral),
    tolerance = 1e-14
  )
}
# with residual degrees of freedom left the weighted regression is taken as
# it was
wSpread <- 0.5 + (seq_len(n) %% 7L) / 4
expect_equal(
  sampler(yA, weights = wSpread, sigest = "dense")$data@sigma,
  summary(lm(y ~ x1 + x2, df(yA), weights = wSpread))$sigma,
  tolerance = 1e-12
)
# weights 100 on 40 rows and 60 columns put the stand-in on the scale of a row
# of weight 1, ten times that at weights 1, as the regression's estimate is
# where it is defined
x60 <- sin(outer(seq_len(40L), seq_len(60L)))
y60 <- x60[, 1L] + cos(3.7 * seq_len(40L))
hundred <- caught(dbarts(
  x60,
  y60,
  weights = rep(100, 40L),
  control = control,
  n.trees = 10L
))
expect_equal(hundred$sigmaFallbacks, 1L)
expect_equal(hundred$value$data@sigma, 10 * sd(y60), tolerance = 1e-14)
expect_equal(
  hundred$value$data@sigma,
  10 * dbarts(x60, y60, weights = rep(1, 40L), control = control)$data@sigma,
  tolerance = 1e-14
)
# two regressions on two residual degrees of freedom, which a BLAS library may
# round past 1e-12
x38 <- x60[, 1:38]
expect_equal(
  dbarts(x38, y60, weights = rep(100, 40L), control = control)$data@sigma,
  10 * dbarts(x38, y60, control = control)$data@sigma,
  tolerance = 1e-10
)
# rows in at one value take the regression over every row unweighted, and so
# what stands in for it where that leaves no residual degrees of freedom
yOne <- y60
yOne[1:2] <- 1.5
made <- caught(dbarts(
  x60,
  yOne,
  weights = c(4, 9, rep(0, 38L)),
  control = control,
  n.trees = 10L
))
expect_equal(length(made$scale), 1L)
expect_equal(made$sigmaFallbacks, 1L)
expect_equal(made$value$data@sigma, sd(yOne), tolerance = 1e-14)
# weights of 1 give the unweighted fit's stand-in to the bit, and a seeded
# fit draws as the unweighted one does, on a response whose weighted sum of
# squares differs from sd()'s in the last bit where R sums in extended
# precision; where it does not (a build without long double, as CRAN's noLD
# check, or valgrind, which runs long double at double precision) the two
# may agree and the pins below hold trivially
ones <- rep(1, 40L)
yUnit <- x60[, 1L] + cos(5.1 * seq_len(40L))
if (sum(c(1, .Machine$double.eps / 2, -1)) != 0) {
  expect_false(identical(dbarts:::weightedSd(yUnit, ones), sd(yUnit)))
}
expect_identical(
  dbarts(x60, yUnit, weights = ones, control = control)$data@sigma,
  sd(yUnit)
)
expect_identical(
  dbarts(x60, yUnit, weights = ones, control = control)$data@sigma,
  dbarts(x60, yUnit, control = control)$data@sigma
)
unitFit <- function(response = yUnit, ...) {
  suppressWarnings(bart(
    x60,
    response,
    ...,
    n.trees = 5L,
    n.samples = 20L,
    n.burn = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  ))
}
unitWeighted <- unitFit(weights = ones)
unweighted <- unitFit()
expect_identical(unitWeighted$sigest, unweighted$sigest)
expect_identical(unitWeighted$sigma, unweighted$sigma)
expect_identical(unitWeighted$yhat.train, unweighted$yhat.train)
# weights summing to at most 1 are as well defined: the denominator is the
# rows less one, not the weights' sum
small <- rep(0.5 / 40, 40L)
expect_equal(
  dbarts(x60, y60, weights = small, control = control)$data@sigma,
  interceptSigma(y60, small),
  tolerance = 1e-12
)
# the verbose line and the fit's record and summary say the sd was weighted,
# and only where some weight is other than 1
lines <- startingLines(dbarts(
  x60,
  y60,
  weights = rep(100, 40L),
  control = verboseControl
))
expect_equal(
  sum(grepl(
    paste0(
      "starting sigma is the sd of a row of weight 1 (the intercept-only ",
      "weighted regression's sigma) ("
    ),
    lines,
    fixed = TRUE
  )),
  1L
)
lines <- startingLines(dbarts(
  x60,
  y60,
  weights = ones,
  control = verboseControl
))
expect_equal(
  sum(grepl("starting sigma is the sd of the response (", lines, fixed = TRUE)),
  1L
)
weightedFit <- unitFit(weights = rep(100, 40L))
expect_true(isTRUE(weightedFit$sigest.fallback))
expect_true(isTRUE(attr(weightedFit$sigest.fallback, "weighted")))
expect_identical(unweighted$sigest.fallback, TRUE)
expect_identical(unitWeighted$sigest.fallback, TRUE)
expect_true(any(grepl(
  paste0(
    "(Starting sigma: the sd of a row of weight 1 (the intercept-only ",
    "weighted regression's sigma);"
  ),
  utils::capture.output(print(summary(weightedFit))),
  fixed = TRUE
)))
expect_true(any(grepl(
  "(Starting sigma: the sd of the response;",
  utils::capture.output(print(summary(unweighted))),
  fixed = TRUE
)))
# a response the predictors fit exactly among the rows in: the floor reads
# the rows in
exact <- 1 + 2 * x[, 1L] - x[, 2L]
exact[out] <- 100
floored <- sampler(exact, weights = w)
expect_equal(
  floored$data@sigma,
  2^16 * .Machine$double.eps * max(abs(exact[rows.in])),
  tolerance = 1e-12
)
# rows out with residual degrees of freedom left: the dense design's sigest
# over the rows in, by both routines
for (rule in c("dense", "sparse")) {
  expect_equal(
    sampler(yA, weights = w, sigest = rule)$data@sigma,
    summary(lm(y ~ x1 + x2, df(yA), weights = w))$sigma,
    tolerance = 1e-10,
    info = rule
  )
}
# a fixed residual sd and a supplied number are held, rows out or not
expect_equal(
  sampler(yA, weights = three, sigest = 2.5)$data@sigma,
  2.5
)
fixedSigma <- caught(
  sampler(yA, weights = three, family = gaussian(sigma = fixed(0.7)))
)
expect_equal(fixedSigma$value$data@sigma, sqrt(0.7))
expect_equal(fixedSigma$sigmaFallbacks, 0L)

# --- xbart in rule 4's case --------------------------------------------------
xb <- caught(xbart(
  x,
  ySame,
  weights = sameIn,
  n.samples = 10L,
  n.burn = 5L,
  n.trees = 5L,
  n.reps = 2L,
  n.test = 4,
  n.threads = 1L,
  seed = 7L,
  verbose = FALSE
))
expect_equal(length(xb$scale), 1L)
expect_equal(length(xb$others), 0L)
expect_match(
  conditionMessage(xb$scale[[1L]]),
  "the starting sigma are taken from all",
  fixed = TRUE
)
expect_equal(xb$sigmaFallbacks, 0L)
expect_true(all(is.finite(xb$value)))
# each fold's sigma is the unweighted fit over its training rows: the floor is
# handed a finite estimate and every training row's residual
seen <- list()
foldSigma <- function(sigma, residual) {
  seen[[length(seen) + 1L]] <<- c(sigma = sigma, rows = length(residual))
}
trace(
  "floorSigmaEstimate",
  tracer = bquote(.(foldSigma)(sigma, residual)),
  print = FALSE,
  where = asNamespace("dbarts")
)
invisible(caught(xbart(
  x,
  ySame,
  weights = sameIn,
  n.samples = 10L,
  n.burn = 5L,
  n.trees = 5L,
  n.reps = 1L,
  n.test = 4,
  n.threads = 1L,
  seed = 7L,
  verbose = FALSE
)))
untrace("floorSigmaEstimate", where = asNamespace("dbarts"))
seen <- do.call(rbind, seen)
folds <- seen[seen[, "rows"] < n, , drop = FALSE]
expect_true(nrow(folds) >= 4L)
expect_true(all(is.finite(folds[, "sigma"])) && all(folds[, "sigma"] > 0.1))
expect_true(all(folds[, "rows"] == n - n %/% 4L))
# What each estimate hands the floor, the all-rows one first: the estimate
# and the residual it stands in for.
floorCalls <- function(...) {
  calls <- list()
  record <- function(sigma, residual) {
    calls[[length(calls) + 1L]] <<- list(sigma = sigma, residual = residual)
  }
  trace(
    "floorSigmaEstimate",
    tracer = bquote(.(record)(sigma, residual)),
    print = FALSE,
    where = asNamespace("dbarts")
  )
  on.exit(untrace("floorSigmaEstimate", where = asNamespace("dbarts")))
  made <- caught(xbart(
    ...,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.reps = 1L,
    n.test = 4,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  ))
  list(made = made, calls = calls)
}
# a fold with rows out, two values in and no residual degrees of freedom:
# 13 rows in and 11 coefficients, so a fold that holds two of them out has
# none left. What stands in, and the floor, read the fold's rows in
xWide <- cbind(x, sin(outer(seq_len(n), 1:8)))
thirteen <- seq.int(1L, by = 9L, length.out = 13L)
wThirteen <- replace(rep(0, n), thirteen, 1)
yFold <- y + 50 * (wThirteen == 0)
seen <- floorCalls(xWide, yFold, weights = wThirteen)
expect_equal(length(seen$made$warnings), 0L)
expect_true(length(seen$calls) >= 5L)
expect_true(is.finite(seen$calls[[1L]]$sigma))
standsIn <- !vapply(seen$calls, function(call) is.finite(call$sigma), NA)
expect_true(any(standsIn))
expect_true(all(vapply(
  seen$calls,
  function(call) {
    length(unique(call$residual)) >= 2L &&
      all(call$residual %in% yFold[thirteen])
  },
  NA
)))
# under weights other than 1 what stands in for a fold's regression is the
# intercept-only one weighted over the fold's rows in, on lm.fit's route and
# where no regression is defined on all rows alike
foldStandIns <- function(x, response, weights) {
  original <- dbarts:::floorSigmaEstimate
  given <- numeric()
  made <- numeric()
  recording <- function(sigma, ...) {
    given <<- c(given, sigma)
    result <- original(sigma, ...)
    made <<- c(made, result)
    result
  }
  assignInNamespace("floorSigmaEstimate", recording, "dbarts")
  on.exit(assignInNamespace("floorSigmaEstimate", original, "dbarts"))
  held <- list()
  loss <- function(y.test, testSamples, weights) {
    held[[length(held) + 1L]] <<- y.test
    0
  }
  invisible(caught(xbart(
    x,
    response,
    weights = weights,
    loss = loss,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.reps = 1L,
    n.test = 4,
    n.threads = 1L,
    seed = 7L,
    verbose = FALSE
  )))
  # the estimate on all rows comes first, then one per fold in its order
  folds <- seq_along(held)
  expected <- vapply(
    folds,
    function(k) {
      train <- !(response %in% held[[k]])
      interceptSigma(response[train], weights[train])
    },
    0
  )
  standsIn <- !is.finite(given[folds + 1L])
  list(
    count = length(folds),
    standsIn = standsIn,
    made = made[folds + 1L][standsIn],
    expected = expected[standsIn]
  )
}
wSpreadThirteen <- replace(rep(0, n), thirteen, 0.5 + (1:13 %% 5L) / 2)
folds <- foldStandIns(xWide, yFold, wSpreadThirteen)
expect_equal(folds$count, 4L)
expect_true(any(folds$standsIn))
expect_equal(folds$made, folds$expected, tolerance = 1e-12)
# 15 coefficients on 13 rows in: no regression on all rows, none in a fold
xWider <- cbind(xWide, cos(outer(seq_len(n), 1:4 + 0.5)))
folds <- foldStandIns(xWider, yFold, wSpreadThirteen)
expect_equal(folds$count, 4L)
expect_true(all(folds$standsIn))
expect_equal(folds$made, folds$expected, tolerance = 1e-12)
# xbart's line for the folds whose stand-in was weighted says so
foldLine <- function(weights) {
  lines <- startingLines(xbart(
    xWide,
    yFold,
    weights = weights,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.reps = 1L,
    n.test = 4,
    n.threads = 1L,
    seed = 7L,
    verbose = TRUE
  ))
  lines[grepl("(replication, fold) units", lines, fixed = TRUE)]
}
weightedLine <- foldLine(wSpreadThirteen)
expect_equal(length(weightedLine), 1L)
expect_true(startsWith(
  weightedLine,
  paste0(
    "starting sigma is, in 4 of 4 (replication, fold) units, the sd of a ",
    "row of weight 1 (the intercept-only weighted regression's sigma):"
  )
))
unitLine <- foldLine(wThirteen)
expect_equal(length(unitLine), 1L)
expect_true(grepl(
  paste0(
    "^starting sigma is, in [0-9]+ of 4 \\(replication, fold\\) units, ",
    "the sd of the response:"
  ),
  unitLine
))
# a fold's rule 4 tests the response less its offset: rows in at one response
# and several offsets hold a range, so its regression keeps the weights
seen <- floorCalls(x, ySame, weights = sameIn, offset = off)
expect_equal(length(seen$made$warnings), 0L)
expect_true(length(seen$calls) >= 5L)
expect_true(all(vapply(
  seen$calls,
  function(call) all(call$residual %in% (ySame - off)[1:60]),
  NA
)))
# a function given as sigest is handed the fold's own weights, in rule 4's
# case as in any other
handed <- list()
recordHanded <- function(x, y, weights, offset) {
  handed[[length(handed) + 1L]] <<- list(y = y, weights = weights)
  1
}
made <- caught(xbart(
  x,
  ySame,
  weights = sameIn,
  sigest = recordHanded,
  n.samples = 10L,
  n.burn = 5L,
  n.trees = 5L,
  n.reps = 1L,
  n.test = 4,
  n.threads = 1L,
  seed = 7L,
  verbose = FALSE
))
expect_equal(length(made$scale), 1L)
expect_equal(length(made$others), 0L)
expect_true(length(handed) >= 4L)
expect_true(all(vapply(
  handed,
  function(call) identical(call$weights, as.double(call$y == 1.5)),
  NA
)))

# --- creation routes for a count fit ----------------------------------------
rowsInCenter <- log(sum(countsA[rows.in]) / sum(rows.in))
everyRowCenter <- log(sum(countsA) / n)
viaDbarts <- sampler(countsA, weights = w, family = "nbinom")
expect_equal(readers(viaDbarts)$response.shift, rowsInCenter, tolerance = 1e-14)
viaSetData <- sampler(countsA, family = "nbinom")
withWeights <- dbarts:::engineData(viaSetData$data)
withWeights@weights <- w
viaSetData$setData(withWeights, updateScale = TRUE)
expect_equal(
  readers(viaSetData)$response.shift,
  rowsInCenter,
  tolerance = 1e-14
)
spec <- dbartsSpec(
  dbartsData(y ~ x1 + x2, df(countsA), weights = w),
  control = control,
  n.trees = 10L,
  family = "nbinom"
)
# the spec's data carries the 0/1 weights, so a sampler built from it by hand
# takes the center over the rows in, as dbarts() does; a mask installed after
# creation without updateScale leaves the every-row center
byHand <- new("dbartsSampler", spec$control, spec$model, spec$data)
expect_null(spec$active)
expect_equal(readers(byHand)$response.shift, rowsInCenter, tolerance = 1e-14)
plainSpec <- dbartsSpec(
  dbartsData(y ~ x1 + x2, df(countsA)),
  control = control,
  n.trees = 10L,
  family = "nbinom"
)
maskedByHand <- new(
  "dbartsSampler",
  plainSpec$control,
  plainSpec$model,
  plainSpec$data
)
maskedByHand$setActiveRows(w)
expect_equal(
  readers(maskedByHand)$response.shift,
  everyRowCenter,
  tolerance = 1e-14
)
rm(plainSpec, maskedByHand)
# The re-derivation under the mask moves the center and the record and
# nothing else: a test offset, here of another row count than the training
# rows, is what creation or setData left, in the object and in the engine.
# The test rows repeat rows in, so a test prediction less its offset is its
# training row's less its own; were the engine's test offset gone, or the
# object's, the two would differ by it.
testRows <- c(1L, 3L, 5L, 7L, 9L, 11L, 13L)
countFrame <- data.frame(y = countsA, x, o = off, w = w)
unitFrame <- countFrame
unitFrame$w <- 1
storing <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  updateState = TRUE,
  n.samples = 10L,
  seed = 7L
)
# the offset and its test counterpart are read in the call, so each form is
# written out
offsetForms <- list(
  scalar = function(frame, ctl = control) {
    dbarts(
      y ~ x1 + x2,
      frame,
      test = frame[testRows, ],
      weights = w,
      offset = 0.7,
      family = "nbinom",
      control = ctl,
      n.trees = 10L
    )
  },
  vector = function(frame, ctl = control) {
    dbarts(
      y ~ x1 + x2,
      frame,
      test = frame[testRows, ],
      weights = w,
      offset = o,
      family = "nbinom",
      control = ctl,
      n.trees = 10L
    )
  },
  term = function(frame, ctl = control) {
    dbarts(
      y ~ x1 + x2 + offset(o),
      frame,
      test = frame[testRows, ],
      weights = w,
      family = "nbinom",
      control = ctl,
      n.trees = 10L
    )
  },
  explicit = function(frame, ctl = control) {
    dbarts(
      y ~ x1 + x2,
      frame,
      test = frame[testRows, ],
      weights = w,
      offset = o,
      offset.test = off[testRows] + 0.125,
      family = "nbinom",
      control = ctl,
      n.trees = 10L
    )
  }
)
offsetLiterals <- list(
  scalar = list(train = rep(0.7, n), test = rep(0.7, 7L)),
  vector = list(train = off, test = off[testRows]),
  term = list(train = off, test = off[testRows]),
  explicit = list(train = off, test = off[testRows] + 0.125)
)
expectTestOffsetLeft <- function(s, form, label) {
  literal <- offsetLiterals[[form]]
  info <- paste(label, form)
  expect_equal(s$data@offset.test, literal$test, info = info)
  expect_equal(model.offset(model.frame(s$data)), literal$train, info = info)
  expect_equal(
    readers(s)$response.shift,
    log(sum(countsA[rows.in]) / sum(exp(literal$train[rows.in]))),
    tolerance = 1e-14,
    info = info
  )
  expect_identical(
    recordedRange(s)[1L],
    readers(s)$response.shift,
    info = info
  )
  draws <- s$run(3L, 4L)
  expect_equal(
    draws$test - literal$test,
    draws$train[testRows, ] - literal$train[testRows],
    tolerance = 1e-12,
    info = info
  )
  draws
}
for (form in names(offsetForms)) {
  masked <- caught(offsetForms[[form]](countFrame))
  everyRow <- caught(offsetForms[[form]](unitFrame))
  expect_equal(length(masked$scale), 0L, info = form)
  # as creation leaves the slots where no mask follows it
  expect_identical(
    masked$value$data@offset.test,
    everyRow$value$data@offset.test,
    info = form
  )
  expect_identical(
    dbarts:::dataWritten(masked$value$data, "offset.test"),
    dbarts:::dataWritten(everyRow$value$data, "offset.test"),
    info = form
  )
  # the center is that of the fit on the rows in
  subset <- caught(offsetForms[[form]](countFrame[rows.in, ]))$value
  expect_equal(
    readers(masked$value)$response.shift,
    readers(subset)$response.shift,
    tolerance = 1e-14,
    info = form
  )
  expectTestOffsetLeft(masked$value, form, "creation")
  # a storing sampler's state, first read once creation is over, is the
  # engine's
  fresh <- caught(offsetForms[[form]](countFrame, storing))$value
  engineState <- fresh$state
  expect_true(inherits(engineState, "bartcoreState"), info = form)
  fresh$storeState()
  expect_identical(fresh$state, engineState, info = form)
  # setData to the same data: the replacement's own slots, and the stored
  # state the engine's
  target <- caught(dbarts(
    y ~ x1 + x2,
    unitFrame,
    test = unitFrame[testRows, ],
    offset = 0.25,
    family = "nbinom",
    control = storing,
    n.trees = 10L
  ))$value
  replacement <- dbarts:::engineData(masked$value$data)
  replacement@weights <- w
  replaced <- caught(target$setData(replacement))
  expect_equal(length(replaced$warnings), 0L, info = form)
  expect_identical(model.weights(model.frame(target$data)), w, info = form)
  expect_null(dbarts:::dataActive(target$data), info = form)
  engineState <- target$state
  target$storeState()
  expect_identical(target$state, engineState, info = form)
  expectTestOffsetLeft(target, form, "setData")
}
# the response of a row out reaches no test prediction either
inertTest <- function(response) {
  frame <- countFrame
  frame$y <- response
  offsetForms$scalar(frame)$run(5L, 5L)$test
}
expect_identical(inertTest(countsA), inertTest(countsB))

# --- a mask over w against weights w * a ------------------------------------
wf <- 0.5 + runif(n)
a <- as.double(seq_len(n) %% 4L != 0L)
yMask <- y
yMask[a == 0] <- yMask[a == 0] + 40
masked <- sampler(yMask, weights = wf)
masked$setActiveRows(a)
reweighted <- sampler(yMask, weights = wf)
reweighted$setWeights(wf * a)
expect_identical(readers(masked), readers(reweighted))
expect_identical(masked$run(5L, 5L)$train, reweighted$run(5L, 5L)$train)
createdUnder <- caught(sampler(yMask, weights = wf * a))$value
expect_false(identical(readers(masked), readers(createdUnder)))

# --- a state across row sets ------------------------------------------------
# A state installs as stored whatever range its donor was created with.
wDonor <- as.double(seq_len(n) %% 3L != 0L)
yDonor <- y
yDonor[wDonor == 0] <- 90
stateArm <- function(make, compare) {
  donor <- make(y, w01)
  invisible(donor$run(2L, 3L))
  donor$storeState()
  recipient <- make(yDonor, wDonor)
  rangeBefore <- recordedRange(recipient)
  readersBefore <- readers(recipient)
  seen <- caught(recipient$setState(donor$state))
  expect_true(isTRUE(seen$value))
  expect_equal(length(seen$warnings), 0L)
  seenForced <- caught(recipient$setState(donor$state, forceUpdate = TRUE))
  expect_null(seenForced$value)
  expect_equal(length(seenForced$warnings), 0L)
  expect_identical(recordedRange(recipient), rangeBefore)
  expect_identical(readers(recipient), readersBefore)
  recipient$storeState()
  compare(donor$state[[1L]]$forests, recipient$state[[1L]]$forests)
}
sameForests <- function(a, b) expect_identical(a, b)
# a gp leaf's covariate standardization is each sampler's own, read over its
# own rows in at creation, and no state installs one
standardizationBlocks <- c(
  "leaf.covariate.center",
  "leaf.covariate.scale",
  "leaf.lengthscales"
)
sameForestsButValues <- function(a, b) {
  for (f in seq_along(a)) {
    expect_identical(
      a[[f]][setdiff(names(a[[f]]), c("tree.values", standardizationBlocks))],
      b[[f]][setdiff(names(b[[f]]), c("tree.values", standardizationBlocks))]
    )
  }
}
stateArm(
  function(r, ww) sampler(r, weights = ww),
  sameForests
)
stateArm(
  function(r, ww) sampler(r, weights = ww, leaf.prior = gp("x1", k = 2)),
  sameForestsButValues
)
stateArm(
  function(r, ww) {
    dbarts(
      y ~ forest(x1 + x2) + forest(x1 + x2, basis = dose, sd = 1),
      df(r),
      weights = ww,
      control = control,
      n.trees = 10L
    )
  },
  sameForests
)

# --- hazard periods ---------------------------------------------------------
set.seed(20261012L)
nh <- 40L
xh <- matrix(runif(nh * 2L), nh, 2L, dimnames = list(NULL, c("x1", "x2")))
timeH <- rep(1:5, length.out = nh)
statusH <- as.double(runif(nh) < 0.7)
weightH <- rep(1, nh)
weightH[1:2] <- 0
timeH[1:2] <- c(3.5, 20)
statusH[1:2] <- 1
fitHazard <- function(xx, tt, ss, ww, family = "hazard") {
  caught(bart(
    xx,
    cbind(tt, ss),
    weights = ww,
    family = family,
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  ))
}
without <- fitHazard(xh[-(1:2), ], timeH[-(1:2)], statusH[-(1:2)], NULL)
with <- fitHazard(xh, timeH, statusH, weightH)
expect_equal(length(with$warnings), 0L)
expect_identical(with$value$periods, without$value$periods)
expect_identical(with$value$periods, as.double(1:5))
# the subjects in expand to that fit's rows, covariates, period and response
timesIn <- timeH[weightH > 0]
# the run the expander projects the fit's memory for
expansionRun <- dbarts:::hazardRunSettings(
  dbartsControl(n.chains = 1L, n.threads = 1L, n.samples = 5L),
  10L
)
expanded <- dbarts:::expandDiscreteTimeHazard(
  xh,
  timeH,
  statusH,
  expansionRun,
  gridTime = timesIn
)
reference <- dbarts:::expandDiscreteTimeHazard(
  xh[-(1:2), ],
  timeH[-(1:2)],
  statusH[-(1:2)],
  expansionRun
)
inRows <- expanded$subject > 2L
expect_identical(expanded$x[inRows, ], reference$x)
expect_identical(expanded$y[inRows], reference$y)
# the subject past the last period is at risk in every period with no event
expect_identical(sum(expanded$subject == 2L), 5L)
expect_identical(expanded$y[expanded$subject == 2L], rep(0, 5L))
# a time within the same period of the grid changes nothing
timeH2 <- timeH
timeH2[1L] <- 3.7
moved <- fitHazard(xh, timeH2, statusH, weightH)
expect_identical(moved$value$yhat.train, with$value$yhat.train)
expect_identical(moved$value$periods, with$value$periods)
# the subject at 3.5 is at risk in four periods, the one at 20 in all five
expect_identical(
  ncol(with$value$yhat.train),
  ncol(without$value$yhat.train) + 9L
)
# the formula interface reads its periods from the same subjects
if (requireNamespace("survival", quietly = TRUE)) {
  hazardFrame <- data.frame(xh, time = timeH, status = statusH)
  viaFormula <- caught(bart(
    survival::Surv(time, status) ~ x1 + x2,
    hazardFrame,
    weights = weightH,
    family = "hazard",
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  ))
  expect_equal(length(viaFormula$warnings), 0L)
  expect_identical(viaFormula$value$periods, as.double(1:5))
  expect_identical(
    unname(viaFormula$value$yhat.train),
    unname(with$value$yhat.train)
  )
  noneIn <- caught(bart(
    survival::Surv(time, status) ~ x1 + x2,
    hazardFrame,
    weights = rep(0, nh),
    family = "hazard",
    n.trees = 5L,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  ))
  expect_equal(length(noneIn$scale), 1L)
  expect_identical(noneIn$value$periods, sort(unique(timeH)))
}
# breaks = K reads the quantiles of the subjects in
quantiled <- fitHazard(
  xh,
  timeH,
  statusH,
  weightH,
  family = dbarts:::hazard(breaks = 3L)
)
expect_identical(
  quantiled$value$periods,
  unique(as.double(quantile(timeH[-(1:2)], (1:3) / 3, names = FALSE)))
)
# stated boundaries are checked against every subject
expect_error(
  fitHazard(
    xh,
    timeH,
    statusH,
    weightH,
    family = dbarts:::hazard(breaks = c(0, 2, 4, 6))
  ),
  "every survival time must lie within"
)
# no subject in: every subject's periods, one warning
none <- fitHazard(xh, timeH, statusH, rep(0, nh))
expect_equal(length(none$scale), 1L)
expect_identical(
  conditionMessage(none$scale[[1L]]),
  paste0(
    "no subject is in the likelihood (0 of ",
    nh,
    " subjects are in it), so ",
    "the hazard periods are taken from all ",
    nh
  )
)
expect_identical(none$value$periods, sort(unique(timeH)))
# the logistic link takes a weight of zero, a count, as the same subjects out
logisticZero <- fitHazard(
  xh,
  timeH,
  statusH,
  weightH,
  family = "hazard.logistic"
)
expect_identical(logisticZero$value$periods, with$value$periods)
rm(logisticZero)

# --- xbart counts the folds that read every training row, under verbose -------
# 9 rows in the likelihood, 8 at one value: the fold that holds the odd row out
# has one distinct value among its rows in, whatever the permutation
nFold <- 60L
xFold <- matrix(
  seq_len(nFold * 2L) / (nFold * 2L),
  nFold,
  2L,
  dimnames = list(NULL, c("x1", "x2"))
)
yScale <- as.double(seq_len(nFold) %% 7L)
wScale <- numeric(nFold)
wScale[1:9] <- 1
yScale[1:8] <- 3
yScale[9] <- 5
scaleCount <- function(verbose) {
  messages <- character()
  value <- withCallingHandlers(
    xbart(
      xFold,
      yScale,
      weights = wScale,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L,
      n.reps = 1L,
      n.test = 3,
      n.threads = 1L,
      seed = 7L,
      verbose = verbose
    ),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, messages = messages)
}
loudScale <- scaleCount(TRUE)
counted <- grep(
  "taken from every training row",
  loudScale$messages,
  value = TRUE
)
expect_identical(
  counted,
  paste0(
    "the response's scale and the prior's center are taken from every ",
    "training row in 1 of 3 (replication, fold) units: fewer than two ",
    "distinct values of the response are in the likelihood of their ",
    "training rows\n"
  )
)
quietScale <- scaleCount(FALSE)
expect_equal(
  sum(grepl("taken from every training row", quietScale$messages)),
  0L
)
