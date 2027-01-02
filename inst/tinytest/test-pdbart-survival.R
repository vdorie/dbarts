# pdbart and pd2bart on aft and hazard fits: survival, the event probability
# and the cumulative hazard per subject, averaged last, at the default time or
# the times given, with the hazard size check and the survival plot views.

if (!requireNamespace("survival", quietly = TRUE)) {
  exit_file("survival is not installed")
}
Surv <- survival::Surv

fitSmall <- function(...) {
  dbarts::bart(
    ...,
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 3L,
    keepTrees = TRUE,
    verbose = FALSE
  )
}
# the subject mean of a per-subject quantity, draws x times
subjectMean <- function(draws) apply(draws, c(1L, 2L), mean)

set.seed(21)
n <- 60L
df <- data.frame(a = runif(n), b = rnorm(n))
df$t <- rexp(n, exp(df$a - 0.5))
df$s <- rbinom(n, 1L, 0.8)
atA <- function(value) {
  rows <- df[, c("a", "b")]
  rows$a <- value
  rows
}

aftFit <- fitSmall(Surv(t, s) ~ a + b, df)
hazardFit <- fitSmall(Surv(t, s) ~ a + b, df, family = "hazard")
times <- c(0.3, 0.8, 1.5)

# --- the averages ---
# survival per subject at the grid value, averaged over subjects
pdAft <- dbarts::pdbart(
  aftFit,
  xind = "a",
  levs = list(c(0.2, 0.7)),
  times = times,
  pl = FALSE
)
expect_identical(pdAft$type, "survival")
expect_equal(dim(pdAft$fd[[1L]]), c(12L, 3L, 2L))
expect_identical(dimnames(pdAft$fd[[1L]])[[2L]], format(times))
aftSurvival <- predict(aftFit, atA(0.7), type = "survival", times = times)
expect_equal(
  pdAft$fd[[1L]][,, 2L],
  subjectMean(aftSurvival),
  check.attributes = FALSE
)
pdHazard <- dbarts::pdbart(
  hazardFit,
  xind = "a",
  levs = list(c(0.2, 0.7)),
  times = times,
  pl = FALSE
)
hazardSurvival <- predict(hazardFit, atA(0.7), type = "survival", times = times)
expect_equal(
  pdHazard$fd[[1L]][,, 2L],
  subjectMean(hazardSurvival),
  check.attributes = FALSE
)
# the event probability and the cumulative hazard, each per subject first
pdEvent <- dbarts::pdbart(
  hazardFit,
  xind = "a",
  levs = list(0.7),
  times = times,
  type = "event",
  pl = FALSE
)
expect_equal(
  pdEvent$fd[[1L]][,, 1L],
  subjectMean(1 - hazardSurvival),
  check.attributes = FALSE
)
pdCumhaz <- dbarts::pdbart(
  aftFit,
  xind = "a",
  levs = list(0.7),
  times = times,
  type = "cumhaz",
  pl = FALSE
)
expect_equal(
  pdCumhaz$fd[[1L]][,, 1L],
  subjectMean(-log(aftSurvival)),
  check.attributes = FALSE
)
expect_true(
  max(abs(pdCumhaz$fd[[1L]][,, 1L] - -log(subjectMean(aftSurvival)))) > 1e-4
)
# the subjects, and the values they are set to, are taken in pieces where the
# draws at all of them would be many: the averages are the same however few a
# piece has
atValues <- c(0.2, 0.5, 0.7)
curvesAt <- function(
  fit,
  rows,
  bound,
  type = "survival",
  weights = NULL,
  offset = NULL
) {
  isHazard <- inherits(fit, "bart") && startsWith(fit$family, "hazard")
  dbarts:::pdbart.draws(
    list(
      fit = fit,
      sampler = fit$fit,
      isSampler = FALSE,
      caller = "pdbart",
      hazard = isHazard,
      survival = TRUE,
      type = type,
      times = times,
      frame = list(
        rows = rows,
        source = rows,
        weights = weights,
        index = seq_len(n),
        offset = offset,
        raw = !is.matrix(rows)
      )
    ),
    list(list(keys = "a", values = list(atValues))),
    bound
  )$fd
}
subjectWeights <- runif(n)
subjectWeights <- subjectWeights / sum(subjectWeights)
predictions <- length(hazardFit$periods) * 12
for (fit in list(aftFit, hazardFit)) {
  byHand <- lapply(atValues, function(a) {
    predict(fit, atA(a), type = "survival", times = times)
  })
  ownRows <- dbarts:::pdbart.base(fit, TRUE, "pdbart")
  # every subject at every value, 2 subjects at 2 values, and one at one
  for (bound in c(5e6, 5 * predictions, 1)) {
    for (rows in list(ownRows, atA(0))) {
      expect_equal(
        curvesAt(fit, rows, bound),
        simplify2array(lapply(byHand, subjectMean)),
        check.attributes = FALSE
      )
      expect_equal(
        curvesAt(fit, rows, bound, "cumhaz", subjectWeights),
        simplify2array(lapply(byHand, function(survival) {
          apply(-log(survival), c(1L, 2L), function(v) sum(v * subjectWeights))
        })),
        check.attributes = FALSE
      )
    }
  }
}
rm(fit, byHand, ownRows, bound, rows, subjectWeights)
# an offset that reads the variable set is another at each of its values
offsetFit <- fitSmall(
  Surv(t, s) ~ a + b + offset(2 * a),
  df,
  family = "hazard"
)
byHand <- simplify2array(lapply(atValues, function(a) {
  subjectMean(predict(offsetFit, atA(a), type = "survival", times = times))
}))
for (bound in c(5e6, 5 * predictions)) {
  for (rows in list(dbarts:::pdbart.base(offsetFit, TRUE, "pdbart"), atA(0))) {
    expect_equal(
      curvesAt(offsetFit, rows, bound),
      byHand,
      check.attributes = FALSE
    )
  }
}
rm(offsetFit, byHand, bound, rows)

# shapes: chains lead when split; the times margin is kept at length 1
splitFit <- dbarts::pd2bart(
  Surv(t, s) ~ a + b,
  df,
  levs = list(c(0.2, 0.7), c(0, 1)),
  n.trees = 5L,
  n.samples = 6L,
  n.burn = 4L,
  n.chains = 2L,
  n.threads = 1L,
  seed = 3L,
  combineChains = FALSE,
  verbose = FALSE,
  pl = FALSE
)
expect_equal(dim(splitFit$fd), c(2L, 6L, 1L, 4L))
expect_equal(length(splitFit$times), 1L)
mergedFit <- dbarts::pd2bart(
  aftFit,
  levs = list(c(0.2, 0.7), c(0, 1)),
  pl = FALSE
)
expect_equal(dim(mergedFit$fd), c(12L, 1L, 4L))
# aft's other scales give no times margin
pdLink <- dbarts::pdbart(aftFit, xind = "a", type = "link", pl = FALSE)
expect_identical(pdLink$type, "bart")
expect_null(pdLink$times)
expect_equal(length(dim(pdLink$fd[[1L]])), 2L)
rm(aftSurvival, hazardSurvival, pdEvent, pdCumhaz, splitFit, pdLink)

# --- the default time ---
# the Kaplan-Meier median survival time of the training data
survfitMedian <- function(time, status) {
  unname(quantile(
    survival::survfit(Surv(time, status) ~ 1),
    0.5,
    conf.int = FALSE
  ))
}
expect_equal(
  dbarts::pdbart(aftFit, xind = "a", levs = list(0.5), pl = FALSE)$times,
  survfitMedian(df$t, df$s)
)
expect_equal(
  dbarts::pdbart(hazardFit, xind = "a", levs = list(0.5), pl = FALSE)$times,
  survfitMedian(df$t, df$s)
)
# on a coarse grid, the median of the coarsened times
breaks <- c(0, 0.25, 0.5, 1, 2, max(df$t) + 1)
coarseFit <- fitSmall(
  Surv(t, s) ~ a + b,
  df,
  family = hazard(breaks = breaks)
)
coarsened <- breaks[-1L][findInterval(df$t, breaks, left.open = TRUE)]
expect_equal(
  dbarts::pdbart(coarseFit, xind = "a", levs = list(0.5), pl = FALSE)$times,
  survfitMedian(coarsened, df$s)
)
# under heavy censoring the curve stays above one half, and the default is the
# median of the observed event times
censored <- df
censored$s <- as.integer(seq_len(n) %% 5L == 0L)
expect_true(is.na(survfitMedian(censored$t, censored$s)))
heavyAft <- fitSmall(Surv(t, s) ~ a + b, censored)
heavyHazard <- fitSmall(Surv(t, s) ~ a + b, censored, family = "hazard")
eventMedian <- median(censored$t[censored$s == 1L])
expect_equal(
  dbarts::pdbart(heavyAft, xind = "a", levs = list(0.5), pl = FALSE)$times,
  eventMedian
)
expect_equal(
  dbarts::pdbart(heavyHazard, xind = "a", levs = list(0.5), pl = FALSE)$times,
  eventMedian
)
rm(breaks, coarseFit, coarsened, censored, heavyAft, heavyHazard)
rm(eventMedian)

# --- no size refusal ---
# a hazard pdbart runs at any count: a 20-period fit at bart's default run
twentyFit <- dbarts::bart(
  Surv(t, s) ~ a + b,
  df,
  family = hazard(breaks = seq(0, max(df$t) + 1, length.out = 21L)),
  n.trees = 5L,
  n.threads = 1L,
  seed = 3L,
  keepTrees = TRUE,
  verbose = FALSE
)
expect_equal(length(twentyFit$periods), 20L)
expect_equal(
  dim(dbarts::pdbart(twentyFit, xind = "a", pl = FALSE)$fd[[1L]]),
  c(2000L, 1L, 11L)
)
rm(twentyFit)

# --- refusals ---
# the period is the time axis, not a predictor
expect_identical(pdHazard$xlbs, "a")
expect_identical(
  dbarts::pdbart(hazardFit, levs = list(0.5, 0), pl = FALSE)$xlbs,
  c("a", "b")
)
expect_error(
  dbarts::pdbart(hazardFit, xind = "period", pl = FALSE),
  "time axis"
)
# times only on a survival scale
gaussianFit <- fitSmall(t ~ a + b, df)
expect_error(
  dbarts::pdbart(gaussianFit, times = 1, pl = FALSE),
  "'times' applies"
)
expect_error(
  dbarts::pdbart(aftFit, type = "bart", times = 1, pl = FALSE),
  "'times' applies"
)
expect_error(
  dbarts::pdbart(hazardFit, type = "ev", pl = FALSE),
  "does not take type = \"ev\""
)
expect_error(
  dbarts::pdbart(aftFit, times = -1, pl = FALSE),
  "'times' must be numbers, finite and positive"
)
# a hazard sampler's rows are person-period rows; an aft sampler takes the
# log-time scale when named
expect_error(dbarts::pdbart(hazardFit$fit, pl = FALSE), "hazard sampler")
expect_error(dbarts::pdbart(aftFit$fit, pl = FALSE), "means survival")
pdSampler <- dbarts::pdbart(
  aftFit$fit,
  xind = 1L,
  levs = list(0.5),
  type = "bart",
  pl = FALSE
)
expect_null(pdSampler$times)
rm(gaussianFit, pdSampler)

# --- plots ---
pdf(NULL)
expect_silent(plot(pdHazard))
expect_silent(plot(pdHazard, plot.type = "curves"))
expect_silent(plot(mergedFit))
expect_silent(plot(
  dbarts::pd2bart(
    hazardFit,
    levs = list(c(0.2, 0.7), c(0, 1)),
    times = times,
    pl = FALSE
  ),
  plot.type = "curves"
))
expect_error(plot(mergedFit, plot.type = "curves"), "at least three times")
expect_error(
  plot(
    dbarts::pdbart(aftFit, xind = "a", type = "link", pl = FALSE),
    plot.type = "curves"
  ),
  "times margin"
)
dev.off()
# the labels name the scale and the time read
expect_identical(dbarts:::pdScaleLabel(pdHazard), "survival probability")
expect_identical(
  dbarts:::pdScaleLabel(mergedFit),
  paste0("survival probability at t = ", format(mergedFit$times))
)
expect_identical(
  dbarts:::pdScaleLabel(list(type = "bart", family = "aft")),
  "log time"
)
expect_identical(
  dbarts:::pdScaleLabel(list(type = "cumhaz", times = 1:3)),
  "cumulative hazard"
)

# --- variables, offsets, links and weights on hazard fits ---
# a formula hazard fit varies variables of the data, and an offset() term in
# the varied variable moves with it
termHazard <- fitSmall(
  Surv(t, s) ~ log(a + 1) + b + offset(0.5 * a),
  df,
  family = "hazard"
)
pdTerms <- dbarts::pdbart(
  termHazard,
  xind = "a",
  levs = list(0.7),
  times = times,
  pl = FALSE
)
expect_identical(pdTerms$xlbs, "a")
expect_equal(
  pdTerms$fd[[1L]][,, 1L],
  subjectMean(predict(termHazard, atA(0.7), type = "survival", times = times)),
  check.attributes = FALSE
)
expect_identical(
  dbarts::pdbart(termHazard, levs = list(0.5, 0), pl = FALSE)$xlbs,
  c("a", "b")
)
# times on the period grid read that period
onGrid <- hazardFit$periods[c(10L, 30L)]
expect_equal(
  dbarts::pdbart(
    hazardFit,
    xind = "a",
    levs = list(0.7),
    times = onGrid,
    pl = FALSE
  )$fd[[1L]][,, 1L],
  subjectMean(predict(hazardFit, atA(0.7), type = "survival", times = onGrid)),
  check.attributes = FALSE
)
# the logistic link
logisticHazard <- fitSmall(Surv(t, s) ~ a + b, df, family = "hazard.logistic")
expect_equal(
  dbarts::pdbart(
    logisticHazard,
    xind = "a",
    levs = list(0.7),
    times = times,
    pl = FALSE
  )$fd[[1L]][,, 1L],
  subjectMean(predict(
    logisticHazard,
    atA(0.7),
    type = "survival",
    times = times
  )),
  check.attributes = FALSE
)
# a subject's own offset, a plain vector, follows it: on every subject, under
# a subsample, and across chunks
offsetValues <- runif(n, -0.5, 0.5)
xHazard <- as.matrix(df[, c("a", "b")])
offsetHazard <- fitSmall(
  xHazard,
  Surv(df$t, df$s),
  family = "hazard",
  offset = offsetValues
)
xAt <- xHazard
xAt[, "a"] <- 0.7
expect_equal(
  dbarts::pdbart(
    offsetHazard,
    xind = "a",
    levs = list(0.7),
    times = times,
    pl = FALSE
  )$fd[[1L]][,, 1L],
  subjectMean(predict(
    offsetHazard,
    xAt,
    type = "survival",
    times = times,
    offset = offsetValues
  )),
  check.attributes = FALSE
)
set.seed(8)
pdSubsample <- dbarts::pdbart(
  offsetHazard,
  xind = "a",
  levs = list(0.7),
  times = times,
  n.average.rows = 20L,
  pl = FALSE
)
set.seed(8)
sampled <- sort(sample.int(n, 20L))
expect_equal(
  pdSubsample$fd[[1L]][,, 1L],
  subjectMean(predict(
    offsetHazard,
    xAt[sampled, ],
    type = "survival",
    times = times,
    offset = offsetValues[sampled]
  )),
  check.attributes = FALSE
)
# on other rows a plain-vector offset is refused, as on every family
expect_error(
  dbarts::pdbart(offsetHazard, newdata = xAt[1:10, ], pl = FALSE),
  "fit with a formula and the offset as a column of 'data'"
)
# each subject has its own in every piece
byHand <- simplify2array(lapply(atValues, function(a) {
  xAt[, "a"] <- a
  subjectMean(predict(
    offsetHazard,
    xAt,
    type = "survival",
    times = times,
    offset = offsetValues
  ))
}))
for (bound in c(5e6, 5 * predictions)) {
  expect_equal(
    curvesAt(offsetHazard, xHazard, bound, offset = offsetValues),
    byHand,
    check.attributes = FALSE
  )
}
# one that reads a variable of the data beside other values follows it, and that
# of a matrix fit, which has the same draws, is not of its columns
a <- df$a
mixedHazard <- fitSmall(
  Surv(t, s) ~ a + b,
  df,
  family = "hazard",
  offset = a * offsetValues
)
heldHazard <- fitSmall(
  xHazard,
  Surv(df$t, df$s),
  family = "hazard",
  offset = a * offsetValues
)
byHand <- simplify2array(lapply(atValues, function(a) {
  xAt[, "a"] <- a
  subjectMean(predict(
    heldHazard,
    xAt,
    type = "survival",
    times = times,
    offset = a * offsetValues
  ))
}))
ownRows <- dbarts:::pdbart.base(mixedHazard, TRUE, "pdbart")
for (bound in c(5e6, 5 * predictions)) {
  expect_equal(
    curvesAt(mixedHazard, ownRows, bound),
    byHand,
    check.attributes = FALSE
  )
}
# of the subjects drawn as well
set.seed(8)
pdMixed <- dbarts::pdbart(
  mixedHazard,
  xind = "a",
  levs = list(0.7),
  times = times,
  n.average.rows = 20L,
  pl = FALSE
)
expect_equal(
  pdMixed$fd[[1L]][,, 1L],
  subjectMean(predict(
    heldHazard,
    xAt[sampled, ],
    type = "survival",
    times = times,
    offset = 0.7 * offsetValues[sampled]
  )),
  check.attributes = FALSE
)
# and of the subjects of a fit that dropped some, in either form
kept <- setdiff(11:50, 20:22)
someTimes <- replace(df$t, 20:22, NA)
for (action in list(
  dbarts::na.keepPredictors,
  function(object, ...) stats::na.omit(object)
)) {
  follows <- fitSmall(
    Surv(someTimes, s) ~ a + b,
    df,
    family = "hazard",
    offset = a * offsetValues,
    subset = 11:50,
    na.action = action
  )
  asks <- fitSmall(
    xHazard,
    Surv(someTimes, df$s),
    family = "hazard",
    offset = a * offsetValues,
    subset = 11:50,
    na.action = action
  )
  curve <- function(fit, key) {
    dbarts::pdbart(
      fit,
      xind = key,
      levs = list(0.7),
      times = times,
      pl = FALSE
    )$fd[[1L]][,, 1L]
  }
  expectHand <- function(draws, rows, offset) {
    byHand <- subjectMean(predict(
      asks,
      rows[kept, ],
      type = "survival",
      times = times,
      offset = offset[kept]
    ))
    expect_equal(draws, byHand, check.attributes = FALSE)
  }
  expectHand(curve(follows, "a"), atA(0.7), 0.7 * offsetValues)
  b <- replace(xHazard, cbind(seq_len(n), 2L), 0.7)
  expectHand(curve(follows, "b"), b, a * offsetValues)
  expectHand(curve(asks, "b"), b, a * offsetValues)
  expect_error(curve(asks, "a"), "cannot be evaluated again")
  expect_error(
    predict(asks, xHazard, type = "survival", times = times),
    "give predict an 'offset'"
  )
  expect_error(
    predict(asks, dbarts::at(a = 0.7), type = "survival", times = times),
    "give an 'offset'"
  )
}
expect_error(
  fitSmall(
    xHazard,
    Surv(df$t, df$s),
    xHazard,
    family = "hazard",
    offset = a * offsetValues
  ),
  "give 'offset.test'"
)
rm(kept, someTimes, action, follows, asks, curve, expectHand, b)
rm(heldHazard, ownRows)
rm(a, mixedHazard, pdMixed, byHand, bound, curvesAt, atValues, predictions)
# averaging weights, on both families
subjectWeights <- runif(n)
weightedMean <- function(survival) {
  apply(survival, c(1L, 2L), function(v) sum(v * subjectWeights)) /
    sum(subjectWeights)
}
for (fit in list(aftFit, hazardFit)) {
  expect_equal(
    dbarts::pdbart(
      fit,
      xind = "a",
      levs = list(0.7),
      times = times,
      average.weights = subjectWeights,
      pl = FALSE
    )$fd[[1L]][,, 1L],
    weightedMean(predict(fit, atA(0.7), type = "survival", times = times)),
    check.attributes = FALSE
  )
}
rm(termHazard, pdTerms, onGrid, logisticHazard, offsetValues, xHazard)
rm(offsetHazard, xAt, pdSubsample, sampled, subjectWeights)
rm(weightedMean, fit)

# --- times and the default time, in detail ---
# the times are sorted
expect_identical(
  dbarts::pdbart(
    aftFit,
    xind = "a",
    levs = list(0.5),
    times = c(1.5, 0.3),
    pl = FALSE
  )$times,
  c(0.3, 1.5)
)
# where the curve sits at exactly one half, the midpoint to the next event
expect_equal(dbarts:::pdbart.medianTime(c(1, 2, 3, 4), rep(1, 4)), 2.5)
expect_equal(
  dbarts:::pdbart.medianTime(c(1, 2, 3, 4), rep(1, 4)),
  survfitMedian(c(1, 2, 3, 4), rep(1, 4))
)
# a wrong 'times' is refused before anything is fit
expect_error(
  dbarts::pdbart(df[, c("a", "b")], df$t, times = 1, n.trees = -1L, pl = FALSE),
  "'times' applies"
)
expect_error(
  dbarts::pdbart(
    Surv(t, s) ~ a + b,
    df,
    type = "link",
    times = 1,
    n.trees = -1L,
    pl = FALSE
  ),
  "'times' applies"
)

# --- the plots, in detail ---
pdTwo <- dbarts::pdbart(
  hazardFit,
  xind = "a",
  times = times[1:2],
  pl = FALSE
)
pdf(NULL)
expect_error(plot(pdTwo, plot.type = "curves"), "only 2 were computed")
expect_silent(plot(
  dbarts::pd2bart(
    hazardFit,
    levs = list(c(0.2, 0.7), c(0, 1)),
    times = times,
    pl = FALSE
  ),
  plot.type = "curves",
  ylab = "S"
))
dev.off()
# the dependence view draws the plquants interval in the caller's colors
drawing <- function(...) {
  psFile <- tempfile(fileext = ".ps")
  on.exit(unlink(psFile))
  postscript(psFile)
  plot(pdTwo, ...)
  dev.off()
  grep("^%%", readLines(psFile, warn = FALSE), value = TRUE, invert = TRUE)
}
expect_false(identical(drawing(plquants = c(0.25, 0.75)), drawing()))
expect_false(identical(drawing(cols = c("red", "green")), drawing()))
rm(pdTwo, drawing)

rm(Surv, fitSmall, subjectMean, n, df, atA, aftFit, hazardFit, times)
rm(pdAft, pdHazard, mergedFit, survfitMedian)
