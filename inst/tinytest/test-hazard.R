# The discrete-time hazard R surface: person-period ingestion sugar over
# the binary families. The family
# adds no engine code - a hazard fit remaps to probit/logistic before any
# family-keyed switch in the engine; the fit's $family records the hazard
# token as specified, every link-keyed generic looks its link up from that
# token, survivalProbabilities dispatches on it, and $periods carries the
# grid. The bitwise reduction gate lives
# in benchmarks/R/hazard-reduction.R; this file covers the surface.

set.seed(517L)
n <- 250L
p <- 3L
x <- matrix(runif(n * p), n, p)
f <- 0.9 * sin(pi * x[, 1L]) + 0.6 * x[, 2L] - 0.4 * x[, 3L]

# a genuinely discrete grid: a small integer number of periods, baseline
# hazard rising over time, covariate effect through f
K <- 6L
baseline <- seq(-2.0, -0.5, length.out = K)
simulate <- function(link) {
  invlink <- if (link == "logistic") plogis else pnorm
  event <- rep(K + 1L, n)
  for (i in seq_len(n)) {
    for (k in seq_len(K)) {
      if (runif(1L) < invlink(baseline[k] + f[i])) {
        event[i] <- k
        break
      }
    }
  }
  cens <- sample.int(K, n, replace = TRUE)
  status <- as.double(event <= cens & event <= K)
  time <- as.double(pmin(event, cens, K))
  list(time = time, status = status)
}

set.seed(11L)
d <- simulate("probit")

fitArgs <- list(
  n.trees = 40L,
  n.burn = 80L,
  n.samples = 150L,
  n.chains = 1L,
  n.threads = 1L,
  keepTrees = TRUE,
  verbose = FALSE,
  seed = 13L
)

# ---- B2: named training predictors (the ordinary matrix-interface spelling,
# bart.Rd:75) are the unnamed fixture's counterpart. The re-expanded design's
# appended period column used to go unnamed on the matrix-training and
# matrix-newdata branches, so a named fit died in predict's column-name match;
# a data.frame training input hit the same branch once bart converted it to
# a named matrix. Small and cheap: only the naming path is under test.
set.seed(929L)
n.named <- 60L
x.named <- matrix(runif(n.named * p), n.named, p)
colnames(x.named) <- c("x1", "x2", "x3")
f.named <- 0.9 *
  sin(pi * x.named[, 1L]) +
  0.6 * x.named[, 2L] -
  0.4 * x.named[, 3L]
event.named <- rep(K + 1L, n.named)
for (i in seq_len(n.named)) {
  for (k in seq_len(K)) {
    if (runif(1L) < pnorm(baseline[k] + f.named[i])) {
      event.named[i] <- k
      break
    }
  }
}
cens.named <- sample.int(K, n.named, replace = TRUE)
d.named <- list(
  time = as.double(pmin(event.named, cens.named, K)),
  status = as.double(event.named <= cens.named & event.named <= K)
)
namedFitArgs <- modifyList(
  fitArgs,
  list(n.trees = 10L, n.burn = 10L, n.samples = 10L)
)

fit.namedMat <- do.call(
  bart,
  c(
    list(x.named, cbind(d.named$time, d.named$status), family = "hazard"),
    namedFitArgs
  )
)
expect_equal(
  colnames(dbarts:::dataPredictors(fit.namedMat$fit$data)),
  c("x1", "x2", "x3", "period")
)
sp.named <- survivalProbabilities(fit.namedMat)
expect_equal(
  dim(sp.named),
  c(nrow(fit.namedMat$yhat.train), length(fit.namedMat$periods), n.named)
)

xn.named <- matrix(runif(4L * p), 4L, p)
colnames(xn.named) <- c("x1", "x2", "x3")
sp.named.mat <- survivalProbabilities(fit.namedMat, newdata = xn.named)
expect_equal(
  dim(sp.named.mat),
  c(nrow(fit.namedMat$yhat.train), length(fit.namedMat$periods), 4L)
)
sp.named.df <- survivalProbabilities(
  fit.namedMat,
  newdata = as.data.frame(xn.named)
)
# a data frame names its rows "1".."n"; the unnamed matrix does not
expect_equal(unname(sp.named.df), sp.named.mat)

# a data.frame training input is coerced to a named matrix by bart, so it
# takes the same branch and must work identically
fit.namedDf <- do.call(
  bart,
  c(
    list(
      as.data.frame(x.named),
      cbind(d.named$time, d.named$status),
      family = "hazard"
    ),
    namedFitArgs
  )
)
sp.namedDf <- survivalProbabilities(fit.namedDf)
expect_equal(dim(sp.namedDf), dim(sp.named))

rm(
  n.named,
  x.named,
  f.named,
  event.named,
  cens.named,
  d.named,
  namedFitArgs,
  fit.namedMat,
  sp.named,
  xn.named,
  sp.named.mat,
  sp.named.df,
  fit.namedDf,
  sp.namedDf,
  i,
  k
)

# ---- both tokens, the grid, and $family as specified ----

fit.probit <- do.call(
  bart,
  c(list(x, cbind(d$time, d$status), family = "hazard"), fitArgs)
)
expect_identical(fit.probit[["family"]], "hazard.probit")
expect_false(is.null(fit.probit[["periods"]]))
expect_equal(fit.probit$periods, sort(unique(d$time)))
# a hazard fit carries no sigma (it is a binary fit under the hood)
expect_true(is.null(fit.probit[["sigma"]]))

fit.logit <- do.call(
  bart,
  c(list(x, cbind(d$time, d$status), family = "hazard.logistic"), fitArgs)
)
expect_identical(fit.logit[["family"]], "hazard.logistic")
expect_false(is.null(fit.logit[["periods"]]))

# hazard.probit is an accepted alias for the probit link
fit.alias <- do.call(
  bart,
  c(list(x, cbind(d$time, d$status), family = "hazard.probit"), fitArgs)
)
expect_identical(fit.alias[["family"]], "hazard.probit")
# same seed/design, so byte-identical to the "hazard" token
expect_equal(fit.alias$yhat.train, fit.probit$yhat.train)

# ---- the plogis lock: the marker design keeps link dispatch correct ----
# type = "ev" transforms the latent by the fit's $family link. A logit-hazard
# fit must use plogis (not the default pnorm) - the wrong number with no error
# had the hazard token been recorded in $family instead of the binary one.
xn <- matrix(runif(4L * p), 4L, p)
xn.exp <- cbind(xn[rep(seq_len(4L), K), ], rep(seq_len(K), each = 4L))
lat.logit <- predict(fit.logit, xn.exp, type = "bart")
ev.logit <- predict(fit.logit, xn.exp, type = "ev")
expect_equal(ev.logit, plogis(lat.logit))
lat.probit <- predict(fit.probit, xn.exp, type = "bart")
ev.probit <- predict(fit.probit, xn.exp, type = "ev")
expect_equal(ev.probit, pnorm(lat.probit))

# ---- Surv ingestion gives an identical fit to the two-column form ----
surv <- structure(
  cbind(time = d$time, status = d$status),
  class = "Surv",
  type = "right"
)
fit.surv <- do.call(bart, c(list(x, surv, family = "hazard"), fitArgs))
expect_identical(fit.surv[["family"]], "hazard.probit")
expect_equal(fit.surv$yhat.train, fit.probit$yhat.train)

# ---- survivalProbabilities shape, range, monotonicity (training) ----
times <- fit.probit$periods
sp <- survivalProbabilities(fit.probit, times)
n.draws <- nrow(fit.probit$yhat.train)
expect_equal(dim(sp), c(n.draws, length(times), n))
expect_true(all(sp >= 0 & sp <= 1))
sp.mean <- apply(sp, c(2L, 3L), mean)
# every posterior-mean curve is non-increasing in t
expect_true(all(apply(sp.mean, 2L, function(curve) all(diff(curve) <= 1e-9))))
# every individual draw's curve is non-increasing too (a cumulative product of
# (1 - hazard) terms in [0, 1])
expect_true(all(sp[, -1L, ] <= sp[, -length(times), ] + 1e-9))
# the default times argument is the training grid
expect_equal(survivalProbabilities(fit.probit), sp)

# ---- survivalProbabilities on newdata expands to the requested grid ----
sp.new <- survivalProbabilities(fit.probit, times, newdata = xn)
expect_equal(dim(sp.new), c(n.draws, length(times), 4L))
expect_true(all(sp.new >= 0 & sp.new <= 1))
# a subset of horizons selects the matching survival columns
sp.sub <- survivalProbabilities(fit.probit, times[c(1L, 3L)], newdata = xn)
expect_equal(sp.sub[, 1L, ], sp.new[, 1L, ])
expect_equal(sp.sub[, 2L, ], sp.new[, 3L, ])

# ---- keepTrees is required (the training design is ragged) ----
fit.notrees <- do.call(
  bart,
  c(
    list(x, cbind(d$time, d$status), family = "hazard"),
    modifyList(fitArgs, list(keepTrees = FALSE))
  )
)
expect_false(is.null(fit.notrees[["periods"]]))
expect_error(
  survivalProbabilities(fit.notrees, times),
  "keepTrees"
)

# ---- breaks: integer count and explicit boundary vector ----
fit.k <- do.call(
  bart,
  c(
    list(x, cbind(d$time, d$status), family = quote(hazard(breaks = 3L))),
    fitArgs
  )
)
expect_true(length(fit.k$periods) <= 3L)
fit.b <- do.call(
  bart,
  c(
    list(
      x,
      cbind(d$time, d$status),
      family = quote(hazard(breaks = c(0, 2, 4, 6)))
    ),
    fitArgs
  )
)
expect_equal(fit.b$periods, c(2, 4, 6))

# a fractional single-value breaks is refused, naming the argument, rather
# than silently truncated (coerceOrError's integer branch)
expect_error(
  do.call(
    bart,
    c(
      list(
        x,
        cbind(d$time, d$status),
        family = quote(hazard(breaks = 3.5))
      ),
      fitArgs
    )
  ),
  "'breaks' must be a whole number; got '3.5'",
  fixed = TRUE
)

# ---- offset / weight replication follow the binary policy ----
# a non-unit probit weight is refused after replication (the binary policy);
# an integer-count logistic weight is accepted
expect_error(
  do.call(
    bart,
    c(
      list(
        x,
        cbind(d$time, d$status),
        family = "hazard",
        weights = runif(n) + 0.5
      ),
      fitArgs
    )
  ),
  "weight"
)
fit.wt <- do.call(
  bart,
  c(
    list(
      x,
      cbind(d$time, d$status),
      family = "hazard.logistic",
      weights = rep(1L, n)
    ),
    fitArgs
  )
)
expect_identical(fit.wt[["family"]], "hazard.logistic")

# ---- refusals: conflicting family, a non-Surv formula response ----
# family = "hazard" with a formula response never wrapped in Surv() is
# refused for lack of one, not for the interface itself
expect_error(
  bart(d$time ~ x, family = "hazard", verbose = FALSE),
  "survival::Surv"
)
# a Surv response with an explicitly conflicting family errors
expect_error(
  bart(x, surv, family = "gaussian", n.chains = 1L, verbose = FALSE),
  "aft|hazard"
)

# ---- the formula interface takes a Surv left-hand side too (dec-B97):
# ---- formula vs matrix bitwise-identical, subset honored, auto -> aft ----
if (requireNamespace("survival", quietly = TRUE)) {
  hazard.df <- data.frame(x1 = x[, 1L], x2 = x[, 2L], x3 = x[, 3L])
  hazard.df$surv <- survival::Surv(d$time, d$status)

  fit.formula <- do.call(
    bart,
    c(list(surv ~ x1 + x2 + x3, hazard.df, family = "hazard"), fitArgs)
  )
  expect_identical(fit.formula[["family"]], "hazard.probit")
  expect_identical(fit.formula[["periods"]], fit.probit[["periods"]])
  expect_identical(unname(fit.formula$yhat.train), fit.probit$yhat.train)

  # 'subset' via the formula honors the same rows a hand-subsetted matrix
  # fit would use, bitwise (dec-B97: applied BEFORE person-period expansion,
  # unlike aft's, since the expanded row indices no longer mean anything)
  sub <- seq.int(1L, n, by = 2L)
  fit.formula.sub <- do.call(
    bart,
    c(
      list(surv ~ x1 + x2 + x3, hazard.df, family = "hazard", subset = sub),
      fitArgs
    )
  )
  fit.matrix.sub <- do.call(
    bart,
    c(
      list(
        x[sub, , drop = FALSE],
        survival::Surv(d$time[sub], d$status[sub]),
        family = "hazard"
      ),
      fitArgs
    )
  )
  expect_identical(
    unname(fit.formula.sub$yhat.train),
    fit.matrix.sub$yhat.train
  )

  # the matrix interface's own 'subset' argument (dbarts()'s hazard block,
  # which subsets covariates/time/status/offset/weights BEFORE the
  # person-period expansion) matches the same hand-subsetted fit bitwise
  fit.matrix.subsetArg <- do.call(
    bart,
    c(
      list(
        x,
        survival::Surv(d$time, d$status),
        family = "hazard",
        subset = sub
      ),
      fitArgs
    )
  )
  expect_identical(fit.matrix.subsetArg$yhat.train, fit.matrix.sub$yhat.train)

  # the formula interface accepts 'test' too: person-period expanded on the
  # SAME training grid, coded against the SAME pre-expansion columns
  # dbartsData() already built data@x.test from - bitwise-identical to the
  # matrix interface's own 'test' acceptance (standalone below) at the same
  # seed, both training and stored test draws
  xn.df <- as.data.frame(xn)
  colnames(xn.df) <- c("x1", "x2", "x3")
  fit.formula.test <- do.call(
    bart,
    c(
      list(surv ~ x1 + x2 + x3, hazard.df, family = "hazard", test = xn.df),
      fitArgs
    )
  )
  fit.matrix.test <- do.call(
    bart,
    c(
      list(x, survival::Surv(d$time, d$status), family = "hazard", test = xn),
      fitArgs
    )
  )
  expect_identical(
    unname(fit.formula.test$yhat.train),
    fit.matrix.test$yhat.train
  )
  expect_identical(
    unname(fit.formula.test$yhat.test),
    fit.matrix.test$yhat.test
  )
  expect_identical(
    unname(survivalProbabilities(fit.formula.test)),
    survivalProbabilities(fit.matrix.test)
  )

  # a written test = NULL is no test set, as for every other family: the fit
  # is the one with no 'test' at all, at both doors
  fit.matrix.noTest <- do.call(
    bart,
    c(list(x, cbind(d$time, d$status), family = "hazard"), fitArgs)
  )
  fit.matrix.nullTest <- do.call(
    bart,
    c(
      list(x, cbind(d$time, d$status), family = "hazard", test = NULL),
      fitArgs
    )
  )
  expect_identical(fit.matrix.nullTest$yhat.train, fit.matrix.noTest$yhat.train)
  expect_null(fit.matrix.nullTest$yhat.test)
  sampler.nullTest <- dbarts(
    x,
    cbind(d$time, d$status),
    family = "hazard",
    test = NULL,
    n.trees = 5L
  )
  expect_equal(NROW(sampler.nullTest$data@x.test), 0L)

  # family = "auto" with a Surv response always dispatches to aft (Decision
  # 2), never to hazard - the hazard family stays explicit on both interfaces
  fit.formula.autoAft <- do.call(
    bart,
    c(list(surv ~ x1 + x2 + x3, hazard.df), fitArgs)
  )
  expect_identical(fit.formula.autoAft[["family"]], "aft")

  # a PRE-BUILT dbartsData object carrying the same Surv attributes
  # (dbartsData(Surv(...) ~ ., data), called directly) is a legitimate
  # explicit family = "hazard" request too, not the unsupported-interface
  # case the matrix-interface guard otherwise refuses
  dataObj <- dbartsData(surv ~ x1 + x2 + x3, hazard.df)
  fit.dataObj.hazard <- do.call(
    bart,
    c(list(dataObj, family = "hazard"), fitArgs)
  )
  expect_identical(fit.dataObj.hazard[["family"]], "hazard.probit")
  expect_identical(fit.dataObj.hazard$yhat.train, fit.formula$yhat.train)
  # the same route with NO Surv attributes still refuses an explicit hazard
  dataObjPlain <- dbartsData(x1 ~ x2, hazard.df)
  expect_error(
    bart(dataObjPlain, family = "hazard", verbose = FALSE),
    "matrix interface"
  )
}

# ---- the matrix interface's own 'test': person-period expanded on the SAME
# ---- training grid, bitwise-identical to re-expansion via
# ---- survivalProbabilities() on a keepTrees = TRUE twin, no keepTrees needed,
# ---- asked for by sample = "test"; no newdata is always the training subjects
fit.htest <- do.call(
  bart,
  c(
    list(x, cbind(d$time, d$status), family = "hazard", test = xn),
    modifyList(fitArgs, list(keepTrees = FALSE))
  )
)
expect_true(!is.null(fit.htest[["yhat.test"]]))
sp.stored <- survivalProbabilities(fit.htest, sample = "test")
sp.reexpand <- survivalProbabilities(fit.probit, newdata = xn)
expect_identical(sp.stored, sp.reexpand)
# a test set never changes what the call with no newdata returns: the
# training subjects, which on a fit kept without trees need them, the refusal
# naming the way to the test subjects the fit stored
expect_error(
  survivalProbabilities(fit.htest),
  paste0(
    "requires the trees; refit with keepTrees = TRUE, or, for the test ",
    "subjects the fit stored, which need none, give sample = \"test\""
  ),
  fixed = TRUE
)
# a fit with no test set names no such way
fit.hbare <- fit.probit
fit.hbare$fit <- NULL
expect_error(
  survivalProbabilities(fit.hbare),
  "requires the trees; refit with keepTrees = TRUE",
  fixed = TRUE
)
expect_false(grepl(
  "sample",
  tryCatch(survivalProbabilities(fit.hbare), error = conditionMessage),
  fixed = TRUE
))
# nor does a call with newdata, which sample = "test" cannot accompany: the
# refusal names only the trees, even on a fit that stored a test set
msg <- tryCatch(
  survivalProbabilities(fit.htest, newdata = xn),
  error = conditionMessage
)
expect_true(grepl(
  "requires the trees; refit with keepTrees = TRUE",
  msg,
  fixed = TRUE
))
expect_false(grepl("sample", msg, fixed = TRUE))
# sample = "test" on a fit kept without trees and without a test set cannot be
# answered by newdata either, which replays the trees: the refusal names what
# does work, a test set at the fit or the trees to give the subjects as newdata
expect_error(
  survivalProbabilities(fit.hbare, sample = "test"),
  "no test set rode the fit call (refit with a test set, or with keepTrees = TRUE to give the subjects as 'newdata')",
  fixed = TRUE
)
# a fit with its trees does take them as newdata
expect_error(
  survivalProbabilities(fit.probit, sample = "test"),
  "no test set rode the fit call (give the subjects as 'newdata' instead)",
  fixed = TRUE
)
# and on a fit kept with trees and a test set it is the training subjects
fit.htest.k <- do.call(
  bart,
  c(
    list(x, cbind(d$time, d$status), family = "hazard", test = xn),
    fitArgs
  )
)
sp.train <- survivalProbabilities(fit.htest.k)
expect_identical(dim(sp.train)[3L], n)
expect_identical(dim(sp.stored)[3L], nrow(xn))
expect_equal(
  unname(sp.train),
  unname(survivalProbabilities(fit.htest.k, newdata = x)),
  tolerance = 1e-12
)
expect_equal(
  survivalProbabilities(fit.htest.k, sample = "test"),
  survivalProbabilities(fit.htest.k, newdata = xn),
  tolerance = 1e-12
)
expect_identical(
  survivalProbabilities(fit.htest.k, sample = "train"),
  sp.train
)
# the two subject sets are not mixed, and a test set must exist to be read
for (named in c("train", "test")) {
  # sample picks among the fit's own subjects, newdata gives other ones, and
  # naming either value beside newdata is refused, with or without a test set
  for (fit.named in list(fit.htest.k, fit.probit)) {
    expect_error(
      survivalProbabilities(fit.named, newdata = xn, sample = named),
      "'sample' picks the fit's own subjects, the training ones or with sample = \"test\" the stored test ones, and 'newdata' gives other subjects; give one or the other",
      fixed = TRUE
    )
  }
}
expect_error(
  survivalProbabilities(fit.probit, sample = "test"),
  "no test set rode the fit call",
  fixed = TRUE
)
expect_error(
  survivalProbabilities(fit.htest.k, sample = "validation"),
  "sample must be in 'train', 'test'",
  fixed = TRUE
)
fit.hdropped <- fit.htest.k
fit.hdropped$yhat.test <- NULL
expect_error(
  survivalProbabilities(fit.hdropped, sample = "test"),
  "'keepFits' == FALSE",
  fixed = TRUE
)
rm(fit.hbare, fit.hdropped)

# an offset with no newdata, off the stored test grid and with no trees
# (dec-B340): the subject's own comes off the latent draws, the new one goes
# on, then the link - the same curves as replaying the trees at the test
# subjects with that offset, which a twin kept with trees can do
offsets.new <- c(0.5, -1, 0.25, 1)
fit.hoff <- do.call(
  bart,
  c(
    list(
      x,
      cbind(d$time, d$status),
      family = "hazard",
      test = xn,
      offset = 0.3,
      offset.test = c(0.1, -0.2, 0.3, 0.4)
    ),
    modifyList(fitArgs, list(keepTrees = TRUE))
  )
)
fit.hoff.bare <- fit.hoff
fit.hoff.bare$fit <- NULL
sp.off.stored <- survivalProbabilities(
  fit.hoff.bare,
  offset = offsets.new,
  sample = "test"
)
expect_equal(
  sp.off.stored,
  survivalProbabilities(fit.hoff, newdata = xn, offset = offsets.new - 0.3),
  tolerance = 1e-12
)
expect_equal(
  survivalProbabilities(fit.hoff.bare, offset = 2, sample = "test"),
  survivalProbabilities(fit.hoff, newdata = xn, offset = 2 - 0.3),
  tolerance = 1e-12
)
# the offset changes the curves, and the fit's own offset given back does not
expect_false(isTRUE(all.equal(
  sp.off.stored,
  survivalProbabilities(fit.hoff, sample = "test")
)))
expect_equal(
  survivalProbabilities(
    fit.hoff.bare,
    offset = c(0.1, -0.2, 0.3, 0.4),
    sample = "test"
  ),
  survivalProbabilities(fit.hoff, sample = "test"),
  tolerance = 1e-12
)
expect_identical(
  tryCatch(
    survivalProbabilities(fit.hoff.bare, offset = 1:3, sample = "test"),
    error = conditionMessage
  ),
  "'offset' must be one number or one per test subject (4)"
)
# under "train" an offset replaces the training subjects' own (0.3 here), one
# value or one per subject, by replaying the trees; the test subjects' offset
# is not theirs
offsets.train <- runif(n, -1, 1)
expect_equal(
  unname(survivalProbabilities(fit.hoff, offset = offsets.train)),
  unname(survivalProbabilities(
    fit.hoff,
    newdata = x,
    offset = offsets.train - 0.3
  )),
  tolerance = 1e-12
)
expect_equal(
  unname(survivalProbabilities(fit.hoff, offset = 2)),
  unname(survivalProbabilities(fit.hoff, newdata = x, offset = 2 - 0.3)),
  tolerance = 1e-12
)
expect_equal(
  survivalProbabilities(fit.hoff, offset = 0.3),
  survivalProbabilities(fit.hoff),
  tolerance = 1e-12
)
expect_identical(
  tryCatch(
    survivalProbabilities(fit.hoff, offset = 1:3),
    error = conditionMessage
  ),
  paste0(
    "'offset' must be one number or one per training subject (",
    nrow(x),
    ")"
  )
)
expect_error(
  survivalProbabilities(fit.hoff.bare, offset = 1),
  "requires the trees; refit with keepTrees = TRUE, or, for the test",
  fixed = TRUE
)
# a missing value in an offset given with no newdata is its subject's
# na.action to answer, as it is at newdata (dec-B482): the default and na.fail
# refuse in newdata's words, na.pass and na.exclude return the subject with NA
# curves, and na.omit drops it, for the test subjects off the stored grid and
# the training subjects through the trees
hazardMissing <- list(train = c(2L, 5L), test = 2L)
hazardOffsets <- list(train = offsets.train, test = offsets.new)
for (set in names(hazardMissing)) {
  given <- hazardOffsets[[set]]
  given[hazardMissing[[set]]] <- NA
  here <- function(object = fit.hoff, ...) {
    survivalProbabilities(object, offset = given, sample = set, ...)
  }
  there <- function(...) {
    survivalProbabilities(
      fit.hoff,
      newdata = if (set == "train") x else xn,
      offset = given - 0.3,
      ...
    )
  }
  messageOf <- function(expr) tryCatch(expr, error = conditionMessage)
  expect_identical(
    messageOf(here()),
    "'offset' has missing values; use na.action = na.pass to return NA for them, or na.omit to drop them"
  )
  expect_identical(messageOf(here()), messageOf(there()), info = set)
  expect_identical(
    messageOf(here(na.action = na.fail)),
    "'offset' has missing values, which na.action = na.fail refuses"
  )
  expect_identical(
    messageOf(here(na.action = na.fail)),
    messageOf(there(na.action = na.fail)),
    info = set
  )
  for (name in c("pass", "omit", "exclude")) {
    action <- get(paste0("na.", name), asNamespace("stats"))
    info <- paste(set, name)
    expect_equal(
      unname(here(na.action = action)),
      unname(there(na.action = action)),
      tolerance = 1e-12,
      info = info
    )
    kept <- here(na.action = action)
    numSubjects <- length(given)
    if (name == "omit") {
      expect_equal(
        dim(kept)[length(dim(kept))],
        numSubjects - length(hazardMissing[[set]]),
        info = info
      )
      expect_false(anyNA(kept), info = info)
    } else {
      expect_equal(dim(kept)[length(dim(kept))], numSubjects, info = info)
      expect_identical(
        unname(which(apply(is.na(kept), length(dim(kept)), any))),
        hazardMissing[[set]],
        info = info
      )
    }
  }
}
# every subject set aside: NA curves for all of them, or none
for (set in c("train", "test")) {
  numSubjects <- length(hazardOffsets[[set]])
  allMissing <- rep(NA_real_, numSubjects)
  pass <- survivalProbabilities(
    fit.hoff,
    offset = allMissing,
    sample = set,
    na.action = na.pass
  )
  expect_equal(dim(pass)[length(dim(pass))], numSubjects)
  expect_true(all(is.na(pass)))
  omitted <- survivalProbabilities(
    fit.hoff,
    offset = allMissing,
    sample = set,
    na.action = na.omit
  )
  expect_equal(dim(omitted)[length(dim(omitted))], 0L)
}
# the test subjects need no trees, and a lone NA is an error whatever the action
for (action in list(na.pass, na.omit, na.exclude)) {
  expect_equal(
    survivalProbabilities(
      fit.hoff.bare,
      offset = replace(offsets.new, 2L, NA),
      sample = "test",
      na.action = action
    ),
    survivalProbabilities(
      fit.hoff,
      offset = replace(offsets.new, 2L, NA),
      sample = "test",
      na.action = action
    ),
    tolerance = 1e-12
  )
}
expect_error(
  survivalProbabilities(
    fit.hoff,
    offset = NA_real_,
    na.action = na.pass
  ),
  "'offset' has missing values"
)
rm(fit.hoff, fit.hoff.bare, sp.off.stored, offsets.new, offsets.train)
# a non-hazard, non-aft fit is refused by survivalProbabilities
fit.gauss <- bart(
  x,
  f + rnorm(n),
  n.trees = 20L,
  n.burn = 30L,
  n.samples = 30L,
  n.chains = 1L,
  verbose = FALSE,
  seed = 7L
)
expect_error(survivalProbabilities(fit.gauss, times = 1), "aft")
# xbart does not fit hazard (its family vector is the refusal)
expect_error(xbart(x, f + rnorm(n), family = "hazard"), "should be one of")

# ---- seeded recovery: fitted survival tracks the truth ----
set.seed(202L)
d.rec <- simulate("logistic")
fit.rec <- do.call(
  bart,
  c(
    list(x, cbind(d.rec$time, d.rec$status), family = "hazard.logistic"),
    fitArgs
  )
)
# true survival curve S(k | x) = prod_{j<=k} (1 - h(j | x)) on the grid
trueHaz <- plogis(outer(baseline, f, "+")) # K x n
trueSurv <- apply(1 - trueHaz, 2L, cumprod) # K x n
estSurv <- apply(
  survivalProbabilities(fit.rec, seq_len(K)),
  c(2L, 3L),
  mean
) # K x n
# the fitted survival surface tracks the truth across (period, subject) cells
expect_true(cor(as.vector(estSurv), as.vector(trueSurv)) > 0.75)
# higher-risk subjects (larger f) survive less: the high-f half has lower mean
# fitted survival than the low-f half (a robust directional check; f is
# nonlinear, so a per-cell correlation understates the recovery)
highRisk <- f > median(f)
expect_true(mean(estSurv[, highRisk]) < mean(estSurv[, !highRisk]))

# ---- an offset fit's curves carry its offset: the training subjects replay
# the fit's own, S is the cumulative product of the stored hazards over each
# subject's at-risk periods, and newdata takes the fit's offset re-evaluated
# there or the one given for its subjects
set.seed(31L)
n.off <- 40L
x.off <- x[seq_len(n.off), ]
o.off <- rep(c(-1, 1), n.off / 2L)
fit.off <- do.call(
  dbarts::bart,
  c(
    list(
      x.off,
      cbind(d$time[seq_len(n.off)], d$status[seq_len(n.off)]),
      family = "hazard",
      offset = o.off
    ),
    replace(fitArgs, c("n.trees", "n.burn", "n.samples"), list(10L, 10L, 20L))
  )
)
sp.off <- survivalProbabilities(fit.off)
ev.off <- extract(fit.off, type = "ev")
subject.off <- cumsum(
  dbarts:::dataPredictors(fit.off$fit$data)[, ncol(dbarts:::dataPredictors(
    fit.off$fit$data
  ))] ==
    1
)
for (i in seq_len(n.off)) {
  atRisk <- sum(subject.off == i)
  # draws x periods, one column a subject at risk in one period has
  manual <- matrix(
    t(apply(1 - ev.off[, subject.off == i, drop = FALSE], 1L, cumprod)),
    ncol = atRisk
  )
  expect_equal(
    as.vector(sp.off[, seq_len(atRisk), i]),
    as.vector(manual),
    tolerance = 1e-12
  )
}
# the per-subject training vector applies to a newdata of as many subjects
expect_equal(
  unname(survivalProbabilities(fit.off, newdata = x.off)),
  unname(sp.off),
  tolerance = 1e-12
)
expect_equal(
  unname(survivalProbabilities(
    fit.off,
    newdata = x.off[1:3, ],
    offset = o.off[1:3]
  )),
  unname(sp.off[,, 1:3]),
  tolerance = 1e-12
)
expect_error(
  survivalProbabilities(fit.off, newdata = x.off[1:3, ]),
  "give survivalProbabilities an 'offset' for them",
  fixed = TRUE
)
# an offset with no newdata replaces the fit's at the training subjects
# (dec-B340): the same curves as newdata = the training predictors given it
expect_equal(
  survivalProbabilities(fit.off, offset = o.off),
  sp.off,
  tolerance = 1e-12
)
expect_equal(
  unname(survivalProbabilities(fit.off, offset = 1)),
  unname(survivalProbabilities(
    fit.off,
    newdata = x.off,
    offset = rep(1, n.off) - o.off
  )),
  tolerance = 1e-12
)
expect_error(
  survivalProbabilities(fit.off, offset = 1:3),
  "one per training subject",
  fixed = TRUE
)
rm(n.off, x.off, o.off, fit.off, sp.off, ev.off, subject.off, i, atRisk, manual)

# ---- a missing time or status is a missing response, as in coxph: the
# na.action drops the subject (the fit equals one on the complete subjects,
# on the matrix interface and a formula alike) or fails
time.na <- d$time
status.na <- d$status
time.na[3L] <- NA
status.na[5L] <- NA
complete.na <- !is.na(time.na) & !is.na(status.na)
naArgs <- replace(
  fitArgs,
  c("n.trees", "n.burn", "n.samples", "keepTrees"),
  list(5L, 5L, 10L, FALSE)
)
fit.naOmit <- do.call(
  dbarts::bart,
  c(
    list(
      x,
      cbind(time.na, status.na),
      family = "hazard",
      na.action = na.omit
    ),
    naArgs
  )
)
fit.complete <- do.call(
  dbarts::bart,
  c(
    list(
      x[complete.na, ],
      cbind(time.na, status.na)[complete.na, ],
      family = "hazard"
    ),
    naArgs
  )
)
expect_identical(
  unname(fit.naOmit$yhat.train),
  unname(fit.complete$yhat.train)
)
expect_identical(fit.naOmit$periods, fit.complete$periods)
expect_error(
  do.call(
    dbarts::bart,
    c(
      list(
        x,
        cbind(time.na, status.na),
        family = "hazard",
        na.action = na.fail
      ),
      naArgs
    )
  ),
  "missing values in object",
  fixed = TRUE
)
if (requireNamespace("survival", quietly = TRUE)) {
  d.na <- data.frame(x, time = time.na, status = status.na)
  fit.naFormula <- do.call(
    dbarts::bart,
    c(
      list(
        survival::Surv(time, status) ~ .,
        data = d.na,
        family = "hazard",
        na.action = na.omit
      ),
      naArgs
    )
  )
  expect_identical(
    unname(fit.naFormula$yhat.train),
    unname(fit.complete$yhat.train)
  )
  # the subject missing only its status drops the rows its time puts it at
  # risk in, and the one missing its time its first-period row, on both
  # interfaces
  expect_identical(
    length(fit.naOmit$na.action),
    as.integer(time.na[5L]) + 1L
  )
  expect_identical(
    as.vector(unclass(fit.naOmit$na.action)),
    as.vector(unclass(fit.naFormula$na.action))
  )
  # a missing time alone is a missing response as a missing status is: under
  # na.pass both interfaces refuse it
  d.naTime <- data.frame(x, time = time.na, status = d$status)
  expect_error(
    do.call(
      dbarts::bart,
      c(
        list(
          survival::Surv(time, status) ~ .,
          data = d.naTime,
          family = "hazard",
          na.action = na.pass
        ),
        naArgs
      )
    ),
    "response contains missing values",
    fixed = TRUE
  )
  expect_error(
    do.call(
      dbarts::bart,
      c(
        list(
          x,
          cbind(time.na, d$status),
          family = "hazard",
          na.action = na.pass
        ),
        naArgs
      )
    ),
    "response contains missing values",
    fixed = TRUE
  )
  rm(d.na, d.naTime, fit.naFormula)
}
rm(time.na, status.na, complete.na, naArgs, fit.naOmit, fit.complete)
