# The evaluation suite's scoring: docs/plans/README.md, Studies, Metrics and
# stopping rules, one function a rule. test.R holds each to an answer known by
# hand or in closed form.
#
# Draws are [chain, draw, quantity] arrays. Coverage and bias are signed: bias
# is estimate minus truth, and a coverage is read as its distance from the
# nominal level, on either side.

nominal <- 0.95
tails <- c(lo = 0.025, hi = 0.975, lo90 = 0.05, hi90 = 0.95)

# R-hat and effective draws are the package's own (R/diagnostics.R), read from
# this checkout so that an arm of another library is scored by the same code.
diagnostics <- local({
  e <- new.env(parent = asNamespace("stats"))
  sys.source(file.path(harnessDir(), "../../../R/diagnostics.R"), e)
  e
})

pooled <- function(draws) {
  d <- dim(draws)
  matrix(draws, d[1L] * d[2L], d[3L])
}

## --------------------------------------------------------- one data set

# Posterior mean and equal-tailed ends of each column.
summarizeColumns <- function(Q) {
  ends <- apply(Q, 2L, stats::quantile, probs = tails, names = FALSE)
  data.frame(
    mean = colMeans(Q),
    lo = ends[1L, ],
    hi = ends[2L, ],
    lo90 = ends[3L, ],
    hi90 = ends[4L, ]
  )
}

covers <- function(truth, lo, hi) as.numeric(lo <= truth & truth <= hi)

# Error, coverage, width and bias of a set of quantities, over its rows.
scoreRows <- function(s, truth) {
  c(
    rmse = sqrt(mean((s$mean - truth)^2)),
    cover = mean(covers(truth, s$lo, s$hi)),
    cover90 = mean(covers(truth, s$lo90, s$hi90)),
    width = mean(s$hi - s$lo),
    bias = mean(s$mean - truth)
  )
}

# The continuous ranked probability score of each row's draws, the mean
# distance to y less half the mean distance between two draws.
crpsRows <- function(Q, y) {
  S <- nrow(Q)
  sorted <- apply(Q, 2L, sort.int)
  colMeans(abs(sorted - rep(y, each = S))) -
    colSums(sorted * (2 * seq_len(S) - S - 1)) / S^2
}

# Predictive draws are made in blocks of rows, since draws by rows does not fit
# in memory at the largest sets. f holds draws of the mean at the new rows.
scoreReal <- function(f, sigma, y, sdTrain, seed, block = 500L) {
  Q <- pooled(f)
  rows <- split(seq_along(y), (seq_along(y) - 1L) %/% block)
  parts <- withSeed(
    seed,
    lapply(rows, function(j) {
      predictive <- Q[, j, drop = FALSE] +
        rnorm(nrow(Q) * length(j), 0, as.vector(sigma))
      s <- summarizeColumns(predictive)
      s$mean <- colMeans(Q[, j, drop = FALSE])
      s$crps <- crpsRows(predictive, y[j])
      s
    })
  )
  s <- do.call(rbind, parts)
  list(
    metrics = c(scoreRows(s, y), crps = mean(s$crps) / sdTrain),
    rows = s
  )
}

# p is the posterior mean probability; one of exactly 0 or 1 is moved by the
# spacing of doubles, which bounds its log loss at 36.
scoreYesNo <- function(p, y) {
  eps <- .Machine$double.eps
  inside <- pmin(pmax(p, eps), 1 - eps)
  r <- rank(p)
  events <- sum(y == 1)
  c(
    logLoss = -mean(ifelse(y == 1, log(inside), log1p(-inside))),
    brier = mean((p - y)^2),
    auc = (sum(r[y == 1]) - events * (events + 1) / 2) /
      (events * (length(y) - events))
  )
}

# Counts: `density` holds the predictive probability of each observed count at
# each draw, `predictive` draws of the counts.
scoreCounts <- function(density, predictive, y) {
  s <- summarizeColumns(predictive)
  c(
    logScore = -mean(log(colMeans(density))),
    crps = mean(crpsRows(predictive, y)),
    cover = mean(covers(y, s$lo, s$hi))
  )
}

# An average effect: the normal interval, which summary() of a bartc fit
# prints, and the equal-tailed one beside it. `sdY` puts the error and length
# in sds of the outcome in the report; both are kept in its own units.
scoreAverage <- function(draws, truth) {
  s <- summarizeColumns(matrix(draws, ncol = 1L))
  half <- stats::qnorm(tails[["hi"]]) * sd(draws)
  half90 <- stats::qnorm(tails[["hi90"]]) * sd(draws)
  c(
    error = s$mean - truth,
    cover = covers(truth, s$mean - half, s$mean + half),
    cover90 = covers(truth, s$mean - half90, s$mean + half90),
    coverTails = covers(truth, s$lo, s$hi),
    length = 2 * half
  )
}

# Effects of the units in `scored`: the average and the individual ones.
scoreEffects <- function(icate, tau) {
  Q <- pooled(icate)
  s <- summarizeColumns(Q)
  average <- scoreAverage(rowMeans(Q), mean(tau))
  individual <- scoreRows(s, tau)
  names(average) <- paste0("ate.", names(average))
  names(individual) <- paste0("ite.", names(individual))
  list(metrics = c(average, individual), rows = s)
}

# Each group's average effect over its scored units, in sds of the outcome, and
# the sds of the group terms, whose draws are [chain, draw, term].
scoreGroups <- function(icate, tau, g, sdDraws, sdGroup, sdY) {
  Q <- pooled(icate)
  g <- droplevels(g)
  effects <- vapply(
    levels(g),
    function(l) rowMeans(Q[, g == l, drop = FALSE]),
    numeric(nrow(Q))
  )
  byGroup <- scoreRows(
    summarizeColumns(effects / sdY),
    as.vector(tapply(tau, g, mean)) / sdY
  )
  s <- summarizeColumns(pooled(sdDraws))
  c(
    stats::setNames(byGroup, paste0("group.", names(byGroup))),
    groupSd.rmse = sqrt(mean((s$mean - sdGroup)^2)),
    groupSd.cover = mean(covers(sdGroup, s$lo, s$hi))
  )
}

## -------------------------------------------------------- chains settled

# The worst R-hat, bulk and tail effective draws over quantities, and whether
# they are settled: four chains, below 1.01, above 400 (Vehtari 2021). A
# quantity that never moves has no R-hat, and is not settled.
mixingOf <- function(draws) {
  read <- vapply(
    seq_len(dim(draws)[3L]),
    function(j) {
      x <- t(matrix(draws[,, j], dim(draws)[1L]))
      c(
        diagnostics$splitRhat(x),
        diagnostics$essBulk(x),
        diagnostics$essTail(x)
      )
    },
    numeric(3L)
  )
  worst <- c(
    rhat = max(read[1L, ]),
    essBulk = min(read[2L, ]),
    essTail = min(read[3L, ])
  )
  settled <- dim(draws)[1L] >= 4L &&
    isTRUE(worst[[1L]] < 1.01 && worst[[2L]] > 400 && worst[[3L]] > 400)
  c(worst, settled = as.numeric(settled))
}

## ------------------------------------------------------- over data sets

estimate <- function(value, error, df = Inf, lo = NA_real_, hi = NA_real_) {
  if (is.na(lo) && is.finite(error)) {
    half <- stats::qt(0.975, df) * error
    lo <- value - half
    hi <- value + half
  }
  c(estimate = value, error = error, lo = lo, hi = hi)
}

# A mean over data sets and its Monte Carlo error (Morris 2019, Table 6).
meanOver <- function(x) {
  estimate(mean(x), sd(x) / sqrt(length(x)), length(x) - 1)
}

# The coverage of one effect a data set.
shareOver <- function(x) {
  estimate(mean(x), sqrt(mean(x) * (1 - mean(x)) / length(x)))
}

resampled <- function(n, statistic, draws = 2000L) {
  withSeed(
    1L,
    vapply(
      seq_len(draws),
      function(i) statistic(sample.int(n, replace = TRUE)),
      0
    )
  )
}

# The root mean square over data sets of an average effect's error.
rootMeanSquareOver <- function(error) {
  s <- resampled(length(error), function(i) sqrt(mean(error[i]^2)))
  ends <- stats::quantile(s, c(0.025, 0.975), names = FALSE)
  estimate(sqrt(mean(error^2)), sd(s), lo = ends[1L], hi = ends[2L])
}

# The log ratio of two arms' root mean square errors of an average effect, its
# interval from resampling the data sets, pairs kept together.
rootRatioOver <- function(error, reference) {
  statistic <- function(i) log(sum(error[i]^2) / sum(reference[i]^2)) / 2
  s <- resampled(length(error), statistic)
  ends <- stats::quantile(s, c(0.025, 0.975), names = FALSE)
  estimate(statistic(seq_along(error)), sd(s), lo = ends[1L], hi = ends[2L])
}

# A paired difference. Where every pair agrees the spread is not estimated, so
# the error is NA and never 0.
pairedOver <- function(x, reference) {
  d <- x - reference
  if (length(d) < 2L || sd(d) == 0) {
    return(estimate(mean(d), NA_real_))
  }
  meanOver(d)
}

# Splits of one data set share rows: Nadeau and Bengio (2003).
splitsOver <- function(x, testToTrain) {
  J <- length(x)
  error <- if (J < 2L) NA_real_ else sqrt(stats::var(x) * (1 / J + testToTrain))
  estimate(mean(x), error, J - 1)
}

# Across real data sets, one reading each: the mean, its interval from
# resampling the sets, and Wilcoxon's signed-rank test.
setsOver <- function(x) {
  s <- resampled(length(x), function(i) mean(x[i]))
  ends <- stats::quantile(s, c(0.025, 0.975), names = FALSE)
  c(
    estimate(mean(x), sd(s), lo = ends[1L], hi = ends[2L]),
    wilcoxon = suppressWarnings(stats::wilcox.test(x)$p.value)
  )
}

# "not resolved": the half-width is missing or above the precision the plan
# stated. With none stated there is nothing to miss.
resolvedLabel <- function(e, precision) {
  half <- unname(e["hi"] - e["lo"]) / 2
  if (is.na(half)) {
    "not resolved: no pair disagrees"
  } else if (is.na(precision)) {
    ""
  } else if (half > precision) {
    "not resolved"
  } else {
    ""
  }
}
