# The scores of one fit to a set of counts, by the rules under "The count
# problems" in the README beside this file. run.R sources this file after
# scoring.R.
#
# f is the log of the expected count at exposure 1. Every score transforms each
# draw first and averages last.

## ------------------------------------------------------- a forecast's scores

# The forecast of each new count y is a mixture over draws: negative binomial
# with log mean `eta`, draws by rows, and one shape a draw. In blocks of rows,
# since the draws by rows of a large set take much memory. Per row:
#   logScore  the log of the probability it gave to y, the mean over draws taken
#             before the log and on its scale, so that it stays finite
#   counted   Czado's (2009, 2.1) coverage of the interval from .025 to .975, by
#             the nonrandomized transform, whose mean is .95 under the truth
#   crps      of one count drawn from each draw
scoreForecast <- function(eta, shape, y, seed, block = 500L) {
  S <- nrow(eta)
  rows <- split(seq_along(y), (seq_along(y) - 1L) %/% block)
  parts <- withSeed(
    seed,
    lapply(rows, function(j) {
      mu <- exp(eta[, j, drop = FALSE])
      each <- rep(y[j], each = S)
      logP <- dnbinom(each, size = shape, mu = mu, log = TRUE)
      below <- pnbinom(each - 1, size = shape, mu = mu)
      upTo <- pnbinom(each, size = shape, mu = mu)
      drawn <- rnbinom(length(mu), size = shape, mu = mu)
      shaped <- function(v) matrix(v, S)
      data.frame(
        logScore = logMeanExp(shaped(logP)),
        counted = countedCoverage(
          colMeans(shaped(below)),
          colMeans(shaped(upTo))
        ),
        crps = crpsRows(shaped(drawn), y[j])
      )
    })
  )
  parts <- do.call(rbind, parts)
  rownames(parts) <- NULL
  parts
}

# The log of each column's mean of exp(x).
logMeanExp <- function(x) {
  top <- apply(x, 2L, max)
  safe <- ifelse(is.finite(top), top, 0)
  top + log(colMeans(exp(x - rep(safe, each = nrow(x)))))
}

# The log scores with those of counts given a probability of 0 set to -708, about
# the log of the smallest number a computer holds in full, or to the lowest the
# forecast gave another count if that is less: as bad as a mean can bear, where
# -Inf would leave nothing to compare.
aboveZero <- function(logScore) {
  zero <- logScore == -Inf
  lowest <- min(log(.Machine$double.xmin), logScore[!zero], na.rm = TRUE)
  ifelse(zero, lowest, logScore)
}

# The transform of y rises evenly from the forecast's probability below y to
# that up to y. Where rounding makes the two one number it is a step.
countedCoverage <- function(below, upTo) {
  at <- function(u) {
    risen <- pmin(pmax((u - below) / (upTo - below), 0), 1)
    ifelse(upTo > below, risen, as.numeric(u >= upTo))
  }
  at(0.975) - at(0.025)
}

## ------------------------------------------------------------- a fit's scores

# What summarizeColumns() gives, for estimates with normal intervals.
normalSummary <- function(estimate, se) {
  s <- data.frame(mean = estimate)
  s[names(tails)] <- lapply(tails, function(at) {
    estimate + stats::qnorm(at) * se
  })
  s
}

# An average effect of one set: its signed error, whether its equal-tailed
# interval holds the truth, and that interval's width.
scoreAverageCount <- function(s, truth) {
  c(
    error = s$mean - truth,
    cover = covers(truth, s$lo, s$hi),
    cover90 = covers(truth, s$lo90, s$hi90),
    width = s$hi - s$lo
  )
}

# The effects over the scored rows, from draws by rows of f with the treatment
# and without: `ratio`, the log of the ratio of the summed expected counts;
# `gap`, the difference of their means; `rowRatio`, each row's log ratio. Each
# is a summary, and `draws` has those of the two averages.
countEffects <- function(treated, untreated) {
  sums <- function(f) rowSums(exp(f))
  draws <- list(
    ratio = log(sums(treated) / sums(untreated)),
    gap = (sums(treated) - sums(untreated)) / ncol(treated)
  )
  c(
    lapply(draws, function(v) summarizeColumns(matrix(v, ncol = 1L))),
    list(rowRatio = summarizeColumns(treated - untreated), draws = draws)
  )
}

scoreCountEffects <- function(effects, fTreated, fUntreated) {
  c(
    ratio = scoreAverageCount(
      effects$ratio,
      log(sum(exp(fTreated)) / sum(exp(fUntreated)))
    ),
    gap = scoreAverageCount(
      effects$gap,
      mean(exp(fTreated) - exp(fUntreated))
    ),
    rowRatio = scoreRows(effects$rowRatio, fTreated - fUntreated)
  )
}

# What a fit of counts is scored on; on real counts, whose f nobody knows, the
# forecast alone, and `tested` is the number of test rows. `fit` holds draws as [chain, draw,
# quantity]: `f` at the new rows, `shape`, and with effects `treated` and
# `untreated`, f at the scored rows. A familiar model has its estimates of f,
# one row of `f`, with their standard errors, `se`, and gives its `effects`.
# Only a fit with `chains` has its chains read.
scoreCounts <- function(d, fit, seed) {
  Q <- pooled(fit$f)
  shape <- as.vector(fit$shape)
  if (is.null(fit$se)) {
    new <- summarizeColumns(Q)
  } else {
    new <- normalSummary(Q[1L, ], fit$se)
    # its forecast is one distribution, which 2,000 counts are drawn from
    Q <- Q[rep(1L, 2000L), , drop = FALSE]
  }
  shift <- if (is.null(d$offsetNew)) 0 else rep(d$offsetNew, each = nrow(Q))
  forecast <- scoreForecast(Q + shift, shape, d$yNew, seed)
  logScore <- aboveZero(forecast$logScore)
  metrics <- c(
    if (!is.null(d$fNew)) {
      c(
        scoreRows(new, d$fNew),
        count.rmse = sqrt(mean((colMeans(exp(Q)) - exp(d$fNew))^2))
      )
    },
    logScore = mean(logScore),
    divergence = if (!is.null(d$logTrue)) mean(d$logTrue) - mean(logScore),
    zeros = sum(forecast$logScore == -Inf),
    crps = mean(forecast$crps),
    count.cover = mean(forecast$counted),
    tested = if (is.null(d$fNew)) length(d$yNew)
  )
  # Poisson counts have a 1 / shape of 0, which no interval of draws can hold
  if (!is.na(d$shape)) {
    s <- summarizeColumns(matrix(1 / shape, ncol = 1L))
    metrics[["invShape.bias"]] <- s$mean - 1 / d$shape
    if (is.finite(d$shape) && s$hi > s$lo) {
      metrics[["invShape.cover"]] <- covers(1 / d$shape, s$lo, s$hi)
    }
  }
  rows <- list(new = cbind(new, forecast))
  read <- list(shape = fit$shape, f = fit$f)
  if (!is.null(d$scored)) {
    effects <- fit$effects
    if (is.null(effects)) {
      effects <- countEffects(pooled(fit$treated), pooled(fit$untreated))
    }
    metrics <- c(metrics, scoreCountEffects(effects, d$fTreated, d$fUntreated))
    rows$effects <- effects$rowRatio
    read <- c(
      read,
      lapply(effects$draws, array, dim = c(dim(fit$f)[1:2], 1L))
    )
  }
  if (isTRUE(fit$chains)) {
    chains <- lapply(read, readChains)
    rows$chains <- t(chains$f)
    metrics <- c(metrics, unlist(lapply(chains, chainMetrics)))
  }
  list(metrics = metrics, rows = rows)
}

# Over one kind of quantity, one or many: the median and the worst R-hat, bulk
# and tail effective draws, and the share that misses the advice of Vehtari and
# others (2021), R-hat below 1.01 and over 400 draws of both kinds. A quantity
# that never moves has none of them, and misses.
chainMetrics <- function(read) {
  met <- read[1L, ] < 1.01 & read[2L, ] > 400 & read[3L, ] > 400
  middle <- apply(read, 1L, stats::median, na.rm = TRUE)
  known <- read[, !is.na(read[1L, ]), drop = FALSE]
  worst <- if (ncol(known) == 0L) {
    rep(NA_real_, 3L)
  } else {
    c(max(known[1L, ]), min(known[2L, ]), min(known[3L, ]))
  }
  c(
    chain = c(rhat = middle[1L], bulk = middle[2L], tail = middle[3L]),
    worst = c(rhat = worst[1L], bulk = worst[2L], tail = worst[3L]),
    missed = mean(!(met %in% TRUE))
  )
}

# The metrics of the chains, which may have no value where a score must.
isChainMetric <- function(names) {
  grepl("^(shape|f|sd|ratio|gap)[.](chain[.]|worst[.]|missed$)", names)
}

## ------------------------------------------------------------ constant rate

# A negative binomial with one mean and one shape, by maximum likelihood, with
# the exposure as offset: the log rate, its standard error and the shape.
# Poisson, a shape of Inf, where the likelihood goes on rising as the shape
# grows, which it does where the counts vary no more than Poisson ones.
constantRate <- function(y, offset = NULL) {
  exposure <- if (is.null(offset)) rep(1, length(y)) else exp(offset)
  if (sum(y) == 0) {
    stop("a constant rate needs one count above 0")
  }
  mean <- exposure * sum(y) / sum(exposure)
  start <- log(sum(y) / sum(exposure))
  if (sum((y - mean)^2 - y) <= 0) {
    return(list(f = start, se = 1 / sqrt(sum(y)), shape = Inf))
  }
  rateAt <- function(shape) {
    b <- start
    for (i in 1:100) {
      mu <- exposure * exp(b)
      information <- sum(mu / (1 + mu / shape))
      step <- sum((y - mu) / (1 + mu / shape)) / information
      # a full step can pass the maximum at small shapes
      b <- b + sign(step) * min(abs(step), 1)
      if (abs(step) < 1e-10) {
        break
      }
    }
    c(b, 1 / sqrt(information))
  }
  logLikelihood <- function(logShape) {
    mu <- exposure * exp(rateAt(exp(logShape))[1L])
    sum(dnbinom(y, size = exp(logShape), mu = mu, log = TRUE))
  }
  best <- stats::optimize(
    logLikelihood,
    log(c(1e-4, 1e6)),
    maximum = TRUE,
    tol = 1e-6
  )
  shape <- exp(best$maximum)
  at <- rateAt(shape)
  list(f = at[1L], se = at[2L], shape = shape)
}
