# The scores of one fit of y = f(x) + s(x) e, by the rules under "The noise
# problems" in the README beside this file. run.R sources this file after
# counts-scoring.R.
#
# A draw d gives a row f_d and s_d. The forecast of a new y is G, the average over
# draws of the normal distribution functions with mean f_d and sd s_d. Nothing here
# is simulated. `f` and `s` are draws by rows.

## ------------------------------------------------------------ the forecast

# One value a row against each draw, and G at it.
inSds <- function(z, f, s) (rep(z, each = nrow(f)) - f) / s
mixtureBelow <- function(z, f, s) colMeans(pnorm(inSds(z, f, s)))

forecastSd <- function(f, s) {
  sqrt(colMeans(s^2) + colMeans(f^2) - colMeans(f)^2)
}

# The value each row's G reaches `p` at. It lies between the least and the greatest
# of the draws' own; Newton's steps that leave the ends found so far are replaced by
# halving. `precision` is in the draws' average sd.
mixtureQuantile <- function(p, f, s, precision = 1e-9) {
  own <- f + stats::qnorm(p) * s
  lo <- apply(own, 2L, min)
  hi <- apply(own, 2L, max)
  size <- colMeans(s)
  # the start is the point of a normal with the forecast's mean and sd
  z <- colMeans(f) + stats::qnorm(p) * forecastSd(f, s)
  z <- pmin(pmax(z, lo), hi)
  open <- which(hi - lo > precision * size)
  for (i in seq_len(200L)) {
    if (length(open) == 0L) {
      break
    }
    at <- z[open]
    fOpen <- f[, open, drop = FALSE]
    sOpen <- s[, open, drop = FALSE]
    gap <- mixtureBelow(at, fOpen, sOpen) - p
    slope <- colMeans(dnorm(inSds(at, fOpen, sOpen)) / sOpen)
    hi[open] <- ifelse(gap >= 0, at, hi[open])
    lo[open] <- ifelse(gap <= 0, at, lo[open])
    to <- at - gap / slope
    outside <- !is.finite(to) | to < lo[open] | to > hi[open]
    to[outside] <- (lo[open] + hi[open])[outside] / 2
    z[open] <- to
    open <- open[abs(to - at) > precision * size[open]]
  }
  z
}

# The log of the chance that a standard normal gives to a..b, which stays finite far
# from its mean: from the tail that is nearer, and from the density where the two
# ends are too close to be told apart there.
logNormalChance <- function(a, b) {
  above <- a + b > 0
  from <- ifelse(above, -b, a)
  to <- ifelse(above, -a, b)
  whole <- pnorm(to, log.p = TRUE)
  less <- whole - pnorm(from, log.p = TRUE)
  close <- is.finite(less) & less < 1e-7
  ifelse(
    close,
    dnorm((from + to) / 2, log = TRUE) + log(to - from),
    whole + log(-expm1(-less))
  )
}

# The continuous ranked probability score of G at y: the mean distance to y less
# half the mean distance between two draws of G. The first has a closed form for a
# normal (Gneiting and Raftery 2007); the second is the area under G (1 - G), as a
# sum over steps that are even in asinh((z - median) / distance between quartiles):
# short in the middle of G and longer away from it, for the long tails that a few
# draws of large sd give it. In nine fits, of default and wilder noise forests, the
# worst of 75 rows each was within 3e-5 of the exact sum over pairs of draws. Draws
# of f in a few heaps were 5 percent off where these lay about 100 sds apart, and 8
# where they lay 300 and more.
mixtureCrps <- function(y, f, s, steps = 40L) {
  z <- inSds(y, f, s)
  toY <- colMeans(s * (2 * dnorm(z) + z * (2 * pnorm(z) - 1)))
  point <- function(p) mixtureQuantile(p, f, s, 0.01)
  middle <- point(0.5)
  size <- point(0.75) - point(0.25)
  from <- asinh((point(1e-6) - middle) / size)
  width <- (asinh((point(1 - 1e-6) - middle) / size) - from) / steps
  area <- numeric(length(y))
  for (i in 0:steps) {
    at <- from + i * width
    G <- mixtureBelow(middle + size * sinh(at), f, s)
    area <- area + G * (1 - G) * size * cosh(at)
  }
  toY - area * width
}

# Each new row's forecast: the interval from the .025 to the .975 point of G, the
# sd, and by what is known of the row
#   simulated  the log of the average density at y, and the exact chance that the
#              interval holds a new y
#   real       the log of the chance G gives to what the recorded outcome stands
#              for, whether the interval holds it, and the CRPS over the training sd
# In blocks of rows, since draws by rows take much memory.
forecastRows <- function(d, f, s, block = 250L) {
  rows <- split(seq_along(d$yNew), (seq_along(d$yNew) - 1L) %/% block)
  parts <- lapply(rows, function(j) {
    f <- f[, j, drop = FALSE]
    s <- s[, j, drop = FALSE]
    y <- d$yNew[j]
    part <- data.frame(
      lo = mixtureQuantile(tails[["lo"]], f, s),
      hi = mixtureQuantile(tails[["hi"]], f, s),
      sd = forecastSd(f, s)
    )
    if (is.null(d$fNew)) {
      chance <- logNormalChance(
        inSds(d$low[j], f, s),
        inSds(d$high[j], f, s)
      )
      part$logScore <- logMeanExp(chance)
      part$held <- covers(y, part$lo, part$hi)
      part$crps <- mixtureCrps(y, f, s) / d$sdTrain
    } else {
      part$logScore <- logMeanExp(
        dnorm(inSds(y, f, s), log = TRUE) - log(s)
      )
      held <- function(end) pnorm(end, d$fNew[j], d$sNew[j])
      part$held <- held(part$hi) - held(part$lo)
    }
    part
  })
  parts <- do.call(rbind, parts)
  rownames(parts) <- NULL
  parts
}

## ------------------------------------------------------------- a fit's scores

# Which tenth of its values each is in, from the lowest; those that are equal in
# the order they stand in.
tenthOf <- function(v) {
  ceiling(10 * rank(v, ties.method = "first") / length(v))
}

byTenth <- function(x, tenth, name) {
  means <- as.vector(tapply(x, factor(tenth, 1:10), mean))
  names(means) <- sprintf("%s.t%02d", name, 1:10)
  means
}

# The variance that a posterior mean has from the length of the run alone, averaged
# over rows: that of the chains' means over their number, the chains being
# independent. The squared error less this is free of it, on average. One chain does
# not tell it.
runVariance <- function(draws) {
  chains <- dim(draws)[1L]
  if (chains < 2L) {
    return(NA_real_)
  }
  means <- colMeans(aperm(draws, c(2L, 1L, 3L)))
  mean(apply(means, 2L, stats::var)) / chains
}

# The new rows whose R-hat and effective draws are read, at most 250, since reading
# them at every row takes longer than the fit. `seed` is the data set's own, so
# that every version is read at the same rows.
chainRows <- function(rows, seed, most = 250L) {
  if (rows <= most) {
    return(seq_len(rows))
  }
  withSeed(seed, sort(sample.int(rows, most)))
}

# What a fit is scored on. `fit` holds draws as [chain, draw, new row]: `f` and `s`.
# One with `ends` has a single draw, its estimates, and gives the summaries of f and
# of log s in place of those of draws. The errors, coverages and widths of s are on
# the log scale. On a real set, where f and s are not known, the forecast alone is
# scored, and `tested` is the number of test rows. `read` is the new rows whose
# R-hat and effective draws are read; all else is of every row.
scoreNoise <- function(d, fit, read = seq_along(d$yNew)) {
  Q <- lapply(fit[c("f", "s")], pooled)
  logS <- log(fit$s)
  new <- fit$ends
  if (is.null(new)) {
    new <- list(f = summarizeColumns(Q$f), sd = summarizeColumns(pooled(logS)))
  }
  forecast <- forecastRows(d, Q$f, Q$s)
  metrics <- if (is.null(d$fNew)) {
    tenth <- tenthOf(forecast$sd)
    width <- (forecast$hi - forecast$lo) / d$sdTrain
    c(
      logScore = mean(forecast$logScore),
      y.rmse = sqrt(mean((colMeans(Q$f) - d$yNew)^2)),
      crps = mean(forecast$crps),
      new.cover = mean(forecast$held),
      new.width = mean(width),
      byTenth(forecast$held, tenth, "new.cover"),
      byTenth(width, tenth, "new.width"),
      tested = length(d$yNew)
    )
  } else {
    true <- dnorm(d$yNew, d$fNew, d$sNew, log = TRUE)
    c(
      scoreRows(new$f, d$fNew),
      sd = scoreRows(new$sd, log(d$sNew)),
      logScore = mean(forecast$logScore) - mean(true),
      new.cover = mean(forecast$held),
      new.width = mean(forecast$hi - forecast$lo),
      if (max(d$sNew) > min(d$sNew)) {
        tenth <- tenthOf(d$sNew)
        c(
          byTenth(forecast$held, tenth, "new.cover"),
          byTenth(new$sd$mean - log(d$sNew), tenth, "sd.bias")
        )
      }
    )
  }
  rows <- list(new = cbind(new$f, sd = new$sd, forecast = forecast))
  if (is.null(fit$ends)) {
    chains <- lapply(list(f = fit$f, sd = logS), function(draws) {
      readChains(draws[,, read, drop = FALSE])
    })
    rows$chains <- c(list(row = read), lapply(chains, t))
    metrics <- c(
      metrics,
      unlist(lapply(chains, chainMetrics)),
      f.chain.var = runVariance(fit$f),
      sd.chain.var = runVariance(logS)
    )
  }
  list(metrics = metrics, rows = rows)
}

## --------------------------------------------------------------- one normal

# One mean and one sd for every row, what stands in for a fit that failed, with the
# usual intervals: t for the mean, chi-squared for the sd, here of its log.
oneNormal <- function(y) {
  n <- length(y)
  v <- sd(y)
  list(
    mean = mean(y),
    sd = v,
    f = c(mean(y), mean(y) + stats::qt(tails, n - 1) * v / sqrt(n)),
    logSd = log(v) + c(0, log((n - 1) / stats::qchisq(1 - tails, n - 1)) / 2)
  )
}
