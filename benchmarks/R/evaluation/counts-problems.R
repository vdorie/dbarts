# The list of count problems, counts-accuracy-1: for choosing among versions of
# the count model by how well they estimate and forecast at the shipped run
# length. The generators, the list, and which of its settings each size runs.
# run.R sources this file after problems.R.
#
# A list is fixed while a study runs. One that is changed takes the next number,
# and a problem that is changed another name.
#
# make(seed, rep, size) returns, for the kind `counts`,
#   x, y, offset       the training rows; the log of the exposure, NULL where it
#                      is 1 throughout
#   xNew, yNew, offsetNew, fNew, logTrue
#                      new rows, the log of their expected count at exposure 1,
#                      and the log of the probability the true distribution gave
#                      to each new count
#   shape              where one shape made the data, Inf for Poisson, or NA
#   treatment, scored, fTreated, fUntreated
#                      with effects: the predictor that is the treatment, the
#                      training rows the average is over, and those rows' log
#                      expected counts with it and without

countList <- "counts-accuracy-1"

# The sizes of the list, each with its own seeds, results and fits: `timing` is
# one fit of each setting, read for its seconds alone.
countSizes <- paste0(countList, c("/quick", "/full", "/timing"))
names(countSizes) <- c("quick", "full", "timing")

## -------------------------------------------------------- one set of counts

# Counts whose expected value at exposure 1 is exp(f), negative binomial with
# `shape` (Inf is Poisson), of which a share `zero` is set to zero as well: the
# first n rows are fitted and the others are new.
countSet <- function(x, f, shape, n, offset = NULL, zero = NULL, one = shape) {
  total <- length(f)
  shift <- if (is.null(offset)) 0 else offset
  p <- if (is.null(zero)) numeric(total) else zero
  mean <- exp(f + shift) / (1 - p)
  y <- rnbinom(total, size = shape, mu = mean)
  if (!is.null(zero)) {
    y[runif(total) < p] <- 0
  }
  logTrue <- log1p(-p) + dnbinom(y, size = shape, mu = mean, log = TRUE)
  logTrue <- ifelse(y == 0 & p > 0, log(p + exp(logTrue)), logTrue)
  fit <- seq_len(n)
  list(
    x = x[fit, , drop = FALSE],
    y = as.numeric(y[fit]),
    offset = offset[fit],
    xNew = x[-fit, , drop = FALSE],
    yNew = as.numeric(y[-fit]),
    offsetNew = offset[-fit],
    fNew = f[-fit],
    logTrue = logTrue[-fit],
    shape = if (length(one) == 1L && !is.na(one)) one else NA_real_
  )
}

uniformPredictors <- function(n, p) {
  x <- matrix(runif(n * p), n, p)
  colnames(x) <- paste0("x", seq_len(p))
  x
}

# Friedman's function on the log scale, with sd .7 (Kowal and Canale 2020, 4.2,
# scale it so). `average` picks the intercept that gives that expected count.
countIntercepts <- c(`0.2` = -1.85, `8` = 1.84, `100` = 4.36)

countFriedman <- function(x, average) {
  a <- countIntercepts[[as.character(average)]]
  a + 0.7 * (surfacesFriedmanMean(x) - 14.41) / 4.881
}

makeCountFriedman <- function(average, shape, n = 1000L, p = 10L) {
  force(c(average, shape, n, p))
  function(seed, rep, size) {
    withSeed(seed, {
      x <- uniformPredictors(n + 1000L, p)
      countSet(x, countFriedman(x, average), shape, n)
    })
  }
}

## ------------------------------------------------------- published designs

# Wuethrich and Buser's (2016) made-up car policies: 500,000 rows with the true
# yearly rate of each. A set is some of them, their claims drawn anew at
# exposure times rate, as Gatti (2026, 4.5) does.
motorPolicies <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      d <- utils::read.csv(
        sourceFile("motor", "MTPL_data.csv"),
        sep = ";",
        stringsAsFactors = TRUE
      )
      cache <<- list(
        x = d[c("age", "ac", "power", "gas", "brand", "area", "dens", "ct")],
        exposure = d$expo,
        rate = d$truefreq
      )
    }
    cache
  }
})

makeMotor <- function(n) {
  force(n)
  function(seed, rep, size) {
    d <- motorPolicies()
    withSeed(seed, {
      rows <- sample.int(length(d$rate), n + 1000L)
      x <- d$x[rows, ]
      rownames(x) <- NULL
      countSet(x, log(d$rate[rows]), Inf, n, log(d$exposure[rows]))
    })
  }
}

# Englert, Ebelt and Chang (2024), section 4: 300 days in each of 128 ZIP codes,
# the exposure a ZIP code's population. The function has the pi of the authors'
# code (sim-study/run-sim.R), which their printed one lacks. The effect of the
# place is left out, and a set is 2,000 of the 38,400 rows; the predictors are
# scaled over all of them.
visitPlaces <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      e <- new.env()
      load(sourceFile("englert2024", "sim-study-data.RData"), e)
      covariance <- diag(10L)
      covariance[1:5, 1:5] <- e$R
      cache <<- list(population = e$population, root = chol(covariance))
    }
    cache
  }
})

makeVisits <- function(seed, rep, size) {
  places <- visitPlaces()
  population <- rep(places$population, 300L)
  total <- length(population)
  withSeed(seed, {
    x <- uniformPredictors(total, 4L)
    z <- matrix(rnorm(10L * total), total) %*% places$root
    z <- apply(z, 2L, function(v) (v - min(v)) / diff(range(v)))
    colnames(z) <- paste0("z", 1:10)
    f <- -10 + drop(x %*% c(-2, -1, 1, 2)) + surfacesFriedmanMean(z) / 5
    rows <- sample.int(total, 2000L)
    x <- cbind(x, z)[rows, ]
    countSet(x, f[rows], 1, 1000L, log(population[rows]))
  })
}

# Klein, Kneib and Lang (2015), section 4.1 and its supplement, E.1: the shape
# differs by row, and with `zeros` a share of the counts is set to zero.
makeKlein <- function(zeros) {
  force(zeros)
  function(seed, rep, size) {
    withSeed(seed, {
      x1 <- sample(seq(1, 6, by = 0.01), 2000L, replace = TRUE)
      x2 <- sample(seq(-3, 3, by = 0.01), 2000L, replace = TRUE)
      f <- log(x1) + 0.3 * x2 * cos(x2)
      shape <- exp(0.1 * exp(0.5 * x1) - 0.5 * asinh(x2))
      zero <- if (zeros) plogis(sin(x1) - 0.2 * x2^2)
      if (zeros) {
        f <- f + log1p(-zero)
      }
      countSet(cbind(x1, x2), f, shape, 1000L, zero = zero, one = NA)
    })
  }
}

# The effects of the training rows in `scored` are those of f with the
# treatment, the predictor z, and without.
withEffects <- function(d, fTreated, fUntreated, scored) {
  fit <- seq_len(nrow(d$x))
  scored <- scored[fit]
  c(
    d,
    list(
      treatment = "z",
      scored = scored,
      fTreated = fTreated[fit][scored],
      fUntreated = fUntreated[fit][scored]
    )
  )
}

# Yadlowsky and others (2021), section 3, setting 1.
makeRates <- function(seed, rep, size) {
  n <- 2000L
  withSeed(seed, {
    x <- matrix(rnorm(10L * n), n)
    x[, 6:10] <- sqrt(0.5) * (x[, 6:10] + rnorm(n))
    x <- pmax(pmin(x, 2), -2)
    colnames(x) <- paste0("x", 1:10)
    z <- rbinom(n, 1L, plogis(-(x[, 1L] + 0.5 * x[, 2L] - 0.5 * x[, 6L])))
    h <- 1.5 * (abs(x[, 1L]) - abs(x[, 6L]))
    treated <- 0.85 + 0.25 * (x[, 1L] + x[, 6L]) + h
    untreated <- 0.95 + h
    f <- ifelse(z == 1L, treated, untreated)
    exposure <- runif(n, 0, 0.75)
    d <- countSet(cbind(x, z), f, Inf, 1000L, log(exposure))
    withEffects(d, treated, untreated, rep(TRUE, n))
  })
}

# The 2016 contest's predictors, treatment and surfaces (Dorie and others 2019)
# with counts for an outcome. The step to log counts and the limit of 3 are
# ours. An expected response is standardized over the file by the responses
# under the treatment each row got, whose counts then average 8.
countContest <- function(surface, draw) {
  d <- acicSurfaces(surface, draw)
  received <- ifelse(d$z == 1, d$mu.1, d$mu.0)
  logCount <- function(m) {
    q <- (m - mean(received)) / sd(received)
    0.7 * pmax(pmin(q, 3), -3)
  }
  a <- log(8 / mean(exp(logCount(received))))
  list(
    z = d$z,
    treated = a + logCount(d$mu.1),
    untreated = a + logCount(d$mu.0)
  )
}

contestShapes <- c(0.3, 2, 20)

# Which of the contest's data sets a repetition is: its surface, its draw and
# the shape. A setting of the full size is all 77 surfaces, one draw of each,
# numbers 2 to 4 for the three shapes in the first study and the next three in
# the next. The quick size has every third surface, always draw 1, the shapes in
# turn.
contestSet <- function(which, rep, size) {
  at <- rep - 1L
  if (size == countSizes[["quick"]]) {
    at <- at %% 25L
    return(c(3L * at + 1L, 1L, at %% 3L + 1L))
  }
  draw <- if (size == countSizes[["full"]]) {
    3L * (at %/% 77L) + which + 1L
  } else {
    1L
  }
  c(at %% 77L + 1L, draw, which)
}

makeContest <- function(which = NULL) {
  force(which)
  function(seed, rep, size) {
    set <- contestSet(which, rep, size)
    d <- countContest(set[1L], set[2L])
    withSeed(seed, {
      rows <- sample.int(length(d$z), 2000L)
      x <- acicPackage()("input_2016")[rows, ]
      rownames(x) <- NULL
      x$z <- as.numeric(d$z[rows])
      treated <- d$treated[rows]
      untreated <- d$untreated[rows]
      f <- ifelse(x$z == 1, treated, untreated)
      s <- countSet(x, f, contestShapes[set[3L]], 1000L)
      withEffects(s, treated, untreated, x$z == 1)
    })
  }
}

## ---------------------------------------------------------------- the list

# `label` is how the report names a setting. `cost` is in core-seconds of a
# default fit, and only orders the jobs.
countProblem <- function(label, make, quick, full, cost, timing = 1L) {
  p <- problem("counts", make, quick, full, cost)
  p$reps <- c(quick, full, timing)
  names(p$reps) <- countSizes
  p$label <- label
  p
}

# The nine of average by shape, and the three with few rows, by name.
countGrid <- expand.grid(shape = c(0.3, 2, 20), average = c(0.2, 8, 100))
countGrid$setting <- paste(countGrid$average, countGrid$shape, sep = "-")
countFew <- countGrid[c(1L, 5L, 9L), ]

countProblems <- c(
  local({
    made <- lapply(seq_len(nrow(countGrid)), function(i) {
      g <- countGrid[i, ]
      countProblem(
        sprintf("grid (%g, %g)", g$average, g$shape),
        makeCountFriedman(g$average, g$shape),
        if (g$setting %in% c("8-2", "100-20")) 25L else 0L,
        100L,
        20
      )
    })
    names(made) <- paste0("grid-", countGrid$setting)
    made
  }),
  local({
    made <- lapply(seq_len(nrow(countFew)), function(i) {
      g <- countFew[i, ]
      countProblem(
        sprintf("few (%g, %g)", g$average, g$shape),
        makeCountFriedman(g$average, g$shape, n = 200L),
        if (g$setting == "0.2-0.3") 25L else 0L,
        100L,
        4
      )
    })
    names(made) <- paste0("few-", countFew$setting)
    made
  }),
  list(
    poisson = countProblem(
      "poisson",
      makeCountFriedman(100, Inf),
      0L,
      100L,
      20
    ),
    wide = countProblem(
      "wide",
      makeCountFriedman(8, 2, p = 100L),
      0L,
      100L,
      20
    ),
    motor = countProblem("motor", makeMotor(10000L), 0L, 100L, 200),
    visits = countProblem("visits", makeVisits, 0L, 100L, 20),
    scatter = countProblem("scatter", makeKlein(FALSE), 0L, 100L, 20),
    zeros = countProblem("zeros", makeKlein(TRUE), 0L, 100L, 20),
    `contest-0.3` = countProblem(
      "contest, shape 0.3",
      makeContest(1L),
      0L,
      77L,
      20
    ),
    `contest-2` = countProblem(
      "contest, shape 2",
      makeContest(2L),
      0L,
      77L,
      20
    ),
    `contest-20` = countProblem(
      "contest, shape 20",
      makeContest(3L),
      0L,
      77L,
      20
    ),
    rates = countProblem("rates", makeRates, 0L, 200L, 20),
    # the quick size's one contest problem, and what replaces `motor` in a study
    # that cuts its cost: neither is among the list's 22 settings
    `contest-quick` = countProblem(
      "contest, three shapes",
      makeContest(),
      25L,
      0L,
      20,
      timing = 0L
    ),
    motor5k = countProblem(
      "motor, 5,000 rows",
      makeMotor(5000L),
      0L,
      100L,
      100,
      timing = 0L
    )
  ),
  realCountProblems()
)

# The settings of a full study, simulated and then real: `motor` at 5,000 rows,
# and the real sets at 5,000 at most, where its protocol cuts them.
countSettings <- function(cut = character()) {
  c(simulatedSettings(cut), realSettings(cut))
}

simulatedSettings <- function(cut = character()) {
  names <- setdiff(names(countProblems), c("contest-quick", "motor5k"))
  names <- setdiff(names, realNames())
  if ("motor" %in% cut) replace(names, names == "motor", "motor5k") else names
}

# The shorter version of a real set has the thousands of its rows in its name.
realSettings <- function(cut = character(), problems = countProblems) {
  all <- realNames(problems)
  short <- grep("^real[0-9.]+k-", all, value = TRUE)
  names <- setdiff(all, short)
  if ("real" %in% cut) {
    long <- sub("^real[0-9.]+k-", "real-", short)
    names[match(long, names)] <- short
  }
  names
}

# The training rows of a setting, by which its cost is reckoned.
countRowsOf <- function(name) {
  if (startsWith(name, "few-")) {
    200
  } else if (startsWith(name, "real")) {
    countProblems[[name]]$rows
  } else {
    switch(name, motor = 10000, motor5k = 5000, 1000)
  }
}
