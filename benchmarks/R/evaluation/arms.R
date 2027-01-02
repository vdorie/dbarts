# The evaluation suite's arms: what is compared. An arm names a package, the
# library it is loaded from (NULL is the caller's), the function here that
# calls it, and that call's arguments. Everything not named is as shipped.
#
#   stream   the sampler's seed stream: a second one makes the same settings a
#            new run on the same data. No seed depends on an arm's name.
#   long     run at 1, 2, 4, 8 and 16 times the length, each a fit and a row of
#            its own, on the first 10 repetitions of longProblems
#   against  the arm it is read against, or the arms
#   kinds    the kinds of problem it is for
#   fixed    what a version of the count model holds fixed by its definition, as
#            "shape", which then has no chains to judge. Said here, before any
#            fit, and never read from the draws.
arm <- function(
  fit = "fitDbarts",
  args = list(),
  package = "dbarts",
  library = NULL,
  stream = 1L,
  long = FALSE,
  against = if (long) "default.long" else "default",
  kinds = c("known", "real", "effects", "groups", "counts", "noise"),
  fixed = character()
) {
  as.list(environment())
}

arms <- list(
  default = arm(),
  again = arm(stream = 2L),
  trees10 = arm(args = list(n.trees = 10L)),
  trees20 = arm(args = list(n.trees = 20L)),
  trees50 = arm(args = list(n.trees = 50L)),
  trees100 = arm(args = list(n.trees = 100L)),
  trees200 = arm(args = list(n.trees = 200L)),
  trees500 = arm(args = list(n.trees = 500L)),
  # the shipped count of 75 trees given about the time 200 take, as 2.5 times
  # the shipped chains: 4 in bart(), 10 in bartc()
  chains10 = arm(
    args = list(n.chains = 10L),
    against = c("trees200", "default"),
    kinds = c("known", "real")
  ),
  chains25 = arm(
    args = list(n.chains = 25L),
    against = c("trees200", "default"),
    kinds = "effects"
  ),
  default.long = arm(long = TRUE),
  trees200.long = arm(args = list(n.trees = 200L), long = TRUE),
  BART = arm("fitBART", package = "BART", kinds = c("known", "real")),
  stochtree = arm(
    "fitStochtree",
    package = "stochtree",
    kinds = c("known", "real")
  ),
  # the settings of the published studies (published.csv); the contest's BART
  # saw its factors as indicators; heHahn's 200 trees are not that paper's, whose
  # own script has the 30 of heHahn30 (README.md)
  chipman = arm(
    args = list(
      n.trees = 200L,
      n.chains = 1L,
      n.burn = 1000L,
      n.samples = 3000L
    )
  ),
  heHahn = arm(
    args = list(
      n.trees = 200L,
      n.chains = 1L,
      n.burn = 1000L,
      n.samples = 2500L
    )
  ),
  heHahn30 = arm(
    args = list(
      n.trees = 30L,
      n.chains = 1L,
      n.burn = 1000L,
      n.samples = 2500L
    )
  ),
  hahn = arm(args = list(n.trees = 200L, method.trt = "none")),
  hahnScore = arm(args = list(n.trees = 200L)),
  contest = arm(
    args = list(
      n.trees = 200L,
      n.chains = 1L,
      n.burn = 100L,
      n.samples = 1000L,
      factors = "indicators",
      method.trt = "none"
    )
  ),
  # the familiar models of counts, yardsticks beside a study's versions and
  # never among its comparisons; `rate` also stands in for a fit that failed
  rate = arm("fitRate", package = "stats", kinds = "counts"),
  linear = arm("fitLinearCounts", package = "MASS", kinds = "counts"),
  additive = arm("fitAdditiveCounts", package = "mgcv", kinds = "counts"),
  # those of the noise list: BART with one sd, an additive model of f and of log s,
  # and f and s themselves, which only a simulated setting knows; `oneNormal` stands
  # in for a fit that failed
  constantNoise = arm(args = list(variance = FALSE), kinds = "noise"),
  additiveNoise = arm("fitAdditiveNoise", package = "mgcv", kinds = "noise"),
  truth = arm("fitTruth", package = "stats", kinds = "noise"),
  oneNormal = arm("fitOneNormal", package = "stats", kinds = "noise")
)

# The versions of `noise-prior`, the study of a variance forest's default prior. A
# chisq() prior of sigma^2 is split over the 40 trees so that their product keeps its
# mean; what it then says of a row's log s before data is two numbers, the sd,
# `spread`, which the df alone sets, and the center, here a multiple of `sigest`. This
# is the `quant` that gives a center.
noiseQuant <- function(df, center, n.trees = 40) {
  each <- 2 / (1 - (1 - 2 / df)^(1 / n.trees))
  raised <- n.trees * (log(each / 2) - digamma(each / 2)) / 2
  stats::pchisq(df * (center / exp(raised))^2, df, lower.tail = FALSE)
}

# By spread in hundredths, the df that gives it; 3 is today's.
noiseSpreads <- c(
  `18` = 16.45,
  `26` = 8.44,
  `37` = 4.74,
  `52` = 3,
  `74` = 2.25,
  `105` = 2.024
)

# `lm26`, `lm58` and `lm100` are centered at .26, .58 and 1 times a linear model's
# residual sd, which is what `sigest` is unless it is given; `sdy` at the sd of y.
noisePrior <- function(spread, center) {
  df <- noiseSpreads[[spread]]
  times <- c(lm26 = 0.26, lm58 = 0.58, lm100 = 1, sdy = 1)[[center]]
  quant <- noiseQuant(df, times)
  c(
    list(family = bquote(gaussian(sigma = chisq(.(df), .(quant))))),
    if (center == "sdy") list(sigest = quote(sd(data$outcome.)))
  )
}

noisePriorArms <- local({
  grid <- expand.grid(
    center = c("lm26", "lm58", "lm100", "sdy"),
    spread = names(noiseSpreads),
    stringsAsFactors = FALSE
  )
  # today's is the default
  grid <- grid[!(grid$spread == "52" & grid$center == "lm58"), ]
  made <- Map(
    function(spread, center) {
      arm(args = noisePrior(spread, center), kinds = "noise")
    },
    grid$spread,
    grid$center
  )
  names(made) <- paste0("spread", grid$spread, "-", grid$center)
  ks <- c(k3 = 3, k5 = 5, k10 = 10)
  today <- lapply(ks, function(k) arm(args = list(k = k), kinds = "noise"))
  narrow <- lapply(ks, function(k) {
    arm(args = c(list(k = k), noisePrior("26", "sdy")), kinds = "noise")
  })
  names(narrow) <- paste0(names(ks), "-spread26-sdy")
  c(made, today, narrow)
})

# The default's prior on another seed, its chains started from the sd of y in place
# of the linear model's: the quantile of the first that is the default's scale. It is
# shown beside a study and never compared.
quantFromSdY <- function(data) {
  usual <- dbarts::dbarts(outcome. ~ ., data)$data@sigma
  stats::pchisq(
    stats::qchisq(0.1, 3) * (usual / sd(data$outcome.))^2,
    3,
    lower.tail = FALSE
  )
}
arms <- c(
  arms,
  noisePriorArms,
  list(
    `default-from-sdy` = arm(
      args = list(
        family = quote(gaussian(sigma = chisq(3, quantFromSdY(data)))),
        sigest = quote(sd(data$outcome.))
      ),
      stream = 2L,
      kinds = "noise"
    )
  )
)

longProblems <- c("friedman", "friedmanLow", "hahn500", "acicYesNo30")
longRepetitions <- 10L
longLengths <- c(1, 2, 4, 8, 16)

# Each fit function returns, as [chain, draw, quantity] arrays, `f` (the mean
# or probability at the new rows) and `sigma` for predictions, or `icate` over
# the scored rows for effects, with `sigma`, the group sds `sdGroup` and the
# interval `population` where they apply. A fit of counts returns what
# scoreCounts() takes, one of the noise list what scoreNoise() does. Calls are built on names, so that a
# recorded call does not hold the data.

asDraws <- function(x) array(x, c(dim(x), 1L))

fitDbarts <- function(d, args, seed, length) {
  switch(
    d$kind,
    effects = fitEffects(d, args, seed, length),
    groups = fitGroups(d, args, seed, length),
    counts = fitCounts(d, args, seed, length),
    noise = fitNoise(d, args, seed, length),
    fitPredictions(d, args, seed, length)
  )
}

# A length of 1 passes nothing, so the fit is the shipped one.
lengthArguments <- function(length) {
  if (length == 1) {
    return(list())
  }
  shipped <- formals(dbarts::bart)
  list(
    n.burn = as.integer(round(eval(shipped$n.burn) * length)),
    n.samples = as.integer(round(eval(shipped$n.samples) * length))
  )
}

fitPredictions <- function(d, args, seed, length) {
  data <- d$x
  data$outcome. <- d$y
  test <- d$xNew
  fit <- eval(as.call(c(
    quote(dbarts::bart),
    quote(outcome. ~ .),
    quote(data),
    test = quote(test),
    verbose = FALSE,
    seed = seed,
    n.threads = 1L,
    keepTrainingFits = FALSE,
    lengthArguments(length),
    args
  )))
  list(
    f = dbarts::extract(fit, "ev", sample = "test", combineChains = FALSE),
    sigma = if (!d$yesno) {
      asDraws(dbarts::extract(fit, "sigma", combineChains = FALSE))
    }
  )
}

fitEffects <- function(d, args, seed, length) {
  estimand <- if (is.null(d$estimand)) "ate" else d$estimand
  predicts <- !is.null(d$xNew)
  # bartc() makes its data before bart() could read `factors`
  if (identical(args$factors, "indicators")) {
    d$x <- as.data.frame(dbarts::makeModelMatrixFromDataFrame(d$x))
    args$factors <- NULL
  }
  fit <- eval(
    as.call(c(
      quote(bartCause::bartc),
      quote(y),
      quote(z),
      quote(x),
      estimand = estimand,
      verbose = FALSE,
      seed = seed,
      n.threads = 1L,
      if (predicts) list(keepTrees = TRUE),
      lengthArguments(length),
      args
    )),
    d[c("x", "y", "z")]
  )
  icate <- bartCause::extract(
    fit,
    "icate",
    sample = "all",
    combineChains = FALSE
  )
  sigma <- if (!d$yesno) {
    asDraws(dbarts::extract(fit$fit.rsp, "sigma", combineChains = FALSE))
  }
  list(
    f = if (predicts) {
      new <- d$xNew
      new$z <- d$zNew
      stats::predict(fit, new, type = "mu", combineChains = FALSE)
    },
    icate = icate[,, d$scored, drop = FALSE],
    sigma = sigma,
    population = if (!is.na(d$population)) {
      unlist(summary(fit)$estimates[1L, c("estimate", "ci.lower", "ci.upper")])
    }
  )
}

fitGroups <- function(d, args, seed, length) {
  data <- d$x
  data[c("y", "z", "g")] <- d[c("y", "z", "g")]
  other <- data
  other$z <- 1 - other$z
  iterations <- eval(formals(stan4bart::stan4bart)$iter)
  # the paper's formula puts treatment in both parts, of which each fit warns
  fit <- eval(as.call(c(
    quote(stan4bart::stan4bart),
    quote(y ~ bart(. - g) + (1 + z | g)),
    quote(data),
    test = quote(other),
    seed = seed,
    cores = 1L,
    if (length != 1) list(iter = as.integer(iterations * length)),
    if (length(args) > 0L) list(bart_args = args)
  )))
  mean <- function(sample) {
    draws <- dbarts::extract(
      fit,
      "ev",
      sample = sample,
      combine_chains = FALSE
    )
    aperm(draws[d$scored, , , drop = FALSE], 3:1)
  }
  sign <- 2 * d$z[d$scored] - 1
  icate <- mean("train") - mean("test")
  covariance <- dbarts::extract(fit, "Sigma", combine_chains = FALSE)$g
  sds <- lapply(1:2, function(j) t(sqrt(covariance[j, j, , ])))
  sigma <- t(dbarts::extract(fit, "sigma", combine_chains = FALSE))
  list(
    icate = sweep(icate, 3L, sign, "*"),
    sigma = asDraws(unname(sigma)),
    sdGroup = array(unlist(sds), c(dim(sds[[1L]]), 2L))
  )
}

## ---------------------------------------------------------------- counts

# The rows a fit of counts predicts, at exposure 1: the new ones and, with
# effects, the scored training rows with the treatment and without.
countTestRows <- function(d) {
  if (is.null(d$scored)) {
    return(d$xNew)
  }
  treated <- d$x[d$scored, , drop = FALSE]
  untreated <- treated
  treated[[d$treatment]] <- 1
  untreated[[d$treatment]] <- 0
  rbind(d$xNew, treated, untreated)
}

# The draws of f at those rows, [chain, draw, row], by what each row is for.
splitCountRows <- function(d, f) {
  new <- nrow(d$xNew)
  scored <- sum(d$scored)
  at <- function(from, count) f[,, from + seq_len(count), drop = FALSE]
  c(
    list(f = at(0L, new)),
    if (scored > 0L) {
      list(treated = at(new, scored), untreated = at(new + scored, scored))
    }
  )
}

# `args` may name a family of its own, as quote(nbinom(shape = 2)). A set whose
# exposure is 1 throughout gives no offset, as its user would not.
fitCounts <- function(d, args, seed, length) {
  data <- d$x
  data$outcome. <- d$y
  test <- countTestRows(d)
  logExposure <- d$offset
  fit <- eval(as.call(c(
    quote(dbarts::bart),
    quote(outcome. ~ .),
    quote(data),
    test = quote(test),
    if (is.null(args$family)) list(family = "nbinom"),
    if (!is.null(logExposure)) {
      list(offset = quote(logExposure), offset.test = 0)
    },
    verbose = FALSE,
    seed = seed,
    n.threads = 1L,
    lengthArguments(length),
    args
  )))
  f <- dbarts::extract(fit, "bart", sample = "test", combineChains = FALSE)
  shape <- dbarts::extract(fit, "shape", combineChains = FALSE)
  c(
    splitCountRows(d, f),
    list(shape = array(shape, c(dim(f)[1:2], 1L)), chains = TRUE)
  )
}

# What a familiar model gives at the rows X of countTestRows(): the estimate of
# f with its standard error, and with effects those of their averages, by the
# delta method. Nothing is drawn: where a class had no counts its coefficient
# has a very large error, and a draw of it an expected count without bound.
familiarResult <- function(d, X, coefficients, covariance, shape) {
  f <- drop(X %*% coefficients)
  errorOf <- function(G) sqrt(pmax(rowSums((G %*% covariance) * G), 0))
  new <- seq_len(nrow(d$xNew))
  result <- list(
    f = array(f[new], c(1L, 1L, length(new))),
    se = errorOf(X[new, , drop = FALSE]),
    shape = array(shape, c(1L, 1L, 1L))
  )
  if (is.null(d$scored)) {
    return(result)
  }
  scored <- sum(d$scored)
  treated <- length(new) + seq_len(scored)
  untreated <- treated + scored
  # the sum of the expected counts at some rows, and its slopes
  total <- function(rows) sum(exp(f[rows]))
  slopes <- function(rows) crossprod(exp(f[rows]), X[rows, , drop = FALSE])
  summaryOf <- function(estimate, G) normalSummary(estimate, errorOf(G))
  result$effects <- list(
    ratio = summaryOf(
      log(total(treated) / total(untreated)),
      slopes(treated) / total(treated) - slopes(untreated) / total(untreated)
    ),
    gap = summaryOf(
      (total(treated) - total(untreated)) / scored,
      (slopes(treated) - slopes(untreated)) / scored
    ),
    rowRatio = summaryOf(
      f[treated] - f[untreated],
      X[treated, , drop = FALSE] - X[untreated, , drop = FALSE]
    )
  )
  result
}

# One mean and one shape.
fitRate <- function(d, args, seed, length) {
  rate <- constantRate(d$y, d$offset)
  X <- matrix(1, nrow(countTestRows(d)))
  familiarResult(d, X, rate$f, matrix(rate$se^2), rate$shape)
}

# What the other two are fitted to: a missing value becomes the training rows'
# median or commonest level, and so does a level they lack; a predictor with one
# value goes.
familiarRows <- function(d) {
  test <- countTestRows(d)
  train <- d$x
  for (name in names(train)) {
    x <- train[[name]]
    if (is.numeric(x)) {
      usual <- stats::median(x, na.rm = TRUE)
      train[[name]][is.na(x)] <- usual
      test[[name]][is.na(test[[name]])] <- usual
    } else {
      counted <- table(x)
      usual <- names(counted)[which.max(counted)]
      levels <- names(counted)[counted > 0L]
      asKnown <- function(v) {
        v <- as.character(v)
        factor(ifelse(v %in% levels, v, usual), levels)
      }
      train[[name]] <- asKnown(x)
      test[[name]] <- asKnown(test[[name]])
    }
    if (length(unique(train[[name]])) < 2L) {
      train[[name]] <- NULL
      test[[name]] <- NULL
    }
  }
  names <- names(train)
  train$outcome. <- d$y
  train$offset. <- if (is.null(d$offset)) 0 else d$offset
  test$offset. <- 0
  list(train = train, test = test, names = names)
}

fitLinearCounts <- function(d, args, seed, length) {
  rows <- familiarRows(d)
  formula <- stats::reformulate(c(rows$names, "offset(offset.)"), "outcome.")
  fit <- MASS::glm.nb(formula, rows$train)
  X <- stats::model.matrix(
    stats::delete.response(stats::terms(fit)),
    rows$test,
    xlev = fit$xlevels
  )
  known <- !is.na(stats::coef(fit))
  familiarResult(
    d,
    X[, known, drop = FALSE],
    stats::coef(fit)[known],
    stats::vcov(fit, complete = FALSE),
    fit$theta
  )
}

# A shrunken curve for each numeric predictor of more than 10 values, its size
# limited where the rows are few for the number of curves; a random effect for a
# factor of more than 2 levels.
additiveTerms <- function(rows, rowsPerCurve) {
  curved <- vapply(
    rows$train[rows$names],
    function(x) is.numeric(x) && length(unique(x)) > 10L,
    NA
  )
  size <- nrow(rows$train) %/% (rowsPerCurve * max(sum(curved), 1L))
  size <- max(4L, min(10L, size))
  vapply(
    rows$names,
    function(name) {
      if (curved[[name]]) {
        sprintf("s(%s, bs = \"ts\", k = %d)", name, size)
      } else if (nlevels(rows$train[[name]]) > 2L) {
        sprintf("s(%s, bs = \"re\")", name)
      } else {
        name
      }
    },
    ""
  )
}

fitAdditiveCounts <- function(d, args, seed, length) {
  rows <- familiarRows(d)
  terms <- additiveTerms(rows, 2L)
  fit <- mgcv::bam(
    stats::reformulate(c(terms, "offset(offset.)"), "outcome."),
    family = mgcv::nb(),
    data = rows$train,
    discrete = TRUE
  )
  familiarResult(
    d,
    stats::predict(fit, rows$test, type = "lpmatrix"),
    stats::coef(fit),
    stats::vcov(fit),
    fit$family$getTheta(TRUE)
  )
}

## ------------------------------------------- noise that differs between rows

# Every setting of a version goes in `args` as bart() takes it: `variance` for the
# forest of the noise, as quote(varianceForest(n.trees = 20L)), which without one is
# the shipped TRUE; a prior as quote(chi(3, 1)); `formula` for a forest() term, as
# quote(outcome. ~ forest(., n.perturb.cuts = 5L)). With variance = FALSE every row
# has the one sd.
fitNoise <- function(d, args, seed, length) {
  data <- d$x
  data$outcome. <- d$y
  test <- d$xNew
  fit <- eval(as.call(c(
    quote(dbarts::bart),
    if (is.null(args$formula)) list(formula = quote(outcome. ~ .)),
    data = quote(data),
    test = quote(test),
    if (is.null(args$variance)) list(variance = TRUE),
    verbose = FALSE,
    seed = seed,
    n.threads = 1L,
    keepTrainingFits = FALSE,
    lengthArguments(length),
    args
  )))
  draws <- function(...) dbarts::extract(fit, ..., combineChains = FALSE)
  f <- draws("ev", sample = "test")
  s <- if (is.null(fit$s.test)) {
    array(draws("sigma"), dim(f))
  } else {
    draws("sigma", sample = "test")
  }
  list(f = f, s = s)
}

# The estimates of f and s at the new rows and the summaries of f and of log s, for
# what is not fitted by draws.
noiseEstimates <- function(f, s, ends) {
  one <- function(v) array(v, c(1L, 1L, length(v)))
  list(f = one(f), s = one(s), ends = ends)
}

fitOneNormal <- function(d, args, seed, length) {
  o <- oneNormal(d$y)
  n <- nrow(d$xNew)
  every <- function(v) {
    names(v) <- c("mean", names(tails))
    as.data.frame(as.list(v))[rep(1L, n), ]
  }
  ends <- list(f = every(o$f), sd = every(o$logSd))
  noiseEstimates(rep(o$mean, n), rep(o$sd, n), ends)
}

fitTruth <- function(d, args, seed, length) {
  ends <- list(f = normalSummary(d$fNew, 0), sd = normalSummary(log(d$sNew), 0))
  noiseEstimates(d$fNew, d$sNew, ends)
}

# The additive model has a normal's mean and the log of its sd as sums of curves,
# made as fitAdditiveCounts() makes them, with normal intervals. The outcome is put
# on an sd of 1, since the model holds its sd above .01.
fitAdditiveNoise <- function(d, args, seed, length) {
  rows <- familiarRows(d)
  size <- sd(d$y)
  rows$train$outcome. <- d$y / size
  terms <- additiveTerms(rows, 4L)
  fit <- mgcv::gam(
    list(stats::reformulate(terms, "outcome."), stats::reformulate(terms)),
    family = mgcv::gaulss(),
    data = rows$train,
    # the usual one takes 15 times as long with two sums of 15 curves
    optimizer = "efs"
  )
  at <- stats::predict(fit, rows$test, se.fit = TRUE)
  above <- exp(at$fit[, 2L])
  s <- size * (0.01 + above)
  # the sd is .01 more than the exponential of what is additive
  ends <- list(
    f = normalSummary(size * at$fit[, 1L], size * at$se.fit[, 1L]),
    sd = normalSummary(log(s), at$se.fit[, 2L] * above / (0.01 + above))
  )
  noiseEstimates(size * at$fit[, 1L], s, ends)
}

## ------------------------------------------------------------ other packages

# The two other BART packages at their defaults, one chain each.
fitBART <- function(d, args, seed, length) {
  name <- if (d$yesno) "pbart" else "gbart"
  utils::capture.output(
    fit <- withSeed(
      seed,
      do.call(
        getExportedValue("BART", name),
        c(list(x.train = d$x, y.train = d$y, x.test = d$xNew), args)
      )
    )
  )
  f <- if (d$yesno) fit$prob.test else fit$yhat.test
  kept <- nrow(f)
  list(
    f = array(f, c(1L, dim(f))),
    sigma = if (!d$yesno) array(utils::tail(fit$sigma, kept), c(1L, kept, 1L))
  )
}

fitStochtree <- function(d, args, seed, length) {
  general <- list(random_seed = seed, num_threads = 1L)
  if (d$yesno) {
    general$outcome_model <- stochtree::OutcomeModel("binary", "probit")
  }
  fit <- stochtree::bart(
    X_train = d$x,
    y_train = d$y,
    X_test = d$xNew,
    general_params = c(general, args)
  )
  f <- t(fit$y_hat_test)
  list(
    f = array(if (d$yesno) pnorm(f) else f, c(1L, dim(f))),
    sigma = if (!d$yesno) {
      array(sqrt(fit$sigma2_global_samples), c(1L, nrow(f), 1L))
    }
  )
}
