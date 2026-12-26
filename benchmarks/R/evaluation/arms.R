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
arm <- function(
  fit = "fitDbarts",
  args = list(),
  package = "dbarts",
  library = NULL,
  stream = 1L,
  long = FALSE,
  against = if (long) "default.long" else "default",
  kinds = c("known", "real", "effects", "groups")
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
  )
)

longProblems <- c("friedman", "friedmanLow", "hahn500", "acicYesNo30")
longRepetitions <- 10L
longLengths <- c(1, 2, 4, 8, 16)

# Each fit function returns, as [chain, draw, quantity] arrays, `f` (the mean
# or probability at the new rows) and `sigma` for predictions, or `icate` over
# the scored rows for effects, with `sigma`, the group sds `sdGroup` and the
# interval `population` where they apply. Calls are built on names, so that a
# recorded call does not hold the data.

asDraws <- function(x) array(x, c(dim(x), 1L))

fitDbarts <- function(d, args, seed, length) {
  switch(
    d$kind,
    effects = fitEffects(d, args, seed, length),
    groups = fitGroups(d, args, seed, length),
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
