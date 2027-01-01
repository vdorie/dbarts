rbart.priors <- list(
  cauchy = function(x, rel.scale) dcauchy(x, 0, rel.scale * 2.5, TRUE),
  gamma = function(x, rel.scale) {
    dgamma(x, shape = 2.5, scale = rel.scale * 2.5, log = TRUE)
  }
)
cauchy <- NULL ## for R CMD check

## A seeded fit leaves the caller's stream where it found it, absent if it
## was absent.
readGlobalSeed <- function() {
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
}

writeGlobalSeed <- function(seed) {
  if (is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  } else {
    assign(".Random.seed", seed, envir = .GlobalEnv)
  }
  invisible(NULL)
}

## The column of 'frame' named by 'name', or NULL when there is none; a name
## that is not a column must fall through to the caller's scope.
rbartColumn <- function(frame, name) {
  name <- as.character(name)
  if (!is.null(names(frame)) && name %in% names(frame)) {
    frame[[name]]
  } else {
    NULL
  }
}

rbart_vi <- function(
  formula,
  data,
  test,
  subset,
  weights,
  offset,
  offset.test = offset,
  group.by,
  group.by.test,
  prior = cauchy, ## can be a symbol in rbart.priors or a function; on log scale
  sigest = NA_real_,
  sigdf = 3.0,
  sigquant = 0.90,
  k = 2.0,
  power = 2.0,
  base = 0.95,
  n.trees = 75L,
  n.samples = 1500L,
  n.burn = 1500L,
  n.chains = 4L,
  n.threads = defaultNumThreads(n.chains),
  combineChains = FALSE,
  n.cuts = 100L,
  useQuantiles = FALSE,
  n.thin = 5L,
  keepTrainingFits = TRUE,
  printEvery = 100L,
  printCutoffs = 0L,
  verbose = TRUE,
  keepTrees = TRUE,
  keepCall = TRUE,
  seed = NA_integer_,
  keepSampler = keepTrees,
  keepTestFits = TRUE,
  callback = NULL,
  ...
) {
  callingEnv <- parent.frame()
  matchedCall <- match.call()
  matchedCall <- bindArguments(matchedCall, callingEnv)
  refuseAtAsData(formula, data)
  if (!missing(formula) && inherits(formula, "dbartsData")) {
    formula <- resolveDataObject(formula)
  }
  # a NULL where the default is not NULL is refused by name
  refuseNullArguments(n.trees, n.cuts, useQuantiles, power, base)
  # the value is read below, so it is judged on the value
  refuseNullArguments(k)
  combineChains <- checkFlag(combineChains, "combineChains")
  keepCall <- checkFlag(keepCall, "keepCall")
  verbose <- checkFlag(verbose, "verbose")
  keepTrainingFits <- checkFlag(keepTrainingFits, "keepTrainingFits")
  keepTrees <- checkFlag(keepTrees, "keepTrees")
  keepSampler <- checkFlag(keepSampler, "keepSampler")
  warnOnce(
    "tombstone.rbart_vi",
    "'rbart_vi' is deprecated and is removed in dbarts ",
    tombstoneExpiry,
    "; grouped random effects live in stan4bart (stan4bart::stan4bart), whose ",
    "group-spread prior differs, so results move.",
    class = "dbartsDeprecatedWarning"
  )

  # the argument list is 0.9-34's, NA defaults included; NULL is the absent
  # spelling everywhere else, so it reads as NA here
  if (is.null(seed)) {
    seed <- NA_integer_
  }
  if (is.null(sigest)) {
    sigest <- NA_real_
  }
  sigest <- forwardedSigest(sigest, "rbart_vi")

  # because we use a lot of trickery to redirect calls in the calling environment
  # (for example, to get the data), we replicate some base mechanisms like complaining
  # about unknown arguments
  argNames <- names(matchedCall)[-1L]
  unknownArgs <- argNames %not_in%
    names(formals(rbart_vi)) &
    argNames %not_in% names(formals(dbartsControl))
  if (any(unknownArgs)) {
    stop(
      "unknown arguments: '",
      paste0(argNames[unknownArgs], collapse = "', '"),
      "'"
    )
  }
  if (!missing(formula)) {
    refuseForestTerm(formula, "rbart_vi")
  }

  n.chains <- coerceOrError(n.chains, "integer")[1L]
  if (is.na(n.chains) || n.chains < 1L) {
    stop("n.chains must be a non-negative integer")
  }

  unstated <- missing(n.threads)
  n.threads <- coerceOrError(n.threads, "integer")[1L]
  n.threads <- fallBackToOneThread(n.threads, unstated)
  if (is.na(n.threads)) {
    stop(naThreadsMessage)
  }
  if (n.threads < 1L) {
    stop("n.threads must be a non-negative integer")
  }

  # the control names none of the count and the cut settings, which go flat to
  # the sampler with a record of what this function's caller stated of them
  checkFlatCopies(n.trees, n.cuts, useQuantiles, orNull = FALSE)
  controlCall <- redirectCall(matchedCall, dbarts::dbartsControl)
  controlCall$seed <- NULL
  controlCall[controlWrittenNames] <- NULL
  missingDefaults <- names(formals(rbart_vi))[
    names(formals(rbart_vi)) %in% names(formals(dbartsControl))
  ]
  missingDefaults <- missingDefaults[
    missingDefaults %not_in%
      c(names(controlCall), "...", "seed", controlWrittenNames)
  ]
  controlCall[missingDefaults] <- formals(rbart_vi)[missingDefaults]
  if ("n.threads" %in% missingDefaults) {
    controlCall[["n.threads"]] <- n.threads
  }
  control <- evalHandedOn(controlCall, callingEnv)
  control@keepFits <- TRUE

  control@call <- if (keepCall) writtenCall(matchedCall) else call("NULL")
  control@n.burn <- control@n.burn %/% control@n.thin
  control@n.samples <- control@n.samples %/% control@n.thin
  control@printEvery <- control@printEvery %/% control@n.thin
  if (control@n.samples == 0L) {
    stop("no posterior draws will be taken after thinning")
  }
  control@n.chains <- 1L
  control@n.threads <- max(control@n.threads %/% n.chains, 1L)
  if (n.chains > 1L && n.threads > 1L) {
    if (control@verbose) {
      warnClassed(
        "dbartsFallbackWarning",
        "verbose output disabled for multiple threads"
      )
    }
    control@verbose <- FALSE
  }

  keepSampler <- keepSampler || control@keepTrees

  if (is.null(power)) {
    power <- 2.0
  }
  if (is.null(base)) {
    base <- 0.95
  }

  if (!is.null(matchedCall[["k"]])) {
    leaf.prior <- quote(normal(k))
    leaf.prior[[2L]] <- k
  } else {
    leaf.prior <- NULL
  }

  family <- withResidPrior(
    newValidated("dbartsFamily", token = "auto"),
    chisq(sigdf, sigquant)
  )

  if (is.null(matchedCall[["group.by"]])) {
    stop("'group.by' must be specified to use rbart_vi")
  }
  # a name is a column of the rows' frame first; any expression is read in that
  # frame and the formula's environment, and failing that where it was written,
  # which comes before the formula's for one forwarded through a wrapper's dots
  readGroups <- function(argument, rows) {
    expr <- matchedCall[[argument]]
    written <- recoverForwardedArgument(expr, callingEnv)
    group <- if (is.symbol(written$expr)) rbartColumn(rows, written$expr)
    if (!is.null(group)) {
      return(group)
    }
    if (!is.formula(formula) || isDotsReference(written$expr)) {
      places <- rowPlaces(NULL, written$env)
    } else {
      envs <- list(environment(formula), written$env)
      places <- do.call(
        rowPlaces,
        c(
          list(if (is.list(rows) || is.environment(rows)) rows),
          if (isDotsReference(expr)) rev(envs) else envs
        )
      )
    }
    readInPlaces(written$expr, places, skipNull = TRUE)$value
  }

  group.by.literal <- readGroups("group.by", if (!missing(data)) data)

  if (is.null(group.by.literal)) {
    stop("'group.by' not found")
  }
  group.by <- group.by.literal
  if (
    !is.numeric(group.by) && !is.factor(group.by) && !is.character(group.by)
  ) {
    stop("'group.by' must be coercible to factor type")
  }

  # the groups of at()'s rows are those of the rows it changes, unless it sets
  # what they are made of
  written <- recoverForwardedArgument(matchedCall[["group.by"]], callingEnv)
  groupReads <- if (is.call(written$expr)) expressionDataNames(written$expr)
  atTest <- if (!missing(test) && isAt(test)) {
    atWithFit(
      test,
      group = list(
        call = list(group.by = written$expr),
        group.by = group.by,
        env = if (is.formula(formula)) environment(formula) else written$env,
        reads = groupReads
      )
    )
  }

  if (!is.null(matchedCall[["group.by.test"]])) {
    group.by.literal <- readGroups(
      "group.by.test",
      if (!missing(test) && is.null(atTest)) test
    )
    testExpr <- recoverForwardedArgument(
      matchedCall[["group.by.test"]],
      callingEnv
    )$expr
    if (is.null(group.by.literal) && is.symbol(testExpr) && !missing(data)) {
      group.by.literal <- rbartColumn(data, testExpr)
    }

    if (is.null(group.by.literal)) {
      stop("'group.by.test' not found")
    }

    group.by.test <- group.by.literal
    if (
      !is.numeric(group.by.test) &&
        !is.factor(group.by.test) &&
        !is.character(group.by.test)
    ) {
      stop("'group.by.test' must be coercible to factor type")
    }

    if (is.null(group.by.test)) {
      stop("'group.by.test' specified but not found")
    }

    if (
      !is.numeric(group.by.test) &&
        !is.factor(group.by.test) &&
        !is.character(group.by.test)
    ) {
      stop("'group.by.test' must be coercible to factor type")
    }
  }

  if (is.null(matchedCall$prior)) {
    matchedCall$prior <- formals(rbart_vi)$prior
  } else {
    matchedCall$prior <- recoverForwardedArgument(
      matchedCall$prior,
      callingEnv
    )$expr
  }

  # a built-in is taken by name, written as a symbol or a string; any other
  # symbol is the caller's own function (or a wrapper's argument naming one)
  priorExpr <- matchedCall$prior
  if (
    (is.symbol(priorExpr) || is.character(priorExpr)) &&
      as.character(priorExpr)[1L] %in% names(rbart.priors)
  ) {
    prior <- rbart.priors[[as.character(priorExpr)[1L]]]
  } else if (
    is.character(prior) &&
      length(prior) == 1L &&
      prior %in% names(rbart.priors)
  ) {
    prior <- rbart.priors[[prior]]
  }
  if (!is.function(prior)) {
    stop(
      "'prior' must be a function or the name of a built-in prior: ",
      paste0("'", names(rbart.priors), "'", collapse = ", ")
    )
  }

  dataCall <- redirectCall(matchedCall, dbarts::dbartsData)
  dataCall[c("n.cuts", "useQuantiles")] <- NULL
  dataCall$keep.data <- FALSE
  if (!inherits(formula, "dbartsData")) {
    dataCall$factors <- "indicators"
    dataCall$na.action <- quote(stats::na.omit)
  }
  # The arguments that hold rows are evaluated once, by this function's own
  # arguments, in the order written: the first, 'data', which 'group.by' was
  # looked for in above, and 'test', which 'group.by.test' was. The data
  # object is handed those values (handOn): evaluated again, an argument that
  # draws its rows would fit other rows than the groups were read from
  dataCall <- handOn(
    dataCall,
    c(
      list(formula = markFitDoor(formula)),
      if (!missing(data)) list(data = data),
      if (!is.null(atTest)) {
        list(test = atTest)
      } else if (!missing(test)) {
        list(test = test)
      }
    )
  )
  source <- if (!missing(data)) data
  if (is.null(source) && is.formula(formula)) {
    source <- environment(formula)
  }
  data <- withMatrixResponseRestated(
    "rbart_vi()",
    "auto",
    withTestMissingAdvice(
      eval(dataCall, envir = callingEnv),
      given = "fit, newdata, group.by"
    )
  )
  data <- withReadValues(data, groupReads, source)

  # a sampler's data fit one forest, as at bart(): the bases they hold are not
  # part of the model
  data <- installFitBases(data, NULL)
  if (!is.null(data@survival) || !is.null(data@counts)) {
    stop("'rbart_vi' fits a continuous or binary response only")
  }
  data <- zeroWhereOut(data, "auto")
  if (
    all(dataResponse(data) %in% c(0, 1)) &&
      !is.null(dataWeights(data)) &&
      !all(dataWeights(data) %in% c(0, 1))
  ) {
    stop(
      "'rbart_vi' takes only 0 and 1 weights with a binary response; ",
      "use stan4bart::stan4bart for weighted grouped fits"
    )
  }

  if (length(group.by) != length(dataResponse(data))) {
    stop(
      "'group.by' not of length equal to that of data; check for NAs in original data, and for name collisions with `data` argument and calling environment"
    )
  }
  group.by <- droplevels(as.factor(group.by))
  if (!is.null(matchedCall[["group.by.test"]])) {
    if (!is.null(atTest) && length(group.by.test) == dataAt(data)$n) {
      group.by.test <- rep(group.by.test, length(dataAt(data)$labels))
    }
    if (length(group.by.test) != dataNumTestRows(data)) {
      stop("'group.by.test' not of length equal to that of data")
    }
    group.by.test <- droplevels(as.factor(group.by.test))
  } else if (!is.null(atTest)) {
    group.by.test <- droplevels(as.factor(dataAt(data)$group.by))
  } else if (dataHasTestRows(data)) {
    warnClassed(
      "dbartsFallbackWarning",
      "'test' supplied by 'group.by.test' missing; recycling 'group.by'"
    )
    group.by.test <- rep_len(group.by, dataNumTestRows(data))
  } else {
    group.by.test <- NULL
  }

  if (!is.null(callback)) {
    if (!is.function(callback)) {
      stop("callback must be a function")
    }
    if (length(formals(callback)) != 5L) {
      stop("callback function must take exactly 5 arguments")
    }
  }

  keepTestFits <- checkFlag(keepTestFits, "keepTestFits")
  rbartArgs <- namedList(
    group.by,
    prior,
    keepTrainingFits,
    keepTestFits,
    callback
  )

  samplerArgs <- namedList(
    formula = data,
    control = new(
      "dbartsHandedControl",
      control = control,
      stated = plainForestStated(NULL, argNames)
    ),
    n.trees,
    n.cuts,
    useQuantiles,
    power,
    base,
    leaf.prior,
    family,
    sigest
  )
  if (is.null(leaf.prior)) {
    samplerArgs[["leaf.prior"]] <- NULL
  }
  if (!is.na(seed)) {
    oldSeed <- readGlobalSeed()
    on.exit(writeGlobalSeed(oldSeed), add = TRUE)
  }

  # any refusal of the chains' arguments surfaces here, once, rather than
  # inside a worker that then retries serially
  streamBefore <- readGlobalSeed()
  # where no regression was defined the starting sigma is the sd of the
  # response, which the fit records as bart's does; every chain's estimate
  # is this one over again
  sigestFallback <- FALSE
  validationSampler <- withCallingHandlers(
    tryCatch(
      do.call(dbarts::dbarts, samplerArgs),
      error = function(e) {
        # the refusal dbarts() gives an unordered factor names dbarts()
        msg <- conditionMessage(e)
        if (grepl("response is multinomial; fit it with", msg, fixed = TRUE)) {
          stop(
            sub(
              " or dbarts\\(x, y, family = \"multinomial\"\\) - .*$",
              " - rbart_vi() fits only binary and continuous responses",
              msg
            ),
            call. = FALSE
          )
        }
        stop(e)
      }
    ),
    dbartsSigmaFallback = function(condition) {
      sigestFallback <<- sigmaFallbackRecord(condition)
    }
  )
  makeFitSampler(validationSampler, kept = control@keepTrees)
  if (identical(validationSampler$model@family, "ordinal")) {
    stop(
      "a ",
      validationSampler$data@response.n.levels,
      "-level ordered factor response is ordinal; fit it with ",
      "bart(x, y, family = \"ordinal\") - rbart_vi() fits only binary and ",
      "continuous responses"
    )
  }
  writeGlobalSeed(streamBefore)
  # "auto" resolved (and was announced) once, above; the chains take the
  # resolved family so none of them announces it again, without the
  # residual prior a binary one takes none of
  samplerArgs$family <- specifiedFamily(
    samplerArgs$family,
    validationSampler$model@family
  )

  chainResults <- vector("list", n.chains)
  runSingleThreaded <- n.threads <= 1L || n.chains <= 1L
  if (!runSingleThreaded) {
    # a socket worker loads dbarts from a library, so one starts only where
    # the session's dbarts came from one; a forked worker shares the
    # session's dbarts, wherever it was loaded from
    sessionLibrary <- sessionDbartsLibrary()
    tryResult <- if (is.null(sessionLibrary)) {
      simpleError("dbarts was not loaded from a library")
    } else {
      tryCatch(
        cluster <- makeCluster(min(n.threads, n.chains), "PSOCK"),
        error = function(e) e
      )
    }
    if (inherits(tryResult, "error")) {
      tryResult <- tryCatch(
        cluster <- makeCluster(min(n.threads, n.chains), "FORK"),
        error = function(e) e
      )
    }

    if (inherits(tryResult, "error")) {
      warnClassed(
        "dbartsFallbackWarning",
        "unable to multithread, defaulting to single: ",
        tryResult$message
      )
      runSingleThreaded <- TRUE
    } else {
      # one seed per chain, drawn sequentially from the given seed or, without
      # one, from R's own stream, so set.seed() reproduces the run
      if (!is.na(seed)) {
        set.seed(seed)
      }
      randomSeeds <- sample.int(.Machine$integer.max, n.chains)

      # a chain that fails hands back its condition rather than raising it,
      # so its class survives the trip; only a worker that cannot load the
      # session's dbarts or run a chain at all fails here, and that falls
      # back to one thread
      tryResult <- tryCatch(
        {
          if (!is.null(sessionLibrary)) {
            useSessionLibrary(cluster, sessionLibrary)
          }
          clusterEvalQ(cluster, require(dbarts))
          chainResults <- clusterMap(
            cluster,
            rbartViFitCaught,
            seq_len(n.chains),
            randomSeeds,
            MoreArgs = namedList(samplerArgs, rbartArgs)
          )
        },
        error = function(e) e
      )

      stopCluster(cluster)

      if (inherits(tryResult, "error")) {
        warnClassed(
          "dbartsFallbackWarning",
          "error running multithreaded, defaulting to single: ",
          tryResult$message
        )
        runSingleThreaded <- TRUE
      } else {
        for (chainNum in seq_along(chainResults)) {
          chainResult <- chainResults[[chainNum]]
          if (inherits(chainResult, "condition")) {
            withFitCall(
              stop(rbartViNameChain(chainResult, chainNum)),
              sys.call()
            )
          }
        }
      }
    }
  }

  if (runSingleThreaded) {
    if (!is.na(seed)) {
      # run serially, every chain draws from the global generator
      set.seed(seed)
    }

    # a chain's sampler repeats the checking sampler's scale fallback when
    # its warm-up sets the rows; parallel chains pass nothing back, so these
    # say nothing either
    for (chainNum in seq_len(n.chains)) {
      chainResults[[chainNum]] <- withFitCall(
        withCallingHandlers(
          rbart_vi_fit(1L, NA_integer_, samplerArgs, rbartArgs),
          dbartsNonFiniteSweepError = function(e) {
            stop(rbartViNameChain(e, chainNum))
          },
          dbartsScaleFallbackWarning = function(w) {
            invokeRestart("muffleWarning")
          }
        ),
        sys.call()
      )
    }
  }
  result <- packageRbartResults(
    control,
    data,
    group.by,
    group.by.test,
    chainResults,
    combineChains,
    seed,
    keepSampler
  )
  if (isTRUE(sigestFallback)) {
    result$sigest.fallback <- sigestFallback
  }
  result
}

rbart_vi_run <- function(
  sampler,
  data,
  state,
  prior,
  verbose,
  n.samples,
  isWarmup,
  rbartArgs
) {
  control <- sampler$control

  numRanef <- data$numRanef
  g.sel <- data$g.sel
  g <- data$g
  offset.orig <- data$offset.orig

  kIsModeled <- data$kIsModeled
  posteriorClosure <- prior$posteriorClosure
  evalEnv <- prior$evalEnv

  numObservations <- length(dataResponse(sampler$data))
  numTestObservations <- dataNumTestRows(sampler$data)

  samples <- list(tau = rep(NA_real_, n.samples))
  if (!control@binary) {
    samples$sigma <- rep(NA_real_, n.samples)
  }
  if (kIsModeled) {
    samples$k <- rep(NA_real_, n.samples)
  }
  if (!isWarmup) {
    samples$ranef <- matrix(NA_real_, numRanef, n.samples)
    samples$yhat.train <- matrix(
      NA_real_,
      if (rbartArgs$keepTrainingFits) numObservations else 0L,
      n.samples
    )
    samples$yhat.test <- matrix(
      NA_real_,
      if (rbartArgs$keepTestFits) numTestObservations else 0L,
      n.samples
    )
    samples$varcount <- matrix(
      NA_integer_,
      ncol(dataPredictors(sampler$data)),
      n.samples
    )
  }

  # order of update matters - need to store a ranef that goes with a prediction
  # or else when they're added together they won't be consistent with `predict`
  for (i in seq_len(n.samples)) {
    # update ranef
    # row variance is sigma^2 / w_i, so a group's precision is its weight
    # total over sigma^2 and its data term is the weighted residual total
    resid <- with(state, y.st - treeFit.train)
    if (!is.null(data$weights)) {
      resid <- resid * data$weights
    }
    post.var <- 1.0 / (data$w.g / state$sigma^2.0 + 1.0 / state$tau^2.0)
    post.mean <- post.var *
      vapply(g.sel, function(sel) sum(resid[sel]), 0) /
      state$sigma^2.0
    ranef <- rnorm(numRanef, post.mean, sqrt(post.var))
    ranef.vec <- ranef[g]

    # update BART params
    sampler$setOffset(
      ranef.vec + if (!is.null(offset.orig)) offset.orig else 0,
      isWarmup
    )
    dbarts_samples <- sampler$run(0L, 1L)
    state$treeFit.train <- as.vector(dbarts_samples$train) - ranef.vec
    if (control@binary) {
      sampler$getLatents(state$y.st)
    }
    state$sigma <- dbarts_samples$sigma[1L]

    # update sd of ranef
    evalEnv$b.sq <- sum(ranef^2.0)
    state$tau <- sliceSample(
      posteriorClosure,
      state$tau,
      control@n.thin,
      boundary = c(0.0, Inf)
    )[control@n.thin]

    .Call(C_dbarts_assignInPlace, samples$tau, i, state$tau)
    if (!is.null(samples$sigma)) {
      .Call(C_dbarts_assignInPlace, samples$sigma, i, state$sigma)
    }
    if (!is.null(samples$ranef)) {
      .Call(C_dbarts_assignInPlace, samples$ranef, i, ranef)
    }
    if (!is.null(samples$yhat.train) && rbartArgs$keepTrainingFits) {
      .Call(C_dbarts_assignInPlace, samples$yhat.train, i, state$treeFit.train)
    }
    if (!is.null(samples$varcount)) {
      .Call(
        C_dbarts_assignInPlace,
        samples$varcount,
        i,
        dbarts_samples$varcount
      )
    }
    if (
      !is.null(samples$yhat.test) &&
        numTestObservations > 0L &&
        rbartArgs$keepTestFits
    ) {
      .Call(C_dbarts_assignInPlace, samples$yhat.test, i, dbarts_samples$test)
    }
    if (!is.null(samples$k)) {
      .Call(C_dbarts_assignInPlace, samples$k, i, dbarts_samples$k)
    }
    if (!isWarmup && !is.null(rbartArgs$callback)) {
      names(ranef) <- data$g.levels
      testFits <- dbarts_samples$test
      if (!is.null(dataAt(sampler$data))) {
        # the base rows by the settings, of the one draw
        testFits <- matrix(
          testFits,
          dim(testFits)[1L],
          dimnames = dimnames(testFits)[1:2]
        )
      }
      if (is.null(samples$callback)) {
        callback_i <- rbartArgs$callback(
          state$treeFit.train,
          testFits,
          ranef,
          state$sigma,
          state$tau
        )
        samples$callback <- matrix(
          NA_real_,
          length(callback_i),
          control@n.samples,
          dimnames = list(names(callback_i), NULL)
        )
        .Call(C_dbarts_assignInPlace, samples$callback, i, callback_i)
        rm(callback_i)
      } else {
        .Call(
          C_dbarts_assignInPlace,
          samples$callback,
          i,
          rbartArgs$callback(
            state$treeFit.train,
            testFits,
            ranef,
            state$sigma,
            state$tau
          )
        )
      }
    }

    if (verbose && i %% control@printEvery == 0L) {
      cat("iter: ", i, "\n", sep = "")
    }
  }

  list(state = state, samples = samples)
}

## Each chain runs as a one-chain fit, so a stopped sweep names chain 1; this
## puts the chain's own number in the message and the condition.
rbartViNameChain <- function(e, chainNum) {
  if (inherits(e, "dbartsNonFiniteSweepError")) {
    e$chain <- as.integer(chainNum)
    e$message <- sub(
      "^the fit stopped at chain [0-9]+,",
      paste0("the fit stopped at chain ", chainNum, ","),
      e$message
    )
  }
  e
}

## rbart_vi_fit on a worker: an error comes back as its condition, without a
## call (which names the worker's frames), for the caller to raise.
rbartViFitCaught <- function(chain.num, seed, samplerArgs, rbartArgs) {
  tryCatch(
    rbart_vi_fit(chain.num, seed, samplerArgs, rbartArgs),
    error = function(e) {
      e$call <- NULL
      e
    }
  )
}

rbart_vi_fit <- function(chain.num, seed, samplerArgs, rbartArgs) {
  chain.num <- "ignored"

  if (!is.na(seed)) {
    set.seed(seed)
  }

  # the starting sigma and each creation warning were said once, by the
  # sampler that validated these arguments; each chain builds the same
  # sampler again and says nothing
  sampler <- withCallingHandlers(
    do.call(dbarts::dbarts, samplerArgs),
    dbartsStartingSigmaMessage = function(m) invokeRestart("muffleMessage"),
    warning = function(w) invokeRestart("muffleWarning")
  )
  sampler$control@call <- samplerArgs$control@control@call
  on.exit(releaseThreads(sampler))

  oldUpdateState <- sampler$control@updateState
  verbose <- sampler$control@verbose
  control <- sampler$control
  control@updateState <- FALSE
  control@verbose <- FALSE
  control@keepTrainingFits <- TRUE
  control@keepFits <- TRUE
  sampler$setControl(control)

  # the loop sets each sweep's offset, intercepts included, which is not the
  # caller's doing, and $setOffset has nothing to say of the test rows' own
  testOffsetWritten <- dataWritten(sampler$data, "offset.test")
  if (followsOffset(dataAt(sampler$data))) {
    # nor do at() rows, whose groups' intercepts are not the training rows'
    sampler$setTestOffset(sampler$data@offset.test)
  }
  dataWritten(sampler$dataHeld, "offset.test") <- NULL

  y <- dataResponse(sampler$data)
  rel.scale <- if (!control@binary) sd(y) else 0.5

  g <- as.integer(rbartArgs$group.by)
  g.levels <- levels(rbartArgs$group.by)
  numRanef <- nlevels(rbartArgs$group.by)
  g.sel <- lapply(seq_len(numRanef), function(j) g == j)
  n.g <- sapply(g.sel, sum)
  offset.orig <- dataOffset(sampler$data)
  # a binary fit keeps its 0/1 weights as the active rows
  weights <- dataWeights(sampler$data)
  if (isMaskedWeightFamily(sampler$model@family)) {
    weights <- maskOrNone(weights)
  }
  if (is.null(weights)) {
    weights <- dataActive(sampler$data)
  }
  w.g <- if (is.null(weights)) {
    n.g
  } else {
    vapply(g.sel, function(sel) sum(weights[sel]), 0)
  }
  spec <- sampler$getLeafPrior()$leaf.prior
  kIsModeled <- is(spec@k, "dbartsDrawnHyperprior") ||
    isSdPrior(spec@prior.sd)
  data <- namedList(
    w.g,
    weights,
    numRanef,
    g.sel,
    g,
    g.levels,
    offset.orig,
    kIsModeled
  )

  evalEnv <- list2env(list(
    rel.scale = rel.scale,
    q = numRanef,
    prior = rbartArgs$prior
  ))
  b.sq <- NULL ## for R CMD check
  posteriorClosure <- function(x) {
    ifelse(
      x <= 0.0 | is.infinite(x),
      -.Machine$double.xmax * .Machine$double.eps,
      -q * base::log(x) - 0.5 * b.sq / x^2.0 + prior(x, rel.scale)
    )
  }
  environment(posteriorClosure) <- evalEnv
  prior <- namedList(posteriorClosure, evalEnv)

  sampler$sampleTreesFromPrior()
  state <- list(
    tau = rel.scale / 5.0,
    sigma = if (!control@binary) sampler$data@sigma else 1.0,
    y.st = if (!control@binary) y else sampler$getLatents()
  )
  # Sample from prior to get started
  ranef <- rnorm(numRanef, 0.0, state$tau)
  ranef.vec <- ranef[g]

  prior <- list(
    posteriorClosure = posteriorClosure,
    evalEnv = evalEnv
  )

  if (control@n.burn > 0L) {
    oldKeepTrees <- control@keepTrees
    control@keepTrees <- FALSE
    sampler$setControl(control)

    sampler$setOffset(
      ranef.vec + if (!is.null(offset.orig)) offset.orig else 0,
      TRUE
    )

    state$treeFit.train <- as.vector(sampler$run(0L, 1L)$train) - ranef.vec

    run_result <- rbart_vi_run(
      sampler,
      data,
      state,
      prior,
      FALSE,
      control@n.burn,
      TRUE,
      rbartArgs
    )
    state <- run_result$state

    firstTau <- run_result$samples$tau
    firstSigma <- run_result$samples$sigma
    firstK <- run_result$samples$k

    if (control@keepTrees != oldKeepTrees) {
      control@keepTrees <- TRUE
      sampler$setControl(control)
    }
  } else {
    sampler$setOffset(
      ranef.vec + if (!is.null(offset.orig)) offset.orig else 0,
      TRUE
    )

    if (control@keepTrees) {
      control@keepTrees <- FALSE
      sampler$setControl(control)
      state$treeFit.train <- as.vector(sampler$run(0L, 1L)$train) - ranef.vec
      control@keepTrees <- TRUE
      sampler$setControl(control)
    } else {
      state$treeFit.train <- as.vector(sampler$run(0L, 1L)$train) - ranef.vec
    }

    firstTau <- NULL
    firstSigma <- NULL
    firstK <- NULL
  }

  run_result <- rbart_vi_run(
    sampler,
    data,
    state,
    prior,
    verbose,
    control@n.samples,
    FALSE,
    rbartArgs
  )

  tau <- run_result$samples$tau
  sigma <- run_result$samples$sigma
  ranef <- run_result$samples$ranef
  yhat.train <- run_result$samples$yhat.train
  yhat.test <- run_result$samples$yhat.test
  k <- run_result$samples$k
  callback <- run_result$samples$callback
  varcount <- run_result$samples$varcount

  sampler$setOffset(if (!is.null(offset.orig)) offset.orig else NULL, FALSE)
  dataWritten(sampler$dataHeld, "offset.test") <- testOffsetWritten

  control@updateState <- oldUpdateState
  sampler$setControl(control)
  # a sampler that leaves a worker, or is saved, is re-created from this
  sampler$storeState()

  rownames(ranef) <- g.levels

  result <- namedList(
    sampler,
    ranef,
    firstTau,
    firstSigma,
    tau,
    sigma,
    yhat.train,
    yhat.test,
    callback,
    varcount
  )
  if (kIsModeled) {
    result$firstK <- firstK
    result$k <- k
  }
  result
}

# One channel of the chains' results, each values x draws, as a fit stores it:
# draws x values with the chains in turn where 'combineChains' merges them, else
# chains x draws x values, named by the first chain's values. Each chain is
# turned straight into its place, so at most one chain is held beside the
# results and the fit's array.
stackChains <- function(chainResults, name, combineChains) {
  first <- chainResults[[1L]][[name]]
  n.chains <- length(chainResults)
  n.values <- nrow(first)
  n.samples <- ncol(first)
  stacked <- vector(typeof(first), length(first) * n.chains)
  valueNames <- rownames(first)
  if (combineChains) {
    dim(stacked) <- c(n.samples * n.chains, n.values)
    for (chain in seq_len(n.chains)) {
      rows <- seq.int((chain - 1L) * n.samples + 1L, chain * n.samples)
      stacked[rows, ] <- t(chainResults[[chain]][[name]])
    }
    if (!is.null(valueNames)) {
      dimnames(stacked) <- list(NULL, valueNames)
    }
  } else {
    dim(stacked) <- c(n.chains, n.samples, n.values)
    for (chain in seq_len(n.chains)) {
      stacked[chain, , ] <- t(chainResults[[chain]][[name]])
    }
    if (!is.null(valueNames)) {
      dimnames(stacked) <- list(NULL, NULL, valueNames)
    }
  }
  stacked
}

packageRbartResults <- function(
  control,
  data,
  group.by,
  group.by.test,
  chainResults,
  combineChains,
  seed,
  keepSampler
) {
  n.chains <- length(chainResults)

  responseIsBinary <- chainResults[[1L]]$sampler$control@binary

  result <- list(
    call = storedFitCall(control@call),
    y = dataResponse(data),
    group.by = group.by
  )
  if (!responseIsBinary) {
    result$sigest <- chainResults[[1L]]$sampler$data@sigma
  }
  # the weights and the rows in the likelihood, kept under a bart fit's names
  # and conditions
  sampler <- chainResults[[1L]]$sampler
  result <- withFitWeights(result, sampler)
  result$active <- fitActiveRows(sampler)
  if (!is.null(group.by.test)) {
    result[["group.by.test"]] <- group.by.test
  }

  if (n.chains > 1L) {
    if (
      !is.null(group.by.test) &&
        any(unmeasuredLevels <- levels(group.by.test) %not_in% levels(group.by))
    ) {
      warnClassed(
        "dbartsFallbackWarning",
        "test includes random effect levels not present in training - ranef estimates default to draws from the ranef distribution parameterized by the posterior of its variance"
      )
      n.samples <- dim(chainResults[[1L]]$ranef)[2L]
      n.unmeasured <- sum(unmeasuredLevels)
      totalRanef <- sapply(seq_along(chainResults), function(k) {
        unmeasuredRanef <- matrix(
          rnorm(
            n.unmeasured * n.samples,
            0,
            rep(chainResults[[k]]$tau, each = n.unmeasured)
          ),
          n.unmeasured,
          n.samples,
          dimnames = list(levels(group.by.test)[unmeasuredLevels], NULL)
        )
        rbind(chainResults[[k]]$ranef, unmeasuredRanef)
      })
      ranefDim <- c(
        dim(chainResults[[1L]]$ranef)[1L] + n.unmeasured,
        n.samples,
        n.chains
      )
      ranefDimnames <- list(
        c(
          rownames(chainResults[[1L]]$ranef),
          levels(group.by.test)[unmeasuredLevels]
        ),
        NULL,
        NULL
      )
      ranef <- array(totalRanef, ranefDim, ranefDimnames)
      result$ranef <- convertSamplesFromDbartsToBart(
        ranef,
        n.chains,
        combineChains
      )
    } else {
      result$ranef <- stackChains(chainResults, "ranef", combineChains)
    }
    result$first.tau <- convertSamplesFromDbartsToBart(
      sapply(chainResults, function(x) x$firstTau),
      n.chains,
      combineChains
    )
    if (!responseIsBinary) {
      result$first.sigma <- convertSamplesFromDbartsToBart(
        sapply(chainResults, function(x) x$firstSigma),
        n.chains,
        combineChains
      )
      result$sigma <- convertSamplesFromDbartsToBart(
        sapply(chainResults, function(x) x$sigma),
        n.chains,
        combineChains
      )
    }
    result$tau <- convertSamplesFromDbartsToBart(
      sapply(chainResults, function(x) x$tau),
      n.chains,
      combineChains
    )
    if (NROW(chainResults[[1L]]$yhat.train) <= 0L) {
      result$yhat.train <- NULL
    } else {
      result$yhat.train <- stackChains(
        chainResults,
        "yhat.train",
        combineChains
      )
    }
    if (NROW(chainResults[[1L]]$yhat.test) <= 0L) {
      result$yhat.test <- NULL
    } else {
      result$yhat.test <- stackChains(
        chainResults,
        "yhat.test",
        combineChains
      )
    }
    if (!is.null(chainResults[[1L]]$callback)) {
      result$callback <- convertSamplesFromDbartsToBart(array(
        sapply(chainResults, function(x) x$callback),
        c(dim(chainResults[[1L]]$callback), n.chains)
      ))
      dimnames(result$callback) <- list(
        NULL,
        NULL,
        dimnames(chainResults[[1L]]$callback)[[1L]]
      )
    }
    result$varcount <- stackChains(chainResults, "varcount", combineChains)
    if (!is.null(chainResults[[1L]]$firstK)) {
      result$first.k <- convertSamplesFromDbartsToBart(
        sapply(chainResults, function(x) x$firstK),
        n.chains,
        combineChains
      )
    }
    if (!is.null(chainResults[[1L]]$k)) {
      result$k <- convertSamplesFromDbartsToBart(
        sapply(chainResults, function(x) x$k),
        n.chains,
        combineChains
      )
    }
  } else {
    result$ranef <- t(chainResults[[1L]]$ranef)
    if (
      !is.null(group.by.test) &&
        any(unmeasuredLevels <- levels(group.by.test) %not_in% levels(group.by))
    ) {
      warnClassed(
        "dbartsFallbackWarning",
        "test includes random effect levels not present in training - ranef estimates default to draws from the ranef distribution parameterized by the posterior of its variance"
      )
      n.unmeasured <- sum(unmeasuredLevels)
      n.samples <- ncol(chainResults[[1L]]$ranef)
      unmeasuredRanef <-
        matrix(
          rnorm(
            n.samples * n.unmeasured,
            0,
            rep(chainResults[[1L]]$tau, n.samples)
          ),
          n.samples,
          n.unmeasured,
          dimnames = list(NULL, levels(group.by.test)[unmeasuredLevels])
        )
      result$ranef <- cbind(result$ranef, unmeasuredRanef)
    }
    result$first.tau <- chainResults[[1L]]$firstTau
    if (!responseIsBinary) {
      result$first.sigma <- chainResults[[1L]]$firstSigma
      result$sigma <- chainResults[[1L]]$sigma
    }
    result$tau <- chainResults[[1L]]$tau
    result$yhat.train <- if (NROW(chainResults[[1L]]$yhat.train) <= 0L) {
      NULL
    } else {
      t(chainResults[[1L]]$yhat.train)
    }
    result$yhat.test <- if (NROW(chainResults[[1L]]$yhat.test) <= 0L) {
      NULL
    } else {
      t(chainResults[[1L]]$yhat.test)
    }
    if (!is.null(chainResults[[1L]]$callback)) {
      result$callback <- t(chainResults[[1L]]$callback)
    }
    result$varcount <- chainResults[[1L]]$varcount
    if (!is.null(chainResults[[1L]]$firstK)) {
      result$first.k <- chainResults[[1L]]$firstK
    }
    if (!is.null(chainResults[[1L]]$k)) {
      result$k <- chainResults[[1L]]$k
    }
  }

  result$ranef.mean <- channelMeans(result$ranef)
  if (control@keepTrainingFits) {
    result$yhat.train.mean <- channelMeans(result$yhat.train)
  }
  if (!is.null(result$yhat.test)) {
    result$yhat.test.mean <- channelMeans(result$yhat.test)
  }

  if (keepSampler) {
    result$fit <- lapply(chainResults, function(x) x$sampler)
  } else {
    result$n.chains <- n.chains
  }

  if (!is.na(seed)) {
    oldSeed <- readGlobalSeed()
    set.seed(seed)
    result$seed <- .GlobalEnv$.Random.seed
    writeGlobalSeed(oldSeed)
  } else {
    if (!exists(".Random.seed", .GlobalEnv)) {
      runif(1L)
    }
    result$seed <- .GlobalEnv$.Random.seed
  }

  # a fit kept without its call carries none, as a bart fit does
  result <- dropAbsentCall(result)
  class(result) <- "rbart"
  withAtTest(result, dataAt(data))
}


## An rbart fit saved by dbarts 0.9-x holds samplers that predate the fields
## this version re-creates them from, so they cannot be used.
isLegacyRbart <- function(object) {
  !is.null(object$fit) &&
    !exists(
      "dataHeld",
      envir = as.environment(object$fit[[1L]]),
      inherits = FALSE
    )
}

refuseLegacyRbart <- function(object) {
  if (isLegacyRbart(object)) {
    stop(savedBy09xSentence(), call. = FALSE)
  }
  invisible(NULL)
}

## The weights of a fit's predictive draws at the rows of 'newdata', a missing
## one its row's na.action's to answer: those stated, else the fit's weights
## column found there (or, lacking it, weight 1, said once). A binary fit's
## weights only mark rows in or out, so a stated one is warned of and its 0 gives
## NA, as the fit's own and a column's do.
rbartNewdataWeights <- function(object, newdata, weights, nObs, own) {
  weights <- readPredictWeights(weights, nObs)
  if (!is.null(weights)) {
    if (length(weights) %not_in% c(1L, nObs)) {
      stop(
        "'weights' must be one number or one per row of 'newdata'",
        call. = FALSE
      )
    }
    weights <- as.double(weights)
    if (fitIsBinary(object)) {
      warning(
        "'weights' other than 0 are not used by a binary rbart_vi fit's ",
        "predictive draws; a 0 gives NA",
        call. = FALSE
      )
      return(weights)
    }
  } else {
    weights <- newdataWeightsColumn(object, newdata, own)
    if (is.null(weights)) {
      warnPredictiveNewdataWeightOne(object, newdata)
    }
  }
  if (!is.null(weights) && !fitIsBinary(object)) {
    refuseUnfitPredictiveWeights(object, weights)
  }
  weights
}

predict.rbart <- function(
  object,
  newdata,
  group.by,
  offset,
  type = c("ev", "ppd", "bart", "ranef"),
  combineChains = TRUE,
  weights = NULL,
  na.action = dbarts::na.keepPredictors,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  if (is.null(object$fit)) {
    stop("predict requires rbart to be called with 'keepTrees' == TRUE")
  }
  refuseLegacyRbart(object)
  if (!missing(offset)) {
    refuseNonNumericOffset(offset)
  }

  dotsList <- list(...)
  if (!is.null(dotsList[["value"]])) {
    warnClassed(
      "dbartsDeprecatedWarning",
      "argument 'value' has been deprecated; use 'type' instead"
    )
    type <- dotsList[["value"]]
    dotsList[["value"]] <- NULL
  }
  warnUnusedDots(dotsList, "predict", "rbart")

  type <- foldTypeAliases(type)
  if (isTRUE(is.character(type) && type[1L] == "post-mean")) {
    warnClassed(
      "dbartsDeprecatedWarning",
      "type of 'post-mean' for predict deprecated; use 'ev' instead"
    )
    type[1L] <- "ev"
  }
  if (
    !is.character(type) ||
      length(type) == 0L ||
      type[1L] %not_in% eval(formals(predict.rbart)$type)
  ) {
    stop(
      "type must be in '",
      paste0(eval(formals(predict.rbart)$type), collapse = "', '"),
      "'"
    )
  }
  type <- type[1L]
  if (missing(offset)) {
    offset <- NULL
  }
  if (!missing(newdata) && isAt(newdata)) {
    if (type == "ranef") {
      stop(
        "type = \"ranef\" gives one effect for each group and no rows, so it ",
        "takes no at()",
        call. = FALSE
      )
    }
    if (!object$fit[[1L]]$control@keepTrees) {
      refuseWithoutTrees("predict")
    }
    return(predictAt(predict.rbart, environment(), parent.frame()))
  }
  # the group effects are stored draws; every other type replays the trees
  if (type != "ranef" && !object$fit[[1L]]$control@keepTrees) {
    refuseWithoutTrees("predict")
  }
  if (type != "ranef" && !onlyDropsRows(na.action)) {
    return(predictReturnedRows(predict.rbart, environment()))
  }
  # a formula's offset() terms are evaluated on newdata, as predict.lm does
  if (type != "ranef") {
    data <- object$fit[[1L]]$data
    own <- atOwn(newdata)
    newdata <- newRows(newdata)
    offset <- predictTermOffset(data, newdata, offset, own = own)
    if (numNewRows(newdata) != length(group.by)) {
      stop("length of group.by not equal to number of rows in test")
    }
    if (type == "ppd") {
      weights <- rbartNewdataWeights(
        object,
        newdata,
        weights,
        length(group.by),
        own
      )
    }
    rows <- preparePredictRows(
      newdata,
      dataPredictors(data),
      na.action,
      list(
        offset = offset,
        weights = if (type == "ppd") weights,
        # only its own trees read no group
        group.by = if (type != "bart") group.by
      ),
      dataMissingSeen(data),
      own = own
    )
    # the draws of this class have no names of rows
    rows$names <- NULL
    if (isTRUE(rows$placeholder)) {
      restoreSeed <- protectRandomSeed()
      on.exit(restoreSeed(), add = TRUE)
    }
    offset <- subsetPredictInput(offset, rows, "offset")
    weights <- subsetPredictInput(weights, rows, "weights")
    group.by <- subsetPredictInput(
      group.by,
      rows,
      "group.by",
      object$group.by[1L]
    )
  }
  # a character or numeric grouping names its levels by value, as at fit
  if (!missing(group.by) && !is.factor(group.by)) {
    group.by <- as.factor(group.by)
  }

  n.chains <- if (is.null(object$n.chains)) {
    length(object$fit)
  } else {
    object$n.chains
  }
  n.samples <- object$fit[[1L]]$control@n.samples

  nonParametricPart <- 0
  # collects results in an array of n.obs x n.samples x n.chains, default for
  # internal sampler
  #
  # utilize bart stuff to get n.obs, since we would otherwise have to build
  # the test matrix
  if (type != "ranef") {
    nonParametricPart <- lapply(object$fit, function(sampler) {
      predictCodedTest(
        sampler,
        rows$x,
        offset,
        sampler$control@n.threads,
        n.settings = rows$n.settings
      )
    })
    nonParametricPart <- if (n.chains > 1L) {
      array(
        unlist(nonParametricPart),
        c(NROW(rows$x), n.samples, n.chains)
      )
    } else {
      nonParametricPart[[1L]]
    }

    nonParametricPart <- convertSamplesFromDbartsToBart(
      nonParametricPart,
      n.chains,
      combineChains
    )
  }

  if (type == "bart") {
    return(padPredictedRows(nonParametricPart, rows))
  }

  ranef <- 0
  if (type != "bart") {
    ranefNames.test <- levels(group.by)
    ranefNames.train <- if (length(dim(object$ranef)) > 2L) {
      dimnames(object$ranef)[[3L]]
    } else {
      dimnames(object$ranef)[[2L]]
    }

    ranef <- object$ranef
    if (n.chains > 1L) {
      if (length(dim(ranef)) > 2L && combineChains) {
        ranef <- combineChains(ranef)
      } else if (length(dim(ranef)) == 2L && !combineChains && n.chains > 1L) {
        ranef <- uncombineChains(ranef, n.chains)
      }
    }

    if (!all(measuredLevels <- ranefNames.test %in% ranefNames.train)) {
      warnClassed(
        "dbartsFallbackWarning",
        "test includes random effect levels not present in training - ranef estimates default to draws from their latent distribution parameterized by the posterior of its variance; draws may not be the same across future calls to 'predict'"
      )
      n.unmeasured <- sum(!measuredLevels)
      if (n.chains > 1L) {
        # the draws' scales in the layout of the intercepts they fill: chain
        # fastest when split, chain-major when combined
        tauSplit <- if (is.null(dim(object$tau))) {
          uncombineChains(object$tau, n.chains)
        } else {
          object$tau
        }
        tauScale <- if (combineChains) {
          as.vector(t(tauSplit))
        } else {
          as.vector(tauSplit)
        }
        if (!combineChains) {
          unmeasuredRanef <- array(
            rnorm(
              n.chains * n.samples * n.unmeasured,
              0,
              rep.int(tauScale, n.unmeasured)
            ),
            c(n.chains, n.samples, n.unmeasured),
            dimnames = list(NULL, NULL, ranefNames.test[!measuredLevels])
          )
        } else {
          unmeasuredRanef <- matrix(
            rnorm(
              n.chains * n.samples * n.unmeasured,
              0,
              rep.int(tauScale, n.unmeasured)
            ),
            n.chains * n.samples,
            n.unmeasured,
            dimnames = list(NULL, ranefNames.test[!measuredLevels])
          )
        }
        if (length(dim(ranef)) == 2L) {
          ranef <- cbind(ranef, unmeasuredRanef)
        } else {
          # ranef are n.chains x n.samples x n.group
          ranef <- array(
            c(ranef, unmeasuredRanef),
            c(n.chains, n.samples, dim(ranef)[3L] + n.unmeasured),

            dimnames = list(
              NULL,
              NULL,
              c(dimnames(ranef)[[3L]], dimnames(unmeasuredRanef)[[3L]])
            )
          )
        }
      } else {
        unmeasuredRanef <- matrix(
          rnorm(n.samples * n.unmeasured, 0, rep.int(object$tau, n.unmeasured)),
          n.samples,
          n.unmeasured,
          dimnames = list(NULL, ranefNames.test[!measuredLevels])
        )
        ranef <- cbind(ranef, unmeasuredRanef)
      }
    }
  }

  if (type == "ranef") {
    ranef <- if (length(dim(ranef)) > 2L) {
      ranef[,, ranefNames.test, drop = FALSE]
    } else {
      ranef[, ranefNames.test, drop = FALSE]
    }
    return(rbartCombineOrUncombineChains(ranef, n.chains, combineChains))
  }

  ranef <- unname(
    if (length(dim(ranef)) > 2L) {
      ranef[,, as.character(group.by), drop = FALSE]
    } else {
      ranef[, as.character(group.by), drop = FALSE]
    }
  )
  ranef <- rbartCombineOrUncombineChains(ranef, n.chains, combineChains)

  if (
    length(dim(nonParametricPart)) != length(dim(ranef)) ||
      any(dim(nonParametricPart) != dim(ranef))
  ) {
    stop("internal error: fixed and random parts do not conform")
  }
  result <- nonParametricPart + ranef

  responseIsBinary <- is.null(object[["sigma"]])
  if (responseIsBinary) {
    result <- pnorm(result)
  }

  if (type == "ppd") {
    result <- sampleFromPPD(
      result,
      object,
      if (!is.null(weights)) rep_len(weights, length(group.by)),
      n.chains
    )
  }

  if (exists("unmeasuredRanef", inherits = FALSE)) {
    attr(result, "ranef") <- unmeasuredRanef
  }

  padPredictedRows(result, rows)
}

extract.rbart <- function(
  object,
  type = c("ev", "ppd", "bart", "ranef", "trees"),
  sample = c("train", "test"),
  combineChains = TRUE,
  ...
) {
  combineChains <- checkCombineChains(combineChains)
  type <- foldTypeAliases(type)
  if (
    !is.character(type) ||
      length(type) == 0L ||
      type[1L] %not_in% eval(formals(extract.rbart)$type)
  ) {
    stop(
      "type must be in '",
      paste0(eval(formals(extract.rbart)$type), collapse = "', '"),
      "'"
    )
  }
  type <- type[1L]

  n.chains <- if (is.null(object$n.chains)) {
    length(object$fit)
  } else {
    object$n.chains
  }

  if (type == "trees") {
    if (is.null(object$fit)) {
      stop(
        "extracting trees requires rbart to be called with 'keepTrees' == TRUE"
      )
    }
    refuseLegacyRbart(object)
    treesCall <- match.call()
    target <- quote(object$fit[[i]]$getTrees)
    target[[2L]][[2L]][[2L]] <- treesCall$object
    treesCall[[1L]] <- target
    treesCall$object <- NULL
    treesCall$type <- NULL
    treesCall$chainNums <- NULL
    refuseTreesArguments(treesCall, c("sample", "combineChains"))
    treesCall <- dropUnusedTreesArguments(treesCall, object$fit[[1L]], "rbart")
    evalEnv <- parent.frame()
    dotsList <- list(...)
    chainNums <- if ("chainNums" %in% names(dotsList)) {
      as.integer(dotsList[["chainNums"]])
    } else {
      seq_len(n.chains)
    }
    varOrder <- c("sample", "chain", "tree", "n", "var", "value")
    allTrees <- lapply(chainNums, function(i) {
      result_i <- eval(subTermInLanguage(treesCall, quote(i), i), evalEnv)
      if (n.chains > 1L) {
        result_i$chain <- i
      }
      result_i[, varOrder[varOrder %in% colnames(result_i)]]
    })
    if (length(allTrees) > 1L) {
      allTrees <- Reduce(rbind, allTrees)
    } else {
      allTrees <- allTrees[[1L]]
    }
    row.names(allTrees) <- as.character(seq_len(nrow(allTrees)))
    return(allTrees)
  }
  warnUnusedDots(list(...), "extract", "rbart")

  if (
    !is.character(sample) ||
      sample[1L] %not_in% eval(formals(extract.rbart)$sample)
  ) {
    stop(
      "sample must be in '",
      paste0(eval(formals(extract.rbart)$sample), collapse = "', '"),
      "'"
    )
  }
  sample <- sample[1L]

  if (sample == "test" && is.null(object[["yhat.test"]])) {
    stop(
      "cannot extract test sample predictions if no test data exists; use `predict` instead"
    )
  }

  if (type == "ranef") {
    ranefNames <- if (sample == "train") {
      levels(object$group.by)
    } else {
      levels(object$group.by.test)
    }
    ranef <- if (length(dim(object$ranef)) > 2L) {
      object$ranef[,, ranefNames, drop = FALSE]
    } else {
      object$ranef[, ranefNames, drop = FALSE]
    }
    if (n.chains > 1L) {
      if (length(dim(ranef)) > 2L && combineChains) {
        ranef <- combineChains(ranef)
      } else if (length(dim(ranef)) == 2L && !combineChains && n.chains > 1L) {
        ranef <- uncombineChains(ranef, n.chains)
      }
    }

    return(ranef)
  }
  if (asksAtTest(object, sample)) {
    return(atTestRead(extract.rbart, environment()))
  }

  result <- if (sample == "train") object$yhat.train else object$yhat.test
  # if necessary, recover chain information or throw it away
  if (n.chains > 1L) {
    if (length(dim(result)) > 2L && combineChains) {
      result <- combineChains(result)
    } else if (length(dim(result)) == 2L && !combineChains && n.chains > 1L) {
      result <- uncombineChains(result, n.chains)
    }
  }

  if (type == "bart") {
    return(result)
  }

  ranefNames <- if (sample == "train") {
    as.character(object$group.by)
  } else {
    as.character(object$group.by.test)
  }
  ranef <- unname(
    if (length(dim(object$ranef)) > 2L) {
      object$ranef[,, ranefNames, drop = FALSE]
    } else {
      object$ranef[, ranefNames, drop = FALSE]
    }
  )

  if (n.chains > 1L) {
    if (length(dim(ranef)) > 2L && combineChains) {
      ranef <- combineChains(ranef)
    } else if (length(dim(ranef)) == 2L && !combineChains && n.chains > 1L) {
      ranef <- uncombineChains(ranef, n.chains)
    }
  }

  result <- result + ranef

  responseIsBinary <- is.null(object[["sigma"]])
  if (responseIsBinary) {
    result <- pnorm(result)
  }

  if (type == "ppd") {
    if (sample == "test") {
      warnPredictiveTestRowsWeightOne(object)
    }
    ppd <- fitPpdWeights(object, sample)
    result <- sampleFromPPD(
      result,
      object,
      ppd$weights,
      n.chains,
      out = ppd$out
    )
  }

  result
}

fitted.rbart <- function(
  object,
  type = c("ev", "ppd", "bart", "ranef"),
  sample = c("train", "test"),
  ...
) {
  warnUnusedDots(list(...), "fitted", "rbart")
  type <- foldTypeAliases(type)
  if (
    !is.character(type) ||
      length(type) == 0L ||
      type[1L] %not_in% eval(formals(fitted.rbart)$type)
  ) {
    stop(
      "type must be in '",
      paste0(eval(formals(fitted.rbart)$type), collapse = "', '"),
      "'"
    )
  }
  type <- type[1L]

  if (
    !is.character(sample) ||
      sample[1L] %not_in% eval(formals(fitted.rbart)$sample)
  ) {
    stop(
      "sample must be in '",
      paste0(eval(formals(fitted.rbart)$sample), collapse = "', '"),
      "'"
    )
  }
  sample <- sample[1L]
  if (type != "ranef" && asksAtTest(object, sample)) {
    return(atTestRead(fitted.rbart, environment(), first = TRUE))
  }

  if (type == "ev") {
    ranefNames <- dimnames(object$ranef)
    ranefNames <- ranefNames[[length(ranefNames)]]
    if (sample == "train") {
      groupByMatch <- match(object$group.by, ranefNames)
      result <- rbartFittedMean(
        object$yhat.train,
        object$ranef,
        groupByMatch,
        is.null(object[["sigma"]])
      )
    } else {
      groupByMatch <- match(object$group.by.test, ranefNames)
      result <- rbartFittedMean(
        object$yhat.test,
        object$ranef,
        groupByMatch,
        is.null(object[["sigma"]])
      )
    }
  } else {
    result <- extract(object, type, sample)

    result <- if (!is.null(dim(result))) {
      apply(result, length(dim(result)), mean)
    } else {
      mean(result)
    }
  }

  result
}

residuals.rbart <- function(object, ...) {
  warnUnusedDots(list(...), "residuals", "rbart")
  object$y - fitted.rbart(object)
}

# the posterior mean of the residual sd, and 1 on a binary response, which
# has none, as sigma.bart reads one
sigma.rbart <- function(object, ...) {
  warnUnusedDots(list(...), "sigma", "rbart")
  if (is.null(object[["sigma"]])) 1 else mean(object[["sigma"]])
}

nobs.rbart <- function(object, ...) {
  warnUnusedDots(list(...), "nobs", "rbart")
  sum(fitRowsInLikelihood(object))
}
print.rbart <- function(x, ...) {
  printCall(x)
  # a fit saved by 0.9-x says what to do as a note, as bart's does
  if (isLegacyRbart(x)) {
    message("Note: ", savedBy09xSentence())
  }
  invisible(x)
}


rbartCombineOrUncombineChains <- function(x, n.chains, combineChains) {
  if (n.chains > 1L) {
    if (length(dim(x)) > 2L && combineChains) {
      x <- combineChains(x)
    } else if (length(dim(x)) == 2L && !combineChains) {
      x <- uncombineChains(x, n.chains)
    }
  }
  x
}

rbartFittedMean <- function(yhat, ranef, groupByMatch, responseIsBinary) {
  nd <- length(dim(yhat))
  n <- dim(yhat)[nd]
  yhat <- matrix(yhat, ncol = n)
  ranef <- matrix(ranef, ncol = dim(ranef)[length(dim(ranef))])
  eta <- yhat + ranef[, groupByMatch, drop = FALSE]
  if (responseIsBinary) {
    eta <- pnorm(eta)
  }
  colMeans(eta)
}

plot.rbart <- function(
  x,
  plquants = c(0.05, 0.95),
  cols = c("blue", "black"),
  ...
) {
  if ("sigma" %in% names(x)) {
    par(mfrow = c(1L, 2L))
    if (!is.null(dim(x$sigma))) {
      plot(
        NULL,
        type = "n",
        ylab = "sigma",
        xlim = c(1, ncol(x$first.sigma) + ncol(x$sigma)),
        ylim = range(x$first.sigma, x$sigma)
      )
      for (i in seq_len(nrow(x$sigma))) {
        lines(
          c(seq_len(ncol(x$first.sigma)), ncol(x$first.sigma) + 0.5),
          c(
            x$first.sigma[i, ],
            0.5 * (x$first.sigma[i, ncol(x$first.sigma)] + x$sigma[i, 1L])
          ),
          col = "red",
          lty = i
        )
        lines(
          c(
            ncol(x$first.sigma) + 0.5,
            seq.int(ncol(x$first.sigma) + 1, length.out = ncol(x$sigma))
          ),
          c(
            0.5 * (x$first.sigma[i, ncol(x$first.sigma)] + x$sigma[i, 1L]),
            x$sigma[i, ]
          ),
          lty = i
        )
      }
    } else {
      plot(
        c(x$first.sigma, x$sigma),
        col = rep(c("red", "black"), c(length(x$first.sigma), length(x$sigma))),
        ylab = "sigma",
        ...
      )
    }
  }

  if (length(dim(x$ranef)) > 2L) {
    ranef <- x$ranef[,, as.integer(x$group.by)]
  } else {
    ranef <- x$ranef[, as.integer(x$group.by)]
  }
  yhat.train <- x$yhat.train + ranef

  if ("sigma" %in% names(x)) {
    ql <- apply(
      yhat.train,
      length(dim(yhat.train)),
      quantile,
      probs = plquants[1L]
    )
    qm <- apply(yhat.train, length(dim(yhat.train)), quantile, probs = .5)
    qu <- apply(
      yhat.train,
      length(dim(yhat.train)),
      quantile,
      probs = plquants[2L]
    )
    plot(
      x$y,
      qm,
      ylim = range(ql, qu),
      xlab = "y",
      ylab = "posterior interval for E(Y | x)",
      ...
    )

    for (i in seq_along(qm)) {
      lines(rep(x$y[i], 2L), c(ql[i], qu[i]), col = cols[1L])
    }
    abline(0, 1, lty = 2L, col = cols[2L])
  } else {
    ## shouldn't happen for now
    pdrs <- pnorm(yhat.train) #draws of p(Y=1 | x)
    ql <- apply(pdrs, length(dim(pdrs)), quantile, probs = plquants[1L])
    qm <- apply(pdrs, length(dim(pdrs)), quantile, probs = .5)
    qu <- apply(pdrs, length(dim(pdrs)), quantile, probs = plquants[2L])
    plot(
      qm,
      qm,
      ylim = range(ql, qu),
      xlab = "median of p",
      ylab = "posterior interval for P(Y = 1|  x)",
      ...
    )
    for (i in seq_along(qm)) {
      lines(rep(qm[i], 2L), c(ql[i], qu[i]), col = cols[1L])
    }
    abline(0, 1, lty = 2L, col = cols[2L])
  }
}

rejectionSample <- function(
  target,
  dgenerator,
  rgenerator,
  constant,
  boundary,
  log = TRUE,
  maxIter = 100L
) {
  useLog <- log
  rm(log)
  numIters <- 0
  if (useLog) {
    while (TRUE) {
      u <- -rexp(1)
      x <- rgenerator()
      numIters <- numIters + 1
      if (x <= boundary[1] || x >= boundary[2]) {
        next
      }
      if (u < target(x) - constant - dgenerator(x)) {
        return(x)
      }
      if (numIters == maxIter) {
        stop("unable to obtain rejection sample after ", maxIter)
      }
    }
  } else {
    while (TRUE) {
      u <- runif(1)
      x <- rgenerator()
      numIters <- numIters + 1
      if (x <= boundary[1] || x >= boundary[2]) {
        next
      }
      if (u < (target(x) / (constant * dgenerator(x)))) {
        return(x)
      }
      if (numIters == maxIter) {
        stop("unable to obtain rejection sample after ", maxIter)
      }
    }
  }
}

sliceSample <- function(
  target,
  start,
  numSamples = 100L,
  width = NA,
  maxIter = 100L,
  boundary = c(-Inf, Inf),
  log = TRUE
) {
  useLog <- log
  rm(log)

  findMode <- function(target, start, boundary) {
    optimResult <- tryCatch(
      optim(
        start,
        target,
        method = "L-BFGS-B",
        lower = boundary[1L],
        upper = boundary[2L],
        hessian = TRUE,
        control = list(fnscale = -1)
      ),
      error = function(e) e
    )
    if (inherits(optimResult, "error")) {
      ## ||
      ##(is.finite(boundary[1]) && abs(optimResult$par - boundary[1]) < 1e-6) ||
      ##(is.finite(boundary[2]) && abs(optimResult$par - boundary[2]) < 1e-6))
      ## if optim fails, do own gradient ascent
      delta <- 1e-6
      while (
        start - 2 * delta <= boundary[1L] && start + 2 * delta >= boundary[2L]
      ) {
        delta <- delta / 2
      }
      if (start - delta <= boundary[1L]) {
        lh <- target(start)
        mh <- target(start + delta)
        rh <- target(start + 2 * delta)
        deriv <- -(3 * lh - 4 * mh + rh) / (2 * delta)
        hess <- (lh - 2 * mh + rh) / (delta^2)
      } else if (start + delta >= boundary[2L]) {
        lh <- target(start - 2 * delta)
        mh <- target(start - delta)
        rh <- target(start)
        deriv <- (3 * rh - 4 * mh + lh) / (2 * delta)
        hess <- (rh - 2 * mh + lh) / (delta^2)
      } else {
        rh <- target(start + delta)
        mh <- target(start)
        lh <- target(start - delta)
        deriv <- (rh - lh) / (2 * delta)
        hess <- (rh - 2 * mh + lh) / (delta^2)
      }
      step <- abs(deriv / hess) / 5

      lh <- start - step
      mh <- start
      rh <- start + step
      if (lh <= boundary[1L]) {
        lh <- if (is.finite(boundary[1L])) {
          boundary[1L] + delta
        } else {
          start - delta
        }
      }
      if (rh >= boundary[2L]) {
        rh <- if (is.finite(boundary[2L])) {
          boundary[2L] - delta
        } else {
          start + delta
        }
      }
      lf <- target(lh)
      mf <- target(mh)
      rf <- target(rh)

      ## keep going until we've got a middle that is higher than one side or the other
      while ((lf < mf && mf < rf) || (lf > mf && mf > rf)) {
        if (lf >= mf) {
          mh <- lh
          mf <- lf
          lh <- lh - step
          if (lh <= boundary[1L]) {
            lh <- if (is.finite(boundary[1L])) {
              boundary[1L] + delta
            } else {
              mh - delta
            }
          }
          lf <- target(lh)
        } else {
          mh <- rh
          mf <- rf
          rh <- rh + step
          if (rh >= boundary[2L]) {
            rh <- if (is.finite(boundary[2L])) {
              boundary[2L] - delta
            } else {
              mh + delta
            }
          }
          rf <- target(rh)
        }
      }

      optimResult <- tryCatch(
        optim(
          mh,
          target,
          method = "L-BFGS-B",
          lower = boundary[1L],
          upper = boundary[2L],
          hessian = TRUE,
          control = list(fnscale = -1)
        ),
        error = function(e) e
      )
    }
    optimResult
  }

  getInterval <- function(f, x, width, height, boundary) {
    r <- runif(1L)
    x.l <- x - r * width
    x.r <- x + (1 - r) * width

    if (is.finite(boundary[1L])) {
      while (x.l > boundary[1L] && f(x.l) > height) {
        x.l <- x.l - width
      }
      if (x.l < boundary[1L]) x.l <- boundary[1L]
    } else {
      while (f(x.l) > height) {
        x.l <- x.l - width
      }
    }
    if (is.finite(boundary[2L])) {
      while (x.r < boundary[2L] && f(x.r) > height) {
        x.r <- x.r + width
      }
      if (x.r > boundary[2L]) x.r <- boundary[2L]
    } else {
      while (f(x.r) > height) {
        x.r <- x.r + width
      }
    }

    c(x.l, x.r)
  }
  shrinkInterval <- function(x, x.p, int) {
    if (x.p > x) {
      int[2L] <- x.p
    } else {
      int[1L] <- x.p
    }
    int
  }

  f <- target
  if (is.na(width)) {
    optimResult <- findMode(target, start, boundary)

    if (!inherits(optimResult, "error")) {
      if (useLog == TRUE) {
        normalizingConstant <- NULL ## for R CMD check
        evalEnv <- list2env(list(
          target = target,
          normalizingConstant = optimResult$value
        ))
        f <- function(x) exp(target(x) - normalizingConstant)
        environment(f) <- evalEnv
        optimResult$value <- 1
        ## optimResult$hessian is this is theoretically unchanged by the transformation, since f'(x_0) = 0 && (h(x_0) - normConst) = 0, however it can be inaccurate numerically
        optimResult$hessian <- optimHess(
          optimResult$par,
          f,
          control = list(fnscale = -1)
        )
      }
      # width is derived from a normal approximation at the mode based on the equality of second derivatives
      # going out two standard deviations
      width <- 2 * abs(optimResult$hessian[1L] * sqrt(2 * pi))^(-1 / 3)
      if (is.nan(width) || is.infinite(width)) width <- 1000
    } else {
      width <- 1000
    }
  }

  result <- rep(NA_real_, numSamples)
  x <- start
  f.x <- f(x)
  if (f.x <= 1e-2) {
    ## if the starting point has a really low density, we grab a different one using
    ## rejection sampling
    mu <- NULL
    sigma <- NULL ## for R CMD check
    # us normal approximation with a slightly inflated standard deviation
    evalEnv <- list2env(list(mu = start, sigma = 1.15 * width / 2))
    r <- function() rnorm(1, mu, sigma)
    d <- function(x) dnorm(x, mu, sigma, log = TRUE)
    environment(r) <- evalEnv
    environment(d) <- evalEnv
    if (exists("optimResult") && useLog == TRUE) {
      if (inherits(optimResult, "error")) {
        stop("slice sampler failed: unable to determine initial curvature")
      }
      evalEnv$mu <- optimResult$par
      # special case for variance components
      if (
        is.finite(boundary[1L]) &&
          optimResult$par - boundary[1L] < evalEnv$sigma
      ) {
        evalEnv$sigma <- optimResult$par - boundary[1L]
      }
      if (
        is.finite(boundary[2L]) &&
          boundary[2L] - optimResult$par < evalEnv$sigma
      ) {
        evalEnv$sigma <- boundary[2L] - optimResult$par
      }
      c <- target(optimResult$par) - d(optimResult$par)
    } else {
      stop(
        "rejection start for case without optimization and/or not on log scale not yet implemented"
      )
    }

    tryResult <- tryCatch(
      x <- rejectionSample(target, d, r, c, boundary, maxIter = maxIter),
      error = function(e) e
    )
    if (inherits(tryResult, "error")) {
      warnClassed(
        "dbartsFallbackWarning",
        "rejection sample failed after ",
        maxIter,
        " iterations; dominating function may require hand-tuning"
      )
      x <- start
    } else {
      f.x <- f(x)
    }
  }
  for (i in seq_len(numSamples)) {
    u.p <- runif(1L, 0, f.x)
    int <- getInterval(f, x, width, u.p, boundary)
    for (j in seq_len(maxIter)) {
      x.p <- runif(1, int[1L], int[2L])
      f.x <- f(x.p)
      if (is.nan(f.x) || is.infinite(f.x)) {
        stop("slice sampler failed: likely due to underflow")
      }
      if (f.x > u.p) {
        break
      }
      int <- shrinkInterval(x, x.p, int)
    }
    if (j == maxIter) {
      stop("slice sampler failed: maxIter reached")
    }
    x <- x.p
    result[i] <- x
  }
  result
}
