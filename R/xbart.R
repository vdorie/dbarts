xbart <- function(
  formula,
  data,
  subset,
  weights,
  offset,
  verbose = FALSE,
  n.samples = 200L,
  method = c("k-fold", "random subsample"),
  n.test = c(5, 0.2),
  n.reps = 40L,
  n.burn = c(200L, 150L),
  loss = c("rmse", "log", "mcr"),
  n.threads = dbarts::defaultNumThreads(),
  n.trees = 75L,
  k = NULL,
  sd = NULL,
  power = 2,
  base = 0.95,
  split.probs = NULL,
  drop = TRUE,
  sigest = NULL,
  seed = NULL,
  factors = c("categorical", "indicators"),
  family = c("auto", "gaussian", "probit", "logistic"),
  weights.type = NULL,
  leaf.prior = NULL,
  monotone = NULL,
  n.cuts = 100L,
  useQuantiles = FALSE,
  n.thin = 1L,
  storage = c("double", "single"),
  parallel = getOption("dbarts.parallel", "auto"),
  cl = NULL,
  control = dbarts::dbartsControl(),
  sigma = NULL,
  na.action = dbarts::na.keepPredictors,
  ...
) {
  matchedCall <- match.call()
  evalEnv <- parent.frame(1L)
  matchedCall <- bindArguments(matchedCall, evalEnv)
  if (!missing(formula) && inherits(formula, "dbartsData")) {
    formula <- resolveDataObject(formula)
  }
  # a NULL where the default is not NULL is refused by name
  refuseNullArguments(n.trees, n.cuts, useQuantiles, power, base)
  if (!missing(parallel)) {
    refuseNullArguments(parallel)
  }
  # the creation-time estimate is 'sigest'; 'sigma' is 0.9-x's spelling of it,
  # accepted for one release
  sigmaSupplied <- !missing(sigma) && !is.null(sigma)
  sigest <- resolveRenamedSigma(
    !sigmaSupplied,
    missing(sigest),
    sigma,
    sigest,
    "xbart"
  )
  sigest <- if (sigmaSupplied) {
    resolveSigestArg(sigest, "xbart", "silent", "sigma")
  } else {
    resolveSigestArg(sigest, "xbart", "refuse")
  }
  # a number, the name of the rule that estimates one in each fold, or a
  # function called for each fold; the retired spelling takes a number only
  sigestRule <- "auto"
  sigestFunction <- NULL
  if (sigmaSupplied) {
    if (!isSingleNA(sigest)) {
      sigest <- validateSigest(sigest, "xbart")
    }
  } else if (is.function(sigest) || is.list(sigest)) {
    sigestFunction <- xbartSigestFunction(sigest)
    sigest <- NA_real_
  } else {
    resolvedSigest <- resolveSigestRule(sigest, "xbart")
    sigest <- resolvedSigest$value
    sigestRule <- resolvedSigest$rule
  }
  if (sigmaSupplied) {
    matchedCall["sigest"] <- list(if (is.na(sigest)) NULL else sigest)
    matchedCall$sigma <- NULL
  }
  # '...' exists only so a retired argument name reaches a message naming
  # its successor; R refuses an unknown name before any body runs
  supplied <- dotNames(...)
  if ("tree.prior" %in% supplied) {
    refuseRetiredTreePrior(matchedCall[["tree.prior"]], evalEnv, "xbart")
  }
  refuseForeignFrontDoorArgs(supplied, "xbart", names(formals(dbarts::xbart)))
  consolidated <- resolveConsolidatedArgs(
    matchedCall,
    supplied,
    "xbart",
    evalEnv
  )
  if (length(consolidated) > 0L) {
    matchedCall[names(consolidated)] <- NULL
  }

  currEnv <- sys.frame(sys.nframe())

  # the four flat knobs: shape-checked at the surface, mirroring
  # dbartsControl's own validity messages, then folded into the control
  # xbart builds for itself below
  spelled <- names(n.cuts)
  n.cuts <- coerceOrError(n.cuts, "integer")
  names(n.cuts) <- spelled
  if (length(n.cuts) == 0L || anyNA(n.cuts) || any(n.cuts <= 0L)) {
    stop("'n.cuts' must contain positive integers")
  }
  useQuantiles <- checkFlag(useQuantiles, "useQuantiles")
  n.thin <- coerceOrError(n.thin, "integer")
  if (is.na(n.thin) || n.thin <= 0L) {
    stop("'n.thin' must be a positive integer")
  }
  storage <- match.arg(storage)

  # One precedence rule: a flat formal the caller named wins over the control's
  # slot, and a slot they did not name flat stands. n.burn is xbart's own grid
  # axis and n.threads its sweep width - neither is the control field of the
  # same name - so they are excluded. The fields below are forced after both:
  # a sweep runs one chain per cell, keeps no trees or training fits, stores
  # no state, prints nothing, and seeds each cell itself.
  control <- releaseCarriedControl(
    requireDbartsControl(control, "xbart"),
    "xbart"
  )
  stated <- plainForestStated(control, names(matchedCall))
  # the count, a grid of one where written on the control, and the cut settings,
  # which go on the model records and the data object
  copies <- list(
    n.trees = n.trees,
    n.cuts = n.cuts,
    useQuantiles = useQuantiles
  )
  read <- readWrittenCopies(
    control,
    copies[intersect(names(copies), names(matchedCall))]
  )
  copies[names(read$flat)] <- read$flat
  n.trees <- copies$n.trees
  n.cuts <- copies$n.cuts
  useQuantiles <- copies$useQuantiles
  carried <- read$carried$values
  control <- clearWrittenCopies(control)
  attr(control, controlCarriedAttr) <- NULL
  resolved <- mergeFrontDoorControl(
    control,
    matchedCall,
    list(n.thin = n.thin, storage = storage)
  )
  n.thin <- resolved$n.thin
  storage <- resolved$storage
  # 'seed' is resolved from its value, not from whether the call named it: a
  # wrapper forwarding its own seed = NULL must still defer to the control.
  seed <- resolveSeedArg(seed, "xbart")
  if (is.na(seed)) {
    seed <- control@seed
  }
  control@n.thin <- n.thin
  control@storage <- storage
  control@n.chains <- 1L
  control@n.threads <- 1L
  control@keepTrees <- FALSE
  control@keepTrainingFits <- FALSE
  control@updateState <- FALSE
  control@verbose <- FALSE
  tryCatch(validObject(control), error = rethrowValidityError)
  # the seed is the sweep's own: it is read above as 'seed' and drives the
  # per-replication splits and the per-sampler seeds every cell sampler is
  # created under, each handed to a fresh copy of this control's @seed below.
  # Left set here it would additionally seed every unit's first sampler
  # identically, off this one value instead of its own draw.
  control@seed <- NA_integer_

  validateCall <- redirectCall(
    matchedCall,
    quoteInNamespace(validateArgumentsInEnvironment),
    verbose,
    n.samples,
    sigest
  )
  validateCall <- addCallArgument(validateCall, 1L, currEnv)
  validateCall <- addCallArgument(validateCall, 2L, xbart)
  validateCall <- addCallArgument(validateCall, 3L, "xbart")
  validateCall <- addCallArgument(validateCall, "control", control)
  eval(validateCall, evalEnv, getNamespace("dbarts"))

  # the shared validator admits n.samples = 0 - a sampler is free to run
  # without keeping draws - but a cell scored on an empty sample matrix
  # would fault deeper, inside the loss
  if (control@n.samples <= 0L) {
    refuseZeroSamples("xbart")
  }

  if (control@call != call("NA")[[1L]]) {
    control@call <- expandForwardedCall(writtenCall(matchedCall), evalEnv)
  }

  # named ahead of the data build, matching bart()/dbarts(), so
  # a bad family is refused before the response is ingested rather than after
  familySpec <- resolveFamily(
    matchedCall$family,
    eval(formals(dbarts::xbart)$family),
    "xbart",
    evalEnv
  )
  family <- familySpec@token

  dataCall <- redirectCall(
    matchedCall,
    quoteInNamespace(dbartsData),
    formula,
    data,
    subset,
    weights,
    offset,
    factors,
    na.action
  )
  dataCall$keep.data <- FALSE
  # a count-matrix data object declares the multinomial model, whose fitted
  # quantity is K probabilities per observation; every loss this function
  # evaluates is written against one location, so the fit would be scored as
  # though the slab were n rows. Refused ahead of the family resolution below,
  # which resolves counts to multinomial from "auto"
  refuseCountsCarryingData(formula, "xbart()", family)
  # beside a data object, as at bart(), no forests list gives one forest: the
  # bases a sampler's data hold are not part of the model; the mask they hold
  # keeps its rows out of every fold's fit and loss as weights of 0 do
  if (inherits(formula, "dbartsData")) {
    formula <- withMaskAsWeights(installFitBases(formula, NULL))
  }
  refuseResponseFreeFormula(formula, "xbart()")
  refuseForestTerm(formula, "xbart")
  # the first argument has been read above and is handed on as its value;
  # predictors that draw their rows are then read once, as the response is.
  # Under a logistic family a two-column response is a binomial's successes
  # and failures, as bart() reads it: on a formula the data object reads them
  # off the model frame, and on the matrix interface they ride its counts
  handed <- list(formula = formula)
  # a data frame of numbers as the matrix interface's response is its matrix,
  # and a matrix of one row its vector, as at bart()
  if (
    !is.formula(formula) &&
      !inherits(formula, "dbartsData") &&
      !missing(data)
  ) {
    data <- readResponseFrame(data, NROW(formula))
  }
  if (identical(family, "logistic")) {
    if (is.formula(formula)) {
      attr(handed$formula, binomialResponseAttr) <- TRUE
    } else if (
      !inherits(formula, "dbartsData") &&
        !missing(data) &&
        is.matrix(data) &&
        ncol(data) == 2L
    ) {
      # another matrix reaches the data object, whose refusal is restated
      # in xbart's words
      handed$counts <- validateCounts(
        data,
        binomialCountsWhat,
        rows = keptRows(if (!missing(subset)) subset, nrow(data))
      )
      if (!missing(subset)) {
        handed["subset"] <- list(subset)
      }
      dataCall$data <- NULL
    }
  } else if (
    identical(family, "probit") &&
      !missing(data) &&
      is.matrix(data) &&
      ncol(data) == 2L
  ) {
    stop(probitBinomialMessage)
  }
  # the response likewise, and a formula's data
  if (!missing(data) && "data" %in% names(dataCall)) {
    handed["data"] <- list(data)
  }
  dataCall <- handOn(dataCall, handed)
  data <- withMatrixResponseRestated(
    "xbart()",
    family,
    withBinaryResponsePrecision(family, eval(dataCall, evalEnv))
  )
  # a Surv formula response silently becomes log(time) with the censoring
  # status parked in the survival slot (dbartsData()'s own short-circuit,
  # which has no family vocabulary to refuse it by) - xbart() reads neither the
  # slot nor 'family' the way dbarts()'s aft/hazard blocks do, so left
  # unrefused this would cross-validate log(time) as an ordinary gaussian
  # response and silently discard every censored observation's status
  if (!is.null(data@survival)) {
    stop(
      "xbart() does not cross-validate a survival (Surv) response; fit ",
      "with bart()/dbarts() using family = \"aft\" or \"hazard\" instead"
    )
  }
  data <- applyCutSettings(
    data,
    list(n.cuts = n.cuts, useQuantiles = useQuantiles, stated = stated)
  )
  # a grid the data object still carries is what its folds take, as dbarts()
  # takes it
  data <- checkCutPointsRecord(data)
  refuseCarriedOrderedGrid(data, list(cutPoints = orderedFactorGrids(data)))
  data@sigma <- sigest
  refuseUnsplittableFit(data)

  # a factor/logical/character response is a classification; xbart cross-
  # validates the 2-level (probit) case only, never multinomial. A numeric
  # response takes the 0/1-vs-continuous path.
  autoDescription <- if (family == "auto") describeAutoResponse(data)
  family <- resolveClassificationFamily(
    data,
    family,
    "xbart",
    "gaussian",
    response = responseWrittenAs(matchedCall, evalEnv)
  )
  binomial <- identical(family, "logistic") && !is.null(dataCounts(data))
  if (binomial) {
    # the response is the trials, which no 0/1 rule reads
    counts <- dataCounts(data)
    if (
      all(counts[, 1L] == 0L, na.rm = TRUE) ||
        all(counts[, 2L] == 0L, na.rm = TRUE)
    ) {
      warnSingleClass(family)
    }
  } else if (data@response.type == "numeric") {
    uniqueResponses <- unique(dataResponse(data))
    responseIsBinary <- length(uniqueResponses) == 2L &&
      all(sort(uniqueResponses) == c(0, 1))
    if (family == "auto") {
      family <- if (responseIsBinary) "probit" else "gaussian"
    } else if (
      family != "gaussian" &&
        !responseIsBinary &&
        !responseHasSingleClass(dataResponse(data))
    ) {
      # gaussian on a 0/1 response is a legitimate request; the binary
      # families need latent-variable coding
      refuseNonBinaryResponse(family, dataResponse(data))
    }
  }
  if (
    isBinaryFamily(family) &&
      !binomial &&
      responseHasSingleClass(dataResponse(data))
  ) {
    warnSingleClass(family)
  }
  control@binary <- isBinaryFamily(family)

  # the shared weight policy (enforceWeightPolicy): a probit takes 0/1
  # weights, membership, and refuses any other (the data object keeps an
  # all-ones vector as given, and the loss reads it as weights of 1), a
  # logistic model takes count weights, whole or not, a 0 a row out, and a
  # gaussian
  # fit is unrestricted. xbart's own family is always
  # gaussian/probit/logistic, so the function's ordinal/nbinom branches never
  # fire here. Each fold's view carries its rows' weights to the fold's
  # sampler, and the held-out loss weights a row of weight 0 out.
  weightsType <- resolveWeightsType(
    validateWeightsType(weights.type),
    family,
    weights = dataWeights(data)
  )
  data <- enforceWeightPolicy(data, family)
  refuseDataOverflow(data)

  # one constraint for every cell and fold, read as the fitting functions read
  # it; it takes the tree moves and the fixed k it takes there
  monotoneResolved <- resolveMonotone(
    resolveForestArguments(matchedCall, evalEnv, "monotone")$monotone,
    data
  )
  constrained <- !is.null(monotoneResolved)
  if (constrained) {
    control@proposal.probs <- monotoneProposalProbs(control@proposal.probs)
  }

  # match.arg's reading, as 'parallel' has: the default vector is its first
  # entry, and one string is matched partially
  methods <- eval(formals(xbart)$method)
  method <- if (identical(method, methods)) {
    methods[1L]
  } else {
    methods[matchOneToken(method, methods)]
  }
  if (anyNA(method)) {
    stop(
      "method must be in '",
      paste0(methods, collapse = "', '"),
      "'"
    )
  }
  if (!is.null(matchedCall$method) && is.null(matchedCall$n.test)) {
    n.test <- eval(formals(xbart)$n.test)[match(
      method,
      eval(formals(xbart)$method)
    )]
  }
  n.test <- n.test[1L]

  if (is.null(matchedCall$loss)) {
    loss <- loss[if (!control@binary) 1L else 2L]
  } else if (is.function(loss)) {
    if (length(formals(loss)) != 3L) {
      stop("supplied loss function must take exactly three arguments")
    }
  } else if (is.list(loss)) {
    if (!is.function(loss[[1L]])) {
      stop("first member of loss-list must be a function")
    }
    if (length(formals(loss[[1L]])) != 3L) {
      stop("supplied loss function must take exactly three arguments")
    }
    if (!is.environment(loss[[2L]])) {
      stop("second member of loss-list must be an environment")
    }
  }

  # the grid: the formal, or a count written on the control
  n.trees <- coerceOrError(n.trees, "integer")
  if (anyNA(n.trees) || any(n.trees <= 0L)) {
    stop("'n.trees' must contain only positive integers")
  }
  # against the grid and the data object the cross-validation takes
  warnNotUsed(
    carried,
    list(
      n.trees = n.trees,
      useQuantiles = isTRUE(data@useQuantiles),
      n.cuts = data@n.cuts
    ),
    notUsedWords("xbart")
  )

  # a supplied leaf.prior contributes the leaf model shape - normal(k), the
  # default, linear(columns, k), or gp(columns, k, ...), whose designated
  # covariate columns resolve against the model matrix; the k argument
  # drives the k grid as always, with a k inside the supplied prior standing
  # in for a missing k argument, and the sd argument drives the same axis in
  # absolute spreads, with a named sd inside the prior standing in for it
  leafSpec <- NULL
  # these default to NULL, so a written NULL is the name left out
  leafRead <- evaluateWrittenNull(
    matchedCall,
    c("k", "sd", "leaf.prior", "split.probs"),
    evalEnv
  )
  matchedCall[leafRead$null] <- NULL
  matchedCall <- withEvaluated(matchedCall, leafRead)
  if (!is.null(matchedCall[["leaf.prior"]])) {
    leafSpec <- evalInVocabulary(
      matchedCall[["leaf.prior"]],
      dbartsPriors[c("normal", "linear", "gp", "chi", "invchi")],
      evalEnv,
      resolvedAs(
        "leaf.prior",
        c("NULL", "dbartsLeafPrior"),
        "leaf prior specification"
      )
    )
  }
  if (constrained) {
    refuseMonotoneLeafCovariates(leafSpec)
  }

  # the k axis is 0.9-x's numeric vector or a list whose entries are numbers
  # and hyperprior objects, so one sweep scores fixed k against modeled k.
  # Read off the unevaluated argument in the prior vocabulary, as every other
  # prior argument here is, so k = list(1, chi()) resolves without the
  # constructor standing on the caller's search path. An absent k is ONE cell
  # at the front door's own default for the response type - fixed 2
  # continuous or under a monotone constraint, chi(1.5, 2) binary - so a
  # default xbart call scores the model a default bart call fits; a k carried
  # by a supplied leaf.prior stands in for a missing argument.
  kGiven <- !is.null(matchedCall[["k"]])
  sdGiven <- !is.null(matchedCall[["sd"]])
  if (kGiven && sdGiven) {
    stop(
      "give either 'k' (relative to each fold's scale) or 'sd' (absolute ",
      "spreads on the family's scale) as the grid, not both"
    )
  }
  leafSd <- if (is.null(leafSpec)) NULL else leafSpec@prior.sd
  if (!is.null(leafSd) && (kGiven || sdGiven)) {
    grid <- if (kGiven) "k" else "sd"
    stop(
      "the leaf prior's 'sd' and the '",
      grid,
      "' grid both state the spread; drop the leaf prior's 'sd' and name ",
      "the spreads in the 'sd' grid"
    )
  }
  if (sdGiven && !is.null(leafSpec) && !is.null(leafSpec@k)) {
    stop(
      "the leaf prior's 'k' and the 'sd' grid both state the spread; drop ",
      "the leaf prior's 'k'"
    )
  }
  # the axis is one of k or sd; a named sd in the leaf prior is a one-cell sd
  # axis. Each cell is a leaf hyperprior plus the anchor it is relative to,
  # NA on the k axis, where the fold's own data fixes the anchor.
  sdAxis <- sdGiven || !is.null(leafSd)
  if (sdAxis) {
    sdSpec <- if (sdGiven) {
      evalInVocabulary(matchedCall[["sd"]], dbartsPriors, evalEnv)
    } else {
      leafSd
    }
    sdGrid <- resolveSdGrid(sdSpec, constrained)
    kGrid <- lapply(sdGrid, function(cell) cell$leaf.hyperprior)
    kAnchors <- vapply(sdGrid, function(cell) cell$prior.scale, 0.0)
    kLabels <- vapply(sdGrid, function(cell) cell$label, "")
    sortKeys <- vapply(sdGrid, function(cell) cell$sort.key, 0.0)
  } else {
    kSpec <- if (kGiven) {
      evalInVocabulary(matchedCall[["k"]], dbartsPriors, evalEnv)
    } else if (!is.null(leafSpec)) {
      leafSpec@k
    }
    kGrid <- resolveKGrid(kSpec, control@binary, constrained)
    kAnchors <- rep(NA_real_, length(kGrid))
    kLabels <- vapply(kGrid, kGridLabel, "")
    sortKeys <- vapply(kGrid, kGridSortKey, 0.0)
  }
  # swept most shrunk first - largest k, smallest sd - so every warm start
  # comes from a simpler forest than the cell before it; a modeled cell has
  # no fixed value to order by and sweeps last, in the order it was written.
  # kOrder un-permutes the reported axis back to the caller's order once the
  # result array is final
  kOrder <- order(sortKeys, decreasing = TRUE)
  kGrid <- kGrid[kOrder]
  kAnchors <- kAnchors[kOrder]

  power <- coerceOrError(power, "numeric")
  base <- coerceOrError(base, "numeric")
  drop <- checkFlag(drop, "drop")
  if (anyNA(power) || any(power <= 0)) {
    stop("'power' must contain only positive values")
  }
  if (anyNA(base) || any(base <= 0 | base >= 1)) {
    stop("'base' must contain only values in (0, 1)")
  }

  # power and base are grid axes, which cellModel writes on the record each
  # cell; split.probs, a vector or dart(), resolves in its vocabulary as the
  # fitting functions resolve it, and rides every cell unchanged
  tree.prior <- splitProbsRecord(
    matchedCall[["split.probs"]],
    ncol(dataPredictors(data)),
    evalEnv
  )
  tree.prior@power <- power[1L]
  tree.prior@base <- base[1L]
  tree.prior <- resolveSplitProbabilities(tree.prior, data)

  # the leaf model is built at the first cell's k; cellModel swaps the
  # hyperprior itself as the sweep moves along the axis
  kValue <- kGridValue(kGrid[[1L]])
  if (is.null(leafSpec)) {
    leafPrior <- quote(normal(k))
    leafPrior[[1L]] <- quoteInNamespace(normal)
    leafPrior[[2L]] <- kValue
    leafPrior <- eval(leafPrior)
  } else {
    # the grid replaces the supplied prior's own k or sd; the leaf model's
    # shape is all it keeps
    leafPrior <- if (is(leafSpec, "dbartsLinearPrior")) {
      resolveLeafCovariates(linear(leafSpec@columns, kValue), data)
    } else if (is(leafSpec, "dbartsGPPrior")) {
      resolveLeafCovariates(
        gp(
          leafSpec@columns,
          kValue,
          leafSpec@lengthscale,
          leafSpec@max.leaf.size
        ),
        data
      )
    } else {
      normal(kValue)
    }
  }
  leaf.hyperprior <- kGrid[[1L]]
  # an infinite value in a leaf covariate is refused in its own words ahead
  # of the starting sigma, whose regression would ask for 'sigest'
  refuseLeafCovariateInfinite(data, leafPrior)

  # a binary family runs on a fixed unit latent scale (R/spec.R's
  # fixedUnitScale rule): the residual prior is overridden where one is
  # given, not just where one is missing, matching the shared resolver, so a
  # caller cannot silently cross-validate an unfixed residual scale under a
  # family that has none. Otherwise the prior comes off the family object it
  # rides, or off the retired flat spelling this door still reads, which is
  # refused beside a family that named 'sigma' too unless the two agree.
  residPrior <- reconcileResidPrior(
    consolidatedResidPrior(consolidated),
    "resid.prior",
    familySpec
  )
  refuseSigestUnderFixedPrior(
    residPrior,
    if (is.null(sigestFunction)) sigest else sigestFunction,
    if (sigmaSupplied) "sigma" else "sigest"
  )
  resid.prior <- if (control@binary) {
    fixed(1)
  } else if (!is.null(residPrior)) {
    residPrior
  } else {
    chisq()
  }
  # An unsupplied sigest is estimated per fold from the fold's training rows,
  # so no fold's residual prior reads its held-out responses. The estimate on
  # all rows still runs once, here, to raise any refusal once, to say what is
  # computed under 'verbose', and to fix the routine every fold runs on its
  # own rows: lm.fit, the sparse one, or none where all rows leave no residual
  # degrees of freedom. A function is called per fold in their place, with no
  # estimate on all rows. A fixed residual scale reads no estimate, so none
  # is made and no fold fits one: the slot holds the fixed value.
  # one warning for the rows in the likelihood leaving nothing to read a scale
  # from; a fold that falls back is counted under 'verbose'. It names the
  # starting sigma where one is estimated from the rows
  allRows <- scaleRowsFallBack(
    data,
    family,
    sigma = identical(family, "gaussian") &&
      is.na(data@sigma) &&
      is.null(sigestFunction) &&
      !control@binary &&
      !is(resid.prior, "dbartsFixedPrior")
  )
  sigmaPerFold <- NULL
  if (is(resid.prior, "dbartsFixedPrior")) {
    if (is.na(data@sigma) && !control@binary) {
      data@sigma <- sqrt(resid.prior@value)
    }
  } else if (!is.null(sigestFunction)) {
    sigmaPerFold <- "function"
  } else if (is.na(data@sigma)) {
    fellBack <- FALSE
    data@sigma <- withCallingHandlers(
      estimateStartingSigma(
        if (allRows) withoutWeights(data) else data,
        sigestRule,
        verbose,
        frequency = identical(weightsType, "frequency")
      ),
      dbartsSigmaFallback = function(condition) fellBack <<- TRUE
    )
    sigmaPerFold <- if (fellBack) {
      "marginal"
    } else {
      startingSigmaRoute(
        dataPredictors(data),
        sigestRule,
        data@sparse.from.indicators
      )
    }
  }
  model <- newValidated(
    "dbartsModel",
    tree.prior,
    leafPrior,
    leaf.hyperprior,
    resid.prior,
    family = family,
    # an sd cell's anchor is held across folds, created or re-modeled:
    # cellModel swaps it per cell, and the setModel branch re-derives it
    prior.scale = kAnchors[[1L]],
    leaf.scale = defaultLeafScale(family)
  )
  model@weights.type <- weightsType
  if (constrained) {
    model <- withMonotone(model, monotoneResolved)
  }
  # each cell's tree count goes on its model's record (cellModel); the
  # quantile rule is the data object's, which the shared handle takes
  model@forests <- list(plainForestRecord(n.trees[1L]))
  refuseUnusableRuleGibbs(control, model)

  numObservations <- length(dataResponse(data))
  if (method == "k-fold") {
    n.test <- coerceOrError(n.test, "integer")
    if (is.na(n.test) || n.test < 2L || n.test > numObservations) {
      stop(
        "for k-fold crossvalidation, 'n.test' must be an integer in [2, ",
        numObservations,
        "]"
      )
    }
    foldSizes <- rep.int(numObservations %/% n.test, n.test) +
      rep.int(
        c(1L, 0L),
        c(numObservations %% n.test, n.test - numObservations %% n.test)
      )
    numTest <- 0L
  } else {
    n.test <- coerceOrError(n.test, "numeric")
    # a count of test rows is whole; 1.5 is neither a fraction nor a count
    if (is.na(n.test) || (n.test > 1 && n.test != round(n.test))) {
      stop(
        "for random subsample crossvalidation, 'n.test' is a fraction in ",
        "(0, 1) or a whole number of test rows"
      )
    }
    if (n.test > 1) {
      n.test <- n.test / numObservations
    }
    if (n.test <= 0 || n.test >= 1) {
      stop(
        "for random subsample crossvalidation, 'n.test' must be in (0, 1)"
      )
    }
    numTest <- max(
      1L,
      min(numObservations - 1L, as.integer(round(n.test * numObservations)))
    )
    foldSizes <- integer()
  }

  n.reps <- coerceOrError(n.reps, "integer")
  if (is.na(n.reps) || n.reps <= 0L) {
    stop("'n.reps' must be a positive integer")
  }
  n.burn <- coerceOrError(n.burn, "integer")
  refuseThreeElementBurn(n.burn)
  n.burn <- rep_len(n.burn, 2L)
  if (anyNA(n.burn) || any(n.burn < 0L)) {
    stop("'n.burn' must contain non-negative integers")
  }
  unstated <- missing(n.threads)
  n.threads <- coerceOrError(n.threads, "integer")
  n.threads <- fallBackToOneThread(n.threads, unstated)
  if (length(n.threads) != 1L) {
    stop("'n.threads' must be of length 1")
  }
  if (is.na(n.threads)) {
    stop(naThreadsMessage)
  }
  if (n.threads <= 0L) {
    stop("'n.threads' must be a positive integer")
  }
  if (!is.null(cl) && (!inherits(cl, "cluster") || length(cl) == 0L)) {
    stop("'cl' must be NULL or a non-empty cluster from the parallel package")
  }
  parallel <- match.arg(parallel, c("auto", "fork", "socket"))
  if (parallel == "fork" && .Platform$OS.type == "windows") {
    stop("parallel = \"fork\" is not available on Windows; use \"socket\"")
  }

  # DART holds its Dirichlet updates until the forest is likelihood-informed;
  # as the fitting functions default it to half the burn-in, default here to
  # half the fresh-sampler burn-in each cell runs
  if (
    is(model@tree.prior, "dbartsDartPrior") &&
      is.na(model@tree.prior@update.delay)
  ) {
    model@tree.prior@update.delay <- as.numeric(n.burn[1L] %/% 2L)
  }

  lossFunction <- xbartLossFunction(loss, control, family)
  lossGiven <- is.function(loss) || is.list(loss)

  # announced once here, after the refusals and in the calling process,
  # however many replications or workers the cross-validation fans out to
  if (!is.null(autoDescription)) {
    announceAutoFamily(verbose, family, autoDescription)
  }

  # a replication draws a data split and sweeps every parameter cell over
  # it. Chains warm-start only across cells - the training data is
  # identical there, so carrying trees is sound - and never across folds
  # or splits, whose held-out rows the previous training set contained.
  # Restarting each split from a fresh forest keeps a slow-mixing cell from
  # remembering the previous fold and scoring optimistically on its own
  # held-out rows. Tree counts are fixed at a sampler's creation, so they
  # vary slowest and each count gets a fresh fit per split.
  kLength <- length(kGrid)
  cells <- expand.grid(
    iBase = seq_along(base),
    iPower = seq_along(power),
    iK = seq_len(kLength),
    iTrees = seq_along(n.trees)
  )
  numCells <- nrow(cells)

  spec <- namedList(
    control,
    model,
    data,
    n.samples = control@n.samples,
    n.burn,
    n.trees,
    kHyperpriors = kGrid,
    kAnchors,
    power,
    base,
    cells,
    lossFunction,
    lossGiven,
    sigmaPerFold,
    sigmaFunction = sigestFunction,
    # a worker starts a fresh session; it is handed this one's warned-once
    # keys so a key already warned here stays silent there. A new key fires
    # once per worker, and the caller's deduplication reports it once
    onceKeys = warnedOnceKeys(),
    warn = getOption("warn")
  )

  # work is distributed over (replication, fold) UNITS rather than over
  # replication ranges: each fold of a replication is an independent fit, so
  # a k-fold call with a single replication fills every worker instead of
  # running the whole sweep on one. Cells still run in a fixed order within a
  # unit, which is what the k warm start inside a fold rides on.
  numFolds <- if (method == "k-fold") length(foldSizes) else 1L
  numUnits <- n.reps * numFolds
  numChunks <- max(
    1L,
    min(if (is.null(cl)) n.threads else min(n.threads, length(cl)), numUnits)
  )
  workerKind <- if (numChunks == 1L) {
    "session"
  } else if (!is.null(cl)) {
    "cluster"
  } else if (
    parallel == "fork" ||
      (parallel == "auto" &&
        .Platform$OS.type != "windows" &&
        !identical(Sys.getenv("RSTUDIO"), "1") &&
        !identical(Sys.getenv("POSITRON"), "1") &&
        !identical(.Platform$GUI, "AQUA"))
  ) {
    "fork"
  } else {
    "socket"
  }
  # a socket worker loads dbarts from a library, so one starts only where the
  # session's dbarts came from one; otherwise the units run here, which
  # changes no result
  sessionLibrary <- sessionDbartsLibrary()
  if (workerKind == "socket" && is.null(sessionLibrary)) {
    warnClassed(
      "dbartsFallbackWarning",
      "unable to multithread, defaulting to single: ",
      "dbarts was not loaded from a library"
    )
    numChunks <- 1L
    workerKind <- "session"
  }
  chunkIndices <- parallel::splitIndices(numUnits, numChunks)

  # each replication draws its data split from its own seed, and each unit's
  # sampler(s) their own: one seed per sampler a unit creates - one per
  # distinct tree count, since a fresh sampler is minted only when the tree
  # count changes (see xbartRunUnits) - all drawn here from the call's seed
  # alone, so a seed reproduces at any 'n.threads': no draw depends on which
  # worker ran a unit, on how many there were, or on RNGkind(), since a
  # unit's seed reaches its sampler through the control's seed slot rather
  # than a worker-side set.seed(). A supplied seed leaves the caller's stream
  # untouched; without one the seeds come off that stream, advancing it
  # exactly that far and no further at any thread count.
  numTreeCounts <- length(n.trees)
  seeds <- if (!is.na(seed)) {
    withFixedSeed(
      seed,
      sample.int(.Machine$integer.max, n.reps + numUnits * numTreeCounts)
    )
  } else {
    sample.int(.Machine$integer.max, n.reps + numUnits * numTreeCounts)
  }
  splitSeeds <- seeds[seq_len(n.reps)]
  # row i holds unit i's per-sampler seeds, in n.trees order
  unitSeeds <- matrix(
    seeds[n.reps + seq_len(numUnits * numTreeCounts)],
    numUnits,
    numTreeCounts,
    byrow = TRUE
  )

  # every stream below is one of those seeds, and at a single worker the
  # units run in THIS process, so the caller's own stream is saved across the
  # whole dispatch rather than left wherever the last fold stopped
  runUnits <- function() {
    # the splits are drawn here rather than on the worker that runs them, so
    # this process's RNGkind() governs them at every thread count regardless
    # of what a worker is set to
    unitRows <- vector("list", numUnits)
    for (replication in seq_len(n.reps)) {
      set.seed(splitSeeds[replication])
      if (method == "k-fold") {
        permutation <- sample.int(numObservations)
        foldOffset <- 0L
        for (fold in seq_len(numFolds)) {
          unitRows[[(replication - 1L) * numFolds + fold]] <- sort(
            permutation[foldOffset + seq_len(foldSizes[fold])]
          )
          foldOffset <- foldOffset + foldSizes[fold]
        }
      } else {
        unitRows[[replication]] <- sort(sample.int(numObservations, numTest))
      }
    }

    if (numChunks == 1L) {
      return(list(xbartRunChunk(spec, unitRows, unitSeeds)))
    }
    chunkRows <- lapply(chunkIndices, function(indices) unitRows[indices])
    chunkSeeds <- lapply(
      chunkIndices,
      function(indices) unitSeeds[indices, , drop = FALSE]
    )
    # a worker that fails hands back its condition rather than raising it, so
    # its class survives the trip and it is raised here, where xbart's call
    # is put on it
    results <- if (workerKind == "fork") {
      forked <- parallel::mclapply(
        seq_len(numChunks),
        function(i) {
          xbartRunChunkCaught(spec, chunkRows[[i]], chunkSeeds[[i]])
        },
        mc.cores = numChunks,
        mc.preschedule = FALSE
      )
      # a child that dies without a condition shows as a NULL result, and
      # mclapply's own warning about it is left to signal
      for (result in forked) {
        if (
          !inherits(result, "condition") &&
            (!is.list(result) || is.null(result$loss))
        ) {
          stop(
            "a forked worker exited without a result; ",
            "try parallel = \"socket\""
          )
        }
      }
      forked
    } else {
      cluster <- if (workerKind == "cluster") {
        cl
      } else {
        made <- parallel::makeCluster(numChunks)
        on.exit(parallel::stopCluster(made), add = TRUE)
        useSessionLibrary(made, sessionLibrary)
        made
      }
      # passing the namespace function itself serializes it by reference,
      # loading dbarts on the workers without shipping this frame; a worker's
      # own RNGkind() never matters, since every sampler it creates seeds off
      # control's seed slot rather than that worker's stream
      parallel::clusterMap(
        cluster[seq_len(numChunks)],
        xbartRunChunkCaught,
        unitRows = chunkRows,
        unitSeeds = chunkSeeds,
        MoreArgs = list(spec = spec),
        SIMPLIFY = FALSE
      )
    }
    for (result in results) {
      if (inherits(result, "condition")) {
        stop(result)
      }
    }
    results
  }

  if (verbose) {
    cat(
      "running ",
      numCells,
      " parameter combination",
      if (numCells > 1L) "s" else "",
      " x ",
      numUnits,
      " (replication, fold) unit",
      if (numUnits > 1L) "s" else "",
      " on ",
      numChunks,
      " ",
      workerKind,
      " worker",
      if (numChunks > 1L) "s" else "",
      "\n",
      sep = ""
    )
  }

  # unit-major, cells within; the folds of one replication are contiguous, so
  # the reported loss is their average, as it was when one worker ran every
  # fold of a replication in sequence
  chunkResults <- withFitCall(withPreservedSeed(runUnits()), sys.call())
  unitLoss <- do.call(rbind, lapply(chunkResults, `[[`, "loss"))
  signalChunkWarnings(chunkResults)
  # all rows allowed a regression; the units whose own rows did not took the
  # sd of their response, which is said once for the run
  numSigmaFallbacks <- sum(unlist(lapply(chunkResults, `[[`, "sigmaFallbacks")))
  numWeightedFallbacks <- sum(unlist(lapply(
    chunkResults,
    `[[`,
    "weightedSigmaFallbacks"
  )))
  if (numSigmaFallbacks > 0L) {
    # the weighted and the unweighted stand-in, each with the units that took
    # it: a fold of weights all 1, or under counts one whose training rows'
    # counts total at most 1, takes the unweighted one, so the two can mix
    byCount <- identical(weightsType, "frequency")
    words <- c(standInWords(TRUE, byCount), standInWords(FALSE, byCount))
    numTaken <- c(
      numWeightedFallbacks,
      numSigmaFallbacks - numWeightedFallbacks
    )
    # counts first, so a count never reads as part of the stand-in's words:
    # "in k of N units, <words>", then "and, in m, <words>" for the other
    taken <- which(numTaken > 0L)
    position <- seq_along(taken)
    stated <- paste0(
      c(", in ", " and, in ")[position],
      numTaken[taken],
      c(paste0(" of ", numUnits, " (replication, fold) units"), "")[position],
      ", ",
      words[taken],
      collapse = ""
    )
    announceStartingSigma(
      verbose,
      "starting sigma is",
      stated,
      ": the linear model leaves no residual degrees of freedom in their ",
      "training rows; supply 'sigest' to set it"
    )
  }
  # folds whose rows in the likelihood left no scale to read: counted, and
  # said under verbose only, as no warning would come of every split
  numScaleFallbacks <- sum(unlist(lapply(chunkResults, `[[`, "scaleFallbacks")))
  if (verbose && numScaleFallbacks > 0L) {
    message(
      "the response's scale and the prior's center are taken from every ",
      "training row in ",
      numScaleFallbacks,
      " of ",
      numUnits,
      " (replication, fold) units: fewer than two distinct values of the ",
      "response are in the likelihood of their training rows"
    )
  }
  numResults <- ncol(unitLoss)
  lossValues <- matrix(
    apply(
      array(unitLoss, c(numCells, numFolds, n.reps, numResults)),
      c(1L, 3L, 4L),
      mean
    ),
    n.reps * numCells,
    numResults
  )

  # place by index so the array layout is independent of evaluation order
  dims <- c(n.reps, length(n.trees), kLength, length(power), length(base))
  repIndex <- rep(seq_len(n.reps), each = numCells)
  cellIndex <- rep.int(seq_len(numCells), n.reps)
  linearIndex <- repIndex +
    n.reps *
      ((cells$iTrees[cellIndex] - 1L) +
        length(n.trees) *
          ((cells$iK[cellIndex] - 1L) +
            kLength *
              ((cells$iPower[cellIndex] - 1L) +
                length(power) * (cells$iBase[cellIndex] - 1L))))
  result <- array(NA_real_, c(dims, numResults))
  cellCount <- prod(dims)
  for (i in seq_len(numResults)) {
    result[linearIndex + (i - 1L) * cellCount] <- lossValues[, i]
  }

  # axis 3 is k, still in the decreasing sweep order; restore the caller's
  # order on both the array and the k axis before anything is reported
  if (length(kGrid) > 1L) {
    kOrderInv <- kOrder
    kOrderInv[kOrder] <- seq_along(kOrder)
    result <- result[,, kOrderInv, , , , drop = FALSE]
  }
  # the k or sd axis labels its cells: a fixed cell by its value, at the two
  # significant digits every other axis prints, a modeled cell by the
  # constructor call that rebuilds it
  k <- sd <- kLabels

  varNames <- c("n.trees", if (sdAxis) "sd" else "k", "power", "base")
  dimIncluded <- c(
    TRUE,
    if (drop) length(n.trees) > 1L else TRUE,
    if (drop) length(k) > 1L else TRUE,
    if (drop) length(power) > 1L else TRUE,
    if (drop) length(base) > 1L else TRUE,
    numResults > 1L
  )
  newDims <- c(dims, numResults)[dimIncluded]
  if (length(newDims) == 1L) {
    result <- as.vector(result)
  } else {
    dim(result) <- newDims
    dimNames <- vector("list", length(newDims))
    names(dimNames) <- c(
      "rep",
      varNames[dimIncluded[2L:5L]],
      if (numResults > 1L) "loss"
    )
    for (varName in varNames[dimIncluded[2L:5L]]) {
      x <- get(varName)
      dimNames[[varName]] <- as.character(
        if (is.double(x)) signif(x, 2L) else x
      )
    }
    dimnames(result) <- dimNames
  }

  result
}

## The position in 'choices' of a single string, matched partially as
## match.arg matches one; NA for anything else.
matchOneToken <- function(value, choices) {
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    return(NA_integer_)
  }
  pmatch(value, choices)
}

## Resolve the loss argument into function(y.test, testSamples, weights):
## testSamples is numTestObservations x numSamples, on the latent scale for
## binary responses. The built-in binary losses transform by the family's
## link.
xbartLossFunction <- function(loss, control, family) {
  # a supplied function keeps its own environment, so a closure keeps what it
  # captured; the list form calls it from the given environment
  if (is.function(loss)) {
    return(loss)
  }
  if (is.list(loss)) {
    lossFunction <- loss[[1L]]
    lossEnv <- loss[[2L]]
    return(function(y.test, testSamples, weights) {
      eval(as.call(list(lossFunction, y.test, testSamples, weights)), lossEnv)
    })
  }

  losses <- c("rmse", "log", "mcr")
  loss <- if (identical(loss, losses)) {
    losses[1L]
  } else {
    losses[matchOneToken(loss, losses)]
  }
  if (anyNA(loss)) {
    stop("loss must be in 'rmse', 'log', 'mcr', or a function")
  }
  if (loss %in% c("log", "mcr") && !control@binary) {
    stop("loss '", loss, "' requires a binary response")
  }

  probFromLatent <- if (identical(family, "logistic")) plogis else pnorm

  switch(
    loss,
    rmse = function(y.test, testSamples, weights) {
      # a binary response is compared on the probability scale: the link per
      # draw, averaged last
      y.test.hat <- if (control@binary) {
        rowMeans(probFromLatent(testSamples))
      } else {
        rowMeans(testSamples)
      }
      if (is.null(weights)) {
        sqrt(mean((y.test - y.test.hat)^2))
      } else {
        sqrt(sum(weights * (y.test - y.test.hat)^2) / sum(weights))
      }
    },
    log = function(y.test, testSamples, weights) {
      p.test <- rowMeans(probFromLatent(testSamples))
      # a binomial row's proportion y is y of its trials' successes; a 0/1
      # row reads one term
      logLikelihood <- ifelse(
        y.test == 1,
        log(p.test),
        ifelse(
          y.test == 0,
          log1p(-p.test),
          y.test * log(p.test) + (1 - y.test) * log1p(-p.test)
        )
      )
      if (is.null(weights)) {
        -mean(logLikelihood)
      } else {
        -sum(weights * logLikelihood) / sum(weights)
      }
    },
    mcr = function(y.test, testSamples, weights) {
      # the share of a row's trials on the wrong side of 0.5: its failures
      # where the probability is above, its successes otherwise
      misclassified <- ifelse(
        rowMeans(probFromLatent(testSamples)) > 0.5,
        1 - y.test,
        y.test
      )
      if (is.null(weights)) {
        mean(misclassified)
      } else {
        sum(weights * misclassified) / sum(weights)
      }
    }
  )
}

## Resolve a 'sigest' function into function(x, y, weights, offset), on
## 'loss's conventions: a function of exactly four arguments, or the list form
## that calls one from the given environment. 'x' is handed on unevaluated, so
## a function that never reads it builds no design; the value must be one
## positive finite number.
xbartSigestFunction <- function(sigest) {
  if (is.function(sigest)) {
    sigest <- list(sigest, environment())
  }
  if (length(sigest) == 0L || !is.function(sigest[[1L]])) {
    stop("first member of sigest-list must be a function")
  }
  if (length(formals(sigest[[1L]])) != 4L) {
    stop("supplied sigest function must take exactly four arguments")
  }
  if (length(sigest) < 2L || !is.environment(sigest[[2L]])) {
    stop("second member of sigest-list must be an environment")
  }
  function(x, y, weights, offset) {
    design <- as.call(list(function() x))
    call <- as.call(list(sigest[[1L]], design, y, weights, offset))
    value <- eval(call, sigest[[2L]])
    valid <- is.numeric(value) && length(value) == 1L && is.finite(value)
    if (!valid || value <= 0) {
      stop("'sigest' function must return one positive finite number")
    }
    as.double(value)
  }
}

## One worker's share of the (replication, fold) units, as the rows each
## unit holds out and the seeds its fits run under (one column per distinct
## tree count, in n.trees order). The predictor store (cuts + codes) is built
## once per chunk; each unit's sampler is a row-subset view over it, so every
## fold bins on the full data's cut grid and no fold re-quantizes the
## predictors. Within a unit every tree count gets a fresh sampler, seeded
## from that unit's row of seeds through the control's seed slot, burned
## n.burn[1] iterations; the remaining parameter cells sweep warm off it with
## n.burn[2] iterations each on the same sampler, sound because the training
## data is unchanged. Chains never carry over between units, whose held-out
## rows the previous training set contained; seeding per sampler creation
## rather than per chunk is what keeps a result independent of how the units
## were distributed, and no worker ever calls set.seed().
## Returns a (units x cells) x numResults matrix, cells in spec$cells order,
## with the number of units whose starting sigma was the sd of their response
## for want of a regression as its attribute "sigmaFallbacks", and of those
## the units whose sd read weights other than 1 as "weightedSigmaFallbacks".
xbartRunUnits <- function(spec, unitRows, unitSeeds) {
  data <- spec$data
  cells <- spec$cells
  numCells <- nrow(cells)
  numObservations <- length(dataResponse(data))
  hasWeights <- !is.null(dataWeights(data))
  family <- spec$model@family
  # what the losses read: a binomial row is its observed proportion, weighted
  # by its trials times its weight
  counts <- dataCounts(data)
  lossResponse <- if (is.null(counts)) {
    dataResponse(data)
  } else {
    binomialObserved(counts, "ev")
  }
  lossWeights <- if (is.null(counts)) {
    dataWeights(data)
  } else {
    as.double(rowSums(counts)) *
      (if (hasWeights) dataWeights(data) else 1)
  }

  # linear and gp leaf priors read raw covariate values, fixed across cells;
  # the handle must own raw for them so each fold view can gather them
  leafPrior <- spec$model@leaf.prior
  leafCovariateColumns <-
    if (is(leafPrior, "dbartsLinearPrior") || is(leafPrior, "dbartsGPPrior")) {
      leafPrior@columns
    } else {
      NULL
    }
  handle <- bartcoreDataHandle(spec$control, data, leafCovariateColumns)

  # the per-fold sigma's design is built on all rows, once per chunk and not
  # per fold; the one a function is handed, only if the function reads it
  route <- spec$sigmaPerFold
  sigmaDesign <- if (isTRUE(route %in% c("dense", "sparse"))) {
    startingSigmaDesign(dataPredictors(data), route)
  }
  delayedAssign("functionDesign", {
    design <- startingSigmaDesign(
      dataPredictors(data),
      indicators = data@sparse.from.indicators
    )
    if (inherits(design, "dbartsSparseSigmaDesign")) {
      writeImputedRows(design$X, design$term, design$imputed)
    } else {
      design
    }
  })
  # under frequency a fold's regression counts each row its weight's times,
  # and is defined where its distinct rows leave residual degrees of freedom
  frequency <- identical(spec$model@weights.type, "frequency") &&
    identical(family, "gaussian")
  # the units that were to run a regression and whose training rows leave it
  # no residual degrees of freedom, counted for the caller to announce
  numSigmaFallbacks <- 0L
  # and of those, the units whose stand-in read weights other than 1
  numWeightedFallbacks <- 0L
  # and the units whose training rows in the likelihood hold fewer than two
  # distinct values, so the response's scale and the prior's center are read
  # from every training row; only a gaussian response reads them
  numScaleFallbacks <- 0L
  foldData <- function(trainRows) {
    if (hasWeights && identical(family, "gaussian")) {
      foldY <- dataResponse(data)[trainRows]
      if (!is.null(dataOffset(data))) {
        foldY <- foldY - dataOffset(data)[trainRows]
      }
      if (
        rowsInLackTwoValues(
          foldY,
          rowsInLikelihood(dataWeights(data)[trainRows])
        )
      ) {
        numScaleFallbacks <<- numScaleFallbacks + 1L
      }
    }
    if (is.null(route)) {
      return(data)
    }
    offset <- if (!is.null(dataOffset(data))) dataOffset(data)[trainRows]
    weights <- if (hasWeights) dataWeights(data)[trainRows]
    y <- dataResponse(data)[trainRows]
    if (route == "function") {
      # the rows of the design are an argument, so they are not taken, and
      # the design is not built, unless the function reads them
      data@sigma <- spec$sigmaFunction(
        functionDesign[trainRows, , drop = FALSE],
        y,
        weights,
        offset
      )
      return(data)
    }
    # rows out of the fold's likelihood leave nothing to read: its estimate
    # is then the regression on every training row. A function, above, is
    # handed the fold's weights whatever they leave
    allRows <- hasWeights &&
      rowsInLackTwoValues(
        if (is.null(offset)) y else y - offset,
        rowsInLikelihood(weights)
      )
    if (allRows) {
      weights <- NULL
    }
    # no routine, or one whose rows leave no residual degrees of freedom,
    # takes the sd of the fold's response, weighted as its regression is
    sigma <- if (route == "dense") {
      x <- sigmaDesign[trainRows, , drop = FALSE]
      residualStandardError(y, x, weights, offset, frequency)
    } else if (route == "sparse") {
      sparseResidualStandardError(
        dataResponse(data),
        sigmaDesign,
        if (!allRows) dataWeights(data),
        dataOffset(data),
        rows = trainRows,
        frequency = frequency
      )
    } else {
      NA_real_
    }
    rowsInWeights <- residualOfRowsIn(weights, weights)
    if (route != "marginal" && !is.finite(sigma)) {
      numSigmaFallbacks <<- numSigmaFallbacks + 1L
      if (isWeightedStandIn(rowsInWeights, frequency)) {
        numWeightedFallbacks <<- numWeightedFallbacks + 1L
      }
    }
    residual <- residualOfRowsIn(
      if (!is.null(offset)) y - offset else y,
      weights
    )
    data@sigma <- floorSigmaEstimate(
      sigma,
      residual,
      rowsInWeights,
      frequency
    )
    data
  }

  cellModel <- function(cell) {
    result <- spec$model
    result@forests[[1L]]@n.trees <- spec$n.trees[cells$iTrees[cell]]
    result@tree.prior@power <- spec$power[cells$iPower[cell]]
    result@tree.prior@base <- spec$base[cells$iBase[cell]]
    result@leaf.hyperprior <- spec$kHyperpriors[[cells$iK[cell]]]
    result@prior.scale <- spec$kAnchors[[cells$iK[cell]]]
    result
  }

  numLossResults <- NULL

  # fit every cell against one split, fresh per tree count, warm across the
  # rest; cells are grouped by iTrees, so a single pass reuses each sampler
  # maximally. The view slices y/weights/offset by row and takes its test
  # offset from offset[testRows], so each fold trains and scores on exactly
  # its own rows. treeSeeds holds one caller-drawn seed per distinct tree
  # count, in n.trees order; a fresh sampler consumes the next one through
  # its control's seed slot, which derives its chain's generator from a
  # dbarts generator rather than R's stream.
  sweepCells <- function(testRows, treeSeeds) {
    trainRows <- seq_len(numObservations)[-testRows]
    trainData <- foldData(trainRows)
    y.test <- lossResponse[testRows]
    weights.test <- if (!is.null(lossWeights)) lossWeights[testRows]

    lossValues <- NULL
    sampler <- NULL
    cellControl <- NULL
    currentTrees <- NA_integer_
    treeIndex <- 0L
    for (cell in seq_len(numCells)) {
      if (
        is.null(sampler) || spec$n.trees[cells$iTrees[cell]] != currentTrees
      ) {
        treeIndex <- treeIndex + 1L
        cellControl <- spec$control
        cellControl@seed <- treeSeeds[treeIndex]
        sampler <- bartcoreSamplerFromHandle(
          handle,
          cellControl,
          cellModel(cell),
          trainData,
          trainRows,
          testRows,
          family
        )
        currentTrees <- spec$n.trees[cells$iTrees[cell]]
        numBurnIn <- spec$n.burn[1L]
      } else {
        bartcoreSetModel(sampler, cellModel(cell), trainData, cellControl)
        numBurnIn <- spec$n.burn[2L]
      }

      samples <- bartcoreRun(sampler, numBurnIn, spec$n.samples)
      # bartcoreRun does not warn on its own (unlike bartcoreSamplerRun); each
      # call here is one complete cell/fold fit, so this is that fit's one
      # warning, not a per-sweep one
      warnOnGPFallback(samples)
      warnOnKDivergence(samples)
      warnOnCloseCalls(samples)
      warnOnSlowCount(samples)
      lossValue <- spec$lossFunction(y.test, samples$test, weights.test)

      if (
        !is.numeric(lossValue) || length(lossValue) == 0L || anyNA(lossValue)
      ) {
        if (
          !spec$lossGiven &&
            !is.null(weights.test) &&
            !any(!is.na(weights.test) & weights.test > 0)
        ) {
          stop(
            "no row of positive weight is among the test rows of a fold, so ",
            "the built-in loss is missing there; give 'loss' a function that ",
            "reads such a fold"
          )
        }
        stop("loss function must return non-missing numeric values")
      }
      if (is.null(numLossResults)) {
        numLossResults <<- length(lossValue)
      } else if (length(lossValue) != numLossResults) {
        stop("loss function must always return the same number of values")
      }

      if (is.null(lossValues)) {
        lossValues <- matrix(0.0, numCells, numLossResults)
      }
      lossValues[cell, ] <- as.numeric(lossValue)
    }
    lossValues
  }

  results <- vector("list", length(unitRows))
  for (i in seq_along(unitRows)) {
    results[[i]] <- sweepCells(unitRows[[i]], unitSeeds[i, ])
  }

  structure(
    do.call(rbind, results),
    sigmaFallbacks = numSigmaFallbacks,
    weightedSigmaFallbacks = numWeightedFallbacks,
    scaleFallbacks = numScaleFallbacks
  )
}

## xbartRunUnits with every warning its fits raise captured rather than
## signaled, so a chunk run in this process and one run on a worker, whose
## own warnings would never reach the caller, report the same way. Returns
## the loss matrix, the warnings as addWarning collects them, the
## warned-once keys the chunk set, and the number of its units whose starting
## sigma was the sd of their response for want of a regression. Under
## options(warn = 2) a warning is left to abort the run where it is raised,
## and an error signals the warnings captured before it ahead of propagating.
xbartRunChunk <- function(spec, unitRows, unitSeeds) {
  # a worker takes the caller's warning level, so 'warn = 2' escalates there
  oldWarn <- options(warn = spec$warn)
  on.exit(options(oldWarn), add = TRUE)
  for (key in spec$onceKeys) {
    onceWarnState[[key]] <- TRUE
  }
  captured <- list()
  loss <- withCallingHandlers(
    xbartRunUnits(spec, unitRows, unitSeeds),
    warning = function(w) {
      if (getOption("warn") >= 2L) {
        return()
      }
      # the call names this chunk's internals, not the caller's code, and can
      # carry a frame too large to send back from a worker
      w$call <- NULL
      captured <<- addWarning(captured, w)
      invokeRestart("muffleWarning")
    },
    error = function(e) {
      signalCollected(captured, length(unitRows) * nrow(spec$cells))
    }
  )
  list(
    loss = loss,
    warnings = captured,
    onceKeys = setdiff(warnedOnceKeys(), spec$onceKeys),
    sigmaFallbacks = attr(loss, "sigmaFallbacks"),
    weightedSigmaFallbacks = attr(loss, "weightedSigmaFallbacks"),
    scaleFallbacks = attr(loss, "scaleFallbacks")
  )
}

## xbartRunChunk on a worker: an error comes back as its condition, without
## a call (which names the worker's frames), for the caller to raise.
xbartRunChunkCaught <- function(spec, unitRows, unitSeeds) {
  tryCatch(
    xbartRunChunk(spec, unitRows, unitSeeds),
    error = function(e) {
      e$call <- NULL
      e
    }
  )
}

## Re-signals the chunks' captured warnings once all units have finished, in
## unit order, each once for the call however many fits raised it (addWarning).
## The chunks' warned-once keys are marked in this session.
signalChunkWarnings <- function(chunkResults) {
  for (key in unlist(lapply(chunkResults, `[[`, "onceKeys"))) {
    onceWarnState[[key]] <- TRUE
  }
  captured <- unlist(lapply(chunkResults, `[[`, "warnings"), recursive = FALSE)
  signalCollected(
    Reduce(addWarning, captured, list()),
    sum(vapply(chunkResults, function(chunk) nrow(chunk$loss), 0L))
  )
}

## The warnings collected so far with one more: each distinct (class, message)
## pair once, in the order first raised, but one whose words state a tally
## (tallyWarnings) once whatever they state, its tally added to the one held
## and the fits that raised it counted.
addWarning <- function(collected, w) {
  tallied <- intersect(class(w), names(tallyWarnings))
  if (length(tallied) > 0L && is.null(w$fits)) {
    w$fits <- 1L
  }
  key <- if (length(tallied) > 0L) {
    tallied
  } else {
    paste(c(class(w), conditionMessage(w)), collapse = "\n")
  }
  held <- collected[[key]]
  if (is.null(held)) {
    collected[[key]] <- w
  } else if (length(tallied) > 0L) {
    collected[[key]]$tally <- tallyWarnings[[tallied]]$merge(
      held$tally,
      w$tally
    )
    collected[[key]]$fits <- held$fits + w$fits
  }
  collected
}

## Signals what addWarning collected in a call of numFits fits, a tallied warning
## in the words of its sum.
signalCollected <- function(collected, numFits) {
  for (key in names(collected)) {
    if (key %in% names(tallyWarnings)) {
      held <- collected[[key]]
      tallyWarnings[[key]]$warn(held$tally, c(held$fits, numFits))
    } else {
      warning(collected[[key]])
    }
  }
  invisible(NULL)
}

## The k axis, normalized to one leaf hyperprior per grid cell: a numeric
## vector is 0.9-x's fixed grid, a list mixes fixed values with hyperprior
## objects, a bare number or hyperprior is a one-cell grid, and NULL takes
## the response type's own front-door default. Under a monotone constraint that
## default is a fixed k and a hyperprior is refused, as at the fitting functions.
resolveKGrid <- function(k, binary, monotone) {
  if (is.null(k)) {
    return(list(resolveLeafHyperprior(NULL, binary, monotone)))
  }
  entries <- if (is.list(k)) {
    k
  } else if (is.numeric(k) || is.character(k)) {
    as.list(k)
  } else {
    list(k)
  }
  if (length(entries) == 0L) {
    stop("'k' must name at least one value")
  }
  lapply(entries, function(entry) {
    resolveLeafHyperprior(kGridValue(resolveKEntry(entry)), binary, monotone)
  })
}

## The sd axis: a numeric vector of absolute spreads, or a list mixing them
## with invchi() distributions, each translated to the leaf hyperprior and
## anchor a leaf prior naming that sd reaches the engine with
## (resolveLeafPrior), which refuses invchi() under a monotone constraint.
resolveSdGrid <- function(sd, monotone) {
  entries <- if (is.list(sd)) {
    sd
  } else if (is.numeric(sd)) {
    as.list(sd)
  } else {
    list(sd)
  }
  if (length(entries) == 0L) {
    stop("'sd' must name at least one value")
  }
  lapply(entries, function(entry) {
    if (is.function(entry)) {
      entry <- entry()
    }
    entry <- validateLeafSd(entry)
    if (is.null(entry)) {
      stop("'sd' must contain positive numbers and invchi() specifications")
    }
    translated <- resolveLeafPrior(
      new("dbartsNormalPrior", prior.sd = entry),
      binary = FALSE,
      monotone = monotone
    )
    c(
      translated,
      label = if (is.numeric(entry)) {
        as.character(signif(entry, 2L))
      } else {
        paste0("invchi(", format(entry@df), ", ", format(entry@scale), ")")
      },
      # most shrunk first: the smallest fixed sd sorts highest
      sort.key = if (is.numeric(entry)) -entry else -Inf
    )
  })
}

## One k grid entry: a positive number fixes k for its cell, a hyperprior
## object models it there. A character entry keeps normal()'s own string
## forms, so "2" and "chi(1.5)" read as they always did.
resolveKEntry <- function(entry) {
  if (is.character(entry)) {
    entry <- normal(entry)@k
  }
  if (is.numeric(entry)) {
    if (length(entry) != 1L || is.na(entry) || entry <= 0.0) {
      stop("'k' must contain only positive values")
    }
    return(newValidated("dbartsFixedHyperprior", k = as.numeric(entry)))
  }
  if (is.function(entry)) {
    entry <- entry()
  }
  if (!is(entry, "dbartsLeafHyperprior")) {
    refuseQuotedK(entry)
    stop(
      "'k' must contain positive numbers and hyperprior specifications; ",
      "see ?dbartsPriors"
    )
  }
  entry
}

## The k one grid cell builds its leaf model at: the value a fixed cell
## holds, or the hyperprior object a modeled one is drawn under.
kGridValue <- function(entry) {
  if (is(entry, "dbartsFixedHyperprior")) entry@k else entry
}

## Sort key for the sweep order: fixed cells sweep from the most shrunk
## down, and a modeled cell, having no fixed k to place, sweeps last.
kGridSortKey <- function(entry) {
  if (is(entry, "dbartsFixedHyperprior")) entry@k else -Inf
}

## One k axis label. A fixed cell prints its value at the two significant
## digits every grid axis prints; a modeled cell prints the constructor
## call that rebuilds it, so the two are told apart in the dimnames.
kGridLabel <- function(entry) {
  if (is(entry, "dbartsFixedHyperprior")) {
    return(as.character(signif(entry@k, 2L)))
  }
  if (!is(entry, "dbartsChiHyperprior")) {
    # a hyperprior class added without a label here would be reported under
    # some other constructor's name, which no reader could tell from a real
    # one; refused by class instead
    stop(
      "no k axis label for a hyperprior of class \"",
      class(entry),
      "\"; add one to kGridLabel"
    )
  }
  paste0(
    "chi(",
    format(entry@degreesOfFreedom),
    ", ",
    format(entry@scale),
    ")"
  )
}
