## terms(), model.frame(), model.matrix() and formula() of a fit, as lm() fits
## answer them. A fit keeps no frame of its own: its kept sampler's data hold
## one, and without a sampler the stored call is read again.

## The arguments of a stored call that say what data it was fitted to.
fitDataArguments <- c(
  "formula",
  "data",
  "subset",
  "weights",
  "offset",
  "na.action",
  "factors",
  "family"
)

## The data of a fit: those its kept sampler holds, or else those its stored
## call gives now, read in 'env' by bart() itself as far as the sampler, so that
## every family's rows are made as the fit's were.
fitData <- function(object, env) {
  sampler <- pdbart.rowSampler(object)
  if (is.list(sampler)) {
    # rbart_vi keeps one for each chain
    sampler <- sampler[[1L]]
  }
  if (!is.null(sampler)) {
    data <- sampler$data
    refuseObjectSavedBy09x(data)
    return(data)
  }
  call <- stats::getCall(object)
  if (is.null(call)) {
    stop(
      "this fit kept neither its call nor its sampler, so its data cannot be ",
      "read; fit with keepCall = TRUE or keepSampler = TRUE",
      call. = FALSE
    )
  }
  if (inherits(object, "rbart") || "x.train" %in% names(call)) {
    # these two functions code and drop rows one way
    call$factors <- "indicators"
    call$na.action <- quote(stats::na.omit)
  }
  bayesTree <- match(c("x.train", "y.train", "binaryOffset"), names(call), 0L)
  names(call)[bayesTree] <- c("formula", "data", "offset")[bayesTree > 0L]
  if (inherits(object, "bartHurdle")) {
    # the rows and the response before they are split in two
    call$family <- "gaussian"
  }
  call <- call[c(1L, match(fitDataArguments, names(call), 0L))]
  call[[1L]] <- quote(dbarts::bart)
  call[c("n.trees", "n.chains", "n.threads", "seed")] <- list(1L, 1L, 1L, 1L)
  call[c("samplerOnly", "verbose")] <- list(TRUE, FALSE)

  # the fit gave its warnings
  read <- function() {
    withCallingHandlers(
      tryCatch(holdingBartNotices(eval(call, env))$data, error = function(e) {
        stop(
          "the data of this fit cannot be read again from its call: ",
          conditionMessage(e),
          call. = FALSE
        )
      }),
      dbartsWarning = function(w) invokeRestart("muffleWarning")
    )
  }
  seed <- readGlobalSeed()
  on.exit(writeGlobalSeed(seed))
  data <- read()
  # bart() itself draws nothing from R's generator here, so the call did
  if (
    !identical(readGlobalSeed(), seed) &&
      !identical(decodeHeldFrame(data), decodeHeldFrame(read()))
  ) {
    stop(
      "the call of this fit draws random numbers for its data, so the data it ",
      "was fitted to cannot be read again; fit with keepSampler = TRUE",
      call. = FALSE
    )
  }
  data
}

modelFrameOfFit <- function(formula, ...) {
  fitFrame(formula, parent.frame(), list(...), "model.frame")
}

## The frame, a generic's extra arguments refused: another 'data' or 'subset'
## would name rows that are not the fit's.
fitFrame <- function(object, env, dots = list(), generic = NULL) {
  given <- names(dots)[!vapply(dots, is.null, NA)]
  given <- intersect(given, c("data", "subset", "weights", "na.action"))
  if (length(given) > 0L) {
    stop(
      "'",
      given[1L],
      "' cannot be given to ",
      generic,
      "() of a fit, which answers for the rows the fit used",
      call. = FALSE
    )
  }
  frame <- decodeHeldFrame(fitData(object, env), as.given = TRUE)
  # a hurdle fit's sampler holds whether the response is positive
  if (inherits(object, "bartHurdle") && !is.null(pdbart.rowSampler(object))) {
    frame <- setFrameColumn(frame, 1L, object[["y"]])
  }
  frame
}

termsOfFit <- function(x, ...) {
  attr(fitFrame(x, parent.frame()), "terms")
}

modelMatrixOfFit <- function(object, ...) {
  frame <- fitFrame(object, parent.frame(), list(...), "model.matrix")
  sparse <- names(frame)[vapply(frame, isS4, NA)]
  if (length(sparse) > 0L) {
    stop(
      "model.matrix() cannot read the sparse column '",
      sparse[1L],
      "'; model.frame() gives it as it is",
      call. = FALSE
    )
  }
  stats::model.matrix(attr(frame, "terms"), frame, ...)
}

## The formula a fit's call was written with, read in 'env'; NULL where the fit
## was not made from one or keeps no call.
writtenFitFormula <- function(object, env) {
  call <- stats::getCall(object)
  written <- eval(call[[fitFormulaArgument(call)]], env)
  if (is.formula(written)) written
}

## The name a fit's call gives its first argument.
fitFormulaArgument <- function(call) {
  if ("x.train" %in% names(call)) "x.train" else "formula"
}

## The formula as written, with '.' as the predictors it stood for, as lm's is;
## one inside forest() stays. A fit made from a matrix or a data object has the
## formula of its frame.
formulaOfFit <- function(x, ...) fitFormula(x, parent.frame())

fitFormula <- function(x, env) {
  # a formula or a matrix that is gone is the frame's to read, or to refuse
  written <- tryCatch(writtenFitFormula(x, env), error = function(e) NULL)
  if (is.null(written)) {
    if (isTRUE(x[["n.forests"]] > 1L)) {
      stop(
        "the formula of a fit of several forests is read from its call, ",
        "which was not kept or no longer gives it",
        call. = FALSE
      )
    }
    return(stats::formula(attr(fitFrame(x, env), "terms")))
  }
  if ("." %not_in% all.vars(written[[3L]]) || formulaHasForestTerm(written)) {
    return(written)
  }
  labels <- attr(attr(fitFrame(x, env), "terms"), "term.labels")
  own <- stats::terms(written, allowDotAsName = TRUE)
  offsets <- as.list(attr(own, "variables"))[-1L][attr(own, "offset")]
  stats::reformulate(
    c(
      # the period is a hazard fit's own
      if (is.null(x[["periods"]])) labels else setdiff(labels, "period"),
      vapply(offsets, deparse1, "")
    ),
    response = written[[2L]],
    intercept = attr(own, "intercept") == 1L,
    env = environment(written)
  )
}
