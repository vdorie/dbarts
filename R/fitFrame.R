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

## The sampler a fit kept that holds all its rows, or NULL. rbart_vi keeps one
## for each chain.
fitSampler <- function(object) {
  sampler <- pdbart.rowSampler(object)
  if (is.list(sampler)) sampler[[1L]] else sampler
}

## The arguments of a fit's stored call that say its data, under bart()'s names
## for them, as a call; the ones bartBT() and rbart_vi() settle themselves are
## put in.
fitDataCall <- function(object) {
  call <- stats::getCall(object)
  if (is.null(call) && !is.null(fitSampler(object))) {
    stop(
      "this fit did not keep its call, which says how other data are read; ",
      "fit with keepCall = TRUE",
      call. = FALSE
    )
  }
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
  if (inherits(object, "bartHurdle") && !is.null(call$offset)) {
    # one for each part may be given in a list; the frame has the amounts'
    call$offset <- as.call(list(
      function(offset) {
        if (is.list(offset)) offset[["positive"]] else offset
      },
      call$offset
    ))
  }
  call[c(1L, match(fitDataArguments, names(call), 0L))]
}

## The data of a fit: those its kept sampler holds, or else those its stored
## call gives now.
fitData <- function(object, env) {
  sampler <- fitSampler(object)
  if (is.null(sampler)) {
    return(readFitAgain(object, env)$data)
  }
  data <- sampler$data
  refuseObjectSavedBy09x(data)
  if (inherits(object, "bartHurdle")) {
    # the zero part's sampler, which has every row, holds that part's offset
    # and terms without offset()
    data@layout$coding$terms <-
      predictorAttr(object$positive$fit$data, "terms")
    data@model.frame <- setFrameColumn(
      data@model.frame,
      "(offset)",
      if (length(dataOffset(object$positive$fit$data)) > 0L) {
        object[["offset"]]
      }
    )
  }
  data
}

## A sampler on the data a fit's stored call gives now, read in 'env' by bart()
## itself, so that every family's rows are made as the fit's were.
readFitAgain <- function(object, env) {
  call <- fitDataCall(object)
  if (inherits(object, "bartHurdle")) {
    # the rows and the response before they are split in two
    call$family <- "gaussian"
  }
  call[[1L]] <- quote(dbarts::bart)
  call[c("n.chains", "n.threads", "seed")] <- list(1L, 1L, 1L)
  call[c("samplerOnly", "verbose")] <- list(TRUE, FALSE)
  # nobody gets this sampler to run, so it takes what the fit took
  class(call$samplerOnly) <- "dbartsReadingFit"
  written <- tryCatch(writtenFitFormula(object, env), error = function(e) NULL)
  call$n.trees <- if (formulaHasForestTerm(written)) {
    # a forest() may state its own number, or divide the call's among blocks
    tryCatch(
      eval(stats::getCall(object)[["n.trees"]], env),
      error = function(e) NULL
    )
  } else {
    1L
  }

  # the fit gave its warnings and messages
  read <- function() {
    withCallingHandlers(
      tryCatch(holdingBartNotices(eval(call, env)), error = function(e) {
        stop(
          "the data of this fit cannot be read again from its call: ",
          conditionMessage(e),
          call. = FALSE
        )
      }),
      dbartsWarning = function(w) invokeRestart("muffleWarning"),
      message = function(m) invokeRestart("muffleMessage")
    )
  }
  seed <- readGlobalSeed()
  on.exit(writeGlobalSeed(seed))
  sampler <- read()
  # bart() itself draws nothing from R's generator here, so the call did
  if (
    !identical(readGlobalSeed(), seed) &&
      !identical(decodeHeldFrame(sampler$data), decodeHeldFrame(read()$data))
  ) {
    stop(
      "the call of this fit draws random numbers for its data, so the data it ",
      "was fitted to cannot be read again; fit with keepSampler = TRUE",
      call. = FALSE
    )
  }
  sampler
}

modelFrameOfFit <- function(formula, ...) {
  fitFrame(formula, parent.frame(), list(...), "model.frame")
}

## The frame of a fit, or, given other 'data', 'subset' or 'na.action', the one
## its terms make of them, as model.frame() of an lm fit reads them. Missing
## values are answered as the fit's were unless an 'na.action' is given.
fitFrame <- function(object, env, dots = list(), generic = NULL) {
  dots <- dots[!vapply(dots, is.null, NA)]
  refused <- intersect(names(dots), c("weights", "offset"))
  if (length(refused) > 0L) {
    stop(
      "'",
      refused[1L],
      "' cannot be given to ",
      generic,
      "() of a fit, which reads it as the fit's call has it",
      call. = FALSE
    )
  }
  data <- fitData(object, env)
  frame <- decodeHeldFrame(data, as.given = TRUE)
  # a hurdle fit's sampler holds whether the response is positive
  if (inherits(object, "bartHurdle") && !is.null(fitSampler(object))) {
    frame <- setFrameColumn(frame, 1L, object[["y"]])
  }
  given <- dots[names(dots) %in% c("data", "subset", "na.action")]
  if (length(given) == 0L) {
    return(frame)
  }
  terms <- predictorAttr(data, "terms")
  if (is.null(terms) || !all(is.na(data@layout$bases$columns))) {
    stop(
      "'",
      names(given)[1L],
      "' can be given to ",
      generic,
      "() only for a fit made from a formula, with no forest() that has a ",
      "'basis'",
      call. = FALSE
    )
  }
  call <- fitDataCall(object)
  # without a formula in the call, stats would look the names of the terms up
  # among the caller's variables
  first <- if (!"data" %in% names(given)) {
    tryCatch(eval(call$formula, env), error = function(e) NULL)
  }
  if (!"data" %in% names(given) && !is.formula(first)) {
    stop(
      "to use '",
      names(given)[1L],
      "' with ",
      generic,
      "() of this fit, also give 'data': ",
      if (inherits(first, "dbartsData")) {
        "the fit was made from a data object"
      } else {
        "the formula in its call cannot be read now"
      },
      call. = FALSE
    )
  }
  call <- call[!names(call) %in% c("factors", "family")]
  call[[1L]] <- quote(stats::model.frame)
  offsets <- attr(terms, "offset")
  # what the formula takes out counts for na.action all the same, as at the fit
  leftOut <- attr(terms, "left.out")
  if ("data" %in% names(given)) {
    if (is.list(given$data) && !is.object(given$data)) {
      # those of its columns that are read, by name
      read <- unique(c(
        all.vars(terms),
        columnsRead(terms),
        all.vars(attr(terms, "response.variable")),
        all.vars(call$weights),
        all.vars(call$subset),
        all.vars(dataWritten(data, "offset")$formula),
        all.vars(as.expression(leftOut)),
        names(frame)
      ))
      given$data <- given$data[names(given$data) %in% read]
    }
    given$data <- newRows(given$data, "data")
    refuseOutsideVariables(terms, given$data)
    place <- storedValues(attr(terms, "needs"), env)
    call["offset"] <- list(offsetOnRows(object, data, given$data))
    own <- list(
      response = attr(terms, "response.variable"),
      weights = call$weights
    )
    for (what in names(own)) {
      refuseOtherRows(
        what,
        own[[what]],
        eval(call$data, env),
        given$data,
        env
      )
    }
  } else {
    # the rows are the fit's
    place <- storedValues(attr(terms, "needs"), env, outsideValues(data))
  }
  call$formula <- termsWithResponse(
    terms,
    attr(terms, "response.variable"),
    attr(terms, "response.predvar")
  )
  attr(call$formula, "offset") <- if (!is.null(offsets)) offsets + 1L
  environment(call$formula) <- place
  if (!"na.action" %in% names(call)) {
    # bart()'s default, or what a data object was made with
    known <- dataWritten(data, "na.action")
    call$na.action <- if (is.null(known)) {
      quote(dbarts::na.keepPredictors)
    } else {
      known
    }
  }
  call[names(given)] <- given
  # model.frame() reads no sparse column: one that is a predictor of the fit's is
  # put in after it, and any other that is read is written out
  held <- as.list(frame)[vapply(frame, isSparseDataFrameColumn, NA)]
  rows <- eval(call$data, env)
  sparse <- Map(sparseColumnOf, list(rows), names(held), held)
  names(sparse) <- names(held)
  if (!is.null(rows)) {
    call$data <- withReadColumnsDense(
      rows,
      c(
        all.vars(call$formula),
        all.vars(call$weights),
        all.vars(call$subset),
        all.vars(as.expression(leftOut))
      )
    )
  }
  # those of them that the rows have; with no 'data' they are read where the
  # formula was written, as its other variables are
  had <- vapply(
    leftOut,
    function(x) is.null(rows) || all(all.vars(x) %in% names(rows)),
    NA
  )
  call[sprintf("dbartsLeftOut%d", seq_along(leftOut))[had]] <- leftOut[had]
  if (length(sparse) > 0L) {
    call$dbartsRowIndex <- seq_len(NROW(sparse[[1L]]))
  }
  levels <- stats::.getXlevels(attr(frame, "terms"), frame)
  variables <- attr(terms, "all.variables")
  na.action <- eval(call$na.action, env)
  if (onlyDropsRows(na.action)) {
    call$drop.unused.levels <- TRUE
    call$xlev <- levels
    call$dbartsSparseMissing <-
      sparseMissingColumn(sparse, NROW(sparse[[1L]]))$dbartsSparseMissing
    made <- withoutLeftOut(eval(call, env))
    if (length(sparse) == 0L) {
      return(made)
    }
    dropped <- dropRowIndex(made)
    sparse <- lapply(sparse, sparseColumnRows, dropped$rows)
    return(frameWithSparse(dropped$frame, sparse, held, variables))
  }
  # a function of the caller's may change a factor's levels, which are the
  # fit's after it and not before
  told <- new.env(parent = emptyenv())
  call$na.action <- besideRowIndex(na.action, told, sparse, variables)
  # evaluated first, since it is what gives `told` its columns
  made <- eval(call, env)
  made <- withoutLeftOut(frameColumnsPut(made, told$columns))
  made <- frameWithLevels(made, levels)
  if (length(sparse) == 0L) {
    return(made)
  }
  frameWithSparse(dropRowIndex(made)$frame, told$sparse, held, variables)
}

## A model frame without the columns of what the formula takes out.
withoutLeftOut <- function(frame) {
  prefix <- "(dbartsLeftOut"
  classes <- attr(attr(frame, "terms"), "dataClasses")
  kept <- classes[!startsWith(names(classes), prefix)]
  attr(attr(frame, "terms"), "dataClasses") <- kept
  frame[startsWith(names(frame), prefix)] <- NULL
  frame
}

## The column `name` of model.frame()'s 'data', stored sparse as `held`, the one
## the fit was made with, is.
sparseColumnOf <- function(data, name, held) {
  column <- data[[name]]
  if (is.null(column)) {
    stop("'data' has no column '", name, "'", call. = FALSE)
  }
  if (identical(class(column), class(held))) {
    return(column)
  }
  column <- rowValues(denseColumn(column), NROW(column))
  if (methods::is(held, "sparseFactor")) {
    column <- as.factor(column)
    if (held@reference %not_in% levels(column)) {
      levels(column) <- c(levels(column), held@reference)
    }
  }
  stored <- storedAs(column, held)
  if (is.null(stored)) {
    stop(
      "'",
      name,
      "' in 'data' must hold ",
      if (methods::is(held, "sparseFactor")) {
        "a factor with no missing level"
      } else {
        "numbers"
      },
      ", as in the fit's data",
      call. = FALSE
    )
  }
  stored
}

## The rows of a sparse column that a model frame kept, each missing where the
## row is.
sparseColumnRows <- function(column, rows) {
  absent <- which(is.na(rows))
  column <- subsetSparseColumn(column, rows)
  if (length(absent) == 0L || methods::is(column, "sparseFactor")) {
    column
  } else if (length(dim(column)) == 2L) {
    column[absent, ] <- NA_real_
    column
  } else {
    column[absent] <- NA_real_
    column
  }
}

## model.frame()'s 'data' with each sparse column that is `read` written out.
withReadColumnsDense <- function(data, read) {
  for (name in intersect(read, names(data))) {
    if (isSparseDataFrameColumn(data[[name]])) {
      data[[name]] <- denseColumn(data[[name]])
    }
  }
  data
}

## A model frame with the `sparse` columns put in where the formula's
## `variables` have them, a factor on the levels of the fit's, `held`.
frameWithSparse <- function(frame, sparse, held, variables) {
  frame[["(dbartsSparseMissing)"]] <- NULL
  terms <- attr(frame, "terms")
  classes <- attr(terms, "dataClasses")
  omitted <- attr(frame, "na.action")
  for (name in names(sparse)) {
    column <- sparse[[name]]
    if (methods::is(held[[name]], "sparseFactor")) {
      column <- withLevelsOf(column, held[[name]], name)
    }
    frame[[name]] <- column
  }
  frame <- frame[order(match(names(frame), variables))]
  terms <- termsOfColumns(terms, names(frame), names(sparse))
  # '(weights)' and '(offset)'
  beside <- setdiff(
    names(classes),
    c(names(attr(terms, "dataClasses")), "(dbartsSparseMissing)")
  )
  attr(terms, "dataClasses") <- c(attr(terms, "dataClasses"), classes[beside])
  attr(frame, "terms") <- terms
  attr(frame, "na.action") <- omitted
  frame
}

## The factor `column` on the levels of the sparseFactor `held`, and with its
## reference where it is stored sparse too.
withLevelsOf <- function(column, held, name) {
  stored <- isS4(column)
  column <- as.factor(denseColumn(column))
  refuseNewLevels(name, column, held@levels)
  column <- factor(column, levels = held@levels)
  if (stored) sparseFactor(column, reference = held@reference) else column
}

refuseNewLevels <- function(name, column, levels) {
  unknown <- setdiff(levels(droplevels(column)), levels)
  if (length(unknown) > 0L) {
    stop(
      "factor '",
      name,
      "' has levels the fit did not have: ",
      quotedLevelList(unknown),
      call. = FALSE
    )
  }
}

## A model frame with its factors on `levels`, by variable, as model.frame()'s
## `xlev` puts them, and any other factor without the levels no row has.
frameWithLevels <- function(frame, levels) {
  for (name in names(frame)) {
    if (!name %in% names(levels)) {
      if (is.factor(frame[[name]])) {
        frame[[name]] <- frame[[name]][, drop = TRUE]
      }
      next
    }
    column <- as.factor(frame[[name]])
    refuseNewLevels(name, column, levels[[name]])
    coding <- attr(column, "contrasts")
    column <- factor(column, levels = levels[[name]], exclude = NULL)
    attr(column, "contrasts") <- coding
    frame[[name]] <- column
  }
  frame
}

## A fit's 'offset' argument on the rows of model.frame()'s 'data', as predict
## evaluates it, one value for each; NULL where the fit has none.
offsetOnRows <- function(object, data, rows) {
  positive <- if (inherits(object, "bartHurdle")) object$positive$fit
  if (!is.null(positive)) {
    data <- positive$data
  }
  if (is.null(dataOffset(data))) {
    # bartBT() writes an offset of 0
    return(NULL)
  }
  argument <- dataWritten(data, "offset")
  value <- evaluateOffsetArgument(argument, rows)
  if (isFALSE(value)) {
    refuseOffsetElsewhere(
      argument,
      "data",
      "add what it reads to 'data' as columns",
      sameRows = ", or leave 'data' out if they are the training rows",
      subject = "the fit's 'offset'",
      value = value
    )
  }
  if (length(value) == 1L) rep_len(value, numNewRows(rows)) else value
}

## Stops where `expr`, the response or the weights as a fit's call has them, has
## a value for each row of `data`, the fit's, and none for `rows`, those given to
## model.frame(), which finds what the rows lack in `env` all the same.
refuseOtherRows <- function(what, expr, data, rows, env) {
  restoreSeed <- protectRandomSeed()
  on.exit(restoreSeed())
  # what cannot be had here is model.frame()'s to refuse
  if (is.null(tryCatch(eval(expr, data, env), error = function(e) NULL))) {
    return(invisible(NULL))
  }
  needs <- newdataVars(
    structure(list(expr), names = what),
    data,
    env
  )
  # a response that goes by the other rows, I(y - mean(y)), is made of those given
  if (what == "response" && length(needs$byRows) > 0L) {
    return(invisible(NULL))
  }
  isHeld <- length(needs$held) > 0L
  lacking <- if (!isHeld) setdiff(needs$columns[[what]], names(rows))
  if (!isHeld && length(lacking) == 0L) {
    return(invisible(NULL))
  }
  text <- deparse1(expr)
  stop(
    "the rows of 'data' have no value for the fit's ",
    what,
    " '",
    if (nchar(text) > 60L) paste0(substr(text, 1L, 57L), "...") else text,
    "'; ",
    if (length(lacking) > 0L) {
      paste0("add ", paste0("'", lacking, "'", collapse = ", "), " to them")
    } else {
      "add it to the fit's data as a column and fit again"
    },
    ", or leave 'data' out if they are the training rows",
    call. = FALSE
  )
}

termsOfFit <- function(x, ...) {
  attr(fitFrame(x, parent.frame()), "terms")
}

modelMatrixOfFit <- function(object, ...) {
  env <- parent.frame()
  dots <- list(...)
  matrixOf <- function(given, contrasts) {
    # a sparse column is written out, which is all that model.matrix() reads
    frame <- fitFrame(object, env, given, "model.matrix")
    frame <- withReadColumnsDense(frame, names(frame))
    stats::model.matrix(attr(frame, "terms"), frame, contrasts.arg = contrasts)
  }
  contrasts <- dots$contrasts.arg
  other <- !all(vapply(dots[c("data", "subset", "na.action")], is.null, NA))
  if (is.null(contrasts) && other) {
    # the fit's own, as model.matrix() of an lm fit uses
    contrasts <- attr(matrixOf(list(), NULL), "contrasts")
  }
  matrixOf(dots, contrasts)
}

## The name a fit's call gives its first argument.
fitFormulaArgument <- function(call) {
  if ("x.train" %in% names(call)) "x.train" else "formula"
}

## The formula a fit's call was written with, read in 'env'; NULL where that
## gives something else now, or the fit keeps no call.
writtenFitFormula <- function(object, env) {
  call <- stats::getCall(object)
  written <- eval(call[[fitFormulaArgument(call)]], env)
  if (is.formula(written)) written
}

## The formula of the terms record a fit was made with, with '.' as the
## predictors it stood for and, in their places, the sparse columns of `data`,
## which the record leaves out.
formulaOfTerms <- function(terms, data, env) {
  every <- predictorAttr(data, "term.labels")
  sparse <- setdiff(
    every,
    c(termNames(terms), if (isTRUE(data@layout$hazard > 0L)) "period")
  )
  # a term with no column stays behind the one before it
  places <- match(termNames(terms), every, nomatch = 0L)
  predictors <- c(
    attr(terms, "term.labels"),
    if (length(sparse) > 0L) asTermCode(sparse)
  )[order(c(cummax(places), match(sparse, every)))]
  offsets <- as.list(attr(terms, "variables"))[-1L][attr(terms, "offset")]
  stats::reformulate(
    c(predictors, vapply(offsets, deparse1, "")),
    response = attr(terms, "response.variable"),
    intercept = attr(terms, "intercept") == 1L,
    env = env
  )
}

## Whether the call of a fit of forest() terms gives the forests its sampler
## has.
sameForests <- function(object, env) {
  forests <- function(sampler) {
    list(
      lapply(sampler$model@forests, function(forest) {
        list(forest@vars, forest@label)
      }),
      attr(sampler, "forest.options"),
      format(predictorAttr(sampler$data, "terms")),
      predictorAttr(sampler$data, "term.labels")
    )
  }
  again <- tryCatch(readFitAgain(object, env), error = function(e) NULL)
  !is.null(again) && identical(forests(again), forests(fitSampler(object)))
}

formulaOfFit <- function(x, ...) fitFormula(x, parent.frame())

## The formula of a fit as written, with '.' as the predictors it stood for, as
## lm's is; one inside forest() stays. A call that names its formula may name
## another by now: with a sampler kept, one that is not the fit's is not given,
## but the one of the sampler's terms. A fit made from a matrix or a data object
## has the formula of its frame.
fitFormula <- function(x, env) {
  call <- stats::getCall(x)
  argument <- if (!is.null(call)) call[[fitFormulaArgument(call)]]
  # a formula or a matrix that is gone is the frame's to read, or to refuse
  written <- tryCatch(writtenFitFormula(x, env), error = function(e) NULL)
  kept <- !is.null(fitSampler(x))
  known <- !kept || (is.call(argument) && identical(argument[[1L]], quote(`~`)))
  if (known && !is.null(written)) {
    if ("." %not_in% all.vars(written[[3L]]) || formulaHasForestTerm(written)) {
      return(written)
    }
  }
  data <- fitData(x, env)
  terms <- predictorAttr(data, "terms")
  if (!known && formulaHasForestTerm(written) && sameForests(x, env)) {
    return(written)
  }
  # the terms alone would drop what is written inside forest()
  if (
    isTRUE(x[["n.forests"]] > 1L) ||
      !is.null(attr(fitSampler(x), "forest.options"))
  ) {
    stop(
      "the formula of a fit with several forests, or with settings in ",
      "forest(), is read from its call, which cannot give it now",
      call. = FALSE
    )
  }
  if (is.null(terms)) {
    return(stats::formula(attr(fitFrame(x, env), "terms")))
  }
  from <- if (is.null(written)) env else environment(written)
  formulaOfTerms(terms, data, from)
}

## The formula update() changes: fitFormula()'s, or, without a sampler, the
## one written where the data are gone.
formulaToUpdate <- function(object, env) {
  call <- stats::getCall(object)
  kept <- !is.null(fitSampler(object))
  given <- tryCatch(
    eval(call[[fitFormulaArgument(call)]], env),
    error = function(e) if (kept) NULL else stop(e)
  )
  fromFormula <- if (kept) {
    pdbart.isFormulaFit(fitSampler(object)) &&
      !inherits(given, "dbartsData")
  } else {
    is.formula(given)
  }
  if (!fromFormula) {
    stop(
      "the fit was not made from a formula, so it has none to update",
      call. = FALSE
    )
  }
  tryCatch(
    fitFormula(object, env),
    error = function(e) if (kept) stop(e) else given
  )
}
