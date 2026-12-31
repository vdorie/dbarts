## A data object built from a formula and a data frame (or list) keeps the
## frame, the positions of the rows it kept and what it takes to read the
## model's variables from them again; its x, y, weights and offset slots hold
## a stand-in that stops when read. dataKeepsFrame() tells the two kinds of
## object apart, and resolveDataObject() makes a block-holding object (the
## kind the sampler's data and keep.data = FALSE give) from a frame-keeping one
## by running the build's own formula branch on the stored frame.

dataKeepsFrame <- function(object) {
  methods::.hasSlot(object, "frame") && !is.null(object@frame)
}

## The slot a stand-in names is the whole of it: dim(), subsetting, arithmetic,
## mean(), c(), unique(), cbind(), sd() and the rest stop, so nothing reads a
## slot that holds no values as if it did. var() and paste() coerce in R's own
## code, which no method reaches.
frameStandIn <- function(slot) {
  structure(slot, class = "dbartsStandIn")
}

refuseStandInRead <- function(...) {
  stop("the data are read with model.frame(o)", call. = FALSE)
}

dim.dbartsStandIn <- dimnames.dbartsStandIn <- length.dbartsStandIn <-
  `[.dbartsStandIn` <- `[[.dbartsStandIn` <- `$.dbartsStandIn` <-
    as.matrix.dbartsStandIn <- as.vector.dbartsStandIn <- mtfrm.dbartsStandIn <-
      Ops.dbartsStandIn <- Math.dbartsStandIn <- Summary.dbartsStandIn <-
        is.na.dbartsStandIn <- anyNA.dbartsStandIn <- is.finite.dbartsStandIn <-
          is.infinite.dbartsStandIn <- is.nan.dbartsStandIn <-
            mean.dbartsStandIn <- c.dbartsStandIn <- rep.dbartsStandIn <-
              unique.dbartsStandIn <- as.double.dbartsStandIn <-
                cbind.dbartsStandIn <- rbind.dbartsStandIn <-
                  refuseStandInRead

## Two stand-ins agree when they name the same slot; the values they stand for
## are in the frame, which all.equal() on the object compares as a slot of its
## own.
all.equal.dbartsStandIn <- function(target, current, ...) {
  if (
    inherits(current, "dbartsStandIn") &&
      identical(unclass(target), unclass(current))
  ) {
    return(TRUE)
  }
  "target, current are not the same data slot"
}

format.dbartsStandIn <- function(x, ...) {
  paste0("<'", unclass(x), "' is read with model.frame(o)>")
}

print.dbartsStandIn <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}

str.dbartsStandIn <- function(object, ...) {
  cat(" ", format(object), "\n", sep = "")
  invisible(NULL)
}

frameNumRows <- function(data) {
  if (is.data.frame(data)) nrow(data) else NROW(data[[1L]])
}

## The number of rows a formula fit was handed: a data frame's, and otherwise
## the length of what formulaRowsRead() reads; NA where that cannot be read.
## `data` is NULL where none was given.
formulaRowsTotal <- function(formula, data) {
  if (is.data.frame(data)) {
    return(nrow(data))
  }
  read <- formulaRowsRead(formula)
  if (is.null(read)) {
    return(NA_integer_)
  }
  tryCatch(
    NROW(eval(read, data, environment(formula))),
    error = function(e) NA_integer_
  )
}

## What gives the number of rows of data that are not a data frame: the
## response, read where the formula reads it, or the first variable a
## one-sided formula names (a list's first element need not be a column); NULL
## where a formula names none.
formulaRowsRead <- function(formula) {
  if (length(formula) == 3L) {
    return(formula[[2L]])
  }
  vars <- setdiff(all.vars(formula), ".")
  if (length(vars) > 0L) as.name(vars[1L])
}

## The row-number column of a model frame read from data that are not a data
## frame, as a call the frame evaluates after its variables, with the data it
## reads them from: it counts the rows where formulaRowsTotal() would, records
## the count in `rowCount$total` and gives the positions, or gives no column
## where the count cannot be read.
rowIndexColumn <- function(formula, rowCount) {
  read <- formulaRowsRead(formula)
  if (is.null(read)) {
    return(NULL)
  }
  count <- function(value) {
    rowCount$total <- tryCatch(NROW(value), error = function(e) NA_integer_)
    if (!is.na(rowCount$total)) seq_len(rowCount$total)
  }
  as.call(list(count, read))
}

## The number of rows a frame-keeping object was handed, as its build counted
## them: where every row is kept in order, the rows the build kept, recorded so
## that no reader evaluates the formula again.
frameRowsTotal <- function(object) {
  if (is.null(object@rows)) object@build$nobs else dataRowsTotal(object)
}

## The kept rows' names as model.frame() gives them, which the rows alone
## determine unless a repeated row is one the na.action then drops.
derivedRowNames <- function(frame, rows) {
  names <- if (is.data.frame(frame)) {
    rownames(frame)
  } else {
    as.character(seq_len(frameNumRows(frame)))
  }
  make.unique(if (is.null(rows)) names else names[rows])
}

## An environment holding the caller's variables a build's expressions name that
## the data do not, as they were at the build, so that reading the frame again
## finds the values the build found (dbartsData() keeps a caller's value, not its
## name). A function from no package is held by value too (heldFunction), and a
## package's function by name. Its parent is the formula's environment where
## that is the global, a namespace or a package environment, which supply the
## package functions, and otherwise the global one.
frozenBuildEnvironment <- function(formula, expressions, dataNames, fallback) {
  names <- unique(unlist(
    lapply(c(list(formula), expressions), namesRead),
    use.names = FALSE
  ))
  home <- environment(formula)
  # a local environment is not kept whole, for it holds whatever else its
  # function did; what the expressions name from it is held instead
  keeps <- identical(home, globalenv()) ||
    isNamespace(home) ||
    startsWith(environmentName(home), "package:")
  held <- new.env(parent = if (keeps) home else globalenv())
  copies <- new.env(parent = emptyenv())
  copies$from <- list()
  copies$to <- list()
  for (name in setdiff(names, c(dataNames, "."))) {
    value <- get0(name, home)
    if (is.null(value)) {
      value <- get0(name, fallback)
    }
    holdValue(held, name, value, copies)
  }
  held
}

## The names an expression may look up as variables, as all.names gives them
## less the ones R never looks up: the name after `$` or `@` (a field) and both
## sides of `::` and `:::` (a package and its object).
namesRead <- function(expr) {
  if (is.symbol(expr)) {
    name <- as.character(expr)
    return(if (nzchar(name)) name else character(0L))
  }
  if (!is.call(expr) && !is.expression(expr) && !is.pairlist(expr)) {
    return(character(0L))
  }
  if (is.call(expr) && is.symbol(expr[[1L]])) {
    head <- as.character(expr[[1L]])
    if (head %in% c("::", ":::")) {
      return(character(0L))
    }
    if (head %in% c("$", "@") && length(expr) == 3L) {
      return(c(head, namesRead(expr[[2L]])))
    }
  }
  found <- character(0L)
  for (index in seq_along(expr)) {
    # an empty argument, as in x[1, ], is no name
    if (!identical(expr[[index]], quote(expr = ))) {
      found <- c(found, namesRead(expr[[index]]))
    }
  }
  found
}

## Whether a function is a package's: a primitive, or one whose environment is
## a namespace or the base environment. A package function is read by name.
isPackageFunction <- function(fn) {
  env <- environment(fn)
  is.primitive(fn) ||
    identical(env, baseenv()) ||
    isNamespace(env) ||
    startsWith(environmentName(env), "package:")
}

## Holds `value` under `name` in `env`, as heldFunction holds a function; a
## package function the global environment finds as this one, and a name read
## nowhere, are not held.
holdValue <- function(env, name, value, copies) {
  if (is.null(value)) {
    return(invisible(NULL))
  }
  if (is.function(value)) {
    if (
      isPackageFunction(value) &&
        identical(value, get0(name, globalenv(), mode = "function"))
    ) {
      return(invisible(NULL))
    }
    value <- heldFunction(value, copies)
  }
  assign(name, value, envir = env)
  invisible(NULL)
}

## A function from no package, held by value: one defined at the top level or in
## a caller's function is copied onto an environment holding only the names it
## reads, each held as the build found it, so that neither a later change to
## the workspace nor the rest of a local frame is carried; one a package's code
## made (its environments reach a namespace before the global one) is held as
## it stands. `copies` pairs each function copied with its copy, so a function
## that reads itself, or two that read each other, are copied once.
heldFunction <- function(fn, copies) {
  if (isPackageFunction(fn)) {
    return(fn)
  }
  env <- environment(fn)
  scope <- env
  while (
    !identical(scope, globalenv()) &&
      !identical(scope, emptyenv()) &&
      !isNamespace(scope)
  ) {
    scope <- parent.env(scope)
  }
  if (!identical(scope, globalenv())) {
    return(fn)
  }
  for (index in seq_along(copies$from)) {
    if (identical(copies$from[[index]], fn)) {
      return(copies$to[[index]])
    }
  }
  scoped <- new.env(parent = globalenv())
  copy <- fn
  environment(copy) <- scoped
  copies$from <- c(copies$from, list(fn))
  copies$to <- c(copies$to, list(copy))
  reads <- setdiff(
    unique(c(namesRead(body(fn)), unlist(lapply(formals(fn), namesRead)))),
    names(formals(fn))
  )
  for (name in reads) {
    holdValue(scoped, name, get0(name, env), copies)
  }
  copy
}

## What the object keeps beside its frame in place of the block: the stand-ins,
## the frame, the record that reads it again, and the row names the frame does
## not give.
keepFrameInObject <- function(result, frame, build) {
  result@frame <- frame
  # the coding record: the block with no rows, and whether each column held a
  # missing value, which is all makeTestModelMatrix() reads of the block
  x <- dataPredictors(result)
  seen <- dataMissingSeen(result)
  flags <- vapply(
    seq_len(ncol(x)),
    function(j) sourceColumnHasNA(x, j, ncol(x), nrow(x)),
    NA
  )
  build$coding <- list(
    x = x[0L, , drop = FALSE],
    missing.seen = if (is.null(seen)) flags else flags | seen
  )
  build$nobs <- NROW(dataResponse(result))
  # print() gives it, and the status is read again from the response
  if (!is.null(result@survival$status)) {
    build$censored <- sum(result@survival$status == 0, na.rm = TRUE)
  }
  build$nobs.likelihood <- sum(
    rowsInLikelihood(dataWeights(result), NULL, NROW(dataResponse(result)))
  )
  result@build <- build
  dataPredictors(result) <- frameStandIn("x")
  result@term.templates <- NULL
  result <- putSlot(result, "read.values", NULL)
  dataResponse(result) <- frameStandIn("y")
  if (!is.null(dataWeights(result))) {
    dataWeights(result) <- frameStandIn("weights")
  }
  if (!is.null(dataOffset(result))) {
    dataOffset(result) <- frameStandIn("offset")
  }
  rowNames <- result@rowNames
  if (identical(rowNames$train, derivedRowNames(frame, result@rows))) {
    rowNames$train <- NULL
  }
  result@rowNames <- if (is.null(rowNames$train) && is.null(rowNames$test)) {
    NULL
  } else {
    rowNames
  }
  # the status and time are read again from the response
  omitted <- result@survival$omitted
  result@survival <- if (!is.null(omitted)) list(omitted = omitted)
  result
}

## What a block-holding object's slots hold, which the slot classes, widened to
## admit a stand-in, no longer say.
validateBlockSlotTypes <- function(object) {
  if (!is.numeric(dataResponse(object))) {
    return("'y' must be numeric")
  }
  for (name in c("weights", "offset")) {
    value <- dataStandIn(object, name)
    if (!is.null(value) && !is.numeric(value)) {
      return(paste0("'", name, "' must be null or numeric"))
    }
  }
  NULL
}

validateFrameKeepingData <- function(object) {
  for (name in c("x", "y")) {
    if (!inherits(dataStandIn(object, name), "dbartsStandIn")) {
      return(paste0(
        "'",
        name,
        "' must be a stand-in on an object that keeps a frame"
      ))
    }
  }
  for (name in c("weights", "offset")) {
    value <- dataStandIn(object, name)
    if (!is.null(value) && !inherits(value, "dbartsStandIn")) {
      return(paste0(
        "'",
        name,
        "' must be null or a stand-in on an object that keeps a frame"
      ))
    }
  }
  frame <- object@frame
  if (!is.list(frame)) {
    return("'frame' must be a data frame or a list")
  }
  if (!is.list(object@build)) {
    return("'build' must be a list")
  }
  rows <- object@rows
  if (!is.null(rows) && any(rows > dataRowsTotal(object), na.rm = TRUE)) {
    return("'rows' must be positions within the rows of 'frame'")
  }
  TRUE
}

## What the data a sampler holds must be: stand-ins in the four slots, a model
## frame whose columns are as long as its response, the layout beside it, and
## the slots the frame holds empty.
validateModelFrameData <- function(object) {
  for (name in c("x", "y")) {
    if (!inherits(dataStandIn(object, name), "dbartsStandIn")) {
      return(paste0(
        "'",
        name,
        "' must be a stand-in on data that hold a frame"
      ))
    }
  }
  frame <- object@model.frame
  if (!is.data.frame(frame) || length(frame) < 1L) {
    return("'model.frame' must be a data frame")
  }
  numObservations <- nrow(frame)
  for (name in names(frame)) {
    if (NROW(frame[[name]]) != numObservations) {
      return(paste0("'model.frame' column '", name, "' has the wrong length"))
    }
  }
  if (is.null(object@layout)) {
    return("'layout' must say how the columns of 'model.frame' are read")
  }
  for (name in c(
    "counts",
    "status",
    "time",
    "offset.category",
    "bases",
    "active"
  )) {
    if (!is.null(methods::slot(object, name))) {
      return(paste0("'", name, "' is held in the model frame"))
    }
  }
  NULL
}

## The block-holding object a frame-keeping one stands for: dbartsData()'s own
## formula branch run again on the stored frame, with the frozen variables, the
## kept positions as 'subset' and every row kept as it stands (the na.action
## ran at the build and its record is put back), so that the block, the response,
## the weights, the offset and a Surv response's record come from the build's
## own code in the build's order. The build's warnings were given once, at the
## build, and are not given again. Any other object passes as it is.
resolveDataObject <- function(object) {
  refuseObjectSavedBy09x(object)
  if (inherits(object, "dbartsData") && dataHoldsModelFrame(object)) {
    return(engineData(object))
  }
  if (!inherits(object, "dbartsData") || !dataKeepsFrame(object)) {
    return(object)
  }
  build <- object@build
  held <- new.env(parent = environment(build$formula))
  held$.frame <- object@frame
  held$.formula <- build$formula
  arguments <- list(
    formula = quote(.formula),
    data = quote(.frame),
    na.action = quote(stats::na.pass),
    factors = build$factors,
    keep.data = FALSE
  )
  if (!is.null(object@rows)) {
    arguments$subset <- object@rows
  }
  arguments$weights <- build$weights
  arguments$offset <- build$offset
  rebuilt <- withCallingHandlers(
    eval(as.call(c(list(quoteInNamespace(dbartsData)), arguments)), held),
    warning = function(w) invokeRestart("muffleWarning")
  )
  object <- copyBlockSlots(object, rebuilt)
  rowNames <- object@rowNames
  train <- if (is.null(rowNames$train)) {
    rebuilt@rowNames$train
  } else {
    rowNames$train
  }
  object@rowNames <- if (is.null(train) && is.null(rowNames$test)) {
    NULL
  } else {
    list(train = train, test = rowNames$test)
  }
  object <- putSlot(object, "read.values", rebuilt@read.values)
  object@frame <- NULL
  object@build <- NULL
  if (!is.null(rebuilt@survival)) {
    object@survival <- c(rebuilt@survival, object@survival["omitted"])
  }
  object
}

## What a data object's rows number: the rows in the likelihood, as lm counts
## positive weights and as nobs() of a fit does.
nobs.dbartsData <- function(object, ...) {
  if (dataKeepsFrame(object)) {
    object@build$nobs.likelihood
  } else {
    sum(rowsInLikelihood(dataWeights(object), NULL, NROW(dataResponse(object))))
  }
}

## A 'weights' or 'offset' expression as model.frame() takes it for data of
## 'n' rows: the fit reads one number as that number for every row, and a matrix
## of one row as a vector, and model.frame() does neither. Evaluated where
## model.frame() would evaluate 'expr'.
frameArgument <- function(expr, argument, n) {
  if (is.null(expr) || is.na(n)) {
    return(expr)
  }
  perRow <- function(value) {
    value <- valuePerRow(value, argument, n)
    if (length(value) == 1L) rep_len(value, n) else value
  }
  as.call(list(perRow, expr))
}

## The model's variables over the rows in, as model.frame() of an lm fit has
## them: the response first, the predictors, '(weights)' and the offsets, with
## the terms record model.response() reads. From the frame where one is kept,
## its sparse columns as stored; otherwise decoded from the block where that is
## exact (the response to its recorded type and levels, a factor column as a
## factor), and the rest as held.
model.frame.dbartsData <- function(formula, ...) {
  object <- formula
  refuseObjectSavedBy09x(object)
  if (dataHoldsModelFrame(object)) {
    return(decodeHeldFrame(object))
  }
  if (!dataKeepsFrame(object)) {
    return(withRowNames(decodeBlockFrame(object), object))
  }
  build <- object@build
  # a sparse column does not survive model.frame: it is read as its row
  # numbers, which 'subset' shapes as it shapes the frame, and taken as stored
  # at the rows they then name, never made dense
  stored <- object@frame
  sparse <- names(stored)[vapply(stored, isSparseDataFrameColumn, NA)]
  if (length(sparse) > 0L) {
    for (name in sparse) {
      stored[[name]] <- seq_len(frameNumRows(object@frame))
    }
  }
  held <- new.env(parent = environment(build$formula))
  held$.frame <- stored
  held$.formula <- build$formula
  arguments <- list(
    quote(.formula),
    data = quote(.frame),
    na.action = quote(stats::na.pass),
    drop.unused.levels = FALSE
  )
  if (!is.null(object@rows)) {
    arguments$subset <- object@rows
  }
  rows <- formulaRowsTotal(build$formula, object@frame)
  arguments$weights <- frameArgument(build$weights, "weights", rows)
  arguments$offset <- frameArgument(build$offset, "offset", rows)
  frame <- tryCatch(
    eval(as.call(c(list(quote(stats::model.frame)), arguments)), held),
    error = function(e) {
      stop(
        "model.frame() cannot read this object's frame: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  terms <- attr(frame, "terms")
  classes <- attr(terms, "dataClasses")
  for (name in intersect(sparse, names(frame))) {
    frame[[name]] <- subsetSparseColumn(object@frame[[name]], frame[[name]])
    classes[[name]] <- "other"
  }
  attr(terms, "dataClasses") <- classes
  attr(frame, "terms") <- terms
  attr(frame, "na.action") <- object@na.action
  frame
}

## `frame` with `column` added at its end under `name`, whatever other column
## has it: a name the user gave.
appendColumn <- function(frame, name, column) {
  columns <- c(unclass(frame), list(column))
  names(columns)[length(columns)] <- name
  # "[[<-" on a data frame would make the names distinct
  kept <- attributes(frame)
  kept$names <- names(columns)
  attributes(columns) <- kept
  columns
}

## `frame` with a column of the package's own added at its end, '(weights)' or
## '(active)' say, its name made distinct from one the user's columns have.
appendOwnColumn <- function(frame, name, column) {
  appendColumn(frame, frameKeys(name, names(frame)), column)
}

## The frame of a data object that holds its block, in the formula's order:
## the response named as the formula wrote it ("y" where none did), each term
## as one column, a matrix term joined again under its own name, the columns
## no term names, '(weights)' and '(offset)'. A column
## the block holds sparse is decoded sparse. The terms record is the held one
## with the response put back, so that model.response() reads it, less the
## variables the frame has no column for (an offset() term, a constant the
## indicators dropped); where no formula was, or a column the formula does not
## name was added, it is that of the response on the other columns. With
## `as.given` the variables a design of indicators or a count matrix coded are
## those the caller gave, as in a fit's frame.
decodeBlockFrame <- function(object, hazard = FALSE, as.given = FALSE) {
  y <- dataResponse(object)
  response <- decodedResponse(object, as.given)
  x <- dataPredictors(object)
  predictors <- decodedPredictors(x)
  terms <- attr(x, "terms")
  labels <- attr(x, "term.labels", exact = TRUE)
  if (as.given) {
    predictors <- withFactorsWhole(predictors, x)
    if (is.null(terms)) {
      # a data frame's columns, which may share a name or have none, each
      # under one that the terms can say
      names(predictors) <- frameKeys(names(predictors), character())
      labels <- frameKeys(labels, character())
    }
    predictors <- columnsAsGiven(predictors, object@term.templates)
  }
  classes <- attr(terms, "dataClasses")
  label <- dataResponseLabel(object)
  # a hazard fit's response holds the 0/1 events, named as survSplit() names
  # them, and its period is a term of the binary model
  extra <- character()
  if (hazard) {
    label <- hazardResponseName(label)
    extra <- "period"
    response <- y
  }
  # columns are added at the end and found by place: two may share a name, and
  # one may have none
  frame <- appendColumn(
    data.frame(row.names = seq_len(NROW(y))),
    if (is.null(label)) frameKeys("y", names(predictors)) else label,
    response
  )
  formulaLabels <- if (!is.null(terms)) termNames(terms)
  if (is.null(labels)) {
    labels <- formulaLabels
  }
  placed <- logical(length(predictors))
  # the columns the formula's terms name, which its record describes; a
  # sparse column, which the record does not hold, rides beside it
  described <- names(predictors)[vapply(predictors, isS4, NA)]
  for (term in labels) {
    free <- which(!placed)
    j <- free[match(term, names(predictors)[free])]
    if (!is.na(j)) {
      parts <- term
      column <- predictors[[j]]
      if (identical(unname(classes[term]), "character") && is.factor(column)) {
        column <- as.character(column)
      }
      frame <- appendColumn(frame, term, column)
      placed[j] <- TRUE
    } else {
      # a term with no column of its own may have none at all: a constant one
      # is dropped from the design, and the one indicator of a two-level
      # factor follows under its own name with the columns no term names
      joined <- joinedTerm(
        x,
        predictors,
        term,
        names(predictors)[placed],
        classes,
        object@term.templates
      )
      parts <- joined$parts
      if (!is.null(joined)) {
        frame <- appendColumn(frame, term, joined$column)
        placed[match(parts, names(predictors))] <- TRUE
      }
    }
    if (term %in% formulaLabels) {
      described <- c(described, parts)
    }
  }
  for (j in which(!placed)) {
    frame <- appendColumn(frame, names(predictors)[j], predictors[[j]])
  }
  columns <- names(frame)[-1L]
  if (!is.null(dataWeights(object))) {
    frame <- appendOwnColumn(frame, "(weights)", dataWeights(object))
  }
  if (!is.null(dataOffset(object))) {
    frame <- appendOwnColumn(frame, "(offset)", dataOffset(object))
  }
  if (
    !is.null(terms) &&
      !is.null(label) &&
      all(setdiff(names(predictors), extra) %in% described)
  ) {
    # none is in the record: a formula is rewritten without those it names
    sparse <- names(frame)[vapply(frame, isS4, NA)]
    # a hazard fit's response is its events column, not the Surv() call
    kept <- termsWithResponse(
      terms,
      if (hazard) as.name(label) else attr(terms, "response.variable"),
      if (!hazard) attr(terms, "response.predvar")
    )
    if (length(extra) > 0L) {
      attr(kept, "dataClasses") <- c(
        structure("numeric", names = label),
        attr(kept, "dataClasses")[-1L]
      )
    }
    attr(frame, "terms") <- termsOfColumns(kept, columns, c(extra, sparse))
  } else {
    attr(frame, "terms") <- plainTerms(names(frame)[1L], columns)
  }
  attr(frame, "na.action") <- object@na.action
  frame
}

## A terms record on the predictor columns a frame has, in their order: without
## the variables that have none, and with each sparse column listed as a term, so
## that a fitter that cannot read one stops at it, as lm does on the frame a kept
## formula gives, and does not fit the dense terms alone.
termsOfColumns <- function(terms, columns, sparse) {
  if (length(sparse) == 0L && all(modelFrameNames(terms)[-1L] %in% columns)) {
    return(terms)
  }
  named <- termNames(terms) %in% columns
  offsets <- as.list(attr(terms, "variables"))[-1L][attr(terms, "offset")]
  names <- c(
    termNames(terms)[named],
    sparse,
    modelFrameNames(terms)[attr(terms, "offset")]
  )
  rhs <- c(
    attr(terms, "term.labels")[named],
    asTermCode(sparse),
    vapply(offsets, deparse1, "")
  )[order(match(names, columns))]
  result <- stats::terms(
    stats::reformulate(
      if (length(rhs) > 0L) rhs else "1",
      response = attr(terms, "variables")[[2L]],
      intercept = attr(terms, "intercept") == 1L
    ),
    keep.order = TRUE
  )
  environment(result) <- environment(terms)
  if (!is.null(attr(terms, "predvars"))) {
    held <- vapply(as.list(attr(terms, "variables"))[-1L], deparse1, "")
    predvars <- as.list(attr(terms, "predvars"))[-1L]
    attr(result, "predvars") <- as.call(c(
      list(quote(list)),
      lapply(as.list(attr(result, "variables"))[-1L], function(variable) {
        found <- match(deparse1(variable), held)
        if (is.na(found)) variable else predvars[[found]]
      })
    ))
  }
  classes <- attr(terms, "dataClasses")
  classes <- c(
    classes[names(classes) %in% modelFrameNames(result)],
    structure(rep("other", length(sparse)), names = sparse)
  )
  attr(result, "dataClasses") <- classes[
    order(match(names(classes), modelFrameNames(result)))
  ]
  result
}

## The response of a block-holding object in its recorded type and levels; a
## factor's single-trial counts are the factor `as.given`.
decodedResponse <- function(object, as.given = FALSE) {
  y <- dataResponse(object)
  # an ordinal sampler's categories are held as 1..K, a factor's from 0
  base <- if (object@ordinal.codes) 0L else 1L
  response <- switch(
    object@response.type,
    factor = ,
    `ordered factor` = factor(
      object@response.levels[y + base],
      levels = object@response.levels,
      ordered = object@response.type == "ordered factor"
    ),
    logical = y == if (base == 0L) 2 else 1,
    character = object@response.levels[y + base],
    if (base == 0L && !is.null(object@response.levels)) {
      as.numeric(object@response.levels)[y]
    } else {
      y
    }
  )
  if (!is.null(object@counts)) {
    response <- if (as.given) {
      multinomialObjectResponse(object)
    } else {
      object@counts
    }
  }
  if (!is.null(object@status)) {
    # the times as given where the response still holds their logs
    time <- object@time
    time <- if (is.null(time)) {
      exp(y)
    } else {
      ifelse(is.na(y) | log(time) == y, time, exp(y))
    }
    response <- survival::Surv(time, object@status)
  }
  if (!is.null(object@survival)) {
    response <- survival::Surv(object@survival$time, object@survival$status)
  }
  response
}

## The predictor columns of a block by name, a factor column as a factor over
## its declared levels and a column held sparse as sparse: a sparse vector, or
## a sparse factor where the column is a factor's.
decodedPredictors <- function(x) {
  if (!inherits(x, "dbartsMixedMatrix") || all(x$map > 0L)) {
    return(as.list(as.data.frame(x)))
  }
  declaredLevels <- attr(x, "factor.levels", exact = TRUE)
  numObservations <- x$numObservations
  columns <- lapply(seq_along(x$map), function(j) {
    levelsOfColumn <- if (j <= length(declaredLevels)) declaredLevels[[j]]
    if (x$map[j] > 0L) {
      column <- x$dense[[x$map[j]]]
      if (!is.null(levelsOfColumn) && !is.factor(column)) {
        column <- factor(levelsOfColumn[column + 1L], levels = levelsOfColumn)
      }
      return(column)
    }
    k <- -x$map[j]
    entries <- seq.int(x$sparse@p[k] + 1L, length.out = diff(x$sparse@p)[k])
    rows <- x$sparse@i[entries] + 1L
    values <- sparseValues(x$sparse)[entries]
    if (is.null(levelsOfColumn)) {
      return(methods::new(
        "dsparseVector",
        i = rows,
        x = values,
        length = numObservations
      ))
    }
    reference <- x$sparseReference[k]
    sparseFactor(
      as.integer(values) + 1L,
      levels = levelsOfColumn,
      reference = if (!is.na(reference)) levelsOfColumn[reference + 1L],
      i = rows,
      length = numObservations
    )
  })
  names(columns) <- x$columnNames
  columns
}

## The predictor columns of a design of indicators with each factor's put back
## together as the factor. The design has no column for a constant, one for the
## second of two levels that occur, and one for each of three or more. A factor
## whose columns no longer hold indicators stays as they are.
withFactorsWhole <- function(predictors, x) {
  levels <- attr(x, "indicator.levels", exact = TRUE)
  counts <- attr(x, "drop", exact = TRUE)
  names <- attr(x, "term.labels", exact = TRUE)
  walked <- 0L
  whole <- list()
  for (term in seq_along(levels)) {
    present <- which(counts[[term]] > 0)
    width <- if (is.null(levels[[term]])) {
      sum(!counts[[term]])
    } else if (length(present) > 2L) {
      length(present)
    } else {
      length(present) - 1L
    }
    columns <- predictors[walked + seq_len(width)]
    walked <- walked + width
    if (!is.null(levels[[term]]) && width > 0L) {
      indicators <- vapply(columns, as.numeric, numeric(length(columns[[1L]])))
      if (width == 1L) {
        indicators <- cbind(1 - indicators, indicators)
      }
      # R may give NaN for a sum over NA, and %in% tells the two apart
      totals <- rowSums(indicators)
      if (
        all(is.na(indicators) | indicators %in% c(0, 1)) &&
          all(is.na(totals) | totals == 1)
      ) {
        codes <- present[drop(indicators %*% seq_along(present))]
        columns <- list(factor(levels[[term]][codes], levels[[term]]))
        names(columns) <- names[term]
      }
    }
    whole <- c(whole, columns)
  }
  c(whole, predictors[seq_along(predictors) > walked])
}

## What each column of a data frame of predictors was, for those whose class
## the engine's column does not say: text, a logical, a date, an ordered factor
## or one with contrasts of its own, each list(column = ), the column with no
## rows, by the names columnsAsGiven() has them under.
columnTemplates <- function(x) {
  names(x) <- frameKeys(names(x), character())
  templates <- lapply(x, function(column) {
    if (isS4(column) || !is.null(dim(column))) {
      return(NULL)
    }
    # a plain factor is known by its levels and a plain number by itself
    said <- if (identical(class(column), "factor")) {
      is.null(attr(column, "contrasts"))
    } else {
      is.numeric(column) && !is.object(column)
    }
    if (!said) list(column = unname(column[0L]))
  })
  templates <- templates[!vapply(templates, is.null, NA)]
  if (length(templates) > 0L) templates
}

## The records of the matrix terms alone.
matrixTemplates <- function(templates) {
  templates <- templates[
    !vapply(templates, function(template) is.null(template$width), NA)
  ]
  if (length(templates) > 0L) templates
}

## The predictor columns with each that has a record in `templates` in the class
## the user gave it. One whose values can no longer be of that class, set to
## others on a sampler, stays as it is. A factor's levels are fixed when its
## sampler is made, so the record's are its own.
columnsAsGiven <- function(predictors, templates) {
  for (name in intersect(names(templates), names(predictors))) {
    given <- templates[[name]]$column
    column <- predictors[[name]]
    if (is.null(given) || isS4(column)) {
      next
    }
    kept <- attributes(given)
    if (is.factor(column)) {
      if (is.character(given)) {
        column <- as.character(column)
      } else if (!is.factor(given)) {
        next
      }
    } else if (is.factor(given) || is.character(given)) {
      next
    } else if (is.logical(given)) {
      if (!all(is.na(column) | column %in% c(0, 1))) {
        next
      }
      column <- column == 1
    }
    attributes(column) <- kept
    predictors[[name]] <- column
  }
  predictors
}

## The block columns a matrix term was split into, named "term.suffix": two or
## more, or one where the term made a one-column matrix or the block holds it
## sparse; none where the term is no matrix.
joinedTermParts <- function(predictors, term, placed, class) {
  parts <- setdiff(
    names(predictors)[startsWith(names(predictors), paste0(term, "."))],
    placed
  )
  if (
    length(parts) > 1L ||
      (length(parts) == 1L &&
        (isS4(predictors[[parts]]) || identical(unname(class), "nmatrix.1")))
  ) {
    parts
  } else {
    character()
  }
}

## The matrix term `term` of the block `x` decoded to `predictors`: the names of
## its `parts` there and the one `column` they make; NULL where it is no matrix.
## `classes` are its terms' and `templates` the object's records of them.
joinedTerm <- function(x, predictors, term, placed, classes, templates) {
  parts <- joinedTermParts(predictors, term, placed, classes[term])
  if (length(parts) > 0L) {
    template <- matrixTemplates(templates)[[term]]
    column <- joinedTermColumns(x, predictors, parts, term, template)
    namedList(parts, column)
  }
}

## A matrix term's columns joined into one, as `template`, the object's record
## of the term, has them, or else named as the term named them (none for a lone
## "1"): a sparse matrix where the block holds every part sparse.
joinedTermColumns <- function(x, predictors, parts, term, template) {
  suffixes <- substring(parts, nchar(term) + 2L)
  if (all(vapply(predictors[parts], isS4, NA))) {
    columns <- x$sparse[, -x$map[match(parts, x$columnNames)], drop = FALSE]
  } else {
    columns <- do.call(cbind, lapply(unname(predictors[parts]), as.vector))
  }
  # the block names the one column of an unnamed one-column matrix (a plain
  # matrix, scale(x)) "1", which a frame of lm's leaves unnamed
  if (!is.null(template)) {
    attributes(columns) <- c(list(dim = dim(columns)), template$attributes)
    return(columns)
  }
  if (identical(suffixes, "1")) {
    return(columns)
  }
  dimnames(columns) <- list(NULL, suffixes)
  columns
}

## A one-sided terms record with `response` put back in front of its variables,
## as the record of the two-sided formula, which R evaluates by itself.
## `predvar` is the response as other rows are read, where that differs.
termsWithResponse <- function(terms, response, predvar = NULL) {
  if (is.null(predvar)) {
    predvar <- response
  }
  terms <- evaluableTerms(terms)
  result <- call("~", response, terms[[2L]])
  attributes(result) <- attributes(terms)
  prepend <- function(variables, first) {
    as.call(c(as.list(variables)[1L], list(first), as.list(variables)[-1L]))
  }
  attr(result, "variables") <- prepend(attr(terms, "variables"), response)
  if (!is.null(attr(terms, "predvars"))) {
    attr(result, "predvars") <- prepend(attr(terms, "predvars"), predvar)
  }
  factors <- attr(terms, "factors")
  if (length(factors) > 0L) {
    factors <- rbind(0L, factors)
    rownames(factors)[1L] <- deparse1(response, backtick = TRUE)
    attr(result, "factors") <- factors
  }
  ## The block holds every offset summed in one "(offset)" column, which
  ## model.offset() reads; an offset() term named here would count twice.
  attr(result, "offset") <- NULL
  attr(result, "response") <- 1L
  attr(result, "response.variable") <- NULL
  attr(result, "response.predvar") <- NULL
  result
}

## The response's name as model.frame() gave it at the build, from the response
## the held terms record keeps; NULL where no formula wrote one.
dataResponseLabel <- function(object) {
  response <- attr(predictorAttr(object, "terms"), "response.variable")
  if (!is.null(response)) modelFrameName(response)
}

## The data a sampler holds, made from a block-holding object: one model frame
## whose columns are the response as the sampler reads it (a count matrix
## where the response is counts), each predictor as lm's frame holds it (a
## matrix term whole under its own column names, a factor as a factor), the
## matrix interface's matrix whole in a column x, then '(weights)', '(offset)',
## '(status)' and '(offset.category)' where the object has them. The sparse
## columns of a mixed design stay beside it in one dgCMatrix. A sampler of
## several forests holds each forest's basis as a '(basis.<label>)' column, a
## number or a factor, and the mask of the rows it keeps as '(active)'. A
## sampler's own data are taken as they are. `hazard` is the count of a hazard
## fit's periods, 0 for any other, and names the response by the Surv() call's
## status; `labels` are the forests' labels.
samplerFrameData <- function(block, hazard = 0L, labels = character()) {
  if (dataHoldsModelFrame(block)) {
    return(block)
  }
  numObservations <- dataNumObservations(block)
  counts <- dataCounts(block)
  label <- dataResponseLabel(block)
  name <- if (hazard > 0L) {
    hazardResponseName(label)
  } else if (is.null(label)) {
    "y"
  } else {
    label
  }
  built <- predictorColumns(
    dataPredictors(block),
    numObservations,
    matrixTemplates(block@term.templates)
  )
  extras <- list(
    "(weights)" = dataWeights(block),
    "(offset)" = dataOffset(block),
    "(offset.category)" = dataCategoryOffset(block),
    "(status)" = dataStatus(block),
    "(time)" = block@time,
    "(active)" = dataActive(block)
  )
  held <- heldBases(dataBases(block), dataBasisLevels(block), labels)
  # a predictor's column is found by its name in the frame, so no two may
  # share one, among themselves or with a column that holds something else
  layout <- built$layout
  name <- frameKeys(name, c(names(extras), names(held$columns)))
  keys <- frameKeys(
    names(built$columns),
    c(name, names(extras), names(held$columns))
  )
  if (layout$kind == "matrix") {
    layout$column <- keys
  } else if (layout$kind == "columns") {
    layout$names <- keys
  } else {
    layout$source <- keys[match(layout$source, names(built$columns))]
  }
  names(built$columns) <- keys
  columns <- list(if (is.null(counts)) dataResponse(block) else counts)
  names(columns) <- name
  columns <- c(
    columns,
    built$columns,
    extras[!vapply(extras, is.null, NA)],
    held$columns
  )
  frame <- structure(
    columns,
    class = "data.frame",
    row.names = .set_row_names(numObservations)
  )
  layout$hazard <- hazard
  layout$bases <- held$layout
  holdModelFrame(block, frame, built$sparse, built$record, layout)
}

## The forests' names in the columns of a sampler's frame: each one's label,
## forest<i> for one that has none.
forestColumnLabels <- function(model) {
  labels <- vapply(model@forests, methods::slot, "", "label")
  none <- is.na(labels) | !nzchar(labels)
  labels[none] <- paste0("forest", seq_along(labels))[none]
  labels
}

## The column a forest's basis takes in a sampler's frame, by the forest's name.
basisColumnName <- function(name) paste0("(basis.", name, ")")

## The columns that hold the forests' bases, with the record that makes the
## engine's blocks from them: each column's name, NA for a forest with no
## basis, and the block's dimnames, which a column does not carry.
heldBases <- function(bases, levels, labels) {
  if (is.null(bases)) {
    return(NULL)
  }
  names <- rep(NA_character_, length(bases))
  dimnames <- vector("list", length(bases))
  given <- seq_len(min(length(labels), length(bases)))
  labels <- replace(paste0("forest", seq_along(bases)), given, labels[given])
  columns <- list()
  for (index in which(!vapply(bases, is.null, NA))) {
    names[index] <- basisColumnName(labels[[index]])
    columns[[names[index]]] <- basisColumn(
      bases[[index]],
      if (index <= length(levels)) levels[[index]]
    )
    dimnames[index] <- list(dimnames(bases[[index]]))
  }
  list(columns = columns, layout = list(columns = names, dimnames = dimnames))
}

## What model.frame() returns of the data a sampler holds: the model's own
## variables as the frame holds them, the response in its recorded type and
## levels, a character column back to characters, a matrix term whole, a sparse
## column sparse, and the matrix interface's matrix whole in a column x.
decodeHeldFrame <- function(object, as.given = FALSE) {
  layout <- object@layout
  block <- engineData(object)
  if (!identical(layout$kind, "matrix")) {
    return(withRowNames(
      withSamplerColumns(
        decodeBlockFrame(block, isTRUE(layout$hazard > 0L), as.given),
        object
      ),
      object
    ))
  }
  label <- dataResponseLabel(block)
  frame <- appendColumn(
    data.frame(row.names = seq_len(dataNumObservations(block))),
    if (is.null(label)) "y" else label,
    decodedResponse(block, as.given)
  )
  frame <- appendColumn(frame, "x", object@model.frame[[layout$column]])
  if (!is.null(dataWeights(block))) {
    frame <- appendOwnColumn(frame, "(weights)", dataWeights(block))
  }
  if (!is.null(dataOffset(block))) {
    frame <- appendOwnColumn(frame, "(offset)", dataOffset(block))
  }
  attr(frame, "terms") <- plainTerms(names(frame)[1L], "x")
  attr(frame, "na.action") <- object@na.action
  withRowNames(withSamplerColumns(frame, object), object)
}

## The frame with the sampler's own per-row columns as held: the mask of the
## rows it keeps, each forest's basis and each forest's weight.
withSamplerColumns <- function(frame, object) {
  held <- unclass(object@model.frame)
  for (name in samplerColumnNames(
    object,
    c("(active)", "(basis.", "(forest.weights.")
  )) {
    frame <- appendOwnColumn(frame, name, held[[name]])
  }
  frame
}

## The rows' names as the data gave them, as lm's frame has them.
withRowNames <- function(frame, object) {
  names <- dataRowNames(object, "train")
  if (!is.null(names) && length(names) == nrow(frame)) {
    attr(frame, "row.names") <- names
  }
  frame
}

## The terms of a frame no formula made: the response, its first column, on its
## predictor `columns`, so that model.response() reads it as it reads lm's.
plainTerms <- function(response, columns) {
  # a formula has no way to name a column that has no name
  columns <- unique(columns[!is.na(columns) & nzchar(columns)])
  # reformulate refuses an empty term list before R 4.3
  formula <- stats::reformulate(
    if (length(columns) > 0L) asTermCode(columns) else "1",
    response = as.name(response)
  )
  environment(formula) <- baseenv()
  stats::terms(formula)
}

## The name of a hazard fit's 0/1 response, as survival::survSplit() names it:
## the status the Surv() call was written with, or "(event)" where it gave none
## to name.
hazardResponseName <- function(label) {
  call <- if (!is.null(label)) {
    tryCatch(str2lang(label), error = function(e) NULL)
  }
  if (is.call(call)) {
    arguments <- as.list(call)[-1L]
    given <- names(arguments)
    if (is.null(given)) {
      given <- rep("", length(arguments))
    }
    status <- if ("event" %in% given) {
      arguments[["event"]]
    } else {
      unnamed <- arguments[given == ""]
      if (length(unnamed) %in% 2:3) unnamed[[length(unnamed)]]
    }
    if (!is.null(status)) {
      return(paste(deparse(status, width.cutoff = 500L), collapse = " "))
    }
  }
  "(event)"
}

## Column names for a model frame: those of `names`, with V<place> where one
## is missing or empty, made distinct from one another and from `reserved`.
frameKeys <- function(names, reserved) {
  unnamed <- is.na(names) | !nzchar(names)
  names[unnamed] <- paste0("V", which(unnamed))
  make.unique(c(reserved, names))[length(reserved) + seq_along(names)]
}

## The columns a model frame holds for the engine's predictors `x`, with the
## record that makes the engine's predictors from them again: the layout and
## what the predictors' builders recorded of them (predictorAttrNames), and the
## sparse columns kept beside.
## `templates` is the object's record of its matrix terms.
predictorColumns <- function(x, numObservations, templates) {
  if (inherits(x, "dgCMatrix")) {
    return(list(
      columns = list(x = x),
      layout = list(kind = "matrix", column = "x"),
      sparse = NULL,
      record = list()
    ))
  }
  record <- attributes(x)
  record <- record[names(record) %in% predictorAttrNames]
  if (is.matrix(x)) {
    # the matrix interface's matrix, whatever hand-written attributes it
    # carries, is held whole; only a design the formula coded is a column each
    if (is.null(record$terms) && is.null(record$indicator.levels)) {
      return(list(
        columns = list(x = x),
        layout = list(kind = "matrix", column = "x"),
        sparse = NULL,
        record = record
      ))
    }
    # a coded design (the indicator columns of a factor) is one column each
    names <- colnames(x)
    if (is.null(names)) {
      names <- paste0("V", seq_len(ncol(x)))
    }
    columns <- lapply(seq_len(ncol(x)), function(j) as.vector(x[, j]))
    names(columns) <- names
    return(list(
      columns = columns,
      layout = list(kind = "columns", names = names, dimnames = dimnames(x)),
      sparse = NULL,
      record = record
    ))
  }
  names <- x$columnNames
  map <- x$map
  numColumns <- length(map)
  source <- ifelse(map > 0L, names, NA_character_)
  part <- integer(numColumns)
  labels <- attr(x, "term.labels", exact = TRUE)
  walked <- 0L
  matched <- length(templates) > 0L
  if (matched) {
    for (label in labels) {
      width <- if (label %in% names(templates)) templates[[label]]$width else 1L
      positions <- walked + seq_len(width)
      plain <- !label %in% names(templates)
      if (
        max(positions) > numColumns ||
          (plain && !identical(names[positions], label))
      ) {
        matched <- FALSE
        break
      }
      if (!plain) {
        source[positions] <- label
        part[positions] <- seq_len(width)
      }
      walked <- walked + width
    }
  }
  if (!matched) {
    source <- ifelse(map > 0L, names, NA_character_)
    part <- integer(numColumns)
    templates <- NULL
  }
  # each column that is not part of a term is read from a column of its own,
  # though two of them share a name
  plain <- map > 0L & part == 0L
  source[plain] <- frameKeys(source[plain], source[part > 0L])
  columns <- list()
  for (j in seq_len(numColumns)) {
    if (map[j] < 0L || !is.na(match(source[j], names(columns)))) {
      next
    }
    if (part[j] == 0L) {
      columns[[source[j]]] <- x$dense[[map[j]]]
    } else {
      width <- templates[[source[j]]]$width
      values <- do.call(
        cbind,
        lapply(seq_len(width), function(k) {
          x$dense[[map[j + k - 1L]]]
        })
      )
      attributes(values) <- c(
        list(dim = dim(values)),
        templates[[source[j]]]$attributes
      )
      columns[[source[j]]] <- values
    }
  }
  rest <- unclass(x)
  rest <- rest[setdiff(names(rest), c("dense", "sparse", "numObservations"))]
  list(
    columns = columns,
    layout = list(
      kind = "container",
      fields = names(x),
      rest = rest,
      source = source,
      part = part
    ),
    sparse = if (any(map < 0L)) x$sparse,
    record = record
  )
}
