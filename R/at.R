## Test rows stated as other rows with some variables changed, at(z = 1 - z).
##
## An at() object holds expressions and no rows. A door that takes rows, predict
## or a fit's 'test', finds the rows the changes are to (atBaseOfData) and
## evaluates the expressions in them (evaluateAt), which gives the settings. It
## makes the stacked rows, every base row at the first setting, then at the
## second (stackAtRows). Those go to its ordinary code, and its result is given
## a margin for the settings, the last (atSettingsMargin).

at <- function(..., data = NULL) {
  force(data)
  frame <- parent.frame()
  matched <- match.call(expand.dots = FALSE)$...
  if (length(matched) == 0L) {
    stop(
      "at() sets no variable; name one and its new value, as in at(z = 1)",
      call. = FALSE
    )
  }
  names <- names(matched)
  if (is.null(names) || !all(nzchar(names))) {
    stop(
      "each change in at() needs the name of the variable it sets, as in ",
      "at(z = 1 - z)",
      call. = FALSE
    )
  }
  repeated <- names[duplicated(names)]
  if (length(repeated) > 0L) {
    stop("at() sets '", repeated[1L], "' twice", call. = FALSE)
  }
  if (inherits(data, "dbartsAt")) {
    stop("'data' in at() must be rows, not another at()", call. = FALSE)
  }
  exprs <- list()
  kept <- list()
  for (i in seq_along(matched)) {
    if (isEmpty(matched[[i]])) {
      stop("at() has no value for '", names[i], "'", call. = FALSE)
    }
    # a wrapper's dots are read where they were written
    written <- recoverForwardedArgument(matched[[i]], frame)
    if (isDotsReference(written$expr)) {
      written$expr <- eval(written$expr, written$env)
    }
    exprs[i] <- list(written$expr)
    kept[[i]] <- keepOutsideNames(written$expr, written$env)
  }
  names(exprs) <- names(kept) <- names
  structure(
    list(exprs = exprs, kept = kept, data = data),
    class = "dbartsAt"
  )
}

isAt <- function(x) inherits(x, "dbartsAt")

## What the names in an expression of at() stand for where it was written, for
## a name that turns out to be no column of the rows: 'values', each variable's
## value then, a function of the user's included; 'functions', each package
## function by its qualified name; and 'absent', the names that were nothing.
keepOutsideNames <- function(expr, env) {
  result <- list(values = list(), functions = list(), absent = character())
  keep <- function(name, value) {
    if (is.function(value) && isPackageCode(value)) {
      result$functions[[name]] <<- qualifyFunctionName(as.name(name), env)
    } else {
      result$values[name] <<- list(value)
    }
  }
  read <- atNamesRead(expr)
  for (name in read$variables) {
    if (exists(name, envir = env)) {
      keep(name, get(name, envir = env))
    } else {
      result$absent <- c(result$absent, name)
    }
  }
  for (name in read$functions) {
    value <- get0(name, envir = env, mode = "function")
    # one that is nowhere the expression may make itself
    if (!is.null(value)) {
      keep(name, value)
    }
  }
  result
}

## The names an expression of at() reads: 'variables', 'functions' that it
## calls, and 'any', whether it may read a variable that it does not name.
atNamesRead <- function(expr) {
  functions <- functionsNamed(expr)
  list(
    variables = setdiff(expressionDataNames(expr), namesAssigned(expr)),
    functions = functions,
    any = any(c(waysByString, waysUnseen, "parse") %in% functions)
  )
}

print.dbartsAt <- function(x, ...) {
  arguments <- paste(names(x$exprs), "=", vapply(x$exprs, atText, ""))
  if (!is.null(x$data)) {
    arguments <- c(
      arguments,
      paste0("data = <", numNewRows(newRows(x$data, "data")), " rows>")
    )
  }
  cat("at(", paste(arguments, collapse = ", "), ")\n", sep = "")
  invisible(x)
}

## An expression of at(), or a value given in the place of one, as a person
## would write it.
atText <- function(expr) {
  text <- paste(trimws(deparse(expr, width.cutoff = 500L)), collapse = " ")
  if (nchar(text) > 200L) paste0(substr(text, 1L, 197L), "...") else text
}

## Refuses, for a door that keeps the object, a function of the user's in it,
## which would be kept with whatever its environment holds.
refuseAtFunctions <- function(x) {
  for (kept in x$kept) {
    own <- names(Filter(isOwnFunction, kept$values))
    if (length(own) > 0L) {
      stop(
        "at() calls '",
        own[1L],
        "', a function from no package; a fit or sampler that keeps its test ",
        "rows does not keep the environment that function lives in, so ",
        "compute the values first and give them, or give the at() to predict()",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## Stops with the message in '...' where rows are an at() object, at a door that
## takes none.
refuseAt <- function(x, ...) {
  if (isAt(x)) stop(..., call. = FALSE)
}

## Stops where at() is given as the rows to fit, 'formula' or 'data'.
refuseAtAsData <- function(formula, data) {
  if ((!missing(formula) && isAt(formula)) || (!missing(data) && isAt(data))) {
    stop(
      "at() states test rows, not the rows to fit; give it as 'test', or to ",
      "predict() as 'newdata'",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## --- the base rows -----------------------------------------------------------

## The rows a data object holds, as the base of at(), an environment with
##  n         how many there are, and 'names', their names
##  columns   the variables as the user gave them, by name, dense or sparse; or
##            'matrix', the one matrix of a fit made from a matrix
##  computed  the columns held of variables the formula computes, log(x), by the
##            names model.frame() gives them
##  pieces    what reads variables besides at() itself (atPieces)
##  tables    the levels of each factor, and 'numeric', the columns of numbers
##  uses      the variables that may be set
##  refused   the variables that may not, by name, with why
##  others    names beside those held that the data had or the fit reads
##  recover   a function of the name of a variable not held that gives its
##            values, or NULL; 'instead' ends the message on one that is not
##            to be had, NULL for the ways there are at any rows; 'by' is what
##            the message says needs it
##  unread    the names of variables that have a value for each row and that no
##            row of the fit's made its terms read, as other values may
##  own       whether these are the data object's rows; where not, 'fitted' is
##            the base of those that are (atBaseOfRows)
##  rows      which of the object's rows they are, NULL for all
##  units     where a hazard fit's rows are each subject's periods, 'of' the
##            subject of each row; and the 'names' of the subjects, or the rows
## 'forests' are the model's, for their bases; 'trials.response' the response of
## a fit to counts; 'subjects' whether a hazard fit's rows are to be its
## subjects', and not each subject's periods; and 'what' names whose rows these
## are.
atBaseOfData <- function(
  data,
  forests = list(),
  trials.response = NULL,
  subjects = FALSE,
  what = "this fit"
) {
  layout <- data@layout
  isHazard <- isTRUE(layout$hazard)
  held <- decodeHeldFrame(data, as.given = TRUE)
  names <- dataRowNames(data, "train")
  rows <- NULL
  units <- list(names = names)
  if (isHazard) {
    first <- hazardFirstRows(data, held)
    units$names <- names[first]
    if (subjects) {
      rows <- first
      names <- units$names
      held <- held[rows, names(held) != "period", drop = FALSE]
    } else {
      units$of <- cumsum(seq_len(nrow(held)) %in% first)
    }
  }
  n <- nrow(held)
  matrix <- NULL
  if (identical(layout$kind, "matrix")) {
    matrix <- held[["x"]]
    if (isHazard && subjects) {
      matrix <- matrix[, -ncol(matrix), drop = FALSE]
    }
  }
  held <- unclass(held)
  attributes(held) <- list(names = names(held))
  pieces <- atPieces(data, forests, trials.response)
  terms <- predictorAttr(data, "terms")
  response <- character()
  computed <- list()
  if (is.null(terms)) {
    predictors <- as.character(
      if (is.null(matrix)) {
        predictorDataNames(predictorShape(data))
      } else {
        colnames(matrix)
      }
    )
    columns <- if (is.null(matrix)) held[names(held) %in% predictors]
  } else {
    isPredictor <- vapply(pieces, `[[`, "", "kind") == "predictor"
    predictors <- unique(c(
      plainPredictors(data),
      if (isHazard && !subjects) "period"
    ))
    columns <- held[names(held) %in% predictors]
    computed <- names(held) %in%
      names(pieces)[isPredictor] &
      !names(held) %in% predictors
    computed <- held[computed]
    response <- all.vars(attr(terms, "response.variable"))
  }
  uses <- unique(c(
    setdiff(predictors, if (isHazard) "period"),
    unlist(lapply(pieces[names(pieces) != "(trials)"], `[[`, "reads"))
  ))
  refused <- list()
  refused[setdiff(response, uses)] <- if (length(response) > 1L) {
    "a variable of the response"
  } else {
    "the response"
  }
  if (isHazard) {
    refused[["period"]] <- "which a hazard fit makes of the times"
  }
  # by predictor, and none where a factor is in indicator columns
  levels <- predictorAttr(data, "factor.levels")
  if (!is.null(levels)) {
    names(levels) <- colnames(dataPredictors(data))
  }
  tables <- lapply(names(columns), function(name) {
    column <- columns[[name]]
    if (is.character(column)) levels[[name]] else columnLevels(column)
  })
  names(tables) <- names(columns)
  kept <- keptValues(data, forests)
  numUnits <- if (is.null(units$of)) n else max(units$of)
  isEach <- !vapply(lapply(kept, atKeptRows, data, numUnits), is.null, NA)
  base <- list2env(
    list(
      n = n,
      names = names,
      columns = columns,
      matrix = matrix,
      computed = computed,
      pieces = pieces,
      tables = tables[!vapply(tables, is.null, NA)],
      numeric = names(columns)[vapply(columns, is.numeric, NA)],
      uses = uses,
      refused = refused,
      others = setdiff(c(data@frame.columns, uses), names(columns)),
      unread = setdiff(names(kept)[isEach], uses),
      what = what,
      by = "at()",
      own = TRUE,
      rows = rows,
      units = units
    ),
    parent = emptyenv()
  )
  base$recover <- function(name) {
    value <- atKeptRows(kept[[name]], data, numUnits)
    if (is.null(value) || is.null(units$of)) value else rowsOf(value, units$of)
  }
  base
}

## The rows of a hazard fit's data, 'held' as a frame, that are the subjects at
## their first period, each before the rest of its own; NULL for another fit.
hazardFirstRows <- function(data, held) {
  if (!isTRUE(data@layout$hazard)) {
    return(NULL)
  }
  period <- if (identical(data@layout$kind, "matrix")) {
    held[["x"]][, ncol(held[["x"]])]
  } else {
    held[["period"]]
  }
  which(period == 1)
}

columnLevels <- function(column) {
  if (methods::is(column, "sparseFactor")) {
    column <- sparseFactorToFactor(column[0L])
  }
  levels(column)
}

## A value for each row that a data object was made from, or for each of the 'n'
## it kept, at those it kept; NULL for any other.
atKeptRows <- function(value, data, n) {
  if (!is.null(data@rows) && NROW(value) == data@rows.total) {
    rowsOf(value, data@rows)
  } else if (NROW(value) == n) {
    value
  }
}

## The values that a data object, and the bases of 'forests', keep of variables
## that are no column of the rows, by name: those a formula read in what it
## computes (withReadValues), and those from outside its data.
keptValues <- function(data, forests = list()) {
  values <- c(
    recordedSlot(data, "read.values"),
    predictorAttr(data, "outside.values"),
    dataWritten(data, "offset")$training,
    do.call(c, lapply(forests, function(f) f@basis.term$training))
  )
  values[!duplicated(names(values))]
}

## The names of a formula's variables that are predictors as they are; the
## sparse columns are none of the terms' variables.
plainPredictors <- function(data) {
  variables <- as.list(attr(predictorAttr(data, "terms"), "variables"))[-1L]
  c(
    # one by one: of a list, as.character() keeps the backticks of a name
    vapply(variables[vapply(variables, is.name, NA)], as.character, ""),
    sparsePredictorNames(data)
  )
}

## The data, keeping for at() the values at their rows of the variables 'names'
## that no column of theirs has, since a formula reads them only in what it
## computes: log(x), an offset, a basis. 'source' is the data frame, the list or
## the environment that the data were made from.
withReadValues <- function(data, names, source) {
  if (is.null(predictorAttr(data, "terms"))) {
    return(data)
  }
  held <- c(plainPredictors(data), names(keptValues(data)))
  values <- valuesFrom(source, setdiff(names, held))
  values <- lapply(values, atKeptRows, data, NROW(dataResponse(data)))
  values <- c(
    recordedSlot(data, "read.values"),
    Filter(Negate(is.null), values)
  )
  putReadValues(data, values)
}

## The data with 'values', a list by name, as what they keep of variables beside
## the predictors, at the training rows or, in 'slot', at the test rows.
putReadValues <- function(data, values, slot = "read.values") {
  putSlot(data, slot, if (length(values) > 0L) values)
}

## The variables 'names' that a data frame, a list or an environment has.
valuesFrom <- function(source, names) {
  values <- lapply(setNames(nm = unique(names)), function(name) {
    value <- if (is.environment(source)) {
      get0(name, envir = source)
    } else {
      .subset2(source, name)
    }
    ordinaryValues(denseColumn(value))
  })
  Filter(Negate(is.null), values)
}

## The predictors 'x' of bart()'s multinomial fit, a frame of the 'rows' of
## 'data' that a formula gave, NULL for all, with what dbartsData() reads of the
## data for a formula: the values there of the variables that they, the weights or
## the trials were computed of, the response as written where it has 'trials' and
## the names of the columns of 'data'.
withFormulaValues <- function(x, weights, trials, data, rows) {
  names <- c(
    columnsRead(attr(x, "dbartsTerms")),
    weights$needs$columns[[1L]],
    all.vars(trials)
  )
  values <- valuesFrom(data, setdiff(names, names(x)))
  attr(x, "dbartsRead") <- if (is.null(rows)) {
    values
  } else {
    lapply(values, rowsOf, rows)
  }
  attr(x, "dbartsTrials") <- trials
  attr(x, "dbartsColumns") <- formulaDataNames(data)
  x
}

## The data with the variables that bases read (readFitBasis) from 'source' kept
## too (withReadValues).
withBasisValues <- function(data, reads, source) {
  if (!is.list(source$data)) {
    # the bases keep what they read
    return(data)
  }
  withReadValues(data, namesInReads(reads), source$data)
}

## The names in the code of bases read (readFitBasis), and in that of the bases
## of a model's forests; none for a basis of values.
namesInReads <- function(reads) {
  namesInTerms(lapply(reads, function(read) attr(read$frame, "terms")))
}

modelBasisReads <- function(model) {
  namesInTerms(lapply(model@forests, function(x) x@basis.term$terms))
}

namesInTerms <- function(terms) {
  unlist(lapply(terms, function(x) expressionDataNames(attr(x, "variables"))))
}

## The variables read for the predictors of a data object, its offset and its
## weights, and those of a count's trials where a predictor changes them.
variablesRead <- function(data, trials.response) {
  pieces <- atPieces(data, list(), trials.response)
  reads <- lapply(pieces, `[[`, "reads")
  trials <- reads[["(trials)"]]
  reads <- unlist(reads[names(reads) != "(trials)"])
  if (any(trials %in% reads)) c(reads, trials) else reads
}

## What a sampler is to hold of new predictors, given the data with them in and
## the variables 'changed' that those it holds kept are no longer: the data and
## the model's forests, without what model.frame() reads again for the rows that
## were there (outsideValues), and with those of the variables kept for at() that
## are still the rows'. It is worked out before the engine is given anything, so
## that nothing can stop between the two (putNewPredictors).
newPredictors <- function(sampler, data, changed) {
  forests <- samplerFields(sampler)$modelHeld@forests
  data <- withoutChangedValues(data, forests, changed)
  list(data = data, forests = withoutTraining(forests))
}

putNewPredictors <- function(sampler, new) {
  fields <- samplerFields(sampler)
  model <- fields$modelHeld
  fields$dataHeld <- new$data
  if (!identical(new$forests, model@forests)) {
    model@forests <- new$forests
    fields$modelHeld <- model
  }
}

## The data with the values kept of variables but those of 'changed'.
withoutChangedValues <- function(data, forests, changed) {
  values <- keptValues(data, forests)
  if (length(values) == 0L) {
    return(data)
  }
  values <- values[names(values) %not_in% changed]
  data <- putReadValues(data, values)
  layout <- data@layout
  layout$coding$outside.values <- NULL
  putSlot(data, "layout", layout)
}

## The engine's columns that a formula's predictor terms compute, 'columns', and
## the variables each reads, 'reads', NULL for none: what a change of a column
## tells of the variables. 'frame' has a column for each term, from which the
## design 'x' was made.
computedColumns <- function(x, terms, frame) {
  widths <- if (is.null(attr(x, "drop"))) {
    vapply(frame, FUN.VALUE = 0L, function(column) {
      if (methods::is(column, "sparseFactor")) 1L else NCOL(column)
    })
  } else {
    indicatorWidths(attr(x, "drop"))
  }
  isPlain <- vapply(as.list(attr(terms, "variables"))[-1L], is.name, NA)
  from <- match(names(frame), modelFrameNames(terms), 0L)
  from[from %in% which(isPlain)] <- 0L
  from <- rep.int(from, widths)
  columns <- which(from > 0L)
  if (length(columns) > 0L) {
    reads <- lapply(from[columns], columnsRead, terms = terms)
    list(columns = columns, reads = reads)
  }
}

## The variables of which the engine's columns 'columns' are computed.
computedReads <- function(data, columns) {
  computed <- attr(predictorAttr(data, "terms"), "needs")$computed
  unlist(computed$reads[computed$columns %in% columns])
}

## The variables from which a column was computed that is not the same in two
## data objects of one sampler, of all of the engine's columns or of 'columns',
## those that were replaced. They are compared as the engine has them, so that
## values waiting to be written stay so (deferColumns). Where the new predictors
## came as a data frame or a list, 'given', a variable kept is what that says: a
## column can be the same for another, as that of I(x > 2), and one computed again
## can differ in its last digits.
changedReads <- function(before, after, columns = NULL, given = NULL) {
  computed <- attr(predictorAttr(after, "terms"), "needs")$computed
  at <- if (is.null(columns)) {
    seq_along(computed$columns)
  } else {
    which(computed$columns %in% columns)
  }
  if (length(at) == 0L) {
    return(NULL)
  }
  isSame <- vapply(computed$columns[at], FUN.VALUE = NA, function(j) {
    identical(waitingColumn(before, j), waitingColumn(after, j))
  })
  changed <- unique(unlist(computed$reads[at[!isSame]]))
  if (is.null(given)) {
    return(changed)
  }
  kept <- keptValues(before)
  told <- intersect(names(kept), unlist(computed$reads))
  given <- valuesFrom(given, told)
  isSame <- vapply(names(given), FUN.VALUE = NA, function(name) {
    sameValues(kept[[name]], given[[name]])
  })
  c(setdiff(changed, names(given)), names(given)[!isSame])
}

## Whether two vectors hold the same values, a whole number being the same as an
## integer and as a double.
sameValues <- function(x, y) {
  if (is.numeric(x) && is.numeric(y)) {
    x <- as.double(x)
    y <- as.double(y)
  }
  identical(x, y)
}

## Each thing that reads variables of a data object, by the name its column has
## in the rows: 'text', it as a person would write it; 'reads', the variables;
## 'kind', which of the fit's parts it is.
atPieces <- function(data, forests, trials.response) {
  pieces <- list()
  terms <- predictorAttr(data, "terms")
  if (!is.null(terms)) {
    names <- modelFrameNames(terms)
    kinds <- rep("predictor", length(names))
    kinds[attr(terms, "offset")] <- "offset"
    reads <- columnsByVariable(terms)
    pieces <- lapply(seq_along(names), function(i) {
      list(
        text = names[i],
        reads = setdiff(reads[[i]], attr(terms, "needs")$held),
        kind = kinds[i]
      )
    })
    names(pieces) <- names
  }
  argument <- function(name) {
    record <- dataWritten(data, name)
    if (is.null(record) || isTRUE(record$matrix)) {
      return(NULL)
    }
    list(list(
      text = record$text,
      reads = setdiff(record$needs$columns[[1L]], record$needs$held),
      kind = paste0("(", name, ")")
    ))
  }
  pieces <- c(
    pieces,
    "(offset)" = argument("offset"),
    "(weights)" = argument("weights")
  )
  for (index in seq_along(forests)) {
    term <- forests[[index]]@basis.term
    if (!is.null(term$terms)) {
      pieces[[paste0("(basis ", index, ")")]] <- list(
        text = term$label,
        reads = basisRowVariables(term),
        kind = "basis"
      )
    }
  }
  if (!is.null(trials.response)) {
    pieces[["(trials)"]] <- list(
      text = deparse1(trials.response[[2L]]),
      reads = all.vars(trials.response),
      kind = "trials"
    )
  }
  pieces
}

## Which of the things that read variables read one that is set.
touchedPieces <- function(pieces, settings) {
  set <- names(settings$slots)
  vapply(pieces, function(piece) any(piece$reads %in% set), NA)
}

isTouched <- function(base, settings, name) {
  isTRUE(touchedPieces(base$pieces, settings)[name])
}

## The rows given in at(data = ), 'at', as a base: what a fit's own rows say of
## the variables, and the rows' own columns and names.
atBaseOfRows <- function(at, own) {
  rows <- asNumericPredictors(newRows(at$data, "data"))
  base <- list2env(as.list(own), parent = emptyenv())
  base$fitted <- own
  base$own <- FALSE
  base$matrix <- base$recover <- NULL
  base$columns <- base$computed <- list()
  # what the fit reads is read of the rows, or not at all
  base$others <- setdiff(
    own$uses,
    if (is.data.frame(rows)) names(rows) else colnames(rows)
  )
  if (is.data.frame(rows)) {
    lacking <- setdiff(
      intersect(names(own$columns), own$uses),
      c(names(rows), names(at$exprs))
    )
    if (is.null(own$matrix) && length(lacking) > 0L) {
      stop(
        "'data' in at() has no column '",
        lacking[1L],
        "', which ",
        own$what,
        " needs",
        call. = FALSE
      )
    }
    base$names <- observationRowNames(rows)
    base$n <- nrow(rows)
    base$columns <- unclass(rows)
    attributes(base$columns) <- list(names = names(rows))
    return(base)
  }
  if (length(own$tables) > 0L) {
    stop(
      "'data' in at() is a matrix or a vector, and ",
      own$what,
      " has '",
      names(own$tables)[1L],
      "', whose values are labels; give a data frame",
      call. = FALSE
    )
  }
  if (is.null(dim(rows))) {
    rows <- matrix(rows, 1L, dimnames = list(NULL, names(rows)))
  }
  base$names <- rownames(rows)
  base$n <- nrow(rows)
  base$matrix <- rows
  base
}

## The base with the rows at 'index' of it.
atBaseCut <- function(base, index) {
  cut <- list2env(as.list(base), parent = emptyenv())
  cut$n <- length(index)
  cut$names <- base$names[index]
  cut$rows <- if (is.null(base$rows)) index else base$rows[index]
  cut$columns <- lapply(base$columns, stackColumn, index)
  cut$computed <- lapply(base$computed, stackColumn, index)
  cut$recover <- function(name) {
    value <- lookForAtColumn(base, name)
    if (!is.null(value)) rowsOf(value, index)
  }
  cut
}

atBaseNames <- function(base) {
  if (is.null(base$matrix)) names(base$columns) else colnames(base$matrix)
}

## A variable's value for each base row, written out.
atBaseColumn <- function(base, name) {
  if (!is.null(base$matrix)) {
    if (name %in% colnames(base$matrix)) {
      return(as.vector(base$matrix[, name]))
    }
  } else if (name %in% names(base$columns)) {
    return(denseColumn(base$columns[[name]]))
  }
  recoverAtColumns(base, name)[[name]]
}

## The value of a variable that the base rows do not hold, or NULL.
lookForAtColumn <- function(base, name) {
  if (!is.null(base$recover)) base$recover(name)
}

## The values, by name, of those of the variables 'names' that the base rows do
## not hold; stops where they are not to be had.
recoverAtColumns <- function(base, names) {
  names <- setdiff(names, atBaseNames(base))
  values <- lapply(setNames(nm = names), lookForAtColumn, base = base)
  for (name in names[vapply(values, is.null, NA)]) {
    reads <- function(piece) name %in% piece$reads
    pieces <- unname(Filter(reads, base$pieces))
    computed <- vapply(pieces, `[[`, "", "text")
    if (!base$own) {
      stop(
        "'data' in at() has no column '",
        name,
        "', which at() reads",
        call. = FALSE
      )
    }
    stop(
      base$by,
      " needs the values of '",
      name,
      "', which ",
      base$what,
      if (length(computed) > 0L) {
        paste0(" holds only in '", computed[1L], "'")
      } else {
        " does not hold"
      },
      if (!is.null(base$instead)) {
        base$instead
      } else if (base$what != "this sampler") {
        "; give the rows as at(..., data = )"
      } else {
        paste0(
          "; add '",
          name,
          "' to the formula as a term of its own, or give the rows as ",
          "at(..., data = )"
        )
      },
      call. = FALSE
    )
  }
  values
}

## The base rows' values of some variables, as a data frame.
atBaseFrame <- function(base, names) {
  names <- unique(names)
  columns <- lapply(names, atBaseColumn, base = base)
  names(columns) <- names
  structure(
    columns,
    class = "data.frame",
    row.names = .set_row_names(base$n)
  )
}

## A variable's column in the base rows, for its kind; NULL where there is none
## or it is not to be had.
atColumnLike <- function(base, name) {
  if (!is.null(base$matrix)) {
    NULL
  } else if (name %in% names(base$columns)) {
    base$columns[[name]]
  } else {
    lookForAtColumn(base, name)
  }
}

## The labels a variable may take, NULL where it has none: those of the training
## rows where they are to be had, and otherwise those of the rows given.
atLevels <- function(base, name) {
  levels <- base$tables[[name]]
  if (is.null(levels) && name %not_in% base$numeric) {
    if (!base$own) {
      levels <- columnLevels(atColumnLike(base$fitted, name))
    }
    if (is.null(levels)) {
      levels <- columnLevels(atColumnLike(base, name))
    }
  }
  levels
}

## --- the settings ------------------------------------------------------------

## The settings an at() object gives on its base rows:
##  slots   for each variable set, in order, the values it takes: each one value
##          or one for each base row
##  table   which slot each setting takes, one row a setting and one column a
##          variable
##  labels  the settings' labels
##  reads   the variables each expression reads of the rows
##  lists   for each variable set by a list, the labels of its slots
## An expression that reads no variable set before it is evaluated once,
## whatever the settings are; one that does, once for each of their values that
## it reads. Expressions that read nothing 'changed' keep the slots of 'last', a
## value of this function's for the same object.
evaluateAt <- function(x, base, last = NULL, changed = NULL) {
  refuseAtNames(x, base)
  names <- names(x$exprs)
  slots <- lists <- reads <- setNames(vector("list", length(names)), names)
  table <- matrix(0L, 1L, 0L)
  for (j in seq_along(names)) {
    before <- names[seq_len(j - 1L)]
    read <- atNamesRead(x$exprs[[j]])
    known <- c(atBaseNames(base), base$others, before)
    read <- if (read$any) known else intersect(read$variables, known)
    earlier <- which(before %in% read)
    # the settings before it that it tells apart, and which each setting is
    of <- rowKeys(table[, earlier, drop = FALSE])
    first <- which(!duplicated(of))
    of <- match(of, of[first])
    if (is.null(last) || any(read %in% changed)) {
      changed <- c(changed, names[j])
      keys <- table[first, earlier, drop = FALSE]
      own <- evaluateAtOne(x, j, base, slots, lists, earlier, keys)
      slots[[j]] <- own$slots
      lists[j] <- list(own$labels)
    } else {
      slots[[j]] <- last$slots[[j]]
      lists[j] <- last$lists[j]
    }
    reads[j] <- list(setdiff(read, before))
    # the earlier settings run fastest
    V <- nrow(table)
    count <- length(slots[[j]]) %/% length(first)
    table <- cbind(
      table[rep(seq_len(V), count), , drop = FALSE],
      rep(count * (of - 1L), count) + rep(seq_len(count), each = V)
    )
  }
  dimnames(table) <- list(NULL, names)
  list(
    slots = slots,
    table = table,
    labels = atSettingLabels(x, table, lists),
    reads = reads,
    lists = lists
  )
}

## The expression at place 'j' evaluated under each row of 'keys', the slots
## taken by the variables at the places 'earlier' that it reads: its 'slots',
## those of the first row first, and their 'labels' where it gives lists.
evaluateAtOne <- function(x, j, base, slots, lists, earlier, keys) {
  name <- names(x$exprs)[j]
  values <- lapply(seq_len(nrow(keys)), function(k) {
    set <- lapply(seq_along(earlier), function(i) {
      atWhole(slots[[earlier[i]]][[keys[k, i]]], base$n)
    })
    names(set) <- names(slots)[earlier]
    value <- eval(x$exprs[[j]], atMask(base, set, x$kept[[j]]))
    refuseAt(value, "at() cannot hold another at(); it is in '", name, "'")
    value
  })
  isList <- vapply(values, function(v) is.list(v) && !is.data.frame(v), NA)
  counts <- ifelse(isList, lengths(values), NA)
  if (length(unique(counts)) > 1L) {
    stop(
      "'",
      name,
      "' in at() must give as many settings at each value of ",
      quotedNameList(names(slots)[earlier]),
      call. = FALSE
    )
  }
  if (!isList[1L]) {
    return(list(slots = lapply(values, conformAtValue, name, base)))
  }
  if (counts[1L] == 0L) {
    stop("'", name, "' in at() is an empty list", call. = FALSE)
  }
  labels <- lapply(values, atLabels, x$exprs[[j]], name)
  values <- unname(do.call(c, values))
  list(
    slots = lapply(values, conformAtValue, name, base),
    labels = unlist(labels)
  )
}

settingCount <- function(n) paste(n, if (n == 1L) "setting" else "settings")

rowKeys <- function(table) {
  if (ncol(table) == 0L) {
    return(rep("", nrow(table)))
  }
  do.call(paste, lapply(seq_len(ncol(table)), function(j) table[, j]))
}

## One value for each row.
atWhole <- function(value, n) {
  if (NROW(value) == n) value else rowsOf(value, rep_len(1L, n))
}

## The variables one expression of at() can read, for the values set before it
## in 'set': the base rows' own unless one was set, over what the names stood
## for where it was written.
atMask <- function(base, set, kept) {
  outside <- list2env(kept$values, parent = baseenv())
  for (name in names(kept$functions)) {
    assign(name, eval(kept$functions[[name]], baseenv()), envir = outside)
  }
  for (name in kept$absent) {
    makeActiveBinding(name, atAbsent(name), outside)
  }
  mask <- new.env(parent = outside)
  for (name in setdiff(c(atBaseNames(base), base$others), c(names(set), ""))) {
    # an error only when read
    eval(substitute(
      delayedAssign(name, atBaseColumn(base, name), assign.env = mask),
      list(name = name)
    ))
  }
  list2env(set, envir = mask)
}

## What an absent name is bound to: an error when read.
atAbsent <- function(name) {
  force(name)
  function(value) {
    stop(
      "'",
      name,
      "' did not exist when at() was written, and the rows have no column '",
      name,
      "'",
      call. = FALSE
    )
  }
}

## Stops for a variable that at() cannot set.
refuseAtNames <- function(x, base) {
  for (name in names(x$exprs)) {
    why <- base$refused[[name]]
    if (!is.null(why)) {
      stop("at() cannot set '", name, "', ", why, call. = FALSE)
    }
    if (name %not_in% base$uses) {
      stop(
        "at() sets '",
        name,
        "', which ",
        base$what,
        " does not use",
        if (length(base$uses) == 0L) {
          ": its predictors have no names"
        },
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## The labels of one list of settings: the names of its elements, and for one
## with none its value, or its expression where it has a value for each row.
atLabels <- function(values, expr, name) {
  labels <- names(values)
  if (is.null(labels)) {
    labels <- rep("", length(values))
  }
  labels[is.na(labels)] <- ""
  written <- if (is.call(expr) && identical(expr[[1L]], quote(list))) {
    as.list(expr)[-1L]
  }
  if (length(written) != length(values)) {
    written <- NULL
  }
  for (i in which(labels == "")) {
    value <- values[[i]]
    labels[i] <- if (is.atomic(value) && length(value) == 1L) {
      as.character(if (is.factor(value)) as.character(value) else value)
    } else if (!is.null(written)) {
      atText(written[[i]])
    } else {
      as.character(i)
    }
  }
  labels[is.na(labels)] <- "NA"
  repeated <- labels[duplicated(labels)]
  if (length(repeated) > 0L) {
    stop(
      "the settings of '",
      name,
      "' repeat the label \"",
      repeated[1L],
      "\"; give them different names, as in ",
      name,
      " = list(a = , b = )",
      call. = FALSE
    )
  }
  labels
}

atSettingLabels <- function(x, table, lists) {
  listed <- which(!vapply(lists, is.null, NA))
  if (length(listed) == 0L) {
    texts <- paste(names(x$exprs), "=", vapply(x$exprs, atText, ""))
    return(paste(texts, collapse = ", "))
  }
  labels <- lapply(listed, function(j) lists[[j]][table[, j]])
  if (length(listed) > 1L) {
    labels <- Map(paste, names(x$exprs)[listed], "=", labels)
  }
  do.call(paste, c(unname(labels), sep = ", "))
}

## A value of at() in the kind the rows' own column is of, one value or one for
## each base row: a factor's by label, and a number for a number.
conformAtValue <- function(value, name, base) {
  if (is.function(value) || is.null(value) || is.language(value)) {
    stop(
      "'",
      name,
      "' in at() is ",
      if (is.null(value)) "NULL" else paste("a", class(value)[1L]),
      ", not a value for the rows",
      call. = FALSE
    )
  }
  value <- rowValues(value, base$n)
  size <- NROW(value)
  if (is.list(value) || size %not_in% c(1L, base$n)) {
    stop(
      "'",
      name,
      "' in at() has ",
      size,
      " values; give one, or one for each of the ",
      base$n,
      " rows",
      if (is.null(dim(value)) && size > 1L) {
        paste0(
          ", or a list to try each on every row, ",
          name,
          " = as.list(...)"
        )
      },
      call. = FALSE
    )
  }
  isLabels <- is.factor(value) || is.character(value)
  if (isLabels && name %in% base$numeric) {
    stop(labelsForNumberMessage(name, "at()"), call. = FALSE)
  }
  # one that the rows hold only by what is computed of it is looked for only
  # where its labels are needed
  table <- if (isLabels) atLevels(base, name) else base$tables[[name]]
  if (is.null(table)) {
    if (is.factor(value)) {
      value <- as.character(value)
    } else if (is.null(dim(value))) {
      names(value) <- NULL
    }
    return(value)
  }
  if (is.logical(value) && !all(is.na(value)) && "TRUE" %in% table) {
    value <- as.character(value)
    isLabels <- TRUE
  }
  if (!isLabels && !all(is.na(value))) {
    stop(numbersForFactorMessage(name, "at()"), call. = FALSE)
  }
  value <- as.character(value)
  unseen <- unique(value[!is.na(value) & value %not_in% table])
  if (length(unseen) > 0L) {
    stop(
      "at() sets '",
      name,
      "' to ",
      quotedLevelList(unseen),
      ", which is not one of its levels: ",
      quotedLevelList(table),
      call. = FALSE
    )
  }
  value
}

## --- the stacked rows --------------------------------------------------------

## The stacked rows, those a user would write by hand, as a list of class
## "dbartsAtRows":
##  rows      the rows, a data frame or a matrix
##  computed  the columns among them that stand as the fit has them, read by the
##            names model.frame() gives them (readTermColumns)
## and, for a reader of new rows (atOwn), what the base rows bring that no
## setting changes: 'offset', 'weights' and 'trials', each as list(value).
## 'read' names variables to put in whether or not the fit reads them.
stackAtRows <- function(base, settings, read = character()) {
  set <- names(settings$slots)
  index <- atStackIndex(base, settings)
  if (!is.null(base$matrix)) {
    rows <- base$matrix[index, , drop = FALSE]
    for (name in intersect(set, colnames(rows))) {
      rows[, name] <- stackAtColumn(base, settings, name)
    }
    rownames(rows) <- NULL
    return(structure(list(rows = rows), class = "dbartsAtRows"))
  }
  # what is computed of a variable set is computed again, of its variables
  again <- touchedPieces(base$pieces, settings)
  needed <- unlist(lapply(base$pieces[again], `[[`, "reads"))
  needed <- c(needed, read, if (base$own && any(again)) base$unread)
  needed <- setdiff(needed, c(set, names(base$columns)))
  columns <- c(base$columns, if (base$own) recoverAtColumns(base, needed))
  rows <- lapply(columns[setdiff(names(columns), set)], stackColumn, index)
  rows[set] <- lapply(set, stackAtColumn, base = base, settings = settings)
  # in the fit's order, which the rows of a data frame are read by
  rows <- rows[unique(c(intersect(names(columns), names(rows)), names(rows)))]
  kept <- setdiff(names(base$computed), names(base$pieces)[again])
  computed <- setdiff(kept, names(rows))
  rows[computed] <- lapply(base$computed[computed], stackColumn, index)
  attributes(rows) <- list(
    names = names(rows),
    class = "data.frame",
    row.names = .set_row_names(length(index))
  )
  structure(list(rows = rows, computed = computed), class = "dbartsAtRows")
}

atStackIndex <- function(base, settings) {
  rep(seq_len(base$n), nrow(settings$table))
}

stackColumn <- function(column, index) {
  if (isSparseDataFrameColumn(column)) {
    subsetSparseColumn(column, index)
  } else {
    rowsOf(column, index)
  }
}

## A variable at every setting, stacked, in the kind of the rows' own column.
stackAtColumn <- function(base, settings, name) {
  slots <- settings$slots[[name]][settings$table[, name]]
  whole <- lapply(slots, atWhole, base$n)
  like <- if (name %in% names(base$columns) || is.character(whole[[1L]])) {
    atColumnLike(base, name)
  }
  if (length(dim(whole[[1L]])) == 2L) {
    value <- do.call(rbind, whole)
    dimnames(value) <- if (is.matrix(like)) list(NULL, colnames(like))
    return(value)
  }
  value <- do.call(c, whole)
  if (is.factor(like) || methods::is(like, "sparseFactor")) {
    # rows given apart may declare fewer levels than the fit had
    factor(value, atLevels(base, name), ordered = is.ordered(like))
  } else if (is.logical(like) && is.character(value)) {
    as.logical(value)
  } else if (is.matrix(like)) {
    matrix(value, ncol = 1L, dimnames = list(NULL, colnames(like)))
  } else {
    value
  }
}

## What at() brought with rows for a reader of new rows, NULL for rows that a
## user gave; newRows() gives the rows themselves.
atOwn <- function(rows) if (inherits(rows, "dbartsAtRows")) unclass(rows)

## An argument that has a value for each row, as at() takes it beside the
## settings: one value for each base row stands in every setting. Where a matrix
## has no meaning of its own, 'grid', one with a row for each base row and a
## column for each setting holds every value. 'n' and 'V' count the two.
atPerRow <- function(value, n, V, grid = FALSE) {
  if (is.null(value) || is.function(value)) {
    return(value)
  }
  if (is.list(value) && !is.data.frame(value)) {
    value[] <- lapply(value, atPerRow, n, V, grid)
    return(value)
  }
  if (grid && identical(dim(value), c(n, V))) {
    return(as.vector(as.matrix(value)))
  }
  value <- rowValues(value, n)
  if (NROW(value) == n && n > 1L) {
    rowsOf(value, rep(seq_len(n), V))
  } else {
    value
  }
}

## The offset of the stacked rows of a data object's own rows, NULL for none:
## 'total', which is the object's rows' own, at the base rows, and the 'change'
## of it that the settings make (atOffsetChange). A sampler may have been given
## another offset since its formula was read, and keeps the difference.
atOwnOffset <- function(total, base, settings, change) {
  if (length(total) > 1L) {
    total <- if (is.null(base$rows)) {
      total[seq_len(base$n)]
    } else {
      total[base$rows]
    }
  }
  atFollowedOffset(total, change, base$n * length(settings$labels))
}

## The offset of 'n' stacked rows of which the base rows' is 'offset' and
## 'change' what the settings add to it; NULL is none of either.
atFollowedOffset <- function(offset, change, n) {
  if (length(offset) == 0L) {
    return(change)
  }
  offset <- rep_len(as.double(offset), n)
  if (is.null(change)) offset else offset + change
}

## What the settings add to the offset of the base rows at each stacked row, of
## which 'rows' are the values: the difference that they make to the 'offset'
## argument and the formula's offset() terms, each where it reads a variable
## set. NULL where neither does. 'pieces' are the object's, which a hurdle fit's
## two parts have each their own of.
atOffsetChange <- function(data, base, settings, rows, pieces = base$pieces) {
  kinds <- vapply(pieces, `[[`, "", "kind")
  again <- touchedPieces(pieces, settings) & kinds %in% c("offset", "(offset)")
  if (!any(again)) {
    return(NULL)
  }
  argument <- if ("(offset)" %in% kinds[again]) dataWritten(data, "offset")
  shares <- function(rows) {
    share <- evaluateOffsetArgument(argument, rows)
    if (isFALSE(share)) {
      refuseOffsetElsewhere(argument, "at()", "give an 'offset' for them")
    }
    terms <- if ("offset" %in% kinds[again]) {
      formulaTermOffset(dataPredictors(data), rows, "newdata")
    }
    addOffsetShares(share, terms, "offset", "newdata")
  }
  reads <- c(
    unlist(lapply(pieces[again], `[[`, "reads")),
    if ("offset" %in% kinds[again]) {
      unlist(lapply(pieces[kinds == "offset"], `[[`, "reads"))
    }
  )
  before <- rep_len(as.double(shares(atBaseFrame(base, reads))), base$n)
  shares(rows) - before[atStackIndex(base, settings)]
}

## Weights of the stacked rows of a data object's own rows, whose own are
## 'weights': NULL where they are made of a variable that is set, for a reader
## of new rows to make of the rows.
atOwnWeights <- function(weights, base, settings) {
  if (is.null(weights) || isTouched(base, settings, "(weights)")) {
    return(NULL)
  }
  if (length(weights) > 1L && !is.null(base$rows)) {
    weights <- weights[base$rows]
  }
  rep_len(as.double(weights), base$n)[atStackIndex(base, settings)]
}

## --- the settings of a result ------------------------------------------------

## A result for stacked rows with the rows' margin parted into the base rows and
## the settings, which go last, or where not 'last' right after the rows. The
## rows' margin is the first, or the one 'trailing' places before the last. 'at'
## has the base rows' 'names' and the settings' 'labels', and its 'periods', the
## slowest of the rows' margin, stay in the rows. An "s" attribute is laid out as
## the value is.
atSettingsMargin <- function(x, at, first = FALSE, trailing = 0L, last = TRUE) {
  s <- attr(x, "s")
  d <- if (is.null(dim(x))) length(x) else dim(x)
  dn <- if (is.null(dimnames(x))) vector("list", length(d)) else dimnames(x)
  margin <- if (first) 1L else length(d) - trailing
  before <- seq_len(margin - 1L)
  after <- seq_len(length(d) - margin) + margin
  V <- length(at$labels)
  K <- max(1L, at$periods)
  # the rows, the settings and the periods, then the settings where they go
  d <- c(d[before], d[margin] / (V * K), V, K, d[after])
  rows <- c(margin, margin + 2L)
  order <- if (last) {
    c(before, rows, after + 2L, margin + 1L)
  } else {
    c(before, rows, margin + 1L, after + 2L)
  }
  names(x) <- NULL
  x <- permuteMargins(x, d, order)
  dn <- c(dn[before], list(atRowNames(at)), dn[after])
  if (last) {
    dim(x) <- c(d[before], prod(d[rows]), d[after + 2L], V)
    dimnames(x) <- c(dn, list(at$labels))
  } else {
    dim(x) <- c(d[before], prod(d[rows]), V, d[after + 2L])
    dimnames(x) <- append(dn, list(at$labels), margin)
  }
  if (!is.null(s)) {
    attr(x, "s") <- atSettingsMargin(s, at, first, trailing, last)
  }
  x
}

## atSettingsMargin undone, for settings that are last: the stacked rows in the
## place of the base rows, and no margin for the settings.
atStackedMargin <- function(x, at, first = FALSE, trailing = 0L) {
  d <- dim(x)
  dn <- dimnames(x)
  margin <- if (first) 1L else length(d) - 1L - trailing
  before <- seq_len(margin - 1L)
  after <- seq_len(length(d) - 1L - margin) + margin
  V <- d[length(d)]
  K <- max(1L, at$periods)
  x <- permuteMargins(
    x,
    c(d[before], d[margin] / K, K, d[after], V),
    c(before, margin, length(d) + 1L, margin + 1L, after + 1L)
  )
  if (length(d) == 2L) {
    return(as.vector(x))
  }
  dim(x) <- c(d[before], d[margin] * V, d[after])
  dn <- c(dn[before], list(NULL), dn[after])
  if (!all(vapply(dn, is.null, NA))) {
    dimnames(x) <- dn
  }
  x
}

## The values of 'x', laid out by the margins 'd', with those in 'order', and
## moved only where that moves one.
permuteMargins <- function(x, d, order) {
  dim(x) <- d
  if (is.unsorted(order[d[order] > 1L])) aperm(x, order) else x
}

## The names of the rows of a result whose settings have a margin of their own.
atRowNames <- function(at) {
  if (is.null(at$periods) || is.null(at$names)) {
    at$names
  } else {
    make.unique(rep(as.character(at$names), times = at$periods))
  }
}

## --- predict of a fit --------------------------------------------------------

## The arguments that a method was given, in its 'frame', as it has read them.
methodArguments <- function(method, frame) {
  arguments <- mget(setdiff(names(formals(method)), "..."), envir = frame)
  arguments[!vapply(arguments, isEmpty, NA)]
}

## The arguments of a fit's predict with the rows of 'settings', and for the
## fit's own rows what goes beside them. An offset, weights, bases or groups
## among 'arguments' have a value for each base row.
atRowArguments <- function(arguments, base, settings, env) {
  object <- arguments$object
  type <- arguments$type
  V <- length(settings$labels)
  perRow <- c("offset", "weights", "bases", "group.by")
  for (name in intersect(perRow, names(arguments))) {
    # an offset of a column for each category is no grid
    grid <- name == "weights" ||
      name == "offset" && !inherits(object, "bartMultinomial")
    value <- atPerRow(arguments[[name]], base$n, V, grid)
    arguments[name] <- list(value)
  }
  offsets <- if (base$own && type != "forest") atFitOffsets(object, base)
  rows <- stackAtRows(
    base,
    settings,
    if (!is.null(arguments$offset)) offsets$reads
  )
  if (base$own) {
    category <- dataCategoryOffset(atSampler(atParts(object)[[1L]])$data)
    if (!is.null(category)) {
      if (is.null(arguments$offset)) {
        index <- atStackIndex(base, settings)
        arguments$offset <- category[index, , drop = FALSE]
      }
    } else if (type != "forest") {
      rows$offset <- offsets$at(settings, rows$rows, arguments$offset)
      arguments["offset"] <- list(NULL)
    }
    if (type == "ppd" && is.null(arguments$weights)) {
      rows[c("weights", "trials")] <- atFitWeights(object, base, settings)
    }
    if (fitIsCoupled(object) && type != "forest") {
      arguments$bases <- atForestBases(
        fitForests(object),
        base,
        settings,
        rows$rows,
        arguments$bases
      )
    }
  }
  if (inherits(object, "rbart") && is.null(arguments$group.by)) {
    arguments$group.by <- atGroups(object, base, settings, rows$rows, env)
  }
  arguments$newdata <- rows
  arguments
}

## predict for an at() object given as 'newdata', for 'method', the method of the
## fit's class, called from 'env': the method at the stacked rows, whose result
## gets the settings' margin. 'frame' is the method's own, which has its
## arguments as it read them.
predictAt <- function(method, frame, env) {
  arguments <- methodArguments(method, frame)
  object <- arguments$object
  type <- arguments$type
  trailing <- as.integer(
    type == "forest" ||
      inherits(object, c("bartMultinomial", "bartOrdinal")) &&
        categoryDrawsCount(object, type, arguments$weights)
  )
  base <- atBaseOfFit(object, type == "survival")
  if (!is.null(arguments$newdata$data)) {
    base <- atBaseOfRows(arguments$newdata, base)
  }
  settings <- evaluateAt(arguments$newdata, base)
  arguments <- atRowArguments(arguments, base, settings, env)
  result <- do.call(method, arguments, quote = TRUE)
  first <- !is.null(arguments$ci.level)
  at <- list(names = base$names, labels = settings$labels)
  d <- if (is.null(dim(result))) length(result) else dim(result)
  numRows <- if (first) d[1L] else d[length(d) - trailing]
  if (numRows != base$n * length(at$labels)) {
    refuseLeftOutRows()
  }
  atSettingsMargin(result, at, first, trailing)
}

## Stops where 'na.action' left rows out of a result for stacked rows.
refuseLeftOutRows <- function() {
  stop(
    "'na.action' leaves out rows with missing values, and those of at() are ",
    "kept for every setting; use na.action = na.pass",
    call. = FALSE
  )
}

## The fits that a fit is made of, one or a hurdle's two, the one with every row
## first.
atParts <- function(object) {
  if (inherits(object, "bartHurdle")) {
    object[c("zero", "positive")]
  } else {
    list(object)
  }
}

## The sampler of a fit, the first chain's of an rbart fit.
atSampler <- function(part) {
  if (is.list(part$fit)) part$fit[[1L]] else part$fit
}

## A fit's rows as the base of at(). A hurdle's two parts may read different
## variables: 'parts' has what each reads, and the pieces of the base are both's.
atBaseOfFit <- function(object, subjects) {
  bases <- lapply(atParts(object), function(part) {
    sampler <- atSampler(part)
    atBaseOfData(
      sampler$data,
      sampler$model@forests,
      object[["trials.response"]],
      subjects
    )
  })
  # the zero part has the rows
  base <- bases[[1L]]
  base$parts <- lapply(bases, `[[`, "pieces")
  for (other in bases[-1L]) {
    more <- other$pieces[!other$pieces %in% base$pieces]
    names(more) <- sprintf("positive %s", names(more))
    base$pieces <- c(base$pieces, more)
    base$uses <- union(base$uses, other$uses)
    base$unread <- setdiff(union(base$unread, other$unread), base$uses)
    base$refused <- base$refused[!names(base$refused) %in% base$uses]
    base$others <- union(base$others, setdiff(other$uses, atBaseNames(base)))
  }
  if (inherits(object, "rbart")) {
    base <- withAtGroups(base, object)
  }
  base
}

## How each part of a fit forms the offset of stacked rows of the fit's own:
## 'reads', the variables of the offset() terms that a given offset is added to
## alone, and 'at', a function of the settings, their rows and the offset given,
## a hurdle's as its predict takes it, that has the offset as list(value), for a
## hurdle a list of the two parts'. As at any new rows, one given is added to
## the fit's own, and stands in for an 'offset' argument that has values for the
## training rows alone.
atFitOffsets <- function(object, base) {
  parts <- atParts(object)
  isHurdle <- length(parts) > 1L
  data <- lapply(parts, function(part) atSampler(part)$data)
  standsIn <- vapply(
    data,
    function(d) {
      needs <- dataWritten(d, "offset")$needs
      length(needs$held) + length(needs$outside) > 0L
    },
    NA
  )
  reads <- lapply(base$parts[standsIn], function(pieces) {
    lapply(pieces, function(p) if (p$kind == "offset") p$reads)
  })
  at <- function(settings, rows, given) {
    given <- if (isHurdle) splitHurdleOffset(given) else list(given)
    own <- lapply(seq_along(parts), function(k) {
      offset <- valuePerRow(given[[k]], "offset", nrow(rows))
      if (!is.null(offset) && standsIn[k]) {
        x <- dataPredictors(data[[k]])
        return(addFormulaTermOffset(x, rows, offset, "offset", "newdata"))
      }
      total <- atPartOffset(parts[[k]], names(parts)[k])
      pieces <- base$parts[[k]]
      change <- atOffsetChange(data[[k]], base, settings, rows, pieces)
      own <- atOwnOffset(total, base, settings, change)
      addOffsetShares(own, offset, "offset", "newdata")
    })
    if (isHurdle) list(setNames(own, names(parts))) else own
  }
  list(reads = unlist(reads), at = at)
}

## A part's offset at the fit's rows. A hurdle's positive part has the training
## rows, which are not all its own, at the head of its test rows.
atPartOffset <- function(part, name = NULL) {
  if (identical(name, "positive")) {
    part[["offset.test"]]
  } else {
    dataOffset(atSampler(part)$data)
  }
}

## The weights and the trials that predictive draws at stacked rows of a fit's
## own read, each as list(value), or NULL where they are to be read of the rows.
atFitWeights <- function(object, base, settings) {
  trials <- if (!is.null(object[["trials.response"]])) {
    as.double(rowSums(object[["y"]]))
  }
  weights <- if (is.null(trials) || !is.null(fitWeightsArgument(object))) {
    fitRowWeights(object)
  }
  weights <- atOwnWeights(weights, base, settings)
  if (isTouched(base, settings, "(trials)")) {
    trials <- NULL
  }
  list(
    weights = if (!is.null(weights)) list(weights),
    trials = if (!is.null(trials)) list(trials[atStackIndex(base, settings)])
  )
}

fitRowWeights <- function(object) {
  part <- atParts(object)[[1L]]
  if (is.null(part[["weights"]])) {
    dataWeights(atSampler(part)$data)
  } else {
    part[["weights"]]
  }
}

## The variables of its rows that a basis written as code reads.
basisRowVariables <- function(term) {
  terms <- basisTerms(term)
  setdiff(columnsRead(terms), attr(terms, "needs")$held)
}

## The bases of 'forests' (fitForests) at the stacked rows: those of 'given', and
## of each other forest its own at the base rows, or, where it reads a variable
## set, made again. Of the base rows it takes their number 'n' and which of the
## training rows they are, 'rows'. 'asCreated' says that every basis is the one
## its forest was created with, which was written as code if it reads a variable
## of the rows.
atForestBases <- function(
  forests,
  base,
  settings,
  rows,
  given = NULL,
  asCreated = TRUE
) {
  given <- placeBases(given, forests)
  index <- atStackIndex(base, settings)
  lapply(seq_along(given), function(k) {
    stored <- forests$stored[[k]]
    if (!is.null(given[[k]]) || is.null(stored)) {
      return(given[[k]])
    }
    term <- forests$terms[[k]]
    isWritten <- !is.null(term$terms)
    if (isWritten && any(basisRowVariables(term) %in% names(settings$slots))) {
      rows <- withTermValues(rows, term, settings, index)
      return(basisAsStored(term, rows, k, stored))
    }
    if (!asCreated && !isWritten) {
      stop(
        "the basis of ",
        forestName(k, forests$labels),
        " was given as values, so nothing says what at() changes in it; give ",
        "it at these rows with 'bases', one value for each training row or one ",
        "for each row and setting",
        call. = FALSE
      )
    }
    if (!is.null(base$rows)) {
      stored <- cutBasisRows(stored, base$rows)
    }
    cutBasisRows(stored, index)
  })
}

## The stacked rows with the values that a basis given to a live sampler read of
## variables outside its data, which can have been others under the same names
## when the sampler was made.
withTermValues <- function(rows, term, settings, index) {
  values <- term$training
  values <- values[!names(values) %in% names(settings$slots)]
  values <- values[vapply(values, NROW, 0L) == max(index)]
  if (length(values) > 0L) {
    if (!is.data.frame(rows)) {
      rows <- readColumns(rows, colnames(rows))
    }
    rows[names(values)] <- lapply(values, stackColumn, index)
  }
  rows
}

## A forest's basis made at other rows, in the form of 'stored', the fit's.
basisAsStored <- function(term, rows, index, stored) {
  value <- replayForestBasis(term, rows, index)
  if (forestBasisKind(stored) == "levels") {
    labels <- levels(stored)
    value <- factor(labels[drop(value %*% seq_along(labels))], labels)
  }
  value
}

## The base of an rbart fit's rows with the variable its rows are grouped by,
## which at() may set too, to a group that the fit has not seen among others.
withAtGroups <- function(base, object) {
  expr <- object$call[["group.by"]]
  if (is.null(expr)) {
    return(base)
  }
  reads <- expressionDataNames(expr)
  base$pieces[["(group.by)"]] <- list(
    text = deparse1(expr),
    reads = reads,
    kind = "group"
  )
  base$uses <- union(base$uses, reads)
  base$refused <- base$refused[!names(base$refused) %in% reads]
  if (is.symbol(expr) && reads %not_in% atBaseNames(base)) {
    recover <- base$recover
    base$recover <- function(name) {
      if (name == reads) as.character(object$group.by) else recover(name)
    }
  }
  base
}

## The groups of the stacked rows of an rbart fit: the base rows' own, or read
## of the rows alone, never of a variable of the caller's with a column's name.
atGroups <- function(object, base, settings, rows, env) {
  if (base$own && !isTouched(base, settings, "(group.by)")) {
    return(rep(object$group.by, nrow(settings$table)))
  }
  expr <- object$call[["group.by"]]
  if (is.symbol(expr) && as.character(expr) %in% names(settings$slots)) {
    return(stackAtColumn(base, settings, as.character(expr)))
  }
  rows <- as.data.frame(rows)
  value <- if (all(expressionDataNames(expr) %in% names(rows))) {
    tryCatch(eval(expr, rows, env), error = function(e) NULL)
  }
  if (is.null(value) || length(value) != nrow(rows)) {
    stop(
      "the rows of at() have no groups; give 'group.by', one for each row",
      call. = FALSE
    )
  }
  value
}
