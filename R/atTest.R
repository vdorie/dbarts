## The test rows a data object or a sampler holds as an at() object: rows like any
## other, and beside them a record of what they are, by which a sampler makes
## them again when its training rows change and a fit gives its results a margin
## for the settings.

## The record, a list in the data object's slot 'test.at':
##  at        the at() object
##  n, names  the base rows' number and names
##  labels    the settings' labels
##  settings  evaluateAt()'s value, whose expressions are not evaluated again
##            until a variable they read changes
##  found     the values of the variables that the settings needed and the data do
##            not hold, at the base rows
##  follows   whether the base rows are the training rows, and not at()'s own
##  offset    whether the rows' offset is the base rows' own, and not one given
##  periods   the number of periods a hazard fit's test rows repeat over, NULL
##            on any other
##  weights, trials, group.by  the rows' weights, trials and groups, where the
##            data object has no slot for them
dataAt <- function(data) recordedSlot(data, "test.at")

## The data with the test rows 'x.test' and the record of the at() object they
## come from.
putAtRows <- function(data, x.test, record) {
  putSlot(putSlot(data, "x.test", x.test), "test.at", record)
}

## An at() object as test rows of 'data', a data object that holds a frame: the
## one place that makes the rows with all that goes beside them. 'base' is the
## data's rows (atBaseOfData), and 'read' names variables that the rows are to
## have whether or not the fit reads them. A list of
##  base, settings  the rows changed, at()'s own if it has any, and
##                  evaluateAt()'s value, of which 'last' is an earlier one and
##                  'changed' the variables that have changed since
##  rows      the stacked rows (stackAtRows)
##  offset    theirs: 'offset.test', in a list, as atPerRow() takes it, or where
##            that is NULL the training rows' own; for a multinomial fit a
##            matrix, and NULL for none
##  weights   theirs, where 'weights' are the training rows' and 'family' says
##            what the fit takes as one
##  record    the record above
atTestSet <- function(
  at,
  data,
  base,
  offset.test = NULL,
  weights = NULL,
  read = character(),
  periods = NULL,
  last = NULL,
  changed = NULL,
  grid = TRUE,
  family = "gaussian"
) {
  # what is not formed again needs no variable
  unread <- c(
    if (!is.null(offset.test)) c("offset", "(offset)"),
    if (is.null(weights)) "(weights)"
  )
  kinds <- vapply(base$pieces, `[[`, "", "kind")
  base$pieces <- base$pieces[!kinds %in% unread]
  if (!is.null(at$data)) {
    base <- atBaseOfRows(at, base)
  }
  settings <- evaluateAt(at, base, last, changed)
  rows <- stackAtRows(base, settings, read)
  V <- length(settings$labels)
  total <- base$n * V * max(1L, periods)
  category <- dataCategoryOffset(data)
  offset <- if (!is.null(offset.test)) {
    atPerRow(offset.test[[1L]], base$n, V, grid)
  } else if (base$own && !is.null(category)) {
    category[atStackIndex(base, settings), , drop = FALSE]
  } else if (base$own) {
    own <- atOwnOffset(data, dataOffset(data), base, settings, rows$rows)
    if (length(own) > 0L) rep_len(as.double(own), total)
  }
  if (!is.null(weights)) {
    if (base$own) {
      weights <- atOwnWeights(weights, base, settings)
    }
    if (!base$own || is.null(weights)) {
      argument <- dataWritten(data, "weights")
      weights <- readRowWeights(argument, rows$rows, "test", family)
    }
    if (!is.null(weights)) {
      weights <- rep_len(as.double(weights), total)
    }
  }
  record <- list(
    at = at,
    n = base$n,
    names = base$names,
    labels = settings$labels,
    settings = settings,
    found = if (base$own) Filter(Negate(is.null), base$found),
    follows = base$own,
    offset = is.null(offset.test),
    periods = periods
  )
  namedList(base, settings, rows, offset, weights, record)
}

## An argument 'test' that is an at() object, or NULL: 'expr' as written in 'env'.
## at() is called as any function is and not over the columns of the data, whose
## names it would take for the caller's variables.
readAtTest <- function(expr, env) {
  if (isDotsReference(expr)) {
    written <- recoverForwardedArgument(expr, env)
    expr <- written$expr
    env <- written$env
  }
  value <- if (isAt(expr)) {
    expr
  } else if (is.symbol(expr) && !isEmpty(expr)) {
    get0(as.character(expr), envir = env)
  } else if (isHandedOn(expr) || callsAt(expr, env)) {
    eval(expr, env)
  }
  if (isAt(value)) value
}

callsAt <- function(expr, env) {
  is.call(expr) &&
    identical(tryCatch(eval(expr[[1L]], env), error = function(e) NULL), at)
}

## An at() object with what a door has read of the fit that the data object,
## given the response and the weights as values, cannot see: the 'weights'
## argument as written (weightsArgumentRecord), the response of counts as the
## formula wrote it, the data the formula was read in, for rbart_vi 'group', its
## groups as a fit has them (withAtGroups) and where to read them, and for a
## hurdle 'reads', the variables that its zero part's offset may read.
atWithFit <- function(
  at,
  weights = NULL,
  trials = NULL,
  source = NULL,
  group = NULL,
  reads = NULL
) {
  at$fit <- namedList(weights, trials, source, group, reads)
  at
}

## The test set (atTestSet) of an at() object given to dbartsData(), in the
## training rows it is making a data object of. 'parts' are the response, the
## predictors, the weights and the offset, 'kept' and 'written' what the object
## records beside them, 'offset.test' the argument as written in a list, NULL
## where it was left out, and 'source' the data as given. Those a fit to counts
## has are 'counts', of a response written as 'trials.response'.
resolveAtTest <- function(
  at,
  parts,
  kept,
  written,
  offset.test,
  counts,
  trials.response,
  family,
  source
) {
  refuseAtFunctions(at)
  fit <- at$fit
  at$fit <- NULL
  if (!is.null(fit$weights)) {
    written$weights <- fit$weights
  }
  if (!is.null(fit$trials)) {
    trials.response <- fit$trials
  }
  if (!is.null(fit$source)) {
    source <- fit$source
    if (is.data.frame(source)) {
      kept$frame.columns <- names(source)
    }
  }
  parts[c("x.test", "weights.test", "offset.test", "counts")] <- list(NULL)
  parts[c("offset.category", "offset.category.test")] <- list(NULL)
  # what there is to say of the training rows is said of the object itself
  data <- suppressWarnings(newValidated(
    "dbartsData",
    modelMatrices = parts,
    n.cuts = NA_integer_,
    sigma = NA_real_
  ))
  data@term.templates <- kept$term.templates
  data@rows <- kept$rows
  data@rows.total <- if (!is.null(kept$rows)) as.integer(kept$rows.total)
  data@frame.columns <- kept$frame.columns
  for (name in names(written)) {
    dataWritten(data, name) <- written[[name]]
  }
  data <- samplerFrameData(setDataRowNames(data, "train", kept$row.names))
  base <- atBaseOfData(
    data,
    trials.response = if (!is.null(counts)) trials.response,
    read = atSourceReader(source, data)
  )
  base$uses <- union(base$uses, fit$reads)
  read <- character()
  if (!is.null(offset.test)) {
    # read of the rows, to which the offset() terms are added
    isTerm <- vapply(base$pieces, `[[`, "", "kind") == "offset"
    read <- intersect(
      if (is.language(offset.test[[1L]])) all.vars(offset.test[[1L]]),
      c(atBaseNames(base), base$others)
    )
    read <- c(read, unlist(lapply(base$pieces[isTerm], `[[`, "reads")))
    offset.test <- list(NULL)
  }
  if (!is.null(fit$group)) {
    base <- withAtGroups(base, fit$group)
  }
  test <- atTestSet(
    at,
    data,
    base,
    offset.test,
    # a matrix brings no weights
    if (is.null(at$data) || !is.null(predictorAttr(data, "terms"))) {
      parts$weights
    },
    read,
    family = family
  )
  base <- test$base
  settings <- test$settings
  if (!is.null(fit$group)) {
    test$record$group.by <- atGroups(
      fit$group,
      base,
      settings,
      test$rows$rows,
      fit$group$env
    )
  }
  if (!is.null(counts) && !is.null(trials.response)) {
    test$record$trials <- if (
      base$own && !isTouched(base, settings, "(trials)")
    ) {
      as.double(rowSums(counts))[atStackIndex(base, settings)]
    } else {
      isBinomial <- family != "multinomial"
      what <- if (isBinomial) binomialCountsWhat else multinomialCountsWhat
      countTestTrials(trials.response, test$rows$rows, ncol(counts), what)
    }
  }
  if (family == "multinomial") {
    # the data object of such a fit has no place for them
    refuseMissingTestWeights(test$weights)
    test$record$weights <- test$weights
  }
  test
}

## The stacked rows at each period of a hazard fit, the periods slowest, as
## its sampler reads them.
atPeriodRows <- function(rows, periods) {
  if (!is.null(periods)) {
    n <- NROW(rows$rows)
    period <- rep(seq_len(periods), each = n)
    rows$rows <- appendHazardPeriodColumn(
      hazardRowSubset(rows$rows, rep(seq_len(n), times = periods)),
      if (is.data.frame(rows$rows)) period else as.double(period)
    )
  }
  rows
}

## --- a sampler's test rows ---------------------------------------------------

## The test set of an at() object at the rows of 'data', which a sampler holds or
## is about to, with 'x.test', its rows as the engine reads them. '...' are
## atTestSet()'s. 'found' has, where the predictors are being changed, the values
## of the variables not held that are still their rows'.
samplerAtSet <- function(
  sampler,
  data,
  at,
  ...,
  periods = NULL,
  found = NULL
) {
  base <- atBaseOfData(
    data,
    samplerFields(sampler)$modelHeld@forests,
    subjects = !is.null(periods),
    what = "this sampler"
  )
  if (!is.null(found)) {
    base$recover <- function(name) found[[name]]
    base$unread <- names(found)
    base$instead <- paste0(
      ", so it cannot make the test rows from the new predictors; give them ",
      "first as $setTestPredictor(at(..., data = )), or $setTestPredictor(NULL) ",
      "for none"
    )
  }
  grid <- !samplerCarriesCounts(sampler)
  set <- atTestSet(at, data, base, ..., periods = periods, grid = grid)
  set$x.test <- codeTestRows(data, atPeriodRows(set$rows, periods))
  set
}

## Puts a test set in a sampler, with its offset and weights or, where it 'keeps'
## those, the ones the test rows have.
putAtSet <- function(sampler, set, keeps = FALSE) {
  ptr <- samplerPointer(sampler)
  offset <- if (!keeps) set$offset
  # the engine replaces no rows under an offset for each category
  category <- heldData(sampler)@offset.category.test
  holdInterrupts({
    if (!is.null(category)) {
      bartcoreSamplerSetCategoryTestOffset(sampler, NULL)
    }
    data <- currentData(sampler)
    if (!keeps && !is.null(data@weights.test)) {
      data <- putSlot(data, "weights.test", set$weights)
    }
    record <- set$record
    arguments <- namedList(sampler, ptr, data, record)
    arguments <- c(
      arguments,
      list(x.test = set$x.test, rowNames = record$names)
    )
    if (keeps) {
      offset <- category
    } else {
      arguments["offset.test"] <- list(if (!is.matrix(offset)) offset)
    }
    do.call(installTestSet, arguments, quote = TRUE)
    if (is.matrix(offset)) {
      bartcoreSamplerSetCategoryTestOffset(sampler, offset)
    }
  })
  invisible(NULL)
}

## The at() object 'at' installed as the test rows of a sampler, evaluated in
## the rows it holds. 'offset.test' is theirs, one for all, one for each base
## row or one for each row, and left out it is the training rows' own, as
## predict forms it.
installAtRows <- function(sampler, at, offset.test) {
  given <- if (!missing(offset.test)) list(offset.test)
  refuseAtFunctions(at)
  takeFlatSets(sampler, samplerPointer(sampler))
  data <- currentData(sampler)
  if (!is.null(dataCategoryOffset(data)) && !is.null(given[[1L]])) {
    refuseFlatOffsetOnMultinomial(offset.test, "offset.test")
  }
  weights <- if (is.null(at$data) && !is.null(data@weights.test)) {
    dataWeights(data)
  }
  set <- samplerAtSet(sampler, data, at, given, weights)
  if (!is.null(given)) {
    set$offset <- testOffsetPerRow(set$offset, nrow(set$x.test))
  }
  putAtSet(sampler, set)
  if (is.null(given)) {
    fields <- samplerFields(sampler)
    # that none was given is not a statement that they have none
    dataWritten(fields$dataHeld, "offset.test") <-
      if (!is.null(set$offset) && !is.matrix(set$offset)) "offset"
    fields$testOffsetNoted <- !fields$testOffsetSaid
  }
  invisible(NULL)
}

## What a sampler needs to make its test rows again after its predictors change:
## the record and the data before it, or NULL where its test rows are not at()
## settings of the training rows.
followedAt <- function(sampler) {
  record <- dataAt(heldData(sampler))
  if (is.null(record) || !record$follows) {
    return(NULL)
  }
  takeFlatSets(sampler, samplerPointer(sampler))
  list(record = record, data = currentData(sampler))
}

## Stops where the test rows need a variable that a change of one column, row by
## row, would lose: they are made after it, when it is too late to refuse. 'x' has
## the column's values where every row takes them.
refuseLostColumn <- function(sampler, before, x, column) {
  if (length(before$record$found) > 0L) {
    predictors <- dataPredictors(before$data)
    predictors <- installPredictorColumns(predictors, NULL, column, x)
    data <- absorbPredictors(before$data, predictors, column)
    followedSet(sampler, before, data)
  }
  invisible(NULL)
}

## The test set that a sampler's at() rows, followedAt()'s 'before', are at the
## training rows of 'data'; NULL where those are what they were. Only the
## expressions that read a variable changed since are
## evaluated, and the rows keep the offset and the weights they had.
followedSet <- function(sampler, before, data) {
  if (is.null(before) || sameHeldPredictors(NULL, before$data, data)) {
    return(NULL)
  }
  record <- before$record
  isSame <- function(names) {
    vapply(names, sameHeldPredictors, NA, before$data, data)
  }
  reads <- unique(as.character(unlist(record$settings$reads)))
  found <- record$found[isSame(as.character(names(record$found)))]
  set <- samplerAtSet(
    sampler,
    data,
    record$at,
    offset.test = list(NULL),
    periods = record$periods,
    last = record$settings,
    changed = reads[!isSame(reads)],
    found = as.list(found)
  )
  set$record$found <- found
  set$record$offset <- record$offset
  set
}

## Whether two data objects of one sampler hold the same predictors, or the same
## values of the one named 'name'. One that they do not hold has the values it had
## unless a column that is computed of it changed.
sameHeldPredictors <- function(name, before, after) {
  held <- c(names(before@model.frame), sparsePredictorNames(before))
  isMatrix <- identical(before@layout$kind, "matrix")
  if (!is.null(name) && !isMatrix && name %not_in% held) {
    pieces <- atPieces(before, list(), NULL)
    reads <- function(p) p$kind == "predictor" && name %in% p$reads
    made <- names(Filter(reads, pieces))
    return(all(vapply(made, sameHeldPredictors, NA, before, after)))
  }
  column <- function(data) {
    frame <- unclass(data@model.frame)
    if (isMatrix) {
      x <- frame[[data@layout$column]]
      return(if (is.null(name)) x else x[, name])
    }
    if (is.null(name)) {
      attributes(frame) <- list(names = names(frame))
      list(frame, data@x.sparse)
    } else if (name %in% names(frame)) {
      frame[[name]]
    } else {
      list(data@x.sparse)
    }
  }
  identical(column(before), column(after))
}

## Makes a sampler's at() test rows again after a change of its predictors that
## has been made; where they cannot be, it is left with none.
followAtRows <- function(sampler, before) {
  if (is.null(before)) {
    return(invisible(NULL))
  }
  # test rows that are not those of the training rows held now are not kept
  followed <- FALSE
  on.exit(
    if (!followed) {
      ptr <- samplerPointer(sampler)
      if (!is.null(heldData(sampler)@offset.category.test)) {
        bartcoreSamplerSetCategoryTestOffset(sampler, NULL)
      }
      installTestSet(sampler, ptr, dropAt(heldData(sampler)), NULL, NULL)
    }
  )
  withCallingHandlers(
    {
      set <- followedSet(sampler, before, currentData(sampler))
      if (!is.null(set)) {
        putAtSet(sampler, set, keeps = TRUE)
      }
    },
    error = function(e) {
      stop(
        "the predictors were changed, but the test rows could not be made ",
        "from them, so the sampler has none now: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  followed <- TRUE
  invisible(NULL)
}

## The data without the record: its test rows, if any, are rows like any other.
dropAt <- function(data) putSlot(data, "test.at", NULL)

## The data about to replace a sampler's, with the settings of their rows as
## test rows where the sampler's are those of the rows it has and the new data
## bring none. 'given' is the data object as it was handed over, which may keep
## the frame it was made from. An offset that was given for the test rows stays
## while there are as many.
withFollowedRows <- function(sampler, data, given) {
  old <- heldData(sampler)
  record <- dataAt(old)
  isData <- inherits(data, "dbartsData")
  if (is.null(record) || !record$follows || !isData || dataHasTestRows(data)) {
    return(data)
  }
  model <- samplerFields(sampler)$modelHeld
  isHazard <- !is.null(model@hazard.periods)
  # rows that are subjects are spread over the periods with the training rows
  isSpread <- isHazard && is.null(data@survival)
  numColumns <- ncol(dataPredictors(data)) + (isHazard && !isSpread)
  if (numColumns != ncol(dataPredictors(old))) {
    # refused below, in the setter's own words
    return(data)
  }
  held <- data
  held@survival <- NULL
  held <- samplerFrameData(held, isSpread)
  periods <- if (isSpread) record$periods
  base <- atBaseOfData(
    held,
    model@forests,
    subjects = !is.null(periods),
    read = if (dataKeepsFrame(given)) atSourceReader(given@frame, held),
    what = "the new data object"
  )
  counts <- dataCounts(data)
  set <- atTestSet(
    record$at,
    held,
    base,
    if (!record$offset) list(NULL),
    if (is.null(counts) || ncol(counts) == 2L) dataWeights(data),
    periods = periods
  )
  x.test <- codeTestRows(data, atPeriodRows(set$rows, periods))
  data@weights.test <- set$weights
  written <- NULL
  if (record$offset) {
    if (is.matrix(set$offset)) {
      data@offset.category.test <- set$offset
    } else {
      data@offset.test <- set$offset
      written <- if (!is.null(set$offset)) "offset"
    }
  } else {
    if (nrow(x.test) == dataNumTestRows(old)) {
      data@offset.test <- old@offset.test
      data@offset.category.test <- old@offset.category.test
    }
    if (identical(dataWritten(old, "offset.test"), "none")) {
      written <- "none"
    }
  }
  dataWritten(data, "offset.test") <- written
  data <- putAtRows(data, x.test, set$record)
  setDataRowNames(data, "test", set$record$names)
}

## 'data' with the test rows of 'subjects', data of a hazard fit's subjects,
## before the one's periods are put to them (expandHazardTest).
withSubjectTestRows <- function(data, subjects) {
  data <- putAtRows(data, dataTestRows(subjects), dataAt(subjects))
  data@offset.test <- subjects@offset.test
  data@weights.test <- subjects@weights.test
  data
}

## An offset for the rows of a sampler's at() test set, one for each row in the
## end, by its record. A hazard fit's base rows are at each of its periods, which
## go slowest among the rows and run before the settings here.
atRecordOffset <- function(value, record) {
  if (is.null(record)) {
    return(value)
  }
  K <- max(1L, record$periods)
  V <- length(record$labels)
  value <- atPerRow(value, record$n * K, V, grid = TRUE)
  if (K > 1L && length(value) == record$n * K * V) {
    value <- as.vector(aperm(array(value, c(record$n, K, V)), c(1L, 3L, 2L)))
  }
  value
}

## The data with its at() test rows' offset noted as one that was given.
atOffsetGiven <- function(data) {
  record <- dataAt(data)
  if (is.null(record)) {
    return(data)
  }
  record$offset <- FALSE
  putSlot(data, "test.at", record)
}

## $predict at an at() object.
predictAtSampler <- function(sampler, at, offset.test, n.threads) {
  given <- if (!missing(offset.test)) list(offset.test)
  set <- samplerAtSet(sampler, currentData(sampler), at, given)
  result <- predictCodedTest(sampler, set$x.test, set$offset, n.threads)
  if (is.null(given) && !set$base$own) {
    warnPredictOffsetMissing(sampler)
  }
  if (is.list(result)) {
    lapply(result, atSettingsMargin, set$record, first = TRUE, last = FALSE)
  } else {
    atSettingsMargin(result, set$record, first = TRUE, last = FALSE)
  }
}

## $samplePriorPredictive at an at() object, the settings the last margin.
priorAtSampler <- function(sampler, at, offset.test, ...) {
  # NULL is the offset left out here
  given <- if (!is.null(offset.test)) list(offset.test)
  set <- samplerAtSet(sampler, currentData(sampler), at, given)
  result <- drawPriorPredictive(sampler, set$rows, set$offset, ...)
  trailing <- length(dim(result)) - 2L
  atSettingsMargin(result, set$record, trailing = trailing)
}

## A run's draws with the test rows' margin parted into the base rows and the
## settings, where the rows are at() settings.
withAtChannels <- function(samples, record) {
  if (is.null(record)) {
    return(samples)
  }
  for (name in intersect(c("test", "varianceTest"), names(samples))) {
    if (!is.null(samples[[name]])) {
      samples[[name]] <- atSettingsMargin(
        samples[[name]],
        record,
        first = TRUE,
        last = FALSE
      )
    }
  }
  samples
}

## A hazard fit's subjects as a data object with the test rows of at(), which
## 'call', dbarts()'s for a matrix of predictors, has as its 'test'. 'time' is
## in the place of the response, missing where a subject's is.
readAtSubjects <- function(call, time, env) {
  call <- redirectCall(call, quoteInNamespace(dbartsData))
  call[c("n.cuts", "useQuantiles", "sigest")] <- NULL
  call$keep.data <- FALSE
  # what there is to say of the rows is said as they are made the fit's
  suppressWarnings(eval(handOn(call, list(data = time)), env))
}

## A fit whose test rows are at() settings keeps, in its element 'at.test', the
## part of the record that says how its test results are laid out: 'at', the
## base rows' number 'n' and 'names', the settings' 'labels' and a hazard fit's
## number of 'periods'.
atLayout <- function(record) {
  record[c("at", "n", "names", "labels", "periods")]
}

## The elements of a fit that have a margin for its test rows, of a value for
## each draw or, with the rows first, for each row.
atDrawElements <- c("yhat.test", "s.test", "latent.test")
atRowElements <- c(
  "yhat.test.mean",
  "offset.test",
  "weights.test",
  "trials.test",
  "group.by.test"
)

## How many margins of a fit's element 'name' come after its rows': the
## categories'.
atTrailing <- function(fit, name) {
  hasCategories <- inherits(fit, c("bartMultinomial", "bartOrdinal"))
  if (hasCategories && name == "yhat.test") 1L else 0L
}

## A packaged fit with the test rows' margin of its elements parted into the
## base rows and the settings, where 'record' is one of at() rows.
withAtTest <- function(fit, record) {
  if (is.null(record)) {
    return(fit)
  }
  for (name in c("weights", "trials")) {
    if (!is.null(record[[name]])) {
      fit[[paste0(name, ".test")]] <- record[[name]]
    }
  }
  layout <- atLayout(record)
  fit <- withAtElements(fit, function(x, first, trailing) {
    atSettingsMargin(x, layout, first, trailing)
  })
  fit$row.names.test <- atRowNames(layout)
  fit$at.test <- layout
  fit
}

withAtElements <- function(fit, change) {
  for (name in intersect(atDrawElements, names(fit))) {
    if (!is.null(fit[[name]])) {
      fit[[name]] <- change(fit[[name]], FALSE, atTrailing(fit, name))
    }
  }
  for (name in intersect(atRowElements, names(fit))) {
    if (!is.null(fit[[name]])) {
      fit[[name]] <- change(fit[[name]], TRUE, 0L)
    }
  }
  fit
}

## Whether extract or fitted is asked for the test rows of such a fit.
asksAtTest <- function(object, sample) {
  sample == "test" && !is.null(object[["at.test"]])
}

## extract or fitted of such a fit at its test rows: what 'method', called with
## the arguments in 'frame', gives for the stacked rows, with the settings'
## margin. 'first' says that the rows' margin is the first of what it gives.
## '...' are arguments that it takes by its own dots, of which 'offset' may have
## a value for each base row.
atTestRead <- function(method, frame, first = FALSE, ..., offset = NULL) {
  arguments <- c(methodArguments(method, frame), list(...))
  layout <- arguments$object[["at.test"]]
  object <- withAtElements(arguments$object, function(x, first, trailing) {
    atStackedMargin(x, layout, first, trailing)
  })
  object["at.test"] <- object["row.names.test"] <- NULL
  arguments$object <- object
  V <- length(layout$labels)
  if (!is.null(offset)) {
    arguments$offset <- atPerRow(offset, layout$n, V, grid = TRUE)
  }
  result <- do.call(method, arguments, quote = TRUE)
  isSurvival <- identical(arguments$type, "survival")
  if (isSurvival) {
    # a curve for each subject, over the periods
    layout["periods"] <- list(NULL)
  }
  d <- if (is.null(dim(result))) length(result) else dim(result)
  labels <- dimnames(result)[[length(d)]]
  hasCategories <- !first &&
    !is.null(labels) &&
    identical(labels, as.character(object[["levels"]]))
  trailing <- if (hasCategories) 1L else 0L
  rows <- as.integer(layout$n * V * max(1L, layout$periods))
  if (
    isSurvival && !identical(d[if (first) 1L else length(d) - trailing], rows)
  ) {
    stop(
      "'na.action' leaves out test rows, and those of at() are ",
      "kept for every setting; use na.action = na.pass",
      call. = FALSE
    )
  }
  atSettingsMargin(result, layout, first, trailing)
}

## The words for a fit's number of test rows, which print shows.
testRowsText <- function(fit, n) {
  layout <- fit[["at.test"]]
  if (is.null(layout)) {
    return(as.character(n))
  }
  # a number for each period of a hazard fit's subjects
  n <- layout$n * max(1L, layout$periods)
  paste(n, "at", settingCount(length(layout$labels)))
}
