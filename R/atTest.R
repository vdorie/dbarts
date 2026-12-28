## The test rows a data object or a sampler holds as an at() object: the rows
## themselves for the engine, and beside them a record of what they are, by
## which a sampler makes them again when its training rows change and a fit
## gives its results a margin for the settings.

## The record, a list in the data object's slot 'test.at':
##  at        the at() object
##  n, names  the base rows' number and names
##  labels    the settings' labels
##  settings  evaluateAt()'s value, whose expressions are not evaluated again
##            until a variable they read changes
##  held      the values of variables that the settings needed and the data have
##            no column of; 'lacks', by the name of each that the predictors or
##            at() read, says in what column a formula computed of it the data
##            hold it, or ""
##  follows   whether the base rows are the training rows, and not at()'s own
##  offset    whether the rows' offset is the base rows' own, and not one given
##  periods   the number of periods a hazard fit's test rows repeat over, NULL
##            on any other
##  weights, trials, group.by  the rows' weights, trials and groups, where the
##            data object has no slot for them
##  rows      on a sampler's data, how the rows are made of the training rows
##            (atOverlay), where the slot x.test is NULL
dataAt <- function(data) recordedSlot(data, "test.at")

atRecord <- function(at, resolved, ownOffset) {
  base <- resolved$base
  settings <- resolved$settings
  held <- base$found[!vapply(base$found, is.null, NA)]
  again <- base$pieces[touchedPieces(base, names(settings$slots))]
  reads <- lapply(again, function(piece) {
    if (piece$kind == "predictor") piece$reads
  })
  lacks <- unlist(c(reads, settings$reads))
  lacks <- if (base$own) intersect(names(held), lacks)
  lacks <- vapply(
    lacks,
    function(name) {
      computed <- unlist(lapply(base$pieces, function(piece) {
        if (piece$kind == "predictor" && name %in% piece$reads) piece$text
      }))
      if (is.null(computed)) "" else computed[1L]
    },
    ""
  )
  list(
    at = at,
    n = base$n,
    names = base$names,
    labels = settings$labels,
    settings = settings,
    held = held,
    lacks = lacks,
    follows = base$own,
    offset = ownOffset,
    periods = NULL
  )
}

atNumRows <- function(record) {
  record$n *
    length(record$labels) *
    (if (is.null(record$periods)) 1L else record$periods)
}

## The data with the test rows 'x.test' and the record of the at() object they
## come from: a sampler's data hold the training rows alone and what differs.
putAtRows <- function(data, x.test, record) {
  record["rows"] <- list(NULL)
  if (dataHoldsModelFrame(data) && record$follows && is.null(record$periods)) {
    record["rows"] <- list(atOverlay(
      dataPredictors(data),
      x.test,
      rep(seq_len(record$n), length(record$labels))
    ))
  }
  data <- putSlot(data, "x.test", if (is.null(record$rows)) x.test)
  putSlot(data, "test.at", record)
}

## The data without the record: its test rows, if any, are rows like any other.
dropAt <- function(data) putSlot(data, "test.at", NULL)

## The test rows as the training rows 'x' at 'index' with other values in some
## columns: 'form', what is not a dense column, and 'from', for each dense
## column of the test rows, the training rows' that it repeats, or 0 with its own
## values in 'columns'. The training rows may hold their columns in a list where
## the test rows are a matrix, whose factors are codes from 0. NULL where the two
## are otherwise not of one kind.
atOverlay <- function(x, x.test, index) {
  if (is.matrix(x.test) && !isS4(x)) {
    own <- function(j) as.vector(x.test[, j])
    from <- if (is.matrix(x)) seq_len(ncol(x)) else pmax(x$map, 0L)
    form <- attributes(x.test)
  } else if (
    inherits(x, "dbartsMixedMatrix") && inherits(x.test, "dbartsMixedMatrix")
  ) {
    own <- function(j) x.test$dense[[j]]
    # which of the training rows' dense columns is the same predictor
    from <- integer(length(x.test$dense))
    both <- which(x.test$map > 0L & x$map > 0L)
    from[x.test$map[both]] <- x$map[both]
    form <- x.test
    form["dense"] <- list(NULL)
  } else {
    return(NULL)
  }
  columns <- vector("list", length(from))
  for (j in seq_along(from)) {
    value <- own(j)
    if (
      from[j] == 0L ||
        !identical(atRepeated(x, from[j], index, is.matrix(x.test)), value)
    ) {
      from[j] <- 0L
      columns[[j]] <- value
    }
  }
  overlay <- list(form = form, from = from, columns = columns)
  # the form is the builder's to choose, and one not seen here is kept whole
  if (identical(atOverlayRows(x, overlay, index), x.test)) overlay
}

## A dense column of the training rows at 'index', as test rows of a matrix or
## of a list of columns have it.
atRepeated <- function(x, j, index, isMatrix) {
  if (is.matrix(x)) {
    return(as.vector(x[, j])[index])
  }
  column <- x$dense[[j]][index]
  if (!isMatrix) {
    column
  } else if (is.factor(column)) {
    as.integer(column) - 1
  } else {
    as.double(column)
  }
}

atOverlayRows <- function(x, overlay, index) {
  isMatrix <- !is.list(overlay$form) || is.null(overlay$form$map)
  columns <- overlay$columns
  for (j in which(overlay$from > 0L)) {
    columns[[j]] <- atRepeated(x, overlay$from[j], index, isMatrix)
  }
  if (isMatrix) {
    rows <- unlist(columns, use.names = FALSE)
    attributes(rows) <- overlay$form
    return(rows)
  }
  rows <- overlay$form
  if (length(columns) > 0L) {
    rows["dense"] <- list(columns)
  }
  rows
}

## The rows of a record that holds them by the training rows.
atTestRows <- function(data) {
  record <- dataAt(data)
  atOverlayRows(
    dataPredictors(data),
    record$rows,
    rep(seq_len(record$n), length(record$labels))
  )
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
## formula wrote it, the data the formula was read in, and for rbart_vi 'group',
## its groups as a fit has them (withAtGroups) and where to read them.
atWithFit <- function(
  at,
  weights = NULL,
  trials = NULL,
  source = NULL,
  group = NULL
) {
  attr(at, "fit") <- namedList(weights, trials, source, group)
  at
}

## at() evaluated in the rows of a data object, 'base' (atBaseOfData), or in its
## own: 'base', the rows it was evaluated in, 'settings' and 'rows', the stacked
## rows with the variables named in 'read' among them. 'last' and 'changed' are
## evaluateAt()'s.
resolveAt <- function(
  at,
  base,
  read = character(),
  last = NULL,
  changed = NULL
) {
  if (!is.null(at$data)) {
    base <- atBaseOfRows(at$data, base)
  }
  settings <- evaluateAt(at, base, last, changed)
  read <- intersect(read, c(atBaseNames(base), base$others))
  rows <- stackAtRows(base, settings, read)
  list(base = base, settings = settings, rows = rows)
}

## An at() object evaluated in the training rows of the data object that
## dbartsData() is making, resolveAt()'s value with
##  at               the object
##  data             the training rows as a data object
##  trials.response  the response of counts as the formula wrote it, or NULL
##  weights          the 'weights' argument as written, or NULL
## 'parts' are the response, the predictors, the weights and the offset, 'kept'
## and 'written' what the object records beside them, 'offset.test' the argument
## as written in a list, NULL where it was left out, and 'source' the data as
## given.
resolveAtTest <- function(
  at,
  parts,
  kept,
  written,
  offset.test,
  trials.response,
  source
) {
  refuseAtFunctions(at)
  fit <- attr(at, "fit")
  attr(at, "fit") <- NULL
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
    trials.response = trials.response,
    getData = function() list(source)
  )
  read <- character()
  if (!is.null(offset.test)) {
    # it stands for the argument
    base$pieces[["(offset)"]] <- NULL
    if (is.language(offset.test[[1L]])) {
      read <- all.vars(offset.test[[1L]])
    }
  }
  if (!is.null(fit$group)) {
    base <- withAtGroups(base, fit$group)
  }
  resolved <- resolveAt(at, base, read)
  if (!is.null(fit$group)) {
    resolved$group.by <- atGroups(
      fit$group,
      resolved$base,
      resolved$settings,
      resolved$rows,
      fit$group$env
    )
  }
  c(
    resolved,
    list(
      at = at,
      data = data,
      trials.response = trials.response,
      weights = written$weights
    )
  )
}

## The offset of an at() test set of the training rows, whose own is 'total'.
atTestOffset <- function(test, total, offset = NULL, replaces = FALSE) {
  atOwnOffset(
    test$data,
    total,
    test$base,
    test$settings,
    test$rows,
    offset,
    replaces
  )
}

## A value for each base row, of a matrix a row, at every setting.
atStacked <- function(value, test) {
  rowsOf(value, rep(seq_len(test$base$n), nrow(test$settings$table)))
}

## The record of an at() test set, with what a fit to counts reads of its rows:
## the trials, and the weights that the data object of a multinomial fit has no
## place for.
atTestRecord <- function(test, ownOffset, weights, counts) {
  record <- atRecord(test$at, test, ownOffset)
  what <- if (NCOL(counts) == 2L) binomialCountsWhat else multinomialCountsWhat
  record$group.by <- test$group.by
  record["trials"] <- list(
    atTestTrials(test$trials.response, counts, test, what)
  )
  if (!is.null(counts)) {
    record["weights"] <- list(
      if (test$base$own) {
        atOwnWeights(weights, test, test$weights, "multinomial")
      } else {
        readRowWeights(test$weights, test$rows, "test", "multinomial")
      }
    )
    refuseMissingTestWeights(record$weights)
  }
  record
}

## The offset of the base rows, where 'total' is the training rows'.
atBaseOffset <- function(total, base) {
  if (length(total) <= 1L) {
    total
  } else if (is.null(base$rows)) {
    total[seq_len(base$n)]
  } else {
    total[base$rows]
  }
}

## Weights of the stacked rows of a data object's own rows: the base rows' own
## where no variable they are made of is set, and otherwise 'argument' read
## again in the rows.
atOwnWeights <- function(weights, resolved, argument, ...) {
  if (is.null(weights)) {
    return(NULL)
  }
  base <- resolved$base
  settings <- resolved$settings
  again <- touchedPieces(base, names(settings$slots))
  if (isTRUE(again["(weights)"])) {
    return(readRowWeights(argument, resolved$rows, "test", ...))
  }
  if (!is.null(base$rows)) {
    weights <- weights[base$rows]
  }
  rep(as.double(weights), nrow(settings$table))
}

## The trials of the stacked rows, NULL where the response is no count.
atTestTrials <- function(response, counts, resolved, what) {
  if (is.null(response) || is.null(counts)) {
    return(NULL)
  }
  base <- resolved$base
  settings <- resolved$settings
  again <- touchedPieces(base, names(settings$slots))
  if (base$own && !isTRUE(again["(trials)"])) {
    return(rep(as.double(rowSums(counts)), nrow(settings$table)))
  }
  countTestTrials(response, resolved$rows, ncol(counts), what)
}

## The stacked rows at each period of a hazard fit, the periods slowest, as
## its sampler reads them.
atPeriodRows <- function(rows, periods) {
  if (is.null(periods)) {
    return(rows)
  }
  n <- NROW(rows)
  period <- rep(seq_len(periods), each = n)
  keepAtRows(
    appendHazardPeriodColumn(
      hazardRowSubset(rows, rep(seq_len(n), times = periods)),
      if (is.data.frame(rows)) period else as.double(period)
    ),
    rows
  )
}

## The at() object 'at' installed as the test rows of a sampler, evaluated in
## the rows it holds. 'offset.test' is theirs, one for all, one for each base
## row or one for each row, and left out it is the training rows' own, as
## predict forms it. 'before' is a value of followedAt(), for rows made again:
## only the expressions that read a variable changed since are evaluated,
## and they keep the offset they had.
installAtRows <- function(sampler, at, offset.test, before = NULL) {
  offsetGiven <- !missing(offset.test)
  keepOffset <- !is.null(before)
  refuseAtFunctions(at)
  ptr <- samplerPointer(sampler)
  takeFlatSets(sampler, ptr)
  data <- currentData(sampler)
  record <- before$record
  periods <- record$periods
  rowsOf <- function(data) {
    atBaseOfData(
      data,
      samplerFields(sampler)$modelHeld@forests,
      subjects = !is.null(periods),
      what = "this sampler"
    )
  }
  base <- rowsOf(data)
  # what is not read again needs no variable
  isRead <- !vapply(base$pieces, `[[`, "", "kind") %in%
    c(
      if (offsetGiven || keepOffset) c("offset", "(offset)"),
      if (is.null(data@weights.test)) "(weights)"
    )
  base$pieces <- base$pieces[isRead]
  if (is.null(at$data)) {
    refuseUnheldOffset(base, names(at$exprs))
  }
  resolved <- resolveAt(
    at,
    base = base,
    last = record$settings,
    changed = if (!is.null(before)) atChanged(rowsOf(before$data), base)
  )
  x.test <- codeTestRows(data, atPeriodRows(resolved$rows, periods))
  isOwn <- resolved$base$own
  new <- atRecord(
    at,
    resolved,
    if (is.null(record)) !offsetGiven else record$offset
  )
  new["periods"] <- list(periods)
  refuseUnheldAt(new)
  n <- nrow(x.test)
  category <- dataCategoryOffset(data)
  if (!keepOffset && offsetGiven) {
    if (!is.null(category) && !is.null(offset.test)) {
      refuseFlatOffsetOnMultinomial(offset.test, "offset.test")
    }
    offset.test <- testOffsetPerRow(
      atGivenOffset(offset.test, resolved$base, resolved$settings),
      n
    )
  } else if (!keepOffset) {
    offset.test <- if (isOwn && is.null(category)) {
      atSamplerOffset(data, resolved)
    }
    if (length(offset.test) > 0L) {
      offset.test <- rep_len(offset.test, n)
    }
    if (!is.null(data@offset.category.test)) {
      # one of other rows, which would stop these
      bartcoreSamplerSetCategoryTestOffset(sampler, NULL)
      data <- currentData(sampler)
    }
  }
  if (!is.null(data@weights.test)) {
    weights <- if (isOwn) {
      atOwnWeights(dataWeights(data), resolved, dataWritten(data, "weights"))
    }
    data <- putSlot(
      data,
      "weights.test",
      if (!is.null(weights)) rep_len(weights, n)
    )
  }
  if (keepOffset) {
    category <- data@offset.category.test
    if (is.null(category)) {
      installTestSet(sampler, ptr, data, x.test, new$names, record = new)
      return(invisible(NULL))
    }
    # the engine replaces no rows under an offset for each category
    holdInterrupts({
      bartcoreSamplerSetCategoryTestOffset(sampler, NULL)
      data <- putSlot(data, "offset.category.test", NULL)
      installTestSet(sampler, ptr, data, x.test, new$names, record = new)
      bartcoreSamplerSetCategoryTestOffset(sampler, category)
    })
    return(invisible(NULL))
  }
  installTestSet(
    sampler,
    ptr,
    data,
    x.test,
    new$names,
    offset.test,
    record = new
  )
  if (offsetGiven) {
    return(invisible(NULL))
  }
  if (!is.null(category) && isOwn) {
    index <- rep(seq_len(new$n), length(new$labels))
    category <- category[index, , drop = FALSE]
    bartcoreSamplerSetCategoryTestOffset(sampler, category)
  }
  fields <- samplerFields(sampler)
  # that none was given is not a statement that they have none
  dataWritten(fields$dataHeld, "offset.test") <-
    if (!is.null(offset.test)) "offset"
  fields$testOffsetNoted <- !fields$testOffsetSaid
  invisible(NULL)
}

## The offset of a sampler's stacked rows, its training rows' own. The sampler
## may have been given another offset since its formula was read, so what the
## settings change of it is added.
atSamplerOffset <- function(data, resolved) {
  base <- resolved$base
  total <- atBaseOffset(dataOffset(data), base)
  again <- atOffsetTouched(base, names(resolved$settings$slots))
  settings <- resolved$settings
  value <- atOwnOffset(data, total, base, settings, resolved$rows, NULL)
  if (!any(again)) {
    return(value)
  }
  # as the formula has it at the base rows, by the same code at one setting
  settings$table <- settings$table[1L, , drop = FALSE]
  here <- atBaseFrame(base, unlist(lapply(base$pieces[again], `[[`, "reads")))
  here <- atOwnOffset(data, total, base, settings, here, NULL)
  total <- rep_len(as.double(if (is.null(total)) 0 else total), base$n)
  here <- rep_len(as.double(here), base$n)
  if (identical(here, total)) value else value + (total - here)
}

atOffsetTouched <- function(base, set) {
  kinds <- vapply(base$pieces, `[[`, "", "kind")
  touchedPieces(base, set) & kinds %in% c("offset", "(offset)")
}

## Stops where at() changes the offset of a sampler's rows by a variable that the
## sampler does not hold.
refuseUnheldOffset <- function(base, set) {
  again <- atOffsetTouched(base, set)
  for (piece in base$pieces[again]) {
    lacking <- setdiff(piece$reads, c(atBaseNames(base), set))
    if (length(lacking) > 0L) {
      stop(
        "at() changes the offset ",
        piece$text,
        ", which reads '",
        lacking[1L],
        "', and the sampler does not hold that; give the test rows' offset ",
        "too, with $setTestPredictorAndOffset(at(...), offset.test = )",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## Stops where the settings read a variable that the sampler has no column of
## its own for: its test rows could not follow a change of the predictors.
refuseUnheldAt <- function(record) {
  if (length(record$lacks) == 0L) {
    return(invisible(NULL))
  }
  name <- names(record$lacks)[1L]
  stop(
    "at() reads '",
    name,
    "', which a sampler ",
    if (nzchar(record$lacks[1L])) {
      paste0("holds only in '", record$lacks[1L], "'")
    } else {
      "does not hold"
    },
    ", so the test rows could not follow a change of its predictors; add '",
    name,
    "' to the formula as a term of its own, or give the rows as ",
    "at(..., data = )",
    call. = FALSE
  )
}

## A test offset given beside at(), one for each row in the end.
atGivenOffset <- function(value, base, settings) {
  atPerRow(value, base, settings, grid = TRUE)
}

## What a sampler needs to make its test rows again after its predictors change:
## the record and the data before it, or NULL where its test rows are not at()
## settings of the training rows.
followedAt <- function(sampler) {
  record <- dataAt(heldData(sampler))
  if (is.null(record) || !record$follows) {
    return(NULL)
  }
  if (length(record$lacks) > 0L) {
    stop(
      "the test rows are at() settings that read '",
      names(record$lacks)[1L],
      "', which the sampler does not hold as a column of its own, so they ",
      "cannot follow a change of its predictors; give other test rows first, ",
      "or none, with $setTestPredictor()",
      call. = FALSE
    )
  }
  takeFlatSets(sampler, samplerPointer(sampler))
  list(record = record, data = currentData(sampler))
}

## Makes a sampler's at() test rows again after a change of its predictors. They
## keep the offset they have.
followAtRows <- function(sampler, before) {
  if (
    is.null(before) || sameEnginePredictors(before$data, currentData(sampler))
  ) {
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
    installAtRows(sampler, before$record$at, before = before),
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
    getData = if (dataKeepsFrame(given)) function() list(given@frame),
    what = "the new data"
  )
  resolved <- resolveAt(record$at, base)
  new <- atRecord(record$at, resolved, record$offset)
  new["periods"] <- list(periods)
  x.test <- codeTestRows(data, atPeriodRows(resolved$rows, periods))
  n <- nrow(x.test)
  category <- dataCategoryOffset(data)
  isSame <- n == dataNumTestRows(old)
  written <- NULL
  if (!record$offset) {
    if (identical(dataWritten(old, "offset.test"), "none")) {
      written <- "none"
    }
    offset <- if (isSame) old@offset.test
    if (isSame) {
      data@offset.category.test <- old@offset.category.test
    }
  } else if (is.null(category)) {
    offset <- atOwnOffset(
      held,
      dataOffset(data),
      base,
      resolved$settings,
      resolved$rows,
      NULL
    )
    offset <- if (length(offset) > 0L) rep_len(offset, n)
    written <- if (!is.null(offset)) "offset"
  } else {
    offset <- NULL
    data@offset.category.test <- atStacked(category, resolved)
  }
  data@offset.test <- offset
  dataWritten(data, "offset.test") <- written
  counts <- dataCounts(data)
  if (is.null(counts) || ncol(counts) == 2L) {
    weights <- atOwnWeights(
      dataWeights(data),
      resolved,
      dataWritten(data, "weights")
    )
    data@weights.test <- if (!is.null(weights)) rep_len(weights, n)
  }
  setDataRowNames(putAtRows(data, x.test, new), "test", new$names)
}

## 'data' with the test rows of 'subjects', data of a hazard fit's subjects,
## before the one's periods are put to them (expandHazardTest).
withSubjectTestRows <- function(data, subjects) {
  data <- putAtRows(data, dataTestRows(subjects), dataAt(subjects))
  data@offset.test <- subjects@offset.test
  data@weights.test <- subjects@weights.test
  data
}

sameEnginePredictors <- function(before, after) {
  identical(dataPredictors(before), dataPredictors(after))
}

## The variables whose values differ between two bases of the same data.
atChanged <- function(before, after) {
  names <- union(atBaseNames(before), atBaseNames(after))
  same <- vapply(
    names,
    function(name) {
      name %in%
        atBaseNames(before) &&
        name %in% atBaseNames(after) &&
        identical(atBaseColumn(before, name), atBaseColumn(after, name))
    },
    NA
  )
  names[!same]
}

## An offset for the rows of a sampler's at() test set, one for each row in the
## end, by its record.
atRecordOffset <- function(value, record) {
  if (is.null(record)) {
    return(value)
  }
  # a hazard fit's base rows are at each of its periods
  base <- list(n = record$n * max(1L, record$periods))
  atGivenOffset(value, base, list(table = matrix(0L, length(record$labels))))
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
  offsetGiven <- !missing(offset.test)
  data <- currentData(sampler)
  base <- atBaseOfData(
    data,
    samplerFields(sampler)$modelHeld@forests,
    what = "this sampler"
  )
  kinds <- vapply(base$pieces, `[[`, "", "kind")
  base$pieces <- base$pieces[
    !kinds %in% c(if (offsetGiven) c("offset", "(offset)"), "(weights)")
  ]
  if (is.null(at$data)) {
    refuseUnheldOffset(base, names(at$exprs))
  }
  resolved <- resolveAt(at, base)
  isOwn <- resolved$base$own
  category <- dataCategoryOffset(data)
  value <- if (!offsetGiven) {
    if (!isOwn) {
      NULL
    } else if (is.null(category)) {
      atSamplerOffset(data, resolved)
    } else {
      atStacked(category, resolved)
    }
  } else if (samplerCarriesCounts(sampler)) {
    atPerRow(offset.test, resolved$base, resolved$settings)
  } else {
    atGivenOffset(offset.test, resolved$base, resolved$settings)
  }
  result <- predictCodedTest(
    sampler,
    codeTestRows(data, resolved$rows),
    value,
    n.threads
  )
  if (!offsetGiven && !isOwn) {
    warnPredictOffsetMissing(sampler)
  }
  record <- atRecord(at, resolved, TRUE)
  if (is.list(result)) {
    lapply(result, atSettingsMargin, record, first = TRUE, last = FALSE)
  } else {
    atSettingsMargin(result, record, first = TRUE, last = FALSE)
  }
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

## The fit as it is for the stacked rows, which its methods read.
withoutAtTest <- function(fit) {
  layout <- fit[["at.test"]]
  if (is.null(layout)) {
    return(fit)
  }
  fit <- withAtElements(fit, function(x, first, trailing) {
    atStackedMargin(x, layout, first, trailing)
  })
  fit["at.test"] <- fit["row.names.test"] <- NULL
  fit
}

## atSettingsMargin undone: the stacked rows in the place of the base rows, and
## no margin for the settings.
atStackedMargin <- function(x, at, first = FALSE, trailing = 0L) {
  d <- dim(x)
  dn <- dimnames(x)
  V <- length(at$labels)
  K <- if (is.null(at$periods)) 1L else at$periods
  ndim <- length(d) - 1L
  margin <- if (first) 1L else ndim - trailing
  before <- seq_len(margin - 1L)
  after <- seq_len(ndim - margin) + margin
  rows <- d[margin]
  dimnames(x) <- NULL
  dim(x) <- c(d[before], rows / K, if (K > 1L) K, d[after], V)
  shift <- as.integer(K > 1L)
  order <- c(
    before,
    margin,
    ndim + shift + 1L,
    if (K > 1L) margin + 1L,
    after + shift
  )
  if (is.unsorted(order)) {
    x <- aperm(x, order)
  }
  if (ndim == 1L) {
    dim(x) <- NULL
    return(x)
  }
  dim(x) <- c(d[before], rows * V, d[after])
  if (!is.null(dn)) {
    names <- dn[seq_len(ndim)]
    names[margin] <- list(NULL)
    if (!all(vapply(names, is.null, NA))) {
      dimnames(x) <- names
    }
  }
  x
}

## Whether extract and fitted, asked for 'sample', read test rows that are at()
## settings.
readsAtTest <- function(object, sample) {
  !is.null(object[["at.test"]]) &&
    is.character(sample) &&
    identical(sample[1L], "test")
}

## What 'method' of the generic called in 'call' gives for the stacked test
## rows, with the settings' margin. 'first' says that the rows' margin is the
## first of the result.
atTestRead <- function(method, object, call, env, type, first = FALSE) {
  layout <- object[["at.test"]]
  if (identical(type, "survival")) {
    # a curve for each subject, over the periods
    layout["periods"] <- list(NULL)
  }
  # evaluated under the names it was written with, which its errors show
  here <- new.env(parent = env)
  if (!is.symbol(call$object)) {
    call$object <- quote(object)
  }
  assign(as.character(call$object), withoutAtTest(object), envir = here)
  if (!is.symbol(call[[1L]])) {
    call[[1L]] <- quote(extract)
  }
  assign(as.character(call[[1L]]), method, envir = here)
  if (!is.null(call[["offset"]])) {
    call$offset <- atRecordOffset(eval(call$offset, env), layout)
  }
  result <- eval(call, here)
  d <- dim(result)
  levels <- object[["levels"]]
  hasCategories <- !first &&
    !is.null(levels) &&
    identical(dimnames(result)[[length(d)]], as.character(levels))
  trailing <- if (hasCategories) 1L else 0L
  rows <- if (is.null(d)) {
    length(result)
  } else {
    d[if (first) 1L else length(d) - trailing]
  }
  K <- if (is.null(layout$periods)) 1L else layout$periods
  if (rows != layout$n * length(layout$labels) * K) {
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
  V <- length(layout$labels)
  # a number for each period of a hazard fit's subjects
  n <- layout$n * (if (is.null(layout$periods)) 1L else layout$periods)
  paste0(n, " at ", V, " setting", if (V != 1L) "s")
}

## The rows of the at() test set that a data object holds with their values, as
## resolveAt() gives them, with the variables named in 'read' among them. No
## expression of at() is evaluated again. 'source' is the data as given.
atHeldRows <- function(data, read = NULL, source = NULL) {
  record <- dataAt(data)
  data <- samplerFrameData(dropAt(data))
  base <- atBaseOfData(data, getData = function() list(source))
  if (!is.null(record$at$data)) {
    base <- atBaseOfRows(record$at$data, base)
  }
  base$found <- record$held
  read <- intersect(read, c(atBaseNames(base), base$others))
  rows <- stackAtRows(base, record$settings, read)
  list(base = base, settings = record$settings, rows = rows, data = data)
}
