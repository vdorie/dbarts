## predict() under a caller's own 'na.action', one that is not R's or this
## package's: the function is called once, on the variables that the fit reads of
## the new rows, as lm() calls it, and what it returns is predicted.

## The rows of the `total` given that those returned by callNaAction(), `taken`,
## take the places of, in the order returned; NULL where nothing tells them.
placesOfReturned <- function(taken, total) {
  if (is.null(taken$at) && !is.null(taken$left)) {
    setdiff(seq_len(total), taken$left)
  } else {
    taken$at
  }
}

## The values beside the predictors that a caller's 'na.action' is given, of
## `values`, a named list: those with one for each of `n` rows. One value for
## every row is no row's.
valuesBeside <- function(values, n) {
  Filter(
    function(value) {
      !is.null(value) &&
        (n == 1L || length(dim(value)) > 1L || length(value) != 1L)
    },
    values
  )
}

## The offset of new rows `rows` as a caller's 'na.action' is given it: a column
## for each of the formula's offset() terms, by the names model.frame() gives
## them, and "(offset)", the rest of it.
offsetsShown <- function(data, rows, offset, own = NULL) {
  terms <- if (is.null(own$offset)) {
    formulaOffsetTerms(dataPredictors(data), rows, "newdata")
  }
  c(terms, list("(offset)" = predictArgumentOffset(data, rows, offset, own)))
}

## The values beside the predictors that `newdata`, the rows given to predict()
## with the rest of its `arguments`, are predicted with, by the names a caller's
## 'na.action' is given them by: `offset`, a list of its parts, the `weights` stated
## or found in a column, the `trials` of a predictive draw and the `groups`.
channelsShown <- function(arguments, newdata, own) {
  object <- arguments$object
  type <- arguments$type
  parts <- atParts(object)
  data <- atSampler(parts[[1L]])$data
  isCategory <- inherits(object, "bartMultinomial")
  offset <- if (inherits(object, "bartHurdle")) {
    given <- splitHurdleOffset(arguments$offset)
    offsets <- lapply(names(parts), function(name) {
      hurdlePartOffset(parts[[name]], newdata, given[[name]], name, own)
    })
    names(offsets) <- paste0("(offset.", names(parts), ")")
    offsets
  } else if (isCategory || type == "forest") {
    list("(offset)" = arguments$offset)
  } else {
    offsetsShown(data, newdata, arguments$offset, own)
  }
  weights <- readPredictWeights(arguments$weights, numNewRows(newdata))
  trials <- NULL
  if (type == "ppd" && is.null(weights)) {
    if (isCategory || fitIsBinomial(object)) {
      trials <- countNewDataTrials(
        object[["trials.response"]],
        newdata,
        if (isCategory) object$K else 2L,
        if (isCategory) multinomialCountsWhat else binomialCountsWhat,
        own = own
      )
    }
    weights <- newdataWeightsColumn(parts[[1L]], newdata, own)
  }
  list(
    offset = offset,
    weights = list("(weights)" = weights),
    trials = list("(trials)" = trials),
    groups = list("(group.by)" = arguments$group.by)
  )
}

## What `method`, a predict method called with the arguments in its `frame`, gives
## for the rows that the caller's own 'na.action' returns. The function is given
## each predictor as a model frame has it, log(x) and not x, and beside them the
## offset, the weights, the trials of a predictive draw and the groups, where they
## have a value for each row. The method then reads what came back as it reads the
## rows of at() (atOwn).
predictReturnedRows <- function(method, frame) {
  arguments <- methodArguments(method, frame)
  object <- arguments$object
  type <- arguments$type
  x.train <- dataPredictors(atSampler(atParts(object)[[1L]])$data)
  own <- atOwn(arguments$newdata)
  newdata <- newRows(arguments$newdata)
  isCurve <- type == "survival" && fitIsHazard(object)
  if (isCurve) {
    newdata <- withoutPeriod(object, newdata)
  }
  if (is.numeric(newdata) && is.null(dim(newdata))) {
    newdata <- matrix(newdata, 1L, dimnames = list(NULL, names(newdata)))
  }
  n <- numNewRows(newdata)

  channels <- channelsShown(arguments, newdata, own)
  beside <- do.call(c, unname(channels))
  for (name in names(beside)) {
    argument <- sub("^[(](offset|weights|trials|group.by)\\b.*", "\\1", name)
    if (n != 1L) {
      predictChannelIncomplete(beside[[name]], n, argument)
    }
  }
  # a refusal of the trials names the columns they were read from
  held <- attributes(beside[["(trials)"]])
  beside[["(trials)"]] <- as.vector(beside[["(trials)"]])
  shownBeside <- valuesBeside(beside, n)

  # as a hazard fit reads its subjects, whose period is none of their columns
  x <- asNumericPredictors(newdata)
  if (is.data.frame(x)) {
    if (isCurve) {
      x <- rowsAtPeriods(x, 1L)
    }
    x <- fitPredictorColumns(x, x.train, "newdata", own$computed)
    if (isCurve) {
      x <- x[names(x) != "period"]
    }
  }
  shown <- predictorsShown(x, names(beside))
  names <- observationRowNames(newdata)
  taken <- callNaAction(
    resolvePredictNaAction(arguments$na.action),
    structure(
      c(shown$columns, shownBeside),
      class = "data.frame",
      row.names = make.unique(paste(if (is.null(names)) seq_len(n) else names)),
      terms = stats::terms(~1)
    ),
    ifNone = function() NULL
  )
  beside[names(shownBeside)] <- as.list(taken$frame)[names(shownBeside)]
  attributes(beside[["(trials)"]]) <- held
  at <- taken$at
  if (!is.null(own) && is.unsorted(at)) {
    refuseLeftOutRows()
  }

  # with the columns that no predictor reads, which a basis may
  rows <- predictorsReturned(shown, taken)
  computed <- if (is.data.frame(rows)) names(rows)
  if (is.data.frame(rows) && !is.null(at)) {
    others <- cutPredictorRows(
      as.data.frame(newdata)[setdiff(names(newdata), names(rows))],
      at
    )
    rows <- structure(
      c(as.list(rows), as.list(others)),
      class = "data.frame",
      row.names = attr(rows, "row.names")
    )
  }
  if (is.data.frame(rows) && is.null(names)) {
    attr(rows, "unnamed") <- TRUE
  }
  if (fitIsCoupled(object) && type != "forest") {
    cut <- list(n = n, keep = knownRows(if (is.null(at)) NA else at))
    cut$placeholder <- FALSE
    arguments$bases <- subsetPredictBases(arguments$bases, cut)
  }
  rows <- list(rows = rows, computed = computed)
  if (is.null(arguments$weights)) {
    rows$weights <- list(beside[["(weights)"]])
    rows$trials <- list(beside[["(trials)"]])
  } else {
    arguments$weights <- beside[["(weights)"]]
  }
  if (!is.null(arguments$group.by)) {
    arguments$group.by <- beside[["(group.by)"]]
  }
  offset <- beside[names(channels$offset)]
  if (inherits(object, "bartMultinomial") || type == "forest") {
    arguments["offset"] <- offset
  } else {
    rows$offset <- list(
      if (inherits(object, "bartHurdle")) {
        stats::setNames(offset, names(atParts(object)))
      } else {
        Reduce(`+`, Filter(Negate(is.null), offset))
      }
    )
    arguments["offset"] <- list(NULL)
  }
  arguments$newdata <- structure(rows, class = "dbartsAtRows")
  arguments$na.action <- na.keepPredictors
  result <- do.call(method, arguments, quote = TRUE)
  if (!inherits(attr(taken$frame, "na.action"), "exclude")) {
    return(result)
  }
  index <- match(seq_len(n), placesOfReturned(taken, n))
  padPredictedRows(
    result,
    list(
      keep = !is.na(index),
      pad = TRUE,
      index = index,
      # as this class's draws have none
      names = if (!inherits(object, "rbart")) names
    ),
    trailing = marginsAfterRows(object, type, arguments$weights),
    first = !is.null(arguments$ci.level)
  )
}

## trainingRowsAnswered() under a caller's own 'na.action', which is given the
## offset and the weights that have a value for each row, one of them missing, and
## nothing else: the fit's own call has settled the rows.
trainingRowsReturned <- function(nObs, na.action, offset, weights, parts) {
  if (is.null(parts)) {
    given <- list("(offset)" = offset)
  } else {
    given <- parts
    names(given) <- paste0("(offset.", names(parts), ")")
  }
  given <- c(given, list("(weights)" = weights))
  shown <- valuesBeside(given, nObs)
  taken <- callNaAction(
    na.action,
    structure(
      shown,
      class = "data.frame",
      row.names = as.character(seq_len(nObs)),
      terms = stats::terms(~1)
    ),
    ifNone = function() NULL
  )
  at <- knownRows(if (is.null(taken$at)) NA else taken$at)
  # the rest of the rows stand at values that are not used
  for (name in names(shown)) {
    returned <- taken$frame[[name]]
    argument <- if (name == "(weights)") "weights" else "offset"
    refuseExtraMissingness(
      stats::setNames(list(anyNA(returned)), argument),
      naActionHint = TRUE
    )
    filled <- fillMissingChannel(
      shown[[name]],
      if (argument == "weights") 1 else 0
    )
    if (length(dim(filled)) > 1L) {
      filled[at, ] <- returned
    } else {
      filled[at] <- returned
    }
    given[[name]] <- filled
  }
  pad <- inherits(attr(taken$frame, "na.action"), "exclude")
  list(
    n = nObs,
    keep = seq_len(nObs) %in% at,
    pad = pad,
    placeholder = length(at) == 0L,
    at = at,
    index = if (pad) match(seq_len(nObs), sort(at)) else rank(at),
    offset = given[["(offset)"]],
    weights = given[["(weights)"]],
    parts = if (!is.null(parts)) {
      stats::setNames(given[seq_along(parts)], names(parts))
    }
  )
}
