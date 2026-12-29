ORDINAL_VARIABLE <- 0L
CATEGORICAL_VARIABLE <- 1L
ORDERED_FACTOR_VARIABLE <- 2L

## The package's own na.action, and the default of every fitting function
## that takes one. It drops the rows whose RESPONSE is missing and keeps the
## rows whose predictors are: BART routes a missing predictor value down a
## learned side of each rule, so an incomplete row is data rather than a
## hole, while a missing response is nothing to fit. rpart's na.rpart is the
## behavioral precedent. The dropped rows are recorded exactly as
## stats::na.exclude records them - a named integer vector of class
## "exclude" - so training fits pad back to the caller's own row count
## through stats::naresid.
##
## `object` is a model frame; the response is the column the frame's terms
## attribute names, and a frame with no response loses no rows at all.
na.keepPredictors <- function(object, ...) {
  response <- attr(attr(object, "terms"), "response")
  if (is.null(response) || length(response) != 1L || response == 0L) {
    return(object)
  }
  ## is.na() on a multi-column response is a matrix, except where a class
  ## defines its own (survival::Surv reduces to one value per row); the
  ## reduction keys off what came back, not off the response's own shape
  dropped <- is.na(object[[response]])
  if (!is.null(dim(dropped))) {
    dropped <- apply(dropped, 1L, any)
  }
  if (!any(dropped)) {
    return(object)
  }
  omit <- seq_along(dropped)[dropped]
  names(omit) <- rownames(object)[dropped]
  class(omit) <- "exclude"
  kept <- object[!dropped, , drop = FALSE]
  attr(kept, "na.action") <- omit
  kept
}

## Before R 4.3, terms.formula() runs as.data.frame() over a plain list
## 'data', which refuses a classed matrix that no as.data.frame method claims
## (a Surv-like response built without survival). Such a list is returned as
## a data frame holding the column as is, which terms() then leaves alone;
## any other list is returned unchanged.
asDataFrameableList <- function(data) {
  lengths <- vapply(data, NROW, 1L)
  bare <- vapply(
    data,
    function(column) {
      is.matrix(column) &&
        is.object(column) &&
        !any(vapply(
          class(column),
          function(k) !is.null(utils::getS3method("as.data.frame", k, TRUE)),
          NA
        ))
    },
    NA
  )
  if (!any(bare) || length(unique(lengths)) != 1L) {
    return(data)
  }
  structure(
    data,
    class = "data.frame",
    row.names = .set_row_names(lengths[1L])
  )
}

## Which rows of a predictor container hold a missing value. Written off the
## stored entries for the sparse flavors: an implicit zero is an observed
## value, so densifying to look for NAs would be both wasteful and wrong.
rowsWithMissingPredictors <- function(x) {
  n <- NROW(x)
  if (is.data.frame(x)) {
    rows <- rep_len(FALSE, n)
    for (column in as.list(x)) {
      if (isSparseDataFrameColumn(column)) {
        rows[sparseColumnMissingRows(column)] <- TRUE
      } else if (anyNA(column)) {
        missing <- is.na(column)
        rows <- rows |
          if (length(dim(missing)) == 2L) rowSums(missing) > 0L else missing
      }
    }
    return(rows)
  }
  if (is.matrix(x)) {
    if (!anyNA(x)) {
      return(rep_len(FALSE, n))
    }
    return(rowSums(is.na(x)) > 0L)
  }
  if (inherits(x, "dbartsMixedMatrix")) {
    rows <- rep_len(FALSE, n)
    for (column in if (is.null(x$dense)) list() else x$dense) {
      if (anyNA(column)) {
        rows <- rows | is.na(column)
      }
    }
    if (!is.null(x$sparse)) {
      rows <- rows | rowsWithMissingPredictors(x$sparse)
    }
    return(rows)
  }
  if (inherits(x, "dgCMatrix")) {
    rows <- rep_len(FALSE, n)
    missingEntries <- is.na(sparseValues(x))
    if (any(missingEntries)) {
      rows[x@i[missingEntries] + 1L] <- TRUE
    }
    return(rows)
  }
  if (!anyNA(x)) {
    return(rep_len(FALSE, n))
  }
  is.na(as.vector(x))
}

## The rows `rows` of predictors as they were handed over. A data frame is cut a
## column at a time, which keeps a sparse one, and loses its row names.
cutPredictorRows <- function(x, rows) {
  if (isSparseDataFrameColumn(x)) {
    return(subsetSparseColumn(x, seq_len(nrow(x))[rows]))
  }
  if (!is.data.frame(x)) {
    return(cutBasisRows(x, rows))
  }
  rows <- seq_len(nrow(x))[rows]
  structure(
    lapply(x, function(column) {
      if (isSparseDataFrameColumn(column)) {
        subsetSparseColumn(column, rows)
      } else {
        cutBasisRows(column, rows)
      }
    }),
    class = "data.frame",
    row.names = .set_row_names(length(rows))
  )
}

## The opening of dbartsData's precision-degenerate response warning, which
## withBinaryResponsePrecision recognizes it by.
responsePrecisionWarningStem <- "response values are indistinguishable"

## Applies an 'na.action' to the (y, x) pair the matrix interface supplies.
## Those functions take a MODEL FRAME, so the pair is presented as one: the
## response, and a single predictor column that is NA exactly on the rows
## where some predictor is. na.omit, na.exclude, na.fail and na.pass then mean
## on this interface what they mean on the formula one. A caller's own function
## has been called before (takeOwnNaAction). Returns the rows kept and the
## record of what was dropped, or NULL when nothing is missing at all and no
## na.action can have anything to say.
applyNaActionToXY <- function(na.action, y, x, weights = NULL, offset = NULL) {
  predictorNA <- rowsWithMissingPredictors(x)
  responseNA <- is.na(y)
  # a row whose weight or offset is missing is one na.action may drop, as with
  # a formula. An argument with no value present, which the validator may have
  # recycled from one NA, is no row's missing one and reaches its own refusal
  channelNA <- rep_len(FALSE, length(responseNA))
  for (channel in list(weights, offset)) {
    if (!all(is.na(channel))) {
      channelNA <- channelNA | is.na(channel)
    }
  }
  if (!any(predictorNA) && !any(responseNA) && !any(channelNA)) {
    return(NULL)
  }
  # unnamed: the caller's row names can hold a missing one, which
  # data.frame refuses; nameOmittedRows relabels the record from them
  hole <- function(missing) replace(numeric(length(missing)), missing, NA)
  act <- function(...) {
    frame <- data.frame(y = hole(responseNA), x = hole(predictorNA), ...)
    stats::model.frame(y ~ ., frame, na.action = na.action)
  }
  # an action that refuses a missing value (na.fail) is asked of the pair
  # alone, and leaves a weight's or an offset's to that argument's refusal
  kept <- tryCatch(act(channels = hole(channelNA)), error = function(e) act())
  omit <- attr(kept, "na.action")
  keep <- replace(rep_len(TRUE, length(responseNA)), unclass(omit), FALSE)
  list(keep = keep, na.action = omit)
}

## What a caller's own 'na.action' makes of the predictors and the response of
## the function that calls this: it is given a model frame of the response, each
## predictor, the weights and the offset, on the rows 'subset' selects, and what
## it returns takes their place, with no 'subset', in the caller's frame and in
## 'matched', its call, which is returned. A sparse predictor is given with
## every value written out, as is a sparse matrix of them, and what the function
## returns is stored sparse again by sparseAgain. An offset the frame has no
## column for, a list or a data frame, is cut to the rows returned. The caller
## refuses arguments that do not fit.
takeOwnNaAction <- function(matched) {
  frame <- parent.frame()
  if (onlyDropsRows(frame$na.action)) {
    return(matched)
  }
  given <- function(name) {
    if (!eval(call("missing", as.name(name)), frame)) frame[[name]]
  }
  x <- asNumericPredictors(given("formula"))
  n <- NROW(x)
  response <- if (is.null(frame$counts)) "data" else "counts"
  y <- given(response)
  if (is.null(y)) {
    y <- numeric(n)
  } else if (!is.data.frame(y) || all(vapply(y, is.numeric, NA))) {
    y <- readResponseFrame(y, if (response == "data") n else NA)
  }
  subset <- given("subset")
  handedOver <- x
  if (inherits(x, "dgCMatrix")) {
    x <- as.matrix(x)
  }
  wide <- is.data.frame(x) || is.matrix(x)
  known <- wide || is.numeric(x) || is.factor(x)
  if (!known || NROW(y) != n) {
    return(matched)
  }
  refuseOutOfRangeSubset(subset, n)
  rows <- if (is.null(subset)) seq_len(n) else subsetPositions(subset, n)
  if (length(rows) == 0L) {
    return(matched)
  }
  chosen <- function(v) if (is.null(subset)) v else cutBasisRows(v, rows)

  offset <- rowValues(given("offset"), n)
  outside <- is.list(offset)
  beside <- list(
    "(weights)" = rowValues(given("weights"), n),
    "(offset)" = if (!outside) offset
  )
  beside <- Filter(function(v) !is.null(v) && length(v) != 1L, beside)
  if (!all(vapply(beside, function(v) is.numeric(v) && NROW(v) == n, NA))) {
    return(matched)
  }

  columns <- if (wide) as.list(as.data.frame(x)) else list(x = x)
  blank <- is.na(names(columns)) | names(columns) == ""
  names(columns)[blank] <- paste0("V", which(blank))
  others <- c("y", "(weights)", "(offset)")
  names(columns) <- make.unique(c(others, names(columns)))[-(1:3)]
  sparse <- Filter(isSparseDataFrameColumn, columns)
  columns[names(sparse)] <- lapply(sparse, denseColumn)
  names <- observationRowNames(x)
  if (is.matrix(x)) {
    # its values are in 'columns', and a second copy can be very large
    x <- selectDesignRows(x, 0L)
  }
  table <- structure(
    lapply(c(list(y = y), columns, beside), chosen),
    class = "data.frame",
    row.names = make.unique(paste(if (is.null(names)) rows else names[rows])),
    terms = stats::terms(y ~ 1)
  )
  taken <- callNaAction(frame$na.action, table)
  kept <- as.list(taken$frame)
  new <- kept[names(columns)]
  new[names(sparse)] <- Map(sparseAgain, new[names(sparse)], sparse)
  if (
    is.matrix(x) && all(vapply(new, is.numeric, NA) & lengths(new) == taken$n)
  ) {
    held <- attributes(x)
    held$dim[1L] <- taken$n
    held$dimnames <- if (!is.null(names) || !is.null(colnames(x))) {
      list(if (!is.null(names)) row.names(taken$frame), colnames(x))
    }
    x <- as.double(unlist(new, use.names = FALSE))
    attributes(x) <- held
    if (isS4(handedOver)) {
      x <- sparseAgain(x, handedOver)
    }
  } else if (wide) {
    x <- structure(
      new,
      names = names(as.data.frame(x)),
      class = "data.frame",
      row.names = attr(taken$frame, "row.names")
    )
  } else {
    x <- new[[1L]]
  }

  at <- if (is.null(taken$at)) rep_len(NA_integer_, taken$n) else rows[taken$at]
  handed <- list(
    formula = x,
    na.action = settledNaAction(
      at,
      n,
      attr(taken$frame, "na.action"),
      as.matrix(table$y)[, 1L],
      handedOver
    )
  )
  handed[[response]] <- kept$y
  handed[gsub("[()]", "", names(beside))] <- kept[names(beside)]
  if (!is.null(subset)) {
    handed["subset"] <- list(NULL)
  }
  if (outside) {
    cut <- function(v) if (NROW(v) == n) cutBasisRows(v, knownRows(at)) else v
    # as a value, which a list( ) in the call is read by
    frame$offset <- if (is.data.frame(offset)) {
      cut(offset)
    } else {
      lapply(offset, cut)
    }
    matched["offset"] <- list(frame$offset)
  }
  list2env(handed, frame)
  handOn(matched, handed, as.list(writtenCall(matched)))
}

## The 'na.action' that stands for one that has been applied: it keeps every
## row, and says which of the `total` rows handed over the rows are, `rows`, each
## NA where nothing tells, the record of those left out, `omitted`, the first
## column of the response it was given, `response`, and the predictors, `x`.
settledNaAction <- function(rows, total, omitted, response = NULL, x = NULL) {
  structure(
    function(object, ...) object,
    dbartsSettled = list(
      rows = if (!identical(rows, seq_len(total))) rows,
      total = total,
      omitted = omitted,
      response = response,
      x = x
    )
  )
}

## The 'rows' of the data that a fit's rows are, for what the 'na.action' was
## not given to be cut by; stops where the function left nothing to tell them by.
knownRows <- function(rows) {
  if (length(rows) > 0L && all(is.na(rows))) {
    stop(
      "cannot tell which rows 'na.action' returned; it should keep the row ",
      "names, leave rows out with na.omit(), and not repeat rows",
      call. = FALSE
    )
  }
  rows
}

## A response, status or offset less the rows the 'na.action' of 'data' dropped,
## or as it is where it has been cut to the rows of 'data' already.
lessOmittedRows <- function(value, data) {
  if (is.null(data@na.action) || NROW(value) == length(dataResponse(data))) {
    return(value)
  }
  cutBasisRows(value, -unclass(data@na.action))
}

## A multinomial fit's true response is 'counts' (an n x K matrix), not the
## 'y' the matrix-interface branches otherwise derive - a placeholder trials
## vector with nothing of its own to be missing. Folding a row's missingness
## in there routes it through applyNaActionToXY exactly as a single-column
## response's own NA would: a count-matrix row is missing when any of its
## cells is NA (resolveMultinomialCounts marks a missing label the same way).
## 'counts' holds the 'n' rows as handed over and 'y' those 'rows' selects, the
## positions 'subset' gave.
multinomialResponseNA <- function(counts, y, rows, n) {
  # a vector is not a count matrix: left for validateMultinomialCounts to
  # refuse by name, as a row-count mismatch is
  if (is.null(counts) || length(dim(counts)) != 2L || NROW(counts) != n) {
    return(y)
  }
  missingRow <- rowSums(is.na(counts)) > 0L
  ifelse(missingRow[rows], NA_real_, y)
}

## applyNaActionToXY's record names its rows by position in a synthetic
## frame; relabel them with the caller's own row names when there are any, as
## a model frame's record would be, so padding fills those names back in.
nameOmittedRows <- function(omit, rowNames) {
  if (!is.null(omit) && !is.null(rowNames)) {
    names(omit) <- rowNames[unclass(omit)]
  }
  omit
}

## The rows `rows` of a basis as it was handed over, a vector or a matrix.
cutBasisRows <- function(basis, rows) {
  if (is.null(basis)) {
    NULL
  } else if (length(dim(basis)) < 2L) {
    basis[rows]
  } else {
    basis[rows, , drop = FALSE]
  }
}

## An index past the data's rows is silent in base R: row indexing pads it
## with NA rather than erroring, and the na.action would then drop exactly
## that row and fit fewer observations than the caller asked for without a
## word. Named here instead, ahead of the model frame. A missing entry of a
## logical or a numeric subset is read as lm reads it, the row it pads left
## to the na.action; a missing name matches no row and is refused with the
## names the data lacks. `n` of NA means the row count is not known this
## early, which leaves the check unrun rather than guessed at.
refuseOutOfRangeSubset <- function(index, n, rowNames = NULL) {
  if (is.null(index) || is.na(n)) {
    return(invisible(NULL))
  }
  outOfRange <- if (is.logical(index)) {
    length(index) > n
  } else if (is.numeric(index)) {
    any(abs(index[!is.na(index)]) > n)
  } else if (is.character(index)) {
    anyNA(index) || any(index %not_in% rowNames)
  } else {
    FALSE
  }
  # only a formula's data can be selected by row name
  if (is.character(index) && is.null(rowNames)) {
    stop(
      "'subset' cannot use row names here; row names work only with a ",
      "formula. Give row numbers or a logical vector"
    )
  }
  if (outOfRange) {
    stop(
      "'subset' selects rows outside the data, which has ",
      n,
      " rows; check that 'subset' selects rows within range"
    )
  }
  invisible(NULL)
}

## The positions among n rows that a 'subset' given as positions, a logical
## or row names selects, so that a later cut by the na.action reads them.
subsetPositions <- function(index, n, rowNames = NULL) {
  if (is.character(index)) {
    return(match(index, rowNames))
  }
  seq_len(n)[index]
}

## The positions among 'count' rows that 'subset' keeps, for a reader that
## judges a response before it is cut. NULL, which reads every row, where
## there is no subset or it is one the cut itself refuses.
keptRows <- function(subset, count, rowNames = NULL) {
  if (is.null(subset)) {
    return(NULL)
  }
  rows <- tryCatch(
    subsetPositions(subset, count, rowNames),
    error = function(e) NULL
  )
  if (length(rows) == 0L || (anyNA(rows) && !anyNA(subset))) {
    return(NULL)
  }
  rows[!is.na(rows)]
}

## Text declares no categories, as a factor does, so its categories are the
## values among the rows 'subset' keeps: the text of every other row is made
## missing before anything reads the categories. The length is kept, the cut
## being made later. Anything but a vector of text is returned as it is.
textOfKeptRows <- function(y, subset) {
  if (!is.character(y) || is.matrix(y)) {
    return(y)
  }
  rows <- keptRows(subset, length(y))
  if (!is.null(rows)) {
    y[!seq_along(y) %in% rows] <- NA
  }
  y
}

## Pads a training-side quantity back to the caller's own row count. A
## na.action of class "exclude" records the rows it dropped and naresid puts
## NA back in their places; "omit" records them and pads nothing, which is
## exactly na.omit's contract. The observation margin is the LAST one in
## every draws array this package reports, and naresid pads the first, so
## only vectors and observation-by-column matrices go through here.
padOmittedRows <- function(naOmitted, x) {
  if (is.null(naOmitted) || is.null(x)) {
    return(x)
  }
  stats::naresid(naOmitted, x)
}

## The row names of a predictor set as given, before any coding: a data
## frame's automatic names count as "1".."n", and a matrix, sparse matrix or
## vector without them gives NULL, as lm.fit does.
observationRowNames <- function(x) {
  if (is.data.frame(x) && isTRUE(attr(x, "unnamed"))) {
    # a plain list's rows (newRows)
    NULL
  } else if (is.data.frame(x) || is.matrix(x) || inherits(x, "dgCMatrix")) {
    rownames(x)
  } else {
    NULL
  }
}

## A slot of a data object, NULL too where the object was saved before the slot
## existed and has none. A slot is the attribute of its name, a NULL one stored
## as a symbol.
recordedSlot <- function(data, name) {
  value <- attr(data, name, exact = TRUE)
  if (is.name(value)) NULL else value
}

## One channel ("train" or "test") of a data object's row-name record.
dataRowNames <- function(data, channel) {
  recordedSlot(data, "rowNames")[[channel]]
}

## The predictor columns a data object's sampler has been given a missing
## value in: NULL, or a logical per column.
dataMissingSeen <- function(data) recordedSlot(data, "missing.seen")

## The levels a data object records for its forests' bases: NULL, or a list
## with one entry per forest. The forests of an object that has none read as
## multiplying numbers.
dataBasisLevels <- function(data) recordedSlot(data, "basis.levels")

## The scale a data object records for each numeric forest's column: NULL, or
## a list with one entry per forest.
dataBasisScale <- function(data) recordedSlot(data, "basis.scale")

## An argument a data object records as its caller wrote it, NULL where it
## records none.
dataWritten <- function(data, name) recordedSlot(data, "written")[[name]]

## Records one, or with NULL drops it; the slot is NULL when nothing is in it.
`dataWritten<-` <- function(data, name, value) {
  held <- as.list(data@written)
  if (!identical(held[[name]], value)) {
    held[[name]] <- value
    data@written <- if (length(held) > 0L) held
  }
  data
}

## What a data object's record must hold for as long as a sampler has it: a
## forest's recorded levels are as many as its block has columns, and its
## basis is of a size this version takes (basisSizeFault), read from the
## levels and the block's width. Nothing here looks at a row, a swap being
## free to leave a level or a column with none. Returns the fault as text
## where `refuse` is FALSE, for the class's validity.
checkBasisRecord <- function(data, refuse = TRUE) {
  levels <- dataBasisLevels(data)
  bases <- dataBases(data)
  for (index in seq_len(max(length(levels), length(bases)))) {
    block <- if (index <= length(bases)) bases[[index]]
    recorded <- if (index <= length(levels)) levels[[index]]
    width <- if (is.null(block)) 0L else NCOL(block)
    fault <- if (!is.null(recorded) && length(recorded) != width) {
      sprintf(
        "'basis.levels' gives forest %d %d %s and its block in 'bases' has %d %s; dbartsData() and dbarts() write the two together",
        index,
        length(recorded),
        if (length(recorded) == 1L) "level" else "levels",
        width,
        if (width == 1L) "column" else "columns"
      )
    } else {
      basisSizeFault(block, recorded, paste("forest", index))
    }
    if (!is.null(fault)) {
      if (refuse) {
        stop(fault, call. = FALSE)
      }
      return(fault)
    }
  }
  NULL
}

## Brings a sampler's record up to its engine's flags, which only the engine
## raises; called after every call that can raise one. Written only where it
## moved, a write of the data field costing more than the read.
recordMissingSeen <- function(sampler, ptr) {
  seen <- .Call(C_dbarts_bartcore_getMissingSeen, ptr)
  if (!identical(seen, dataMissingSeen(heldData(sampler)))) {
    putHeldData(sampler, putSlot(heldData(sampler), "missing.seen", seen))
  }
  invisible(NULL)
}

## The derived values a data object records for its sampler: NULL where it
## records none.
dataCutPoints <- function(data) recordedSlot(data, "cutPoints")
dataResponseRange <- function(data) recordedSlot(data, "response.range")
## A data object with its response-based calibration records cleared, so that
## a fit made from it derives them from its response: the response's scale
## (a count model's center and a survival fit's span ride the same record) and
## a several-forest calibration map's anchor and unit.
clearResponseCalibration <- function(data) {
  if (methods::.hasSlot(data, "response.range")) {
    data@response.range <- NULL
  }
  if (methods::.hasSlot(data, "forest.calibration")) {
    data@forest.calibration <- NULL
  }
  data
}
dataForestCalibration <- function(data) recordedSlot(data, "forest.calibration")
dataStandardization <- function(data) recordedSlot(data, "standardization")

## The names of the columns a model's linear leaves take, NA for one
## whose name cannot key the record: missing, empty, or not that of exactly
## one column, the test setData's alignment matches names by; NULL where the
## leaves take none or the columns have no names. The record is keyed by the
## names where none is NA and otherwise by the columns' positions, so no name
## key can match another column's entry.
leafCovariateNames <- function(model, data) {
  columns <- leafCovariateColumns(model)
  if (!is.null(columns)) {
    names <- colnames(dataPredictors(data))
    if (!is.null(names)) {
      once <- !is.na(names) &
        nzchar(names) &
        !(duplicated(names) | duplicated(names, fromLast = TRUE))
      names[!once] <- NA_character_
      names[columns]
    }
  }
}

## The positions of the columns a model's linear leaves take, NULL where the
## leaves take none.
leafCovariateColumns <- function(model) {
  prior <- model@leaf.prior
  if (is(prior, "dbartsLinearPrior")) {
    prior@columns
  }
}

## Whether names can key a record: present, non-empty and distinct.
usableKeys <- function(names) {
  !is.null(names) &&
    !anyNA(names) &&
    all(nzchar(names)) &&
    !anyDuplicated(names)
}

## Holds the derived values a data object records to the data before a
## sampler is created from it, and returns it with each grid in order, a
## count family's range as the window (c, c + 1) of its first number and the
## standardization matched to the model's leaves, by their names in
## covariates. Only the record's form, the columns' kinds and the leaf
## covariates are read, never a row: a record is the values to use, whatever
## data they came from. Each refusal names the slot and says that NULL
## derives the value instead.
checkDerivedRecord <- function(
  data,
  model,
  covariates = leafCovariateNames(model, data)
) {
  refuse <- refuseDerivedRecord
  data <- checkCutPointsRecord(data)
  # a count family's record is its center c, held as (c, c + 1), which is
  # never an equal pair; a pair of another width, as a range recorded under
  # another family is, is read by its first number and recorded in that form
  # at every door, so the sampler's record is the window it holds
  range <- dataResponseRange(data)
  count <- identical(model@family, "nbinom")
  if (
    !is.null(range) &&
      (!is.numeric(range) ||
        length(range) != 2L ||
        !all(is.finite(range)) ||
        range[[2L]] < range[[1L]] ||
        (count && range[[2L]] == range[[1L]]))
  ) {
    refuse(
      "response.range",
      "must be two finite numbers, the second ",
      if (count) "above" else "not below",
      " the first"
    )
  }
  if (count && !is.null(range)) {
    data@response.range <- as.double(range[[1L]]) + c(0, 1)
  }
  calibration <- dataForestCalibration(data)
  if (
    !is.null(calibration) &&
      (!is.numeric(calibration) ||
        length(calibration) != 2L ||
        !all(is.finite(calibration)) ||
        any(calibration <= 0) ||
        !(is.null(names(calibration)) ||
          identical(names(calibration), c("anchor", "unit"))))
  ) {
    refuse(
      "forest.calibration",
      "must be two positive finite numbers, c(anchor = , unit = )"
    )
  }
  standardization <- dataStandardization(data)
  if (!is.null(standardization)) {
    data@standardization <- checkStandardizationRecord(
      standardization,
      model,
      covariates,
      refuse
    )
  }
  data
}

refuseDerivedRecord <- function(slot, ...) {
  stop(
    "the data's '",
    slot,
    "' record ",
    ...,
    "; set it to NULL to derive it from the data",
    call. = FALSE
  )
}

## A data object's grid record held to its columns' kinds and put in the order a
## grid takes, as a sampler or xbart()'s store is built on it.
checkCutPointsRecord <- function(data) {
  refuse <- refuseDerivedRecord
  grids <- dataCutPoints(data)
  if (!is.null(grids)) {
    varTypes <- data@varTypes
    if (!is.list(grids) || length(grids) != length(varTypes)) {
      refuse(
        "cutPoints",
        "must be a list with one entry per predictor column, ",
        length(varTypes),
        " here"
      )
    }
    for (j in seq_along(grids)) {
      grid <- grids[[j]]
      if (varTypes[[j]] == CATEGORICAL_VARIABLE) {
        if (!is.null(grid)) {
          refuse(
            "cutPoints",
            "gives predictor ",
            j,
            ", an unordered factor, cut points; its entry must be NULL"
          )
        }
        next
      }
      if (!is.numeric(grid) || length(grid) == 0L || !all(is.finite(grid))) {
        refuse(
          "cutPoints",
          "for predictor ",
          j,
          " must be one or more finite numbers"
        )
      }
      mass <- attr(grid, "mass", exact = TRUE)
      grid <- as.double(grid)
      if (
        !is.null(mass) &&
          (!is.numeric(mass) ||
            length(mass) != length(grid) + 1L ||
            !all(is.finite(mass)) ||
            any(diff(mass) <= 0))
      ) {
        refuse(
          "cutPoints",
          "for predictor ",
          j,
          " carries weights, its 'mass' attribute, that are not ",
          length(grid) + 1L,
          " finite numbers strictly increasing"
        )
      }
      # a grid is a set of thresholds, so one out of order is sorted, as
      # setCutPoints sorts one, each point keeping its weight: the mass is
      # cumulative, point k weighing mass[k + 1] - mass[k]
      if (is.unsorted(grid)) {
        ordering <- order(grid)
        grid <- grid[ordering]
        if (!is.null(mass)) {
          mass <- mass[[1L]] + c(0, cumsum(diff(mass)[ordering]))
        }
      }
      if (anyDuplicated(grid) > 0L) {
        refuse(
          "cutPoints",
          "for predictor ",
          j,
          " repeats a point (",
          grid[[anyDuplicated(grid)]],
          "): a cut grid holds each point once"
        )
      }
      if (!is.null(mass)) {
        attr(grid, "mass") <- as.double(mass)
      }
      grids[[j]] <- grid
    }
    data@cutPoints <- grids
  }
  data
}

## The standardization record's part of checkDerivedRecord: a list of one
## entry per forest, each NULL or list(center = , scale = ), as many of each: a
## finite center and a positive or NA scale, a logical NA read as one, keyed by
## the names of center, present, non-empty and distinct, or by columns, their
## positions. Any other form is refused. Which covariates the
## leaves take is the model's, so the rest is matched and never refused: only
## the first forest's leaves can take any, and its entry goes to them by key,
## names to leaf columns whose names can be keys, as covariates gives them,
## the others deriving, and positions where any leaf column's name cannot be
## a key (leafCovariateNames); an entry with neither, as only a hand can
## write, goes by position where the counts agree. An entry for a covariate
## the leaves do not take is ignored, and a covariate no entry matches gets an
## NA center, which derives it. Returns the matched record, NULL where nothing
## matches.
checkStandardizationRecord <- function(record, model, covariates, refuse) {
  if (is.null(record)) {
    return(NULL)
  }
  given <- if (is.list(record)) !vapply(record, is.null, NA)
  if (
    !is.list(record) ||
      length(record) == 0L ||
      !all(vapply(record[given], is.list, NA))
  ) {
    refuse(
      "standardization",
      "must be a list with one entry per forest, each NULL or a list of ",
      "'center' and 'scale'"
    )
  }
  numbersOf <- function(value) {
    if (is.logical(value) && length(value) > 0L && all(is.na(value))) {
      as.double(value)
    } else {
      value
    }
  }
  for (entry in record[given]) {
    center <- entry$center
    scale <- numbersOf(entry$scale)
    positions <- entry$columns
    keys <- names(center)
    q <- length(center)
    if (
      !is.numeric(center) ||
        q == 0L ||
        !all(is.finite(center)) ||
        !is.numeric(scale) ||
        length(scale) != q ||
        !all(is.na(scale) | (is.finite(scale) & scale > 0)) ||
        !(is.null(positions) ||
          (is.numeric(positions) &&
            length(positions) == q &&
            all(is.finite(positions) & positions >= 1) &&
            all(positions == round(positions)))) ||
        !(is.null(keys) || usableKeys(keys))
    ) {
      refuse(
        "standardization",
        "must give a finite 'center' and a positive or NA 'scale', one value ",
        "each per leaf covariate, keyed by distinct non-empty names or by ",
        "'columns', their positions"
      )
    }
  }
  entry <- record[[1L]]
  prior <- model@leaf.prior
  if (is.null(entry) || !is(prior, "dbartsLinearPrior")) {
    return(NULL)
  }
  q <- length(prior@columns)
  keys <- names(entry$center)
  none <- rep(NA_integer_, q)
  matched <- if (!is.null(keys)) {
    if (!is.null(covariates)) match(covariates, keys) else none
  } else if (!is.null(entry$columns)) {
    if (is.null(covariates) || anyNA(covariates)) {
      match(prior@columns, entry$columns)
    } else {
      none
    }
  } else if (length(entry$center) == q) {
    seq_len(q)
  } else {
    none
  }
  if (all(is.na(matched))) {
    return(NULL)
  }
  list(list(
    center = as.double(entry$center)[matched],
    scale = as.double(numbersOf(entry$scale))[matched]
  ))
}

## Refuses data whose record gives an ordered factor other cut points than the
## ones the engine holds for it, those of its levels, which the record cannot
## move; records holds the engine's (C_dbarts_bartcore_derivedRecords), or the
## sampler's record of them at setData.
refuseCarriedOrderedGrid <- function(data, records) {
  grids <- dataCutPoints(data)
  for (j in which(data@varTypes == ORDERED_FACTOR_VARIABLE)) {
    if (j > length(grids) || is.null(grids[[j]])) {
      next
    }
    if (!identical(grids[[j]], records$cutPoints[[j]])) {
      stop(
        "the data's 'cutPoints' record gives predictor ",
        j,
        ", an ordered factor, other cut points than those of its levels; ",
        "set it to NULL to derive it from the data",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## What an ordered factor's cut points are, from its levels alone, for a caller
## with no sampler to ask: one between each pair, by level code.
orderedFactorGrids <- function(data) {
  grids <- vector("list", length(data@varTypes))
  levelTables <- predictorAttr(data, "factor.levels")
  for (j in which(data@varTypes == ORDERED_FACTOR_VARIABLE)) {
    numLevels <- length(levelTables[[j]])
    grids[[j]] <- if (numLevels >= 2L) {
      seq_len(numLevels - 1L) - 0.5
    } else {
      dataCutPoints(data)[[j]]
    }
  }
  grids
}

## Brings a sampler's record of what it derived from its data up to its
## engine; called after creation and after every call that can change a grid,
## recordResponseRange after one that can move only the range.
## The object a caller handed in is never written, the record being on the
## sampler's own copy.
recordDerived <- function(sampler, ptr, records = NULL) {
  if (is.null(records)) {
    records <- .Call(C_dbarts_bartcore_derivedRecords, ptr, TRUE)
  }
  data <- heldData(sampler)
  data@cutPoints <- records$cutPoints
  data@response.range <- records$response.range
  data@forest.calibration <- records$forest.calibration
  data@standardization <- keyStandardization(
    sampler$model,
    data,
    records$standardization
  )
  putHeldData(sampler, data)
  invisible(NULL)
}

## The engine's standardization as a data object records it: keyed by the
## leaf covariates' names, or by their positions where any of those names
## cannot be a key.
keyStandardization <- function(model, data, standardization) {
  if (is.null(standardization)) {
    return(NULL)
  }
  covariates <- leafCovariateNames(model, data)
  standardization[[1L]] <- if (!is.null(covariates) && !anyNA(covariates)) {
    lapply(standardization[[1L]], `names<-`, covariates)
  } else {
    c(
      standardization[[1L]],
      list(columns = as.integer(model@leaf.prior@columns))
    )
  }
  standardization
}

## Brings a sampler's record of the response range, and with standardization
## its leaf covariates' standardization, up to its engine after a call that
## can move them and no grid: a response, offset, weights or active-row change
## with updateScale or updateStandardization, which can run every iteration of
## a larger sampler. A calibration map's anchor and unit are fixed at
## construction, so none of those calls moves them, and the grids, whose read
## grows with the predictors, are not read.
recordResponseRange <- function(
  sampler,
  ptr,
  range = TRUE,
  standardization = FALSE
) {
  records <- .Call(C_dbarts_bartcore_derivedRecords, ptr, FALSE)
  if (
    range &&
      !identical(records$response.range, dataResponseRange(heldData(sampler)))
  ) {
    sampler$dataHeld@response.range <- records$response.range
  }
  if (standardization) {
    keyed <- keyStandardization(
      sampler$model,
      heldData(sampler),
      records$standardization
    )
    if (!identical(keyed, heldData(sampler)@standardization)) {
      sampler$dataHeld@standardization <- keyed
    }
  }
  invisible(NULL)
}

## Stores one channel's names on a data object, keeping the slot NULL when
## neither channel is named.
setDataRowNames <- function(data, channel, names) {
  rowNames <- recordedSlot(data, "rowNames")
  if (identical(rowNames[[channel]], names)) {
    return(data)
  }
  if (is.null(rowNames)) {
    rowNames <- list(train = NULL, test = NULL)
  }
  rowNames[channel] <- list(names)
  data@rowNames <- if (is.null(rowNames$train) && is.null(rowNames$test)) {
    NULL
  } else {
    rowNames
  }
  data
}

## Names the observation margin of an output: a vector's elements, or
## otherwise the margin 'trailing' places before the last (0 when the
## observations are last, 1 when a category, forest or interval axis trails).
## Set in place, so an unshared array is not copied.
nameObservationMargin <- function(x, names, trailing = 0L) {
  if (is.null(names) || is.null(x)) {
    return(x)
  }
  d <- dim(x)
  if (is.null(d)) {
    if (length(x) != length(names)) {
      stop("internal error: row names do not match the observations")
    }
    names(x) <- names
    return(x)
  }
  margin <- length(d) - trailing
  if (d[margin] != length(names)) {
    stop("internal error: row names do not match the observations")
  }
  dn <- dimnames(x)
  if (is.null(dn)) {
    dn <- vector("list", length(d))
  }
  dn[margin] <- list(names)
  dimnames(x) <- dn
  x
}

## Whether a multinomial data object's response was written as a factor (TRUE)
## or as a count matrix (FALSE); NA where it carries no counts, and for an
## object saved before the slot existed.
dataCountsAsFactor <- function(data) {
  if (!methods::.hasSlot(data, "counts.as.factor")) {
    return(NA)
  }
  data@counts.as.factor
}

methods::setMethod(
  "initialize",
  "dbartsData",
  function(.Object, modelMatrices, n.cuts = 100L, sigma = NA_real_) {
    if (!missing(modelMatrices)) {
      dataResponse(.Object) <- modelMatrices$y
      dataPredictors(.Object) <- modelMatrices$x
      # The "varTypes" attribute is the coding channel the package's own
      # matrices carry: one kind per column (0 ordinal, 1 categorical, 2
      # ordered factor) beside the factor codes makeCategoricalModelMatrix
      # writes, and tests use it to reach codings a factor cannot hold. It is
      # honored on a matrix a caller writes by hand but is not a documented
      # argument; a matrix with none is ordinal throughout.
      marked <- attr(modelMatrices$x, "varTypes", exact = TRUE)
      .Object@varTypes <- if (!is.null(marked)) {
        as.integer(marked)
      } else {
        rep.int(ORDINAL_VARIABLE, ncol(dataPredictors(.Object)))
      }
      dataTestRows(.Object) <- modelMatrices$x.test
      dataWeights(.Object) <- modelMatrices$weights
      .Object@weights.test <- modelMatrices$weights.test
      dataOffset(.Object) <- integerToDouble(modelMatrices$offset)
      .Object@offset.test <- integerToDouble(modelMatrices$offset.test)
      dataBases(.Object) <- modelMatrices$bases
      .Object@basis.levels <- modelMatrices$basisLevels
      .Object@counts <- modelMatrices$counts
      # a count matrix as far as this constructor can tell; dbarts() states a
      # factor it one-hot expanded
      .Object@counts.as.factor <- if (is.null(modelMatrices$counts)) {
        NA
      } else {
        FALSE
      }
      .Object@offset.category <- modelMatrices$offset.category
      .Object@offset.category.test <- modelMatrices$offset.category.test
    }

    .Object@n.cuts <- rep_len(as.integer(n.cuts), ncol(dataPredictors(.Object)))
    .Object@sigma <- sigma

    validObject(.Object)
    .Object
  }
)

makeTestModelMatrix <- function(data, newdata) {
  if (dataKeepsFrame(data)) {
    coding <- data@build$coding
    return(validateXTest(
      newdata,
      coding$x,
      missing.seen = coding$missing.seen,
      argument = "newdata"
    ))
  }
  validateXTest(
    newdata,
    dataPredictors(data),
    missing.seen = dataMissingSeen(data),
    argument = "newdata"
  )
}

## A split rule holds a route for NA only on a column that can hold one: its
## training values carry one or, on a sampler, it has been given one since
## ('missing.seen', the data object's record). On a column that never has,
## every rule sends NA down one fixed branch. Refuse rather than answer from a
## route the model never learned.
sourceColumnHasNA <- function(source, j, numColumns, numObservations) {
  column <- predictorSourceColumn(source, j, numColumns, numObservations)
  if (is.list(column)) {
    return(anyNA(column$x) || is.na(column$implicit))
  }
  anyNA(column)
}

sourceHasNA <- function(source) {
  if (inherits(source, "dbartsMixedMatrix")) {
    return(
      any(vapply(source$dense, anyNA, logical(1L))) ||
        (!is.null(source$sparse) && anyNA(sparseValues(source$sparse)))
    )
  }
  if (inherits(source, "dgCMatrix")) {
    return(anyNA(sparseValues(source)))
  }
  anyNA(source)
}

## The predictor columns a test set leaves without a route: missing there,
## complete in training and never seen missing.
unroutableTestColumns <- function(x.test, x.train, missing.seen = NULL) {
  # the whole-object probe short-circuits, so complete test data - the usual
  # case - pays one scan and never touches the training side
  if (!sourceHasNA(x.test)) {
    return(integer(0L))
  }
  # validateXTest has already matched the two sides' column counts by here,
  # so one count serves both
  numColumns <- NCOL(x.test)
  numTest <- NROW(x.test)
  numTrain <- NROW(x.train)
  offending <- integer(0L)
  for (j in seq_len(numColumns)) {
    if (!sourceColumnHasNA(x.test, j, numColumns, numTest)) {
      next
    }
    if (
      isTRUE(missing.seen[j]) ||
        sourceColumnHasNA(x.train, j, numColumns, numTrain)
    ) {
      next
    }
    offending <- c(offending, j)
  }
  offending
}

## The test rows missing a value in any of 'columns', read off the stored
## entries so that a sparse container is never densified.
testRowsMissingIn <- function(x.test, columns) {
  numTest <- NROW(x.test)
  numColumns <- NCOL(x.test)
  rows <- rep_len(FALSE, numTest)
  for (j in columns) {
    column <- predictorSourceColumn(x.test, j, numColumns, numTest)
    if (!is.list(column)) {
      rows <- rows | is.na(column)
    } else if (is.na(column$implicit)) {
      missingRows <- rep_len(TRUE, numTest)
      missingRows[column$i + 1L] <- is.na(column$x)
      rows <- rows | missingRows
    } else {
      rows[column$i[is.na(column$x)] + 1L] <- TRUE
    }
  }
  rows
}

unroutableTestRows <- function(x.test, x.train, missing.seen = NULL) {
  testRowsMissingIn(
    x.test,
    unroutableTestColumns(x.test, x.train, missing.seen)
  )
}

## Labels predictor columns by name, or by position when training had none.
testColumnLabels <- function(columns, x.train) {
  predictorNames <- colnames(x.train)
  labels <- if (is.null(predictorNames)) {
    paste0("column ", columns)
  } else {
    paste0("'", predictorNames[columns], "'")
  }
  shown <- labels[seq_len(min(5L, length(labels)))]
  paste0(
    toString(shown),
    if (length(labels) > 5L) {
      paste0(" and ", length(labels) - 5L, " more column(s)")
    }
  )
}

## 'naActionHint' is set by the predict methods, whose callers can choose
## another na.action; the sampler's methods keep the default and say nothing.
refuseTestMissingness <- function(
  x.test,
  x.train,
  naActionHint = FALSE,
  missing.seen = NULL
) {
  offending <- unroutableTestColumns(x.test, x.train, missing.seen)
  # every NA sits in a column that carried training NAs: every one has a
  # learned route, and nothing is refused
  if (length(offending) == 0L) {
    return(invisible(NULL))
  }
  stop(
    "test predictors have missing values in ",
    testColumnLabels(offending, x.train),
    ", which carried none in training: a split rule learns a route for NA ",
    "only on a column that had missing values when the trees were grown, ",
    "so these rows have no route to take",
    if (naActionHint) {
      paste0(
        "; use na.action = na.pass to return NA for them, or na.omit to ",
        "drop them"
      )
    }
  )
}

## The predict methods' 'na.action' (dec-B34): a function or its name, with
## NULL applying no action, which on new data gives the default's result - the
## option is never consulted.
resolvePredictNaAction <- function(na.action) {
  if (is.null(na.action)) {
    return(na.keepPredictors)
  }
  if (is.character(na.action) && length(na.action) == 1L) {
    return(match.fun(na.action))
  }
  if (!is.function(na.action)) {
    stop("'na.action' must be a function, the name of one, or NULL")
  }
  na.action
}

## A per-row 'offset' or 'weights' channel given to predict has no route an
## na.action can assign it but its own (dec-A89): a length-one value recycles
## and is out of scope, unconditionally refused if NA since there is then no
## row for na.action to drop; anything else must match newdata's rows, and a
## row with a missing cell anywhere in it (a flat NA, or any NA in a category
## offset's row) joins the incomplete-row set resolvePredictRows resolves.
## Returns a logical vector, or NULL when the channel is absent or complete.
predictChannelIncomplete <- function(value, n, argument) {
  if (is.null(value)) {
    return(NULL)
  }
  if (is.null(dim(value)) && length(value) == 1L) {
    if (anyNA(value)) {
      stop("'", argument, "' has missing values")
    }
    return(NULL)
  }
  if (NROW(value) != n) {
    stop("'", argument, "' must have the same number of rows as 'newdata'")
  }
  incomplete <- if (length(dim(value)) < 2L) {
    is.na(value)
  } else {
    rowSums(is.na(value)) > 0L
  }
  if (!any(incomplete)) NULL else incomplete
}

## The refusal a 'channels' entry earns when na.action keeps every row
## despite it (dec-A89): unlike a predictor, an offset or weight is never
## routable, so a survivor is refused outright, with the same hint
## refuseTestMissingness gives a predictor's.
refuseExtraMissingness <- function(extra, naActionHint, labels = NULL) {
  for (name in names(extra)) {
    if (any(extra[[name]])) {
      stop(
        extraMissingSubject(name, labels),
        " missing values",
        if (naActionHint) {
          paste0(
            "; use na.action = na.pass to return NA for them, or na.omit ",
            "to drop them"
          )
        },
        labels[[name]]$remedy
      )
    }
  }
  invisible(NULL)
}

## How a refusal names a missing 'extra' channel: "'name' has", or the
## subject and verb 'labels' gives it, with the remedy that closes it (a
## binomial's response columns, dec-B641).
extraMissingSubject <- function(name, labels = NULL) {
  subject <- labels[[name]]$subject
  if (is.null(subject)) paste0("'", name, "' has") else subject
}

## Joins quoted names in prose: one alone, or every name but the last
## comma-separated with "and" before it.
quotedNameList <- function(names) {
  joinNames(paste0("'", names, "'"))
}

joinNames <- function(quoted) {
  if (length(quoted) <= 1L) {
    return(quoted)
  }
  paste0(
    paste(quoted[-length(quoted)], collapse = ", "),
    " and ",
    quoted[length(quoted)]
  )
}

## The same, for a list that can be long: the first 'max' names, then a count
## of the rest. A message that names every level of a factor with thousands
## of them runs past R's limit on one and is cut mid-list. 'comma' keeps a
## list that fits as a plain comma-separated one.
quotedLevelList <- function(names, max = 5L, width = 40L, comma = FALSE) {
  names <- unique(names)
  shown <- names[seq_len(min(length(names), max))]
  # a label past 'width' characters is cut, so five of them cannot run the
  # message past the limit either; a missing label is shown as R prints one
  size <- nchar(shown, "chars", allowNA = TRUE)
  long <- !is.na(size) & size > width
  shown[long] <- paste0(substr(shown[long], 1L, width - 3L), "...")
  quoted <- ifelse(is.na(shown), "<NA>", paste0("'", shown, "'"))
  if (length(names) <= max) {
    return(if (comma) paste(quoted, collapse = ", ") else joinNames(quoted))
  }
  paste0(
    paste(quoted, collapse = ", "),
    " and ",
    length(names) - max,
    " more"
  )
}

## na.fail's refusal, naming whichever of the predictor columns and the
## 'extra' channels (dec-A89) carried a missing value.
refuseNaFail <- function(x.test, x.train, extra, labels = NULL) {
  columns <- Filter(
    function(j) any(testRowsMissingIn(x.test, j)),
    seq_len(NCOL(x.test))
  )
  channels <- Filter(function(name) any(extra[[name]]), names(extra))
  parts <- character(0L)
  if (length(columns) > 0L) {
    parts <- c(
      parts,
      paste0(
        "test predictors have missing values in ",
        testColumnLabels(columns, x.train)
      )
    )
  }
  labeled <- channels[channels %in% names(labels)]
  channels <- setdiff(channels, labeled)
  if (length(channels) > 0L) {
    parts <- c(
      parts,
      paste0(
        quotedNameList(channels),
        if (length(channels) > 1L) {
          " have missing values"
        } else {
          " has missing values"
        }
      )
    )
  }
  for (name in labeled) {
    parts <- c(
      parts,
      paste0(extraMissingSubject(name, labels), " missing values")
    )
  }
  stop(paste(parts, collapse = "; "), ", which na.action = na.fail refuses")
}

## Which rows of a coded test set a predict method answers (dec-B34). The
## incomplete-row set is the union of an unroutable predictor and a missing
## 'extra' channel (offset, weights; dec-A89), named by 'channels' in
## preparePredictRows. na.pass drops only those rows and pads them back;
## na.fail refuses any of them, by name; every other function is applied to a
## one-column frame that is NA on the incomplete rows, as applyNaActionToXY
## does for the matrix interface, and whatever it keeps then meets the
## default's refusal; 'labels' gives a channel its own words there
## (extraMissingSubject). Returns the logical 'keep' and whether the dropped
## rows 'pad' back as NA, or NULL when every row is answered as it stands.
resolvePredictRows <- function(
  na.action,
  x.test,
  x.train,
  extra = list(),
  missing.seen = NULL,
  labels = NULL
) {
  numTest <- NROW(x.test)
  extraDropped <- Reduce(`|`, extra, rep_len(FALSE, numTest))
  if (identical(na.action, stats::na.pass)) {
    dropped <- unroutableTestRows(x.test, x.train, missing.seen) | extraDropped
    if (!any(dropped) && numTest > 0L) {
      return(NULL)
    }
    return(list(keep = !dropped, pad = TRUE))
  }
  hasNA <- sourceHasNA(x.test) || any(extraDropped)
  if (identical(na.action, stats::na.fail)) {
    if (hasNA) {
      refuseNaFail(x.test, x.train, extra, labels)
    }
    return(if (numTest == 0L) list(keep = logical(0L), pad = FALSE))
  }
  if (!hasNA) {
    # a function passes a complete frame through unchanged
    return(if (numTest == 0L) list(keep = logical(0L), pad = FALSE))
  }
  incomplete <- testRowsMissingIn(x.test, seq_len(NCOL(x.test))) | extraDropped
  frame <- data.frame(predictors = ifelse(incomplete, NA_real_, 0.0))
  kept <- stats::model.frame(~predictors, frame, na.action = na.action)
  omit <- attr(kept, "na.action")
  # read off the kept rows' names, so a function that drops rows without
  # recording them is still followed
  keep <- rownames(frame) %in% rownames(kept)
  # the default's refusal, on the rows kept
  if (all(keep)) {
    refuseTestMissingness(x.test, x.train, naActionHint = TRUE, missing.seen)
    refuseExtraMissingness(extra, naActionHint = TRUE, labels)
    return(NULL)
  }
  refuseTestMissingness(
    x.test[keep, , drop = FALSE],
    x.train,
    naActionHint = TRUE,
    missing.seen
  )
  refuseExtraMissingness(
    lapply(extra, `[`, keep),
    naActionHint = TRUE,
    labels
  )
  list(keep = keep, pad = inherits(omit, "exclude"))
}

## The record padPredictedRows reads, from resolvePredictRows's answer over
## 'names', the rows' names.
keptRowsRecord <- function(resolved, names) {
  keep <- resolved$keep
  list(
    n = length(keep),
    keep = keep,
    pad = resolved$pad,
    names = names,
    keptNames = if (any(keep)) names[keep],
    placeholder = !any(keep)
  )
}

## The shared front of every predict method: codes newdata once, resolves its
## rows under 'na.action' - which a missing 'channels' entry (offset,
## weights) marks incomplete exactly as an unroutable predictor does
## (dec-A89) - and returns the rows to predict. When none survives, or
## newdata has none, the fit's first training row stands in and the caller
## slices its answer away, so the result keeps the draw dimensions (dec-B34).
preparePredictRows <- function(
  newdata,
  x.train,
  na.action,
  channels = NULL,
  missing.seen = NULL,
  labels = NULL,
  computed = NULL
) {
  if (missing(newdata) || is.null(newdata)) {
    stop("newdata cannot be NULL")
  }
  rowNames <- observationRowNames(newdata)
  refuseMatrixOfCodes(newdata, x.train, "'newdata'")
  x <- validateXTest(
    newdata,
    x.train,
    refuseMissing = FALSE,
    argument = "newdata",
    computed = computed
  )
  extra <- list()
  for (name in names(channels)) {
    incomplete <- predictChannelIncomplete(channels[[name]], NROW(x), name)
    if (!is.null(incomplete)) {
      extra[[name]] <- incomplete
    }
  }
  resolved <- resolvePredictRows(
    resolvePredictNaAction(na.action),
    x,
    x.train,
    extra,
    missing.seen,
    labels
  )
  if (is.null(resolved)) {
    return(list(
      x = x,
      newdata = newdata,
      n = NROW(x),
      keptNames = rowNames,
      computed = computed
    ))
  }
  result <- keptRowsRecord(resolved, rowNames)
  result$computed <- computed
  if (result$placeholder) {
    result$x <- suppressTestMatchWarnings(validateXTest(
      x.train[1L, , drop = FALSE],
      x.train,
      refuseMissing = FALSE
    ))
  } else {
    result$x <- x[result$keep, , drop = FALSE]
    result$newdata <- if (is.null(dim(newdata))) {
      newdata
    } else {
      newdata[result$keep, , drop = FALSE]
    }
  }
  result
}

suppressTestMatchWarnings <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) invokeRestart("muffleWarning")
  )
}

## A per-row input at the rows preparePredictRows kept: a length-one value
## recycles and passes through, anything else must match newdata's rows. A
## placeholder row takes 'stub'. Missingness in a per-row value is resolved
## upstream, in preparePredictRows's 'channels' (dec-A89): a row that reaches
## here survived na.action, so it carries none of its own.
subsetPredictInput <- function(value, rows, argument, stub = NULL) {
  if (is.null(rows$keep)) {
    return(value)
  }
  if (rows$placeholder) {
    return(stub)
  }
  if (is.null(value)) {
    return(NULL)
  }
  if (is.null(dim(value)) && length(value) == 1L) {
    return(value)
  }
  if (NROW(value) != rows$n) {
    stop(
      "'",
      argument,
      "' must have the same number of rows as 'newdata'"
    )
  }
  if (length(dim(value)) < 2L) {
    value[rows$keep]
  } else {
    value[rows$keep, , drop = FALSE]
  }
}

## The same for 'bases', a bare value or one entry per forest.
subsetPredictBases <- function(bases, rows, stub) {
  if (!is.list(bases) || is.data.frame(bases) || !isFALSE(rows$placeholder)) {
    return(subsetPredictInput(bases, rows, "bases", stub))
  }
  lapply(bases, subsetPredictInput, rows = rows, argument = "bases")
}

## Puts a predicted result back on newdata's rows: under na.exclude and
## na.pass the dropped rows return as NA in place, under anything else they
## stay dropped, and a placeholder's answer is cut to zero width or all NA.
## The row margin is the first ('first') or the one 'trailing' places before
## the last. The "s" attribute, laid out as draws by rows, goes the same way.
padPredictedRows <- function(x, rows, trailing = 0L, first = FALSE) {
  if (is.null(rows$keep) || (!rows$pad && !rows$placeholder)) {
    return(x)
  }
  index <- if (rows$pad) {
    index <- rep_len(NA_integer_, rows$n)
    if (!rows$placeholder) {
      index[rows$keep] <- seq_len(sum(rows$keep))
    }
    index
  } else {
    integer(0L)
  }
  names <- if (rows$pad) rows$names else rows$names[rows$keep]
  s <- attr(x, "s")
  d <- dim(x)
  if (is.null(d)) {
    x <- x[index]
    names(x) <- names
  } else {
    margin <- if (first) 1L else length(d) - trailing
    indices <- rep(list(quote(expr = )), length(d))
    indices[[margin]] <- index
    x <- do.call(`[`, c(list(x), indices, list(drop = FALSE)))
    dn <- dimnames(x)
    if (!is.null(dn) || !is.null(names)) {
      if (is.null(dn)) {
        dn <- vector("list", length(d))
      }
      dn[margin] <- list(names)
      dimnames(x) <- dn
    }
  }
  # an "s" attribute shares the value's layout: draws, or a band per row
  if (!is.null(s)) {
    attr(x, "s") <- padPredictedRows(s, rows, first = first)
  }
  x
}

## Leaves R's generator exactly as it was found, removing '.Random.seed' again
## when it was absent: a placeholder row's answer is discarded, and so is any
## draw it made. Returns the restoring function for on.exit.
protectRandomSeed <- function() {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  seed <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  function() {
    if (had) {
      assign(".Random.seed", seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
}

## The names an expression reads as data: its symbols, less the function in
## each call, the pieces of a pkg::name reference and what follows a '$' or
## '@', which `withParts` adds, d$z, with a string that indexes, d[["z"]] or
## d[, "z"]. A function written out in it reads those of its
## body and of its arguments' defaults that are neither its arguments nor
## assigned there.
expressionDataNames <- function(expr, withParts = FALSE) {
  if (is.symbol(expr)) {
    name <- as.character(expr)
    return(if (nzchar(name)) name)
  }
  if (!is.call(expr)) {
    return(NULL)
  }
  head <- expr[[1L]]
  if (is.symbol(head) && as.character(head) %in% c("::", ":::")) {
    return(NULL)
  }
  if (identical(head, as.name("function"))) {
    parts <- c(as.list(expr[[2L]]), expr[[3L]])
    own <- c(names(expr[[2L]]), unlist(lapply(parts, namesAssigned)))
    return(setdiff(unlist(lapply(parts, expressionDataNames, withParts)), own))
  }
  arguments <- as.list(expr)[-1L]
  if (!withParts && is.symbol(head) && as.character(head) %in% c("$", "@")) {
    arguments <- arguments[1L]
  }
  isIndex <- is.symbol(head) && as.character(head) %in% c("[[", "[")
  unique(c(
    if (is.call(head)) expressionDataNames(head, withParts),
    if (withParts && isIndex) unlist(Filter(is.character, arguments[-1L])),
    unlist(
      lapply(arguments, expressionDataNames, withParts),
      use.names = FALSE
    )
  ))
}

## The function a call names, as a stored expression resolves it with no
## environment: a base function by its own name, a package function as
## pkg::name, and either by the function itself where the name is not its own,
## f after f <- exp. A function from no package is refused by name, since nothing
## would carry it to another session.
qualifyFunctionName <- function(head, env) {
  name <- as.character(head)
  fn <- get0(name, envir = env, mode = "function")
  if (is.null(fn)) {
    return(head)
  }
  if (!isPackageCode(fn)) {
    stop(
      "the formula calls '",
      name,
      "', a function from no package; a fit stores its formula without ",
      "the environment that function lives in, so compute the column in ",
      "'data' instead"
    )
  }
  fnEnv <- environment(fn)
  # a generic that attaching a package made of a function of another is that
  # function still
  if (methods::is(fn, "genericFunction")) {
    fnEnv <- asNamespace(fn@package)
    fn <- get0(name, envir = fnEnv, mode = "function", ifnotfound = fn)
  }
  if (
    is.primitive(fn) ||
      identical(fnEnv, baseenv()) ||
      identical(fnEnv, .BaseNamespaceEnv)
  ) {
    return(if (identical(get0(name, envir = baseenv()), fn)) head else fn)
  }
  package <- getNamespaceName(fnEnv)
  if (identical(package, "base")) {
    return(head)
  }
  if (!identical(get0(name, envir = fnEnv, inherits = FALSE), fn)) {
    return(fn)
  }
  call(
    if (name %in% getNamespaceExports(fnEnv)) "::" else ":::",
    as.name(package),
    as.name(name)
  )
}

## The names an expression has as its own, `a` in { a <- o; a * 2 }; `<<-` gives
## it none.
namesAssigned <- function(expr) {
  if (!is.call(expr) || identical(expr[[1L]], as.name("function"))) {
    return(NULL)
  }
  assigns <- is.symbol(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% c("<-", "=", "for") &&
    is.symbol(expr[[2L]])
  c(
    if (assigns) as.character(expr[[2L]]),
    unlist(lapply(as.list(expr)[-1L], namesAssigned))
  )
}

## Whether `name`, called in a function that has the names `own`, is a package's
## function.
isPackagesOwn <- function(name, own, env) {
  fn <- if (!name %in% own) get0(name, envir = env, mode = "function")
  !is.null(fn) && isPackageCode(fn)
}

## `expr` with every function call qualified (qualifyFunctionName), so that it
## evaluates with no environment but base; `functions` are the variables that
## hold a function, `f` in sapply(x, f). In a function written out its arguments
## and the names it assigns stay, and so does a function from no package, which
## the caller finds by the value it then lacks.
qualifyFunctions <- function(expr, env, functions = character()) {
  qualify <- function(e, own = NULL) {
    if (is.symbol(e)) {
      if (as.character(e) %in% setdiff(functions, own)) {
        e <- qualifyFunctionName(e, env)
      }
      return(e)
    }
    if (!is.call(e)) {
      return(e)
    }
    head <- e[[1L]]
    if (is.symbol(head) && as.character(head) %in% c("::", ":::")) {
      return(e)
    }
    if (identical(head, as.name("function"))) {
      parts <- c(as.list(e[[2L]]), e[[3L]])
      own <- c(own, names(e[[2L]]), unlist(lapply(parts, namesAssigned)), "")
      arguments <- as.list(e[[2L]])
      isEmpty <- vapply(arguments, identical, NA, quote(expr = ))
      arguments[!isEmpty] <- lapply(arguments[!isEmpty], qualify, own)
      arguments <- if (length(arguments) > 0L) as.pairlist(arguments)
      # without the record of its source, which has other code
      return(as.call(list(head, arguments, qualify(e[[3L]], own))))
    }
    positions <- seq_along(e)[-1L]
    if (is.symbol(head) && as.character(head) %in% c("$", "@")) {
      positions <- 2L
    }
    if (!is.symbol(head)) {
      e[[1L]] <- qualify(head, own)
    } else if (is.null(own) || isPackagesOwn(as.character(head), own, env)) {
      e[[1L]] <- qualifyFunctionName(head, env)
    }
    for (i in positions) {
      if (!identical(e[[i]], quote(expr = ))) {
        e[i] <- list(qualify(e[[i]], own))
      }
    }
    e
  }
  qualify(expr)
}

## Which rows of `value` are those of `all`, two values of one expression, NA
## where the two are not of one shape, or are lists that differ. A basis is
## built by matrix products, whose rounding depends on the order of the rows.
sameRows <- function(value, all) {
  n <- NROW(all)
  if (NROW(value) != n || NCOL(value) != NCOL(all)) {
    return(NA)
  }
  if (is.list(value) || is.list(all)) {
    return(if (identical(value, all)) rep_len(TRUE, n) else NA)
  }
  numeric <- is.numeric(value) && is.numeric(all)
  value <- as.vector(value)
  all <- as.vector(all)
  if (identical(value, all)) {
    return(rep_len(TRUE, n))
  }
  same <- value == all
  if (numeric) {
    allowed <- apply(matrix(all, n), 2L, function(x) {
      x <- x[is.finite(x)]
      if (length(x) == 0L) 0 else 1e-8 * diff(range(x)) + 1e-14 * max(abs(x))
    })
    same <- same | abs(value - all) <= rep(allowed, each = n)
  }
  same <- (is.na(value) & is.na(all)) | (!is.na(same) & same)
  rowSums(matrix(!same, n)) == 0
}

rowsOf <- function(x, rows) {
  others <- length(dim(x)) - 1L
  if (others < 1L) {
    x[rows]
  } else if (others == 1L) {
    x[rows, , drop = FALSE]
  } else {
    do.call(`[`, c(list(x, rows), rep(list(TRUE), others), drop = FALSE))
  }
}

## `values` with those named in `moved` that have `n` rows at the rows `rows`.
moveRows <- function(values, moved, rows, n) {
  values[moved] <- lapply(values[moved], function(x) {
    if (NROW(x) == n) rowsOf(x, rows) else x
  })
  values
}

## Whether leaving out a row leaves out one of `n` values, where `countWithout`
## gives how many there are without a row, 0 for none to be had. That is no
## answer, as where the row has the only value of a level, and another row is
## left out. `columns` are the variables the row is left out of.
losesOne <- function(countWithout, columns, n) {
  for (row in unique(c(1L, n, n %/% 2L + 1L))) {
    count <- countWithout(row)
    if (count > 0L) {
      return(count == n - 1L)
    }
  }
  row <- repeatedRow(columns, n)
  !is.null(row) && countWithout(row) == n - 1L
}

## The parts of an object that may have values, which countValues, hasRows and
## blankRows all go over: its elements, and its attributes (valuesBeside), the
## slots of an S4 object among them. A list's are those with its class off, since
## a class may have elements of its own class, as POSIXlt has. A function has
## none, and what encloses an environment is no part of it. A call with nothing
## but numbers and strings written in it, seq(0.1, 6, 0.1), has the values it
## makes: given `n`, only where they are as many, since a grid of another length
## has none for each of `n` rows.
elementsOf <- function(x, n = NULL) {
  if (is.environment(x)) {
    if (identical(topenv(x), x) && !identical(x, globalenv())) {
      # a package's
      return(NULL)
    }
    # the class of a reference object has none of its values
    bound <- setdiff(ls(x, all.names = TRUE, sorted = FALSE), ".refClassDef")
    # an active binding or a promise may stop, which hides none of the others
    structure(
      lapply(bound, function(name) {
        tryCatch(get(name, envir = x, inherits = FALSE), error = function(e) {
          NULL
        })
      }),
      names = bound
    )
  } else if (isWrittenOut(x)) {
    made <- tryCatch(eval(x, baseenv()), error = function(e) NULL)
    isOther <- !is.null(n) && is.atomic(made) && length(made) != n
    if (isOther) codeOf(x) else list(made)
  } else if (is.call(x) || is.pairlist(x)) {
    codeOf(x)
  } else if (is.list(x) || is.expression(x)) {
    as.list(unclass(x))
  }
}

## Whether a call has nothing but numbers and strings written in it, and only
## makes values of them: 1:60, rep(0:1, each = 30), paste0("x", 1), or names an
## attached table, as.environment("rates").
isWrittenOut <- function(x) {
  makers <- c(
    c("(", "+", "-", "*", "/", "^", ":", "c"),
    c("paste", "paste0", "sprintf"),
    c("seq", "seq.int", "seq_len", "rep", "rep.int", "rep_len", "gl"),
    "as.environment"
  )
  is.call(x) &&
    is.symbol(x[[1L]]) &&
    as.character(x[[1L]]) %in% makers &&
    all(vapply(
      as.list(x)[-1L],
      function(part) {
        is.atomic(part) || isWrittenOut(part)
      },
      NA
    ))
}

## The pieces of a call, without the record of its source.
codeOf <- function(x) {
  code <- as.list(x)
  # a formula's are its class and more
  attributes(code) <- NULL
  Filter(function(part) !isEmpty(part) && !inherits(part, "srcref"), code)
}

## Whether `x` is the empty name that an argument with no default has.
isEmpty <- function(x) identical(x, quote(expr = ))

## The attributes of an object but for those that arrange or name its values or
## record its source.
valuesBeside <- function(x) {
  beside <- attributes(x)
  arranging <- c("names", "dim", "dimnames", "row.names", "levels", "tsp")
  source <- c("srcref", "srcfile", "wholeSrcref", ".Environment")
  beside[!names(beside) %in% c(arranging, source, "class", ".internal.selfref")]
}

## Whether `is` holds for `x` or a part of it at any depth, but for a package's
## own functions. `seen` has as keys the environments and functions gone over.
## It goes by depth and does not call itself: a chain of environments may be long.
anyPart <- function(x, is, n) {
  seen <- utils::hashtab()
  isNew <- function(part) {
    if (!is.environment(part) && !is.function(part)) {
      return(!isEmpty(part))
    }
    isKnown <- (is.function(part) && isPackageCode(part)) ||
      utils::gethash(seen, part, FALSE)
    if (!isKnown) {
      utils::sethash(seen, part, TRUE)
    }
    !isKnown
  }
  parts <- Filter(isNew, list(x))
  while (length(parts) > 0L) {
    for (part in parts) {
      if (is(part)) {
        return(TRUE)
      }
    }
    within <- lapply(parts, function(part) {
      c(elementsOf(part, n), valuesBeside(part))
    })
    parts <- Filter(isNew, unlist(within, recursive = FALSE, use.names = FALSE))
  }
  FALSE
}

## How many values there are in `x` that may be those of rows; Inf for what
## cannot be bounded: an environment, an S4 object or a function that is no
## package's own.
countValues <- function(x, n) {
  count <- 0
  anyPart(
    x,
    function(part) {
      count <<- count +
        if (is.atomic(part) && !isS4(part)) {
          length(part)
        } else if (is.null(part) || is.list(part) || is.language(part)) {
          0
        } else {
          Inf
        }
      count == Inf
    },
    n
  )
  count
}

## The dimensions of an object that may have a value for each row, or its length
## where it has none.
sizesOf <- function(x) {
  isTable <- is.atomic(x) || (is.list(x) && !is.object(x)) || isS4(x)
  if (isTable && !is.environment(x)) {
    if (is.null(dim(x))) length(x) else dim(x)
  }
}

## Whether `x` has a value for each of `n` rows, itself or in a part of it. A size
## that cannot be had, of a closed file, is none. With `>=` for `is`, or more.
hasRows <- function(x, n, is = `==`) {
  hasSize <- function(part) {
    sizes <- tryCatch(sizesOf(part), error = function(e) NULL)
    any(is(sizes, n), na.rm = TRUE)
  }
  anyPart(x, hasSize, n)
}

## Whether a column of `n` rows could stand for `x`, of any number for NULL.
isColumn <- function(x, n = NULL) {
  (is.atomic(x) || isS4(x) || inherits(x, "POSIXlt")) &&
    (is.null(n) || NROW(x) == n)
}

## `x` with NA for `rows` in each part of it that has a value for each of `n`
## rows, or more. Functions, S4 objects and calls stay as they are. `made` has
## the environments made again.
blankRows <- function(x, rows, n, made = utils::hashtab()) {
  if (is.environment(x)) {
    place <- utils::gethash(made, x)
    if (is.null(place)) {
      place <- utils::sethash(made, x, new.env(parent = x))
      list2env(lapply(elementsOf(x), blankRows, rows, n, made), place)
      if (!isS4(x)) {
        attributes(place) <- attributes(x)
      }
    }
    return(place)
  }
  if (is.pairlist(x) || isS4(x) || !(is.atomic(x) || is.list(x))) {
    return(x)
  }
  beside <- lapply(valuesBeside(x), blankRows, rows, n, made)
  if (is.list(x)) {
    parts <- lapply(elementsOf(x), blankRows, rows, n, made)
    attributes(parts) <- attributes(x)
    x <- parts
  }
  for (name in names(beside)) {
    attr(x, name) <- beside[[name]]
  }
  sizes <- sizesOf(x)
  along <- c(rev(which(sizes == n)), which(sizes > n))[1L]
  if (is.na(along)) {
    return(x)
  }
  at <- rep(list(TRUE), length(sizes))
  at[[along]] <- rows
  do.call(`[<-`, c(list(x), at, list(value = NA)))
}

## The names of the functions an expression calls, `c` in ifelse(x > 0, c, c(1, 2))
## though a variable has the name too.
functionsNamed <- function(expr) {
  if (!is.call(expr) && !is.pairlist(expr)) {
    return(character())
  }
  head <- if (is.call(expr)) expr[[1L]]
  unique(c(
    if (is.symbol(head)) as.character(head),
    unlist(lapply(as.list(expr), functionsNamed), use.names = FALSE)
  ))
}

## The names by which code reads what it does not show: an environment it takes
## whole.
waysUnseen <- c(
  ".GlobalEnv",
  "globalenv",
  "global_env",
  "topenv",
  "parent.frame",
  "sys.frame"
)

## Those by which it reads a variable that it need not have written as one.
waysByString <- c("get", "get0", "mget", "dynGet", "eval", "evalq")

## What an expression reads of the global environment or the options where the
## name is written out, globalenv()$k, get("k", globalenv()), getOption("k"), a
## list of the values; NULL where it reads otherwise by way of what it does not
## show, or reads a function or nothing there.
readByName <- function(expr) {
  ways <- c(waysUnseen, "getOption", "options", ".Options")
  values <- list()
  # whether it is all read by name
  walk <- function(x) {
    if (is.symbol(x)) {
      # `options` alone is a variable of the user's
      return(!as.character(x) %in% setdiff(ways, "options"))
    } else if (!is.call(x) && !is.pairlist(x)) {
      return(TRUE)
    }
    parts <- lapply(codeOf(x), withoutPackage)
    head <- if (is.call(x) && is.symbol(parts[[1L]])) as.character(parts[[1L]])
    isOption <- identical(head, "getOption") && length(parts) > 1L
    if (isOption && is.character(parts[[2L]])) {
      value <- getOption(parts[[2L]])
      values <<- c(values, list(value))
      # it may have a default
      return(!is.function(value) && all(vapply(parts[-(1:2)], walk, NA)))
    }
    if (length(parts) == 3L && isTRUE(head %in% c("$", "[[", "get", "get0"))) {
      isGet <- head %in% c("get", "get0")
      from <- deparse(parts[[if (isGet) 3L else 2L]])[1L]
      name <- parts[[if (isGet) 2L else 3L]]
      from <- switch(
        sub("^.*::", "", from),
        .GlobalEnv = ,
        `globalenv()` = ,
        `global_env()` = globalenv(),
        .Options = ,
        `options()` = list2env(options(), parent = emptyenv())
      )
      if (
        !is.null(from) &&
          (is.character(name) || (head == "$" && is.symbol(name)))
      ) {
        value <- get0(as.character(name), envir = from, inherits = isGet)
        values <<- c(values, list(value))
        return(!is.null(value) && !is.function(value))
      }
    }
    if (identical(head, "options")) {
      if (length(parts) == 1L) {
        # all of them
        return(FALSE)
      }
      # options("k") reads, options(digits = 4) and options(old) set
      asked <- parts[-1L][vapply(parts[-1L], is.character, NA)]
      if (is.null(names(x)) && length(asked) > 0L) {
        read <- options(unlist(asked))
        values <<- c(values, read)
        return(!any(vapply(read, is.function, NA)))
      }
    }
    all(vapply(parts, walk, NA))
  }
  if (!any(ways %in% all.names(expr)) || walk(expr)) values
}

## base::get as get.
withoutPackage <- function(x) {
  if (is.call(x) && identical(x[[1L]], quote(`::`))) x[[3L]] else x
}

## The calls that give one value for each that they are given.
arithmeticCalls <- c(
  c("(", "+", "-", "*", "/", "^", "%%", "%/%"),
  c("==", "!=", "<", "<=", ">", ">=", "!", "&", "|"),
  c("pmin", "pmax", "sqrt", "exp", "log", "abs")
)

## Whether an expression is no more than those, of single numbers and of the
## `values` of its variables, numbers alone or for each of `n` rows.
isArithmetic <- function(expr, values, n, place) {
  if (is.call(expr)) {
    name <- deparse1(expr[[1L]])
    return(
      name %in%
        c(arithmeticCalls, "I") &&
        identical(get(name, place, mode = "function"), get(name, baseenv())) &&
        all(vapply(expr[-1L], isArithmetic, NA, values, n, place))
    )
  }
  x <- if (is.symbol(expr)) values[[as.character(expr)]] else expr
  is.numeric(x) &&
    is.null(attributes(x)) &&
    length(x) %in% c(1L, if (is.symbol(expr)) n)
}

## A bound on how many values an expression makes by the numbers written in it,
## 60 or more for 1:60 and rep(0:1, each = 30). A number that is an operand
## alone, x * 100, or is compared with or chosen, ifelse(x > 100, 2, 1), makes
## one; `inCall` says that it is in a call where it may say how many.
valuesMade <- function(expr, inCall = FALSE) {
  if (!is.call(expr)) {
    size <- max(length(expr), 1)
    return(
      if (inCall && is.numeric(expr)) {
        max(size, abs(expr[is.finite(expr)])) + 1
      } else {
        size
      }
    )
  }
  elementwise <- c(arithmeticCalls, "{", "&&", "||", "if", "ifelse", "round")
  head <- expr[[1L]]
  inCall <- inCall ||
    !(is.symbol(head) && as.character(head) %in% elementwise)
  if (identical(head, as.name("function"))) {
    parts <- c(as.list(expr[[2L]]), expr[[3L]])
  } else {
    parts <- as.list(expr)
  }
  made <- vapply(parts, valuesMade, 0, inCall)
  isPower <- inCall && identical(head, as.name("^"))
  if (isPower && length(all.names(expr, functions = FALSE)) == 0L) {
    made[2L]^made[3L]
  } else {
    prod(made)
  }
}

## The variables an expression evaluated in `place` could reach by a name: those
## of `place` and of what encloses it, up to the workspace, and of the tables
## attached. A package's own are not among them, but the workspace is in reach of
## its functions too.
reachableNames <- function(place) {
  names <- character()
  while (!identical(place, emptyenv())) {
    if (isNamespace(place)) {
      place <- globalenv()
    }
    names <- c(names, ls(place, all.names = TRUE, sorted = FALSE))
    if (identical(place, globalenv())) {
      attached <- grep(
        "^package:|^tools:|^Autoloads$",
        search()[-1L],
        invert = TRUE
      )
      for (position in attached + 1L) {
        attachedNames <- ls(as.environment(position), all.names = TRUE)
        names <- c(names, attachedNames)
      }
      break
    }
    place <- parent.env(place)
  }
  setdiff(names, ".Random.seed")
}

## The strings written in an expression or a list of them.
stringsOf <- function(x) {
  if (is.character(x)) {
    x
  } else if (is.call(x) || is.pairlist(x) || is.list(x)) {
    unlist(lapply(elementsOf(x), stringsOf), use.names = FALSE)
  }
}

## Whether code may read the variables that its strings name: it has one of
## waysByString, do.call("get", ...) among them, or makes a formula. Without one a
## string that is a variable's name may be a level, a == "treated".
readsByString <- function(expr) {
  ways <- c(waysByString, "as.formula", "formula", "reformulate")
  any(ways %in% c(all.names(expr), stringsOf(expr)))
}

## The variables an expression could reach that a string names, as in get("v") or
## eval(str2lang("v * 2")): one written in it, or in a variable it reads,
## `values`.
namesByString <- function(expr, values, place) {
  strings <- unique(unlist(lapply(c(list(expr), values), stringsOf)))
  strings <- strings[!is.na(strings) & nzchar(strings)]
  if (length(strings) == 0L) {
    return(character())
  }
  code <- grepl("[^[:alnum:]._]", strings) & grepl("[[:alpha:].]", strings)
  inCode <- lapply(strings[code], function(string) {
    tryCatch(all.vars(str2lang(string)), error = function(e) NULL)
  })
  intersect(c(strings, unlist(inCode)), reachableNames(place))
}

## Whether a function is a package's own, a generic that attaching another package
## made of one, as Matrix does of mean, among them.
isPackageCode <- function(x) {
  if (methods::is(x, "genericFunction")) {
    return(isNamespaceLoaded(x@package))
  }
  env <- environment(x)
  is.primitive(x) ||
    (is.function(x) && (isNamespace(env) || identical(env, baseenv())))
}

isOwnFunction <- function(x) is.function(x) && !isPackageCode(x)

## The functions of the user's that an expression calls or hands on, f(x) and
## sapply(x, f), and with `byString` sapply(x, "f"), by name.
functionsOfUser <- function(expr, place, byString = TRUE) {
  called <- c(
    functionsNamed(expr),
    if (byString) namesByString(expr, list(), place)
  )
  handed <- expressionDataNames(expr)
  found <- c(
    lapply(called, get0, envir = place, mode = "function"),
    lapply(handed, get0, envir = place)
  )
  names(found) <- c(called, handed)
  found <- found[!duplicated(names(found))]
  Filter(isOwnFunction, found)
}

## Whether code has a function of the user's as its value, as kept$scale has.
givesOwnFunction <- function(expr, place) {
  isOwnFunction(tryCatch(
    suppressMessages(suppressWarnings(eval(expr, new.env(parent = place)))),
    error = function(e) NULL
  ))
}

## Whether an expression calls a function of the user's, one that another object
## has, kept$scale(x) and sapply(x, kept$scale), among them.
callsUser <- function(expr, place, byString = TRUE) {
  if (length(functionsOfUser(expr, place, byString)) > 0L) {
    return(TRUE)
  }
  hasOne <- function(part) {
    if (!is.call(part)) {
      return(FALSE)
    }
    head <- part[[1L]]
    isPart <- is.symbol(head) && as.character(head) %in% c("$", "@", "[[")
    any(vapply(codeOf(part), hasOne, NA)) ||
      (isPart && givesOwnFunction(part, place)) ||
      (is.call(head) && givesOwnFunction(head, place))
  }
  hasOne(expr)
}

## Whether a call is of a function of the user's or hands one on, f(x) and
## sapply(x, f), one that is written out in it among them, but not whether it has
## such a call within, f(x) * v.
isUserCall <- function(expr, place) {
  isOne <- function(part) {
    if (!is.call(part)) {
      return(length(functionsOfUser(part, place)) > 0L)
    }
    # an index may call one, table[[f(x)]], and is not run to see
    isPart <- all(functionsNamed(part) %in% c("$", "@", "[["))
    identical(part[[1L]], quote(`function`)) ||
      (isPart && givesOwnFunction(part, place))
  }
  head <- expr[[1L]]
  if (is.call(head)) {
    if (callsUser(head, place) || givesOwnFunction(head, place)) {
      return(TRUE)
    }
  } else if (isOwnFunction(get0(head, envir = place, mode = "function"))) {
    return(TRUE)
  }
  any(vapply(codeOf(expr)[-1L], isOne, NA))
}

## A value of one row that has a value for each row of the data, t(v), as its
## vector; one of a further dimension too, where that has one place.
oneRowValues <- function(value) {
  if (length(dim(value)) > 2L && sum(dim(value) != 1L) <= 1L) {
    return(as.vector(value))
  }
  rowValues(value, length(value))
}

## A row whose value in each of `columns` that repeats any is one that repeats,
## NULL for none.
repeatedRow <- function(columns, n) {
  isRepeated <- rep_len(TRUE, n)
  for (x in columns) {
    if (length(x) == n) {
      again <- duplicated(x) | duplicated(x, fromLast = TRUE)
      isRepeated <- isRepeated & (again | !any(again))
    }
  }
  if (any(isRepeated)) which.max(isRepeated)
}

## The names of the variables that an expression reads in `place`, as it is
## evaluated, whether or not it has them written.
variablesReached <- function(expr, place, restoreSeed) {
  on.exit(restoreSeed())
  called <- functionsNamed(expr)
  read <- character()
  found <- new.env(parent = place)
  for (name in setdiff(unique(reachableNames(place)), called)) {
    local({
      name <- name
      given <- NULL
      makeActiveBinding(
        name,
        function(value) {
          if (!missing(value)) {
            given <<- list(value)
          }
          if (!is.null(given)) {
            return(given[[1L]])
          }
          read <<- union(read, name)
          get(name, envir = place)
        },
        found
      )
    })
  }
  tryCatch(
    suppressMessages(suppressWarnings(eval(expr, new.env(parent = found)))),
    error = function(e) NULL
  )
  read
}

## What a fit keeps of an expression it evaluates again on other rows, a term of
## its formula or its 'offset' argument, and what those rows must have for it.
##
## The expression stays as written: a name is looked up when it is evaluated, in
## the new rows and then in the values kept here, since a function may find it
## elsewhere, `v` in with(rates, v). What it reads row by row is seen by putting
## the rows in another order: the data's columns, and with them those of the
## variables outside that have a value for each row. The variables that have to
## go along for the result to come in that order are columns to the other rows.
## What can stay, a constant, knots or a table that a column indexes, holds for
## any rows.
##
## `data` is the fit's data, NULL for none, and `columns` the names of its
## columns, given alone where the expression was not evaluated in them. Returns
## `expr`; `reads`, the columns other rows need; `outside`, those of them that
## the fit found outside its data; `held`, whether the value is the training
## rows' own by no name other rows could have as a column (rates$v); and
## `values`, what else it reads, by name, with the values of `outside` beside
## them. `known` is the expression's value on the training rows, where its
## caller has it.
##
## A variable that the expression has written and the training rows do not make
## it read, `v` in ifelse(is.na(x), v, x) where none is missing, is judged by its
## value: a constant or a table is among `values`, and one that has a value for
## each row is in `unread`, with it. `mentioned` are the names of such that only
## a string gives. Other rows need no column for these, and reading one where
## they have none is an error (storedValues). A term of columns alone reads no
## other thing by their names, and has them all in `reads`.
##
## With `keepsFunctions` the calls are not qualified, for a caller that keeps the
## environment. An expression that calls a function of the user's is not judged
## by its values (storeOwnCall), and with `once`, for weights, whose caller has
## no use for them, is not evaluated.
## `place` is where the expression finds its variables, given to make it once for
## many.
storeExpression <- function(
  expr,
  data,
  env,
  columns = names(data),
  known = NULL,
  keepsFunctions = FALSE,
  once = FALSE,
  place = variablesPlace(data, env)
) {
  variables <- setdiff(expressionDataNames(expr), namesAssigned(expr))
  # a list or an environment may hold a constant beside its columns
  isFrame <- is.data.frame(data)
  if (is.environment(data)) {
    columns <- ls(data, all.names = TRUE)
    env <- data
  }
  fixed <- if (isFrame || is.null(data)) variables[variables %in% columns]
  written <- function(functions = character()) {
    if (keepsFunctions) expr else qualifyFunctions(expr, place, functions)
  }
  values <- list()
  for (name in variables) {
    # base's own (T, pi) are found again by name
    found <- mget(name, envir = place, ifnotfound = list(NULL), inherits = TRUE)
    if (is.null(found[[1L]]) && !exists(name, envir = place)) {
      next
    }
    base <- exists(name, envir = baseenv()) &&
      identical(found[[1L]], get(name, envir = baseenv()))
    if (!base || name %in% columns) {
      values <- c(values, found)
    }
  }
  ofRows <- function(values, n) {
    names(values)[vapply(values, isColumn, NA, n)]
  }
  if (is.call(expr) && callsUser(expr, place, byString = keepsFunctions)) {
    n <- if (isFrame) {
      nrow(data)
    } else {
      # by the columns where it reads any, a table being as long as it likes
      sizes <- vapply(values[ofRows(values, NULL)], NROW, 0L)
      ofData <- sizes[names(sizes) %in% columns & sizes > 1L]
      max(if (length(ofData) > 0L) ofData else sizes, 0L)
    }
    if (is.null(fixed)) {
      # what a list or an environment has with a value for each row is a column
      fixed <- intersect(ofRows(values, n), columns)
    }
    isFunction <- vapply(values, is.function, NA)
    expr <- written(names(values)[isFunction])
    return(storeOwnCall(
      expr,
      values[!isFunction],
      fixed,
      # one row has none that another could lack
      if (n > 1L) n else Inf,
      columns,
      place,
      isLost = !keepsFunctions &&
        length(functionsOfUser(expr, place, FALSE)) > 0L,
      once
    ))
  }

  restoreSeed <- protectRandomSeed()
  parent <- place
  # whether its value is one row that has a value for each row, t(v)
  isOneRow <- FALSE
  seen <- character()
  evaluate <- function(expr, values, parent) {
    on.exit(restoreSeed())
    found <- new.env(parent = parent)
    for (name in names(values)) {
      local({
        name <- name
        makeActiveBinding(
          name,
          function(value) {
            if (!missing(value)) {
              # for this evaluation alone
              values[name] <<- list(value)
            } else {
              seen <<- c(seen, name)
            }
            values[[name]]
          },
          found
        )
      })
    }
    # what the expression assigns is its own
    value <- tryCatch(
      suppressMessages(suppressWarnings(
        eval(expr, new.env(parent = found))
      )),
      error = function(e) NULL
    )
    if (isOneRow) oneRowValues(value) else value
  }
  # the values where the rows of the data's columns and of `cut` are `rows`
  evaluateAt <- function(rows, cut, n) {
    evaluate(expr, moveRows(values, c(fixed, cut), rows, n), parent)
  }
  cuts <- function(cut, n) {
    losesOne(
      function(row) NROW(evaluateAt(-row, cut, n)),
      values[c(fixed, cut)],
      n
    )
  }

  total <- if (isFrame) nrow(data) else NROW(known)
  # how many values it reads by name that its variables do not have
  byName <- readByName(expr)
  inNamed <- vapply(byName, countValues, 0, total)
  isBounded <- inNamed < Inf
  isLarge <- any(vapply(byName[!isBounded], hasRows, NA, total, `>=`))
  unseen <- if (is.null(byName) || isLarge) Inf else sum(inNamed[isBounded])
  mentioned <- if (!is.symbol(expr)) {
    namesByString(expr, values[!names(values) %in% fixed], place)
  }
  byString <- length(mentioned) > 0L
  isOfColumns <- !byString && length(fixed) == length(variables)
  isFunctionToo <- function(name) {
    !is.symbol(expr) && exists(name, envir = place, mode = "function")
  }
  # whether the names it has written are the variables it reads: one that it
  # assigns, { v <- 2 * v; v }, may have been read before, and one that a
  # function has too, sapply(x1, mean), may stand for that
  isPlain <- !byString &&
    !any(vapply(fixed, isFunctionToo, NA)) &&
    !any(vapply(namesAssigned(expr), exists, NA, envir = place))
  if (
    isPlain &&
      length(fixed) > 0L &&
      length(fixed) == length(variables) &&
      countValues(expr, total) < total
  ) {
    stored <- list(expr = written(), reads = fixed, held = FALSE)
    if (length(namesAssigned(expr)) > 0L) {
      # the names it has as its own are not columns to look for
      stored$values <- list()
    }
    # it is evaluated again only where it could make a value for each row
    makesFew <- valuesMade(expr) < total
    if (total <= 1L || (unseen < total && (makesFew || cuts(NULL, total)))) {
      return(stored)
    }
  }
  if (
    isPlain &&
      !is.null(known) &&
      length(c(fixed, ofRows(values, NROW(known)))) == 0L
  ) {
    # there is no more to ask, and it is not evaluated a second time
    held <- NROW(known) > 1L
    return(list(expr = written(), reads = NULL, held = held, values = values))
  }
  # in arithmetic every column has to go along, and what is found needs no trial
  n <- max(lengths(values), 0L)
  if (!isFrame && isPlain && n > 1L && isArithmetic(expr, values, n, place)) {
    cut <- ofRows(values, n)
    return(list(
      expr = written(),
      reads = cut,
      outside = if (!is.null(columns)) setdiff(cut, columns),
      held = FALSE,
      values = values,
      isColumn = structure(logical(), names = character())
    ))
  }

  seen <- character()
  all <- evaluate(expr, values, place)
  if (NROW(all) == 1L && total != 1L) {
    isOneRow <- TRUE
    all <- oneRowValues(all)
  }
  n <- NROW(all)
  unread <- values[!names(values) %in% seen]
  values <- values[names(values) %in% seen]
  parent <- env
  if (!keepsFunctions) {
    functions <- names(values)[vapply(values, is.function, NA)]
    expr <- written(functions)
    values <- values[!names(values) %in% functions]
    parent <- baseenv()
  }
  # whether the kept expression has the value of `all`
  gives <- function(values) {
    isTRUE(all(sameRows(evaluate(expr, values, parent), all)))
  }
  kept <- isS4(all) || gives(values)
  # A variable may be read by no name that the expression has, get("v"); one with
  # the name of a function it calls is passed over. An expression that keeps its
  # environment would find them there unseen.
  if (!kept || (keepsFunctions && !is.symbol(expr))) {
    read <- setdiff(variablesReached(expr, place, restoreSeed), names(values))
    found <- mget(read, envir = place, inherits = TRUE)
    own <- vapply(found, is.function, NA)
    values <- c(values, found[!own])
    kept <- isS4(all) || gives(values)
    if (isFrame) {
      fixed <- intersect(names(data), names(values))
    }
  }
  # one passed over on the way to a function of its name, sapply(x1, "abs")
  if (kept && !isS4(all)) {
    for (name in Filter(isFunctionToo, names(values))) {
      # the function in its place, since NULL would be a table with no columns,
      # with(df, v)
      itself <- get(name, envir = place, mode = "function")
      if (gives(replace(values, name, list(itself)))) {
        if (name %in% intersect(variables, functionsNamed(expr))) {
          # called alone, ifelse(is.na(x), c, c(2, 3)[1])
          unread <- c(unread, values[name])
        }
        values <- values[names(values) != name]
      }
    }
  }
  fixed <- fixed[fixed %in% names(values)]
  outside <- values[!names(values) %in% fixed]
  perRow <- ofRows(outside, n)
  # what is written and was not read
  unread <- unread[!names(unread) %in% names(values)]
  numRows <- max(total, n)
  isOfRows <- vapply(
    unread,
    function(x) numRows > 1L && hasRows(x, numRows),
    NA
  )
  constant <- unread[!isOfRows]
  unread <- unread[isOfRows]
  asked <- if (isOfColumns) names(unread)
  unread <- unread[!names(unread) %in% asked]
  mentioned <- setdiff(mentioned, c(seen, names(values), names(unread)))
  mentioned <- Filter(
    function(name) {
      if (numRows <= 1L || isFunctionToo(name)) {
        # a string may stand for the function, sapply(x1, "abs")
        return(FALSE)
      }
      x <- tryCatch(get(name, envir = place), error = function(e) NULL)
      isColumn(x, numRows)
    },
    mentioned
  )
  result <- function(cut = character(), held = FALSE) {
    list(
      expr = expr,
      reads = c(fixed, asked, cut),
      outside = if (!is.null(columns)) cut[!cut %in% columns],
      held = held,
      values = c(outside, constant),
      unread = unread,
      # whether a column of its name would do for new rows
      isColumn = c(
        vapply(unread, isColumn, NA, numRows),
        structure(rep_len(TRUE, length(mentioned)), names = mentioned)
      ),
      training = if (held) all
    )
  }
  # nor is what cannot be evaluated for any other rows, or takes what it reads
  # from where that cannot be seen
  isUnseen <- numRows > 1L &&
    (is.null(byName) || any(vapply(byName, hasRows, NA, numRows)))
  if (!kept || is.null(all) || isUnseen) {
    return(result(held = TRUE))
  }
  counts <- vapply(outside, countValues, 0, n)
  # the code's own, of a number read by name too, seq_len(k)
  inCode <- countValues(writeNumbers(expr, outside), n)
  if (n <= 1L) {
    return(result())
  }

  # The values are for any rows if, for some of the variables outside, leaving
  # out a row of those and the data leaves out one of the values, and another
  # order of the rows orders them. Values the code makes for these very rows,
  # `x + rep(0:1, each = 30)`, stay as many.
  if (inCode + sum(counts) + unseen < n) {
    # nothing outside the data has room for a value for each row
    return(result(held = !cuts(NULL, n)))
  }
  # two orders that leave no row in its place
  orders <- lapply(sqrt(2:3), function(step) {
    cycle <- order((seq_len(n)^2 * step) %% 1)
    replace(integer(n), cycle, cycle[c(2:n, 1L)])
  })
  # Values that repeat may agree with those of other rows, so each order is asked
  # for once more with each half of the rows missing in the values that stay in
  # place. `half` puts neighbors in different halves.
  half <- replace(integer(n), orders[[1L]], seq_len(n))[seq_len(n %/% 2L)]
  large <- names(counts)[counts >= n]
  agrees <- function(values, all, cut) {
    for (order in orders) {
      moved <- moveRows(values, c(fixed, cut), order, n)
      same <- sameRows(evaluate(expr, moved, parent), rowsOf(all, order))
      if (!isTRUE(all(same))) {
        return(FALSE)
      }
    }
    TRUE
  }
  largest <- NULL
  follows <- function(cut) {
    if (!cuts(cut, n)) {
      return(FALSE)
    }
    largest <<- cut
    # a sparse one is not compared, and has all of them
    if (isS4(all)) {
      return(FALSE)
    }
    if (!agrees(values, all, cut)) {
      return(FALSE)
    }
    stay <- setdiff(large, cut)
    for (rows in if (length(stay) > 0L) list(half, seq_len(n)[-half])) {
      blanked <- values
      blanked[stay] <- lapply(blanked[stay], function(x) {
        # a chain of environments may be too long to be made again
        tryCatch(blankRows(x, rows, n), error = function(e) x)
      })
      without <- evaluate(expr, blanked, parent)
      # code that takes no missing value says nothing by them
      if (!is.null(without) && !agrees(blanked, without, cut)) {
        return(FALSE)
      }
    }
    TRUE
  }
  # the fewest that have to; of many, a few or all but a few are tried
  sizes <- seq(0L, length(perRow))
  if (length(perRow) > 5L) {
    sizes <- sizes[pmin(sizes, rev(sizes)) <= 2L]
  }
  cut <- NULL
  for (size in sizes) {
    cut <- Find(follows, utils::combn(perRow, size, simplify = FALSE))
    if (!is.null(cut)) {
      break
    }
  }
  if (is.null(cut)) {
    # the order of the rows matters, cumsum(v), which new rows with those can
    # give, or the values are had by no name
    others <- inCode +
      sum(counts[!names(counts) %in% perRow]) +
      unseen
    return(result(largest, length(largest) == 0L || others >= n))
  }
  result(cut)
}

## The same for each of `exprs`, by the names of their variables, in one place:
## `stored`, what storeExpression gives for each, and `needs`, the record that a
## fit keeps of them, a list:
## - `columns`, for each variable the names of the columns that other rows need
##   for it, its own name where it is held;
## - `outside`, those that the fit found outside its data, `columns` in '...';
## - `held`, the variables that have the training rows' own values;
## - `values`, what else they are evaluated with (storedValues). New rows are
##   never read from the values that the training rows have of a column;
## - `unread`, by the names of the variables that have a value for each training
##   row and that no training row made the expressions read, whether a column of
##   that name would do for new rows: it is no help to rates$v.
storeExpressions <- function(exprs, data, env, ...) {
  place <- variablesPlace(data, env)
  stored <- lapply(exprs, storeExpression, data, env, ..., place = place)
  held <- vapply(stored, `[[`, NA, "held")
  answers <- unname(stored[!held])
  values <- do.call(c, lapply(answers, `[[`, "values"))
  isColumn <- unlist(lapply(answers, `[[`, "isColumn"))
  isColumn <- isColumn[!duplicated(names(isColumn))]
  # An unread one that is a table to another variable, or whose name is called
  # as a function, cannot be an error to read: it is asked for.
  called <- c("list", unlist(lapply(exprs, functionsNamed)))
  taken <- c(names(values), called)
  unread <- unlist(lapply(answers, function(x) names(x$unread)))
  clash <- intersect(unread, taken)
  # a column for one variable is a column for all of them
  needed <- unique(c(unlist(lapply(answers, `[[`, "reads")), clash))
  values <- values[!names(values) %in% needed & !duplicated(names(values))]
  columns <- lapply(stored, function(x) {
    read <- c(names(x$values), intersect(names(x$unread), clash))
    as.character(unique(c(x$reads, intersect(read, needed))))
  })
  columns[held] <- as.list(names(exprs)[held])
  ofData <- if (is.environment(data)) {
    ls(data, all.names = TRUE)
  } else {
    names(data)
  }
  outside <- unique(c(
    unlist(lapply(answers, `[[`, "outside")),
    if (!is.null(ofData)) setdiff(clash, ofData)
  ))
  list(
    stored = stored,
    needs = list(
      columns = columns,
      outside = as.character(outside),
      held = as.character(names(exprs)[held]),
      values = as.list(values),
      unread = isColumn[!names(isColumn) %in% taken]
    )
  )
}

## As storeExpression returns, for an expression that calls functions of the
## user's: they are believed on other rows with what they are given, by lm() too,
## so that scale01(x, d$x) is by the training rows' `x`, and only what stands
## beside them is looked at. Other rows need its columns, `fixed`, and the
## variables from outside the data with a value for each of the `n` rows, but not
## one that a column looks up, v[id], or that is made a number, mean(v). Those
## given to the functions are asked for where nothing else is, f(v), or where there
## are no data, of which each may be a column. It is held where it has a part with
## a value for each row that is no variable, d$w, where it reads none of these and
## has more than one value, or with `once` is not to be evaluated, and where it
## `isLost`, calling what the fit does not keep.
storeOwnCall <- function(
  expr,
  values,
  fixed,
  n,
  columns,
  place,
  isLost,
  once
) {
  restoreSeed <- protectRandomSeed()
  on.exit(restoreSeed())
  valueOf <- function(part) {
    tryCatch(
      suppressMessages(suppressWarnings(eval(part, new.env(parent = place)))),
      error = function(e) NULL
    )
  }
  hasRows <- function(x) NROW(x) == n && (is.data.frame(x) || isColumn(x))
  own <- c(fixed, namesAssigned(expr))
  isTable <- vapply(values, is.data.frame, NA)
  ofRows <- names(values)[vapply(values, hasRows, NA)]
  reads <- fixed
  # whether a part is held; what it reads goes to `reads`
  look <- function(part) {
    names <- expressionDataNames(part)
    if (!is.call(part)) {
      read <- intersect(names, ofRows)
      reads <<- union(reads, read[!isTable[read]])
      return(any(isTable[read]))
    }
    if (isUserCall(part, place)) {
      return(FALSE)
    }
    head <- deparse1(part[[1L]])
    if (!any(names %in% own) && !callsUser(part, place)) {
      isOfRows <- hasRows(valueOf(part))
      if (!isOfRows || !any(names %in% ofRows)) {
        return(isOfRows)
      }
    }
    parts <- codeOf(part)
    if (head %in% c("$", "@")) {
      # the name after it is no variable
      parts <- parts[2L]
    } else if (!is.call(part[[1L]])) {
      parts <- parts[-1L]
    }
    at <- switch(head, "[" = , "[[" = 1L, match = , "%in%" = 2L)
    if (!is.null(at)) {
      index <- unlist(lapply(parts[-at], expressionDataNames))
      parts <- if (any(index %in% columns)) parts[-at] else parts
    }
    any(vapply(parts, look, NA))
  }
  isHeld <- look(expr) || isLost
  if (length(reads) == 0L || is.null(columns)) {
    reads <- union(reads, ofRows[!isTable[ofRows]])
  }
  training <- if (!once && (isHeld || length(reads) == 0L)) valueOf(expr)
  isHeld <- isHeld || (length(reads) == 0L && length(training) != 1L)
  list(
    expr = expr,
    reads = reads,
    outside = if (!is.null(columns)) setdiff(reads, columns),
    held = isHeld,
    values = values[!names(values) %in% fixed],
    training = if (isHeld) training
  )
}

## Whether code may read a variable that it does not name as one.
readsByWays <- function(expr, place) {
  any(waysByString %in% all.names(expr)) ||
    (readsByString(expr) && length(namesByString(expr, list(), place)) > 0L)
}

## An expression with the numbers it reads by name written in it.
writeNumbers <- function(expr, values) {
  isNumber <- vapply(values, function(x) is.numeric(x) && length(x) == 1L, NA)
  do.call(substitute, list(expr, values[isNumber]))
}

## Where an expression finds its variables: in `data`, NULL for none, and then
## in `env`.
variablesPlace <- function(data, env) {
  if (is.null(data)) {
    return(env)
  }
  if (is.environment(data)) {
    return(data)
  }
  data <- as.list(data)
  list2env(data[nzchar(names(data))], parent = env)
}

## An environment holding the values an expression was stored with, by the record
## `needs` (storeExpressions) and `training`, those of the training rows where it
## is evaluated on them; `parent`, base R's, where it needs none. Reading one
## that was unread is an error each time, by an active binding: a promise that
## failed would be forced again with a warning.
storedValues <- function(needs, parent = baseenv(), training = NULL) {
  values <- c(needs$values, training)
  unread <- needs$unread[!names(needs$unread) %in% names(values)]
  if (length(values) + length(unread) == 0L) {
    return(parent)
  }
  place <- list2env(as.list(values), parent = parent)
  for (name in names(unread)) {
    makeActiveBinding(name, errorWhenRead(name, unread[[name]]), place)
  }
  place
}

## A function that stops with what new rows lack: `name`, which new rows can give
## as a column where `isColumn`. It holds no more than its message, since it is
## saved with what it is bound in.
errorWhenRead <- function(name, isColumn) {
  condition <- errorCondition(
    paste0(
      "'",
      name,
      "' has ",
      if (isColumn) {
        paste0(
          "one value for each training row and none for new rows; add a ",
          "column '",
          name,
          "' to the new rows"
        )
      } else {
        paste0(
          "values for the training rows and none for new rows; make what is ",
          "used of it a variable of its own and fit again"
        )
      }
    ),
    class = "dbartsNoValueError",
    column = if (isColumn) name
  )
  read <- function(value) stop(condition)
  environment(read) <- list2env(
    list(condition = condition),
    parent = baseenv()
  )
  read
}

## A formula fit's predictor terms, kept on the design matrix as its "terms"
## attribute: the training terms without the response, carrying the predvars
## model.frame stamped on them, so that a data-dependent basis (poly(), ns(),
## scale()) is rebuilt on the test set and on predict's newdata from the
## training values, as predict.lm rebuilds it, and the offset() terms can be
## evaluated there. They keep no environment but base, and what they read
## outside the data in their "needs" (evaluableTerms), so a fit carries neither
## its caller's frame nor the global environment; the variables stay as written,
## since they name the columns.
predictorTerms <- function(modelTerms, data) {
  terms <- stats::delete.response(modelTerms)
  # the response as written, which names its column again in a record of both
  # sides (termsWithResponse)
  if (attr(modelTerms, "response") > 0L) {
    attr(terms, "response.variable") <-
      attr(modelTerms, "variables")[[attr(modelTerms, "response") + 1L]]
  }
  # the data classes keep the response's entry first, as lm's record has it;
  # R from 4.7.0 drops it in delete.response()
  attr(terms, "dataClasses") <- attr(modelTerms, "dataClasses")
  storeTerms(terms, data)
}

## A terms record whose variables are stored to be evaluated on other rows, with
## what those need for them as its "needs" (storeExpressions). A variable that is
## held is read as a column of its own name. With `keepsEnvironment` the record's
## own environment stays, and the user's functions that the terms name are among
## the values. "training" has the training rows' values of what is outside the
## data or held, for its caller to take off the record (takeTerms): new rows are
## never read from them.
storeTerms <- function(terms, data, keepsEnvironment = FALSE) {
  predvars <- attr(terms, "predvars")
  if (is.null(predvars)) {
    predvars <- attr(terms, "variables")
  }
  read <- storeExpressions(
    structure(as.list(predvars)[-1L], names = modelFrameNames(terms)),
    data,
    environment(terms),
    keepsFunctions = keepsEnvironment
  )
  attr(terms, "predvars") <- as.call(c(
    list(predvars[[1L]]),
    unname(Map(
      function(stored, name) if (stored$held) as.name(name) else stored$expr,
      read$stored,
      names(read$stored)
    ))
  ))
  if (keepsEnvironment) {
    own <- functionsOfUser(predvars, environment(terms))
    values <- read$needs$values
    read$needs$values <- c(values, own[!names(own) %in% names(values)])
  } else {
    environment(terms) <- baseenv()
  }
  attr(terms, "needs") <- read$needs
  held <- vapply(read$stored, `[[`, NA, "held")
  training <- c(
    do.call(
      c,
      lapply(unname(read$stored[!held]), function(x) {
        c(x$values[x$outside], x$unread)
      })
    ),
    lapply(read$stored[held], `[[`, "training")
  )
  training <- training[!duplicated(names(training))]
  attr(terms, "training") <- if (length(training) > 0L) training
  terms
}

## A formula fit's design with its predictor terms, and beside them the training
## rows' values of the variables outside the data, which a reader of the fit's
## own rows takes (outsideValues). 'frame' has the predictors it was made from,
## of whose dates and date-times it keeps which each is (datesAsTrained).
takeTerms <- function(x, terms, frame) {
  isDate <- vapply(frame, inherits, NA, c("Date", "POSIXct"))
  if (any(isDate)) {
    attr(x, "date.columns") <- lapply(frame[isDate], function(column) {
      column[0L]
    })
  }
  attr(x, "outside.values") <- attr(terms, "training")
  attr(terms, "training") <- NULL
  attr(terms, "needs")$computed <- computedColumns(x, terms, frame)
  attr(x, "terms") <- terms
  x
}

## The training rows' `values` that are not among those `kept` already.
valuesNotKept <- function(values, kept) {
  again <- vapply(
    names(values),
    function(name) identical(values[[name]], kept[[name]]),
    NA
  )
  values[!again]
}

## Those of the terms, for the rows the fit's data had before 'subset' and
## na.action; NULL where the fit has none, and stops where new predictors have
## replaced the rows they were for (putNewPredictors).
outsideValues <- function(data) {
  needs <- attr(predictorAttr(data, "terms"), "needs")
  values <- predictorAttr(data, "outside.values")
  if (!all(c(needs$outside, needs$held) %in% names(values))) {
    stop(
      "the fit's predictors have been changed, and its rows cannot be read ",
      "again",
      call. = FALSE
    )
  }
  values
}

## The forests without the values that their bases keep of variables outside the
## data (fitBasisRecords), for a sampler's new predictors.
withoutTraining <- function(forests) {
  lapply(forests, function(forest) {
    if (length(forest@basis.term$training) > 0L) {
      forest@basis.term$training <- list()
    }
    forest
  })
}

## A terms record as model.frame() takes it, with the values it was stored with
## for environment.
evaluableTerms <- function(terms, parent = baseenv()) {
  environment(terms) <- storedValues(attr(terms, "needs"), parent)
  attr(terms, "needs") <- NULL
  terms
}

## The columns new rows need for the variables of a terms record, or for those
## at `positions` (storeTerms).
columnsRead <- function(terms, positions = NULL) {
  columns <- columnsByVariable(terms)
  if (!is.null(positions)) {
    columns <- columns[positions]
  }
  unique(unlist(columns, use.names = FALSE))
}

## The same as a list, an element for each of the variables. It works out the
## names of them all, so it is not for a call at each one.
columnsByVariable <- function(terms) {
  needs <- attr(terms, "needs")
  if (is.null(needs)) {
    lapply(as.list(attr(terms, "predvars"))[-1L], expressionDataNames)
  } else {
    # which has a variable that `terms` has no more (dropOffsetTerms)
    needs$columns[modelFrameNames(terms)]
  }
}

## Stops where `data`, new rows, lack a variable of a terms record that the fit
## found outside its data with a value for each training row: these are not the
## new rows' values, however many rows there are.
refuseOutsideVariables <- function(terms, data, positions = NULL) {
  needs <- attr(terms, "needs")
  lacking <- setdiff(columnsRead(terms, positions), names(data))
  # one that no column can stand for is told of first
  named <- intersect(needs$held, lacking)
  held <- length(named) > 0L
  if (!held) {
    named <- intersect(needs$outside, lacking)
  }
  if (length(named) == 0L) {
    return(invisible(NULL))
  }
  several <- length(named) > 1L
  quoted <- paste0("'", named, "'", collapse = ", ")
  stop(
    quoted,
    if (several) {
      " are not columns of the fit's data and have "
    } else {
      " is not a column of the fit's data and has "
    },
    "one value for each training row and none for new rows; ",
    if (held) {
      paste0(
        "add ",
        if (several) "them" else "it",
        " to the data as ",
        if (several) "columns" else "a column",
        " and fit again"
      )
    } else {
      paste0(
        "add ",
        if (several) "columns " else "a column ",
        quoted,
        " to the new rows"
      )
    },
    ", or use fitted() for the training rows",
    call. = FALSE
  )
}

## The name model.frame() gives the column of a variable: a name stands bare,
## and a call is deparsed with the names in it in backticks.
modelFrameName <- function(variable) {
  paste(
    deparse(
      variable,
      width.cutoff = 500L,
      backtick = !is.symbol(variable) && is.language(variable)
    ),
    collapse = " "
  )
}

## The same of each of a terms record's variables.
modelFrameNames <- function(terms) {
  vapply(as.list(attr(terms, "variables"))[-1L], modelFrameName, "")
}

## The column name of each term. A term's label is code, `the x` in its
## backticks, so a term of one variable is named as that variable's column is;
## an interaction, which has no column, keeps its label. Not for a record whose
## offset() variables have been dropped, whose factors no longer line up.
termNames <- function(terms) {
  labels <- attr(terms, "term.labels")
  single <- which(attr(terms, "order") == 1L)
  if (length(single) > 0L) {
    # the label of such a term is its variable as the rows of "factors" have it
    variables <- match(labels[single], rownames(attr(terms, "factors")))
    labels[single] <- modelFrameNames(terms)[variables]
  }
  labels
}

## The predictor columns of a formula's model frame, one for each term. The
## frame is read by name, so two variables of one name, log(x) beside a column
## `log(x)`, are refused.
formulaPredictorFrame <- function(modelFrame, terms) {
  named <- termNames(terms)
  shared <- named[named %in% names(modelFrame)[duplicated(names(modelFrame))]]
  if (length(shared) > 0L) {
    stop(
      "two variables of 'formula' are both named '",
      shared[1L],
      "'; rename the column",
      call. = FALSE
    )
  }
  modelFrame[named]
}

## The columns the predictors of `data` are read from: the variables of the
## right-hand side of its formula, whose term labels are code, or without one
## the names of the columns themselves.
predictorVariables <- function(data) {
  terms <- predictorAttr(data, "terms")
  if (is.null(terms)) {
    return(predictorAttr(data, "term.labels"))
  }
  labels <- attr(terms, "term.labels")
  unique(c(
    unlist(lapply(labels, function(label) all.vars(str2lang(label)))),
    sparsePredictorNames(data)
  ))
}

## The sparse columns among a formula fit's predictors, which its terms leave
## out, as model.frame takes none. A hazard fit's rows have their period, which
## its terms leave out too.
sparsePredictorNames <- function(data) {
  setdiff(
    predictorAttr(data, "term.labels"),
    termNames(predictorAttr(data, "terms"))
  )
}

## Column names written as code, in backticks where they need them.
asTermCode <- function(names) {
  vapply(
    names,
    function(name) deparse(as.name(name), backtick = TRUE),
    "",
    USE.NAMES = FALSE
  )
}

## The names a formula's 'data' carries.
formulaDataNames <- function(data) {
  if (is.environment(data)) {
    return(ls(data, all.names = TRUE))
  }
  names(data)
}

## The same terms without their offset() terms, for rebuilding the predictors
## alone.
dropOffsetTerms <- function(terms) {
  offsets <- attr(terms, "offset")
  if (is.null(offsets)) {
    return(terms)
  }
  dropTermVariables(terms, offsets)
}

## The terms without the variables at 'positions'; model.frame reads only the
## variables and predvars.
dropTermVariables <- function(terms, positions) {
  keep <- -(positions + 1L)
  attr(terms, "variables") <- attr(terms, "variables")[keep]
  if (!is.null(attr(terms, "predvars"))) {
    attr(terms, "predvars") <- attr(terms, "predvars")[keep]
  }
  if (!is.null(attr(terms, "dataClasses"))) {
    attr(terms, "dataClasses") <- attr(terms, "dataClasses")[-positions]
  }
  attr(terms, "offset") <- NULL
  terms
}

## Names the variables an expression list needs that 'data' does not carry,
## rather than letting model.frame or eval find a same-named object in an
## enclosing scope (a predictor 'c' binding to base::c).
refuseMissingVariables <- function(
  neededVars,
  data,
  argument,
  what,
  advice = NULL
) {
  missingVars <- neededVars[neededVars %not_in% names(data)]
  if (length(missingVars) > 0L) {
    stop(
      "'",
      argument,
      "' has no ",
      if (length(missingVars) > 1L) "columns " else "column ",
      quotedNameList(missingVars),
      ", which ",
      what,
      " needs",
      advice
    )
  }
  invisible(NULL)
}

## The fit's offset() terms evaluated on 'newdata', as predict.lm evaluates
## them, or NULL when the fit's formula has none.
formulaTermOffset <- function(x.train, newdata, argument) {
  terms <- attr(x.train, "terms")
  offsets <- attr(terms, "offset")
  if (is.null(offsets)) {
    return(NULL)
  }
  if (!is.data.frame(newdata)) {
    stop(
      "the fit's formula has an offset() term, which is evaluated on '",
      argument,
      "'; supply '",
      argument,
      "' as a data frame"
    )
  }
  predvars <- attr(terms, "predvars")
  reads <- columnsRead(terms, offsets)
  columns <- readColumns(newdata, reads)
  refuseOutsideVariables(terms, columns, offsets)
  refuseMissingVariables(
    reads,
    columns,
    argument,
    "the formula's offset() term"
  )
  n <- numNewRows(newdata)
  result <- numeric(n)
  values <- storedValues(attr(terms, "needs"))
  for (i in offsets) {
    value <- rowValues(eval(predvars[[i + 1L]], columns, values), n)
    # as the fit does, which takes TRUE as 1 in an offset() term
    if (!is.logical(value)) {
      refuseNonNumericOffset(value)
    }
    value <- as.double(unlist(value, use.names = FALSE))
    if (length(value) != n && length(value) != 1L) {
      stop(
        "the formula's offset() term '",
        modelFrameNames(terms)[i],
        "' has ",
        length(value),
        " values for the ",
        n,
        " rows of '",
        argument,
        "'"
      )
    }
    result <- result + value
  }
  result
}

## An argument with a value for each row as written, `what`, for the data object's
## written slot, so that predict and the test-set default evaluate it again on
## new rows (evaluateArgument), as predict.lm does lm's call$offset: `formula`, a
## one-sided formula of the expression, whose environment is base's, or its own
## with `keepsFunctions`; `text`, the expression
## for messages, NULL for a plain vector; `needs`, what other rows need for it
## (storeExpressions); and `training`, what the training rows have in the place
## of the columns, for partial dependence. '...' is storeExpression's.
argumentRecord <- function(
  what,
  expr,
  env,
  data,
  keepsFunctions = FALSE,
  ...
) {
  read <- storeExpressions(
    structure(list(expr), names = what),
    data,
    env,
    keepsFunctions = keepsFunctions,
    ...
  )
  stored <- read$stored[[1L]]
  # held, it is evaluated for the training rows alone, with all that it reads
  training <- if (stored$held) {
    stored$values
  } else {
    c(stored$values[stored$outside], stored$unread)
  }
  keepsPlace <- keepsFunctions && !stored$held
  list(
    formula = stats::as.formula(
      call("~", stored$expr),
      env = if (!keepsPlace) {
        baseenv()
      } else if (is.environment(data)) {
        data
      } else {
        env
      }
    ),
    text = if (is.language(expr)) deparse1(expr),
    needs = read$needs,
    training = training
  )
}

## The record of an 'offset' argument. One forwarded through a wrapper's dots is
## recovered as written. `value` is its value on the training rows.
offsetArgumentRecord <- function(
  expr,
  env,
  data,
  value,
  columns = names(data)
) {
  if (isDotsReference(expr)) {
    written <- recoverForwardedArgument(expr, env)
    expr <- written$expr
    env <- written$env
  }
  # a function from no package is refused, as in a formula
  tryCatch(
    argumentRecord("offset", expr, env, data, columns = columns, known = value),
    error = function(e) {
      stop(
        sub(
          "^the formula calls",
          "the 'offset' expression calls",
          conditionMessage(e)
        ),
        call. = FALSE
      )
    }
  )
}

## A multinomial fit's offset matrix as an offset argument: one row for each
## training row, and evaluated nowhere else.
matrixOffsetArgument <- list(needs = list(held = "offset"), matrix = TRUE)

## The record of a formula fit's 'weights' argument; NULL for a constant. Its
## values at the training rows are the fit's weights.
weightsArgumentRecord <- function(expr, env, data) {
  if (is.null(expr) || isDotsReference(expr)) {
    return(NULL)
  }
  # no expression was kept, so the value is all there is to judge
  if (isHandedOn(expr)) {
    expr <- eval(expr)
  }
  record <- argumentRecord(
    "weights",
    expr,
    env,
    data,
    keepsFunctions = callsUser(expr, variablesPlace(data, env)),
    once = TRUE
  )
  record$training <- NULL
  if (length(record$needs$columns$weights) > 0L) record
}

## The value of an argument on `rows`, new rows or, with `training`, the training
## rows in their order, by what the fit recorded of it (argumentRecord). NULL
## where they have none: it is the training rows' own, or a column that it reads
## is not there, which could otherwise be found as something else of its name.
evaluateArgument <- function(argument, rows, training = FALSE) {
  isHeld <- length(argument$needs$held) > 0L
  if (isHeld && !training) {
    return(NULL)
  }
  expr <- argument$formula[[2L]]
  read <- argument$needs$columns[[1L]]
  columns <- readColumns(rows, c(all.vars(expr), read))
  own <- if (training) argument$training
  if (!isHeld && !all(read %in% c(names(columns), names(own)))) {
    return(NULL)
  }
  values <- storedValues(argument$needs, environment(argument$formula), own)
  eval(expr, columns, values)
}

## A formula fit's 'offset' expression evaluated as model.frame evaluates
## one: in 'data', with 'env' for every name it does not carry. Returns the
## error rather than signaling it.
evaluateOffsetExpression <- function(expr, data, env) {
  tryCatch(
    if (is.environment(data)) {
      eval(expr, data)
    } else {
      eval(expr, data, env)
    },
    error = function(e) e
  )
}

## The places an argument that holds rows is read in, for readInPlaces: each of
## the environments in '...', in turn, with 'data' (NULL for none) before it.
## An environment given as the data is the one place.
rowPlaces <- function(data, ...) {
  if (is.environment(data)) {
    return(list(list(data = data)))
  }
  envs <- Filter(is.environment, unique(list(...)))
  lapply(envs, function(env) list(data = data, env = env))
}

## The one reader of the arguments that hold rows, 'subset', 'weights',
## 'offset', 'offset.test' and rbart_vi's groups: an expression evaluated in the
## first of 'places' (rowPlaces) that can evaluate it. Only evaluating it tells
## which can: a name may be one the expression itself binds, or be read inside a
## function it calls. The random number stream is put back before each later
## place, so that the reading that counts draws what a single one would; any
## other side effect of a reading that failed happens again. Returns the
## 'value' and 'place', the position of the place that gave it; or, where none
## did, the 'error' of the place in 'written', the environment the caller wrote
## the expression in, the last place's where that is none of them. With
## 'skipNull' a place that gives NULL is passed over.
readInPlaces <- function(expr, places, written = NULL, skipNull = FALSE) {
  restoreSeed <- protectRandomSeed()
  failed <- list()
  for (i in seq_along(places)) {
    if (i > 1L) {
      restoreSeed()
    }
    env <- places[[i]]$env
    value <- evaluateOffsetExpression(expr, places[[i]]$data, env)
    if (inherits(value, "error")) {
      if (!isTRUE(failed$written)) {
        failed <- list(error = value, written = identical(env, written))
      }
    } else if (!(skipNull && is.null(value))) {
      return(list(value = value, place = i))
    }
  }
  failed["error"]
}

## How an offset argument reads in a message: its expression, or a plain
## vector by its kind.
describeOffsetArgument <- function(argument) {
  if (isTRUE(argument$matrix)) {
    return("a matrix")
  }
  text <- argument$text
  if (is.null(text)) {
    return("a numeric vector")
  }
  paste0(
    "'",
    if (nchar(text) > 60L) paste0(substr(text, 1L, 57L), "...") else text,
    "'"
  )
}

## The fit's 'offset' argument evaluated on new rows: NULL when the fit had
## none, FALSE when it has no value there (evaluateArgument, or its value is of
## the wrong length), with the columns they lack as its "lacks", and otherwise
## one value or one per row. Every reader of an offset at rows other than the
## training ones asks here whether it has one, and refuseOffsetElsewhere says
## that it has none. 'training' says that the rows are the training rows, all of
## them and in order.
evaluateOffsetArgument <- function(argument, newdata, training = FALSE) {
  if (is.null(argument)) {
    return(NULL)
  }
  n <- numNewRows(newdata)
  lacks <- if (length(argument$needs$held) == 0L && !is.environment(newdata)) {
    setdiff(argument$needs$columns[[1L]], newRowsNames(newdata))
  }
  value <- tryCatch(
    evaluateArgument(argument, newdata, training),
    dbartsNoValueError = function(e) {
      lacks <<- e$column
      NULL
    },
    error = function(e) NULL
  )
  if (is.null(value)) {
    return(structure(FALSE, lacks = if (length(lacks) > 0L) lacks))
  }
  # what the fit refuses as an offset is refused here
  refuseNonNumericOffset(value)
  value <- valuePerRow(value, "offset", n)
  if (length(value) != 1L && length(value) != n) {
    return(FALSE)
  }
  as.double(value)
}

## Stops where a fit's offset has no value on the rows of the argument named
## 'rows' (evaluateOffsetArgument): what it is, why not, and in '...' what to
## give. 'sameRows' ends the message where the offset belongs to the training
## rows, saying how those are asked for. 'subject' names the offset, and 'value'
## is what evaluateOffsetArgument gave for it. The error carries 'argument',
## 'value' and 'rows', so a caller that knows more of the offset can say it again
## in its own words.
refuseOffsetElsewhere <- function(
  argument,
  rows,
  ...,
  sameRows = NULL,
  subject = "'offset'",
  value = FALSE
) {
  needs <- argument$needs
  lacks <- attr(value, "lacks")
  # a column of the data that is missing is no matter of the training rows
  ofTraining <- length(needs$held) > 0L ||
    length(needs$outside) > 0L &&
      (is.null(lacks) || any(lacks %in% needs$outside))
  stop(errorCondition(
    paste0(
      subject,
      " was given as ",
      describeOffsetArgument(argument),
      if (ofTraining) {
        paste0(
          ", which has one ",
          if (isTRUE(argument$matrix)) "row" else "value",
          " for each training row and none for the rows of '"
        )
      } else {
        ", which cannot be evaluated on the rows of '"
      },
      rows,
      "'",
      if (!ofTraining && length(lacks) > 0L) {
        paste0(
          " as they have no column",
          if (length(lacks) > 1L) "s",
          " ",
          quotedNameList(lacks)
        )
      },
      "; ",
      ...,
      if (ofTraining) sameRows
    ),
    class = "dbartsOffsetRowsError",
    argument = argument,
    value = value,
    rows = rows
  ))
}

## What ends refuseOffsetElsewhere's message where a test set is given.
sameTestRows <- ", or offset.test = offset if they are the training rows"

## Two shares of an offset at new rows summed, each a single value or one per
## row; either alone when the other is absent.
addOffsetShares <- function(share, offset, argument, rows) {
  if (is.null(share) || is.null(offset)) {
    return(if (is.null(share)) offset else share)
  }
  if (
    !is.null(dim(offset)) ||
      (length(offset) != 1L &&
        length(share) != 1L &&
        length(offset) != length(share))
  ) {
    stop("'", argument, "' must have the same number of rows as '", rows, "'")
  }
  share + offset
}

## The offset a formula fit's test set or predict's newdata carries: its
## offset() terms evaluated there plus the offset the caller gives for those
## rows, a single number or one per row; either alone when the other is
## absent.
addFormulaTermOffset <- function(x.train, newdata, offset, argument, rows) {
  termOffset <- formulaTermOffset(x.train, newdata, rows)
  if (is.null(termOffset) || is.null(offset)) {
    return(if (is.null(termOffset)) offset else termOffset)
  }
  if (
    !is.null(dim(offset)) ||
      (length(offset) != 1L && length(offset) != length(termOffset))
  ) {
    stop(
      "'",
      argument,
      "' must have the same number of rows as '",
      rows,
      "'"
    )
  }
  termOffset + offset
}

## Predictors given as a matrix or vector take the types a data frame column
## does: integer and logical values are numbers, any sparse Matrix class (a
## sparseVector as one column) is the dgCMatrix the engine ingests, and a
## dense Matrix class is a plain matrix. A factor is left as is.
asNumericPredictors <- function(x) {
  if (isS4(x) && methods::is(x, "sparseVector")) {
    x <- methods::as(x, "CsparseMatrix")
  } else if (
    isS4(x) && methods::is(x, "Matrix") && !methods::is(x, "sparseMatrix")
  ) {
    x <- as.matrix(x)
  }
  x <- asDgCMatrix(x)
  if (
    !is.factor(x) &&
      (is.matrix(x) || is.null(dim(x))) &&
      (is.integer(x) || is.logical(x))
  ) {
    # storage.mode<- keeps the dimnames that as.double() would drop
    storage.mode(x) <- "double"
  }
  x
}

## The data columns a fit's predictors are read from: its stored terms'
## variables, else its term labels' and column names.
predictorDataNames <- function(x.train) {
  trainTerms <- attr(x.train, "terms")
  if (!is.null(trainTerms)) {
    return(all.vars(attr(dropOffsetTerms(trainTerms), "variables")))
  }
  unique(c(attr(x.train, "term.labels"), colnames(x.train)))
}

## A sparse column of a data-frame test set made dense where the fit cannot
## take it resident: on a formula fit whose own column of that name is dense,
## the model frame replay reads its values (a data-dependent term such as
## poly() included), and on a fit with no level table the indicator expansion
## does. A sparseFactor becomes the factor over its levels, a sparseVector or
## a one-column sparse matrix a vector, a wider sparse matrix a matrix. Of a
## fit with a level table, a column the training design itself holds sparse, and
## every sparse column where it was made from a data frame, stays as given.
densifyUnheldSparseColumns <- function(x.test, x.train) {
  isSparseColumn <- vapply(x.test, isSparseDataFrameColumn, FALSE)
  if (
    !any(isSparseColumn) ||
      (is.null(attr(x.train, "terms")) &&
        !is.null(attr(x.train, "factor.levels")))
  ) {
    return(x.test)
  }
  expandsLevels <- is.null(attr(x.train, "factor.levels")) &&
    !is.null(attr(x.train, "drop"))
  heldSparse <- if (predictorSourceIsSparse(x.train) && !expandsLevels) {
    if (inherits(x.train, "dgCMatrix")) {
      colnames(x.train)
    } else {
      x.train$columnNames[x.train$map < 0L]
    }
  } else {
    character()
  }
  for (name in names(x.test)[isSparseColumn]) {
    if (
      name %in% heldSparse || any(startsWith(heldSparse, paste0(name, ".")))
    ) {
      next
    }
    x.test[[name]] <- denseColumn(x.test[[name]])
  }
  x.test
}

## A data frame's sparse column with every row written out; any other as it is.
denseColumn <- function(column) {
  if (!isSparseDataFrameColumn(column)) {
    column
  } else if (methods::is(column, "sparseFactor")) {
    sparseFactorToFactor(column)
  } else if (methods::is(column, "sparseVector")) {
    as.vector(column)
  } else if (ncol(column) == 1L) {
    as.vector(as.matrix(column))
  } else {
    as.matrix(column)
  }
}

# The variables 'x' of test rows with each that is one column of numbers held as
# the fit held it: as a vector, whose predictor is 'X', or as a matrix of one
# column, whose predictor is 'X.1' or has the column's own name after the dot.
singleColumnsAsTrained <- function(x, predictorNames, termLabels) {
  if (is.null(names(x))) {
    return(x)
  }
  # a vector under the name of one of the fit's columns is that column
  settled <- names(x) %in%
    predictorNames &
    vapply(x, function(column) is.null(dim(column)), NA)
  for (j in which(!settled)) {
    column <- .subset2(x, j)
    name <- names(x)[j]
    if (NCOL(column) != 1L || is.na(name) || !nzchar(name)) {
      next
    }
    sparse <- isSparseDataFrameColumn(column) &&
      !inherits(column, "sparseFactor")
    if (!sparse && !is.numeric(column) && !is.logical(column)) {
      next
    }
    fitted <- if (name %in% termLabels && !anyNA(predictorNames)) {
      predictorNames[resolveTermColumns(name, predictorNames, termLabels)]
    }
    if (length(fitted) == 1L && startsWith(fitted, paste0(name, "."))) {
      column <- if (sparse) {
        asDgCMatrix(methods::as(column, "sparseMatrix"))
      } else {
        matrix(column, ncol = 1L)
      }
      dimnames(column) <- list(NULL, substring(fitted, nchar(name) + 2L))
      x[[j]] <- column
    } else if (length(dim(column)) > 0L) {
      x[[j]] <- if (sparse) {
        methods::as(column, "sparseVector")
      } else {
        as.vector(column)
      }
    }
  }
  x
}

## The variables 'labels' of a fit's 'terms' on 'rows', a data frame: a plain
## column by its name, and one the formula computes by the formula, with the
## training predvars, as predict.lm does, so a data-dependent basis means at a
## new row what it meant in training, whatever other rows there are. A label the
## terms do not cover (a hazard fit's period, a sparse column) is read by its
## name, never as code, and so is every one of a fit made from a data frame,
## which has no terms. Those named in 'computed' the rows have as the fit does, and
## they are not computed again.
readTermColumns <- function(rows, terms, labels, argument, computed = NULL) {
  if (is.null(terms)) {
    # the fit's names in the fit's places are read by place, whatever they are:
    # an empty, missing or repeated name finds no column by itself
    if (identical(names(rows), labels)) {
      return(rows)
    }
    if (anyNA(labels) || !all(nzchar(labels)) || anyDuplicated(labels) > 0L) {
      stop(
        "some column names of 'x' were empty or repeated, so '",
        argument,
        "' needs the same column names in the same order",
        call. = FALSE
      )
    }
  } else if (!holdsVariables(rows, terms)) {
    given <- modelFrameNames(terms) %in% computed
    if (any(given)) {
      terms <- dropTermVariables(terms, which(given))
    }
    reads <- columnsRead(terms)
    if (!all(reads %in% names(rows))) {
      refuseOutsideVariables(terms, rows)
      refuseMissingVariables(
        reads,
        rows,
        argument,
        "the model",
        computedColumnsAdvice(rows, terms)
      )
    }
    rows <- computeTermVariables(rows, terms)
  }
  refuseMissingVariables(labels, rows, argument, "the model")
  rows[labels]
}

## Whether every variable of 'terms' is a plain column, and one that 'rows' has,
## so that nothing is left to refuse or to compute.
holdsVariables <- function(rows, terms) {
  variables <- as.list(attr(terms, "variables"))[-1L]
  all(vapply(variables, is.name, NA)) &&
    all(as.character(variables) %in% names(rows))
}

## What a refusal of 'rows' adds where they hold a column the formula computes,
## as model.frame() of a fit does, in the place of its variables.
computedColumnsAdvice <- function(rows, terms) {
  computed <- setdiff(
    intersect(modelFrameNames(terms), names(rows)),
    columnsRead(terms)
  )
  if (length(computed) > 0L) {
    paste0(
      "; give the variables, not the columns computed from them, ",
      quotedNameList(computed)
    )
  }
}

## 'rows' with the variables of 'terms' that are not plain columns of it
## computed, under the names model.frame() gives them. The formula is evaluated
## for those alone, and not at all where there are none.
computeTermVariables <- function(rows, terms, parent = baseenv()) {
  variables <- as.list(attr(terms, "variables"))[-1L]
  plain <- which(vapply(variables, is.name, NA))
  if (length(plain) == length(variables)) {
    return(rows)
  }
  if (length(plain) > 0L) {
    terms <- dropTermVariables(terms, plain)
  }
  computed <- stats::model.frame(
    evaluableTerms(terms, parent),
    data = rows,
    na.action = stats::na.pass
  )
  if (nrow(computed) != nrow(rows)) {
    # a function of the user's may give as many values as the fit had rows
    text <- "'%s' gives %d values for %d rows"
    name <- names(computed)[1L]
    stop(sprintf(text, name, nrow(computed), nrow(rows)), call. = FALSE)
  }
  rows[names(computed)] <- computed
  rows
}

## 'rows' with each date and date-time as the one of the two that the fit had in
## its place, 'kept', as c() makes them one: days are not seconds.
datesAsTrained <- function(rows, kept) {
  for (name in names(kept)) {
    other <- if (inherits(kept[[name]], "Date")) "POSIXct" else "Date"
    if (inherits(.subset2(rows, name), other)) {
      rows[[name]] <- c(kept[[name]], rows[[name]])
    }
  }
  rows
}

## A data frame of new rows as a design of the columns of 'x.train', the one
## reader of a user's frame: the fit's variables are found by name, any others
## ignored, and factors coded by label. 'argument' is the user's name for the
## frame and 'training' whether its rows take the place of training rows, for
## the refusals. A sparse column stays sparse where the fit takes it so.
## 'computed' is readTermColumns()'s.
readPredictorFrame <- function(
  rows,
  x.train,
  argument,
  training = FALSE,
  computed = NULL
) {
  labels <- attr(x.train, "term.labels")
  predictorNames <- colnames(x.train)
  # a fit made from a matrix has no terms, and names its columns alone
  byColumn <- is.null(labels) &&
    !is.null(predictorNames) &&
    anyDuplicated(predictorNames) == 0L
  if (byColumn) {
    lacking <- predictorNames[predictorNames %not_in% names(rows)]
    if (length(lacking) == 0L) {
      rows <- rows[predictorNames]
    } else {
      # a matrix column and a factor's indicators are named 'column.part'
      others <- setdiff(names(rows), predictorNames)
      isPart <- vapply(
        lacking,
        function(name) any(startsWith(name, paste0(others, "."))),
        NA
      )
      refuseMissingVariables(lacking[!isPart], rows, argument, "the model")
      hasPart <- vapply(
        others,
        function(name) any(startsWith(lacking, paste0(name, "."))),
        NA
      )
      rows <- rows[names(rows) %in% c(predictorNames, others[hasPart])]
    }
  }
  refusePOSIXltColumns(rows, predictorDataNames(x.train))
  rows <- densifyUnheldSparseColumns(rows, x.train)
  if (!is.null(labels)) {
    terms <- attr(x.train, "terms")
    if (!is.null(terms)) {
      terms <- dropOffsetTerms(terms)
    }
    rows <- readTermColumns(rows, terms, labels, argument, computed)
  }
  rows <- datesAsTrained(rows, attr(x.train, "date.columns"))
  # before a matrix of one column is made of a number, which a factor's one
  # indicator may look like
  rows <- codeByLevels(rows, x.train, argument, training)
  rows <- singleColumnsAsTrained(rows, predictorNames, labels)
  if (nrow(rows) == 0L) {
    return(matrix(
      0,
      0L,
      ncol(x.train),
      dimnames = if (!is.null(predictorNames)) list(NULL, predictorNames)
    ))
  }
  if (
    !is.null(attr(x.train, "factor.levels")) ||
      (is.null(labels) && any(vapply(rows, isSparseDataFrameColumn, NA)))
  ) {
    makeCategoricalModelMatrix(rows)
  } else {
    drop <- attr(x.train, "drop")
    if (is.list(drop) && length(drop) == length(rows)) {
      refuseWiderTestColumns(rows, drop, argument)
    }
    # a design with no drop record had no column dropped, so none is here: one
    # constant on the new rows, as every column of a one-row frame is, is a
    # value to predict at
    makeIndicatorModelMatrix(
      rows,
      if (!is.null(drop)) drop else FALSE,
      storage = "dense"
    )
  }
}

validateXTest <- function(
  x.test,
  x.train,
  refuseMissing = TRUE,
  missing.seen = NULL,
  argument = "test",
  training = FALSE,
  whole = TRUE,
  computed = NULL
) {
  termLabels <- attr(x.train, "term.labels")
  numPredictors <- ncol(x.train)
  predictorNames <- colnames(x.train)
  factorLevels <- attr(x.train, "factor.levels")
  varTypes <- attr(x.train, "varTypes")

  if (is.null(x.test)) {
    return(x.test)
  }
  # what the refusals call the fit's predictors, whose argument 'x' was unless
  # it is the rows' here
  fitted <- if (training) "the sampler's predictors" else "'x'"
  x.test <- newRows(x.test, argument)
  x.test <- asNumericPredictors(x.test)
  # a vector is one row, its names those of the columns
  if (is.numeric(x.test) && is.null(dim(x.test)) && length(x.test) > 0L) {
    x.test <- matrix(
      x.test,
      nrow = 1L,
      dimnames = list(NULL, names(x.test))
    )
  }
  if (is.numeric(x.test) && NCOL(x.test) == 0L) {
    return(NULL)
  }
  given <- x.test
  if (is.data.frame(x.test)) {
    x.test <- readPredictorFrame(x.test, x.train, argument, training, computed)
  }
  # a bare dgCMatrix test set takes the same resident path a mixed-container
  # test set's sparse columns already do (below), symmetric with a bare
  # dgCMatrix train set: wrap it as an all-sparse mixed container rather than
  # densifying. A bare numeric sparse matrix carries no factor levels, so it
  # cannot supply a categorical training column's values - refuse informatively
  # rather than let the bridge reject a malformed container.
  # any other sparse Matrix class takes the same path as its dgCMatrix
  x.test <- asDgCMatrix(x.test)
  if (inherits(x.test, "dgCMatrix")) {
    if (any(lengths(factorLevels) > 0L)) {
      stop(
        "a sparse matrix test set cannot supply values for a ",
        "categorical training column; supply '",
        argument,
        "' as a dense matrix or ",
        "data frame instead"
      )
    }
    x.test <- wrapSparseTestMatrix(x.test)
  }
  # a container assembled elsewhere carries its own level order, so its factor
  # columns - CSC-backed and dense-backed alike - are re-coded against the
  # training tables before anything reads their codes. One branch at this
  # funnel aligns every entrance (creation, setTestPredictor, predict,
  # getTrees) by construction; a container this call built from a data frame
  # was already coded against those tables, so it passes through untouched.
  if (inherits(x.test, "dbartsMixedMatrix") && !is.null(factorLevels)) {
    x.test <- alignContainerFactorLevels(
      x.test,
      predictorNames,
      factorLevels,
      argument
    )
  }
  # a sparse column's declared reference level means one thing to this
  # function's own densification (as.matrix.dbartsMixedMatrix, gated only
  # on is.na) and another to the engine (referenceCodeOf ignored for a
  # non-categorical column); refuse the mismatch here rather than let the two
  # disagree silently
  if (inherits(x.test, "dbartsMixedMatrix")) {
    refuseSparseTestReferenceAgainstTrainTypes(
      x.test,
      predictorNames,
      if (is.null(varTypes)) {
        rep.int(ORDINAL_VARIABLE, numPredictors)
      } else {
        varTypes
      }
    )
  }
  # a sparse-backed container stays resident (the engine codes it against the
  # training cuts); everything else densifies
  xTestIsSparseContainer <-
    inherits(x.test, "dbartsMixedMatrix") && predictorSourceIsSparse(x.test)
  if (!is.matrix(x.test) && !xTestIsSparseContainer) {
    x.test <- as.matrix(x.test)
  }

  if (!xTestIsSparseContainer) {
    if (!is.numeric(x.test) && !is.logical(x.test)) {
      stop("test matrix must be numeric")
    }

    if (is.integer(x.test) || is.logical(x.test)) {
      # storage.mode<- keeps the dimnames that matrix() would drop
      storage.mode(x.test) <- "double"
    }
  }

  if (!identical(NCOL(x.test), numPredictors)) {
    if (!whole) {
      stop("'", argument, "' must have ", numPredictors, " column(s)")
    }
    if (is.null(factorLevels) && is.data.frame(given)) {
      # a factor whose levels expand to another count of columns than
      # training's is named, with its levels
      testFactorLevels <- lapply(
        Filter(is.factor, lapply(given, denseColumn)),
        levels
      )
      mismatched <- Filter(
        function(nm) {
          !identical(
            length(resolveTermColumns(nm, predictorNames, termLabels)),
            length(resolveTermColumns(nm, colnames(x.test), termLabels))
          )
        },
        names(testFactorLevels)
      )
      if (length(mismatched) > 0L) {
        stop(
          "'",
          argument,
          "' factor '",
          mismatched[1L],
          "' does not match training's indicator columns ('",
          argument,
          "' levels: ",
          quotedLevelList(testFactorLevels[[mismatched[1L]]]),
          "); give the test factor the training levels, factor(x, levels = ",
          "...), or fit with factors = \"categorical\""
        )
      }
    }
    stop(
      "number of columns in '",
      argument,
      "' must be equal to that of ",
      fitted
    )
  }
  xIsNamed <- !is.null(predictorNames)
  testIsNamed <- !is.null(colnames(x.test))
  repeatedNames <- anyDuplicated(predictorNames) > 0L
  # both named, the fit's names distinct: 'test' is matched by name at any
  # predictor count, and a column that is not the fit's is refused, as at
  # setData and setPredictor
  if (xIsNamed && testIsNamed && !repeatedNames) {
    matchIndices <- match(predictorNames, colnames(x.test))
    if (any(is.na(matchIndices))) {
      stop(
        "column names of '",
        argument,
        "' do not match those of ",
        fitted,
        ": '",
        toString(predictorNames[is.na(matchIndices)]),
        "' present in ",
        fitted,
        " but not in '",
        argument,
        "' (whose columns are '",
        toString(colnames(x.test)),
        "')",
        formulaPrefixHint(
          predictorNames[is.na(matchIndices)],
          colnames(x.test),
          argument
        )
      )
    }
  }
  if (numPredictors > 1) {
    columnIndices <- seq.int(numPredictors)
    if (repeatedNames) {
      warning(
        fitted,
        " has repeated column names, so '",
        argument,
        "' is matched by position",
        call. = FALSE
      )
    } else if (!xIsNamed && testIsNamed) {
      warning(
        fitted,
        " and '",
        argument,
        "' are not both named; columns of '",
        argument,
        "' will be matched by position",
        call. = FALSE
      )
    } else if (xIsNamed && testIsNamed) {
      columnIndices <- matchIndices
    }

    if (xTestIsSparseContainer) {
      # reorder columns without densifying: the map re-points each predictor
      # position at its source, the names follow
      x.test$map <- x.test$map[columnIndices]
      if (!is.null(x.test$columnNames)) {
        x.test$columnNames <- x.test$columnNames[columnIndices]
      }
      if (xIsNamed) x.test$columnNames <- predictorNames
    } else {
      x.test <- x.test[, columnIndices, drop = FALSE]
      if (xIsNamed) colnames(x.test) <- predictorNames
    }
  }

  if (refuseMissing) {
    refuseTestMissingness(x.test, x.train, missing.seen = missing.seen)
  }

  x.test
}

## A formula fit's 'weights' or 'test' argument as model.frame reads its
## extras: the expression evaluated in 'data' with the formula's environment
## for every name 'data' does not carry, so a name is never looked up in this
## package's own frames, whatever the caller has defined globally. NULL when
## it cannot be evaluated there, which leaves the caller its plain argument.
findTermInFormulaData <- function(formula, data, term) {
  expr <- substitute(term)
  if (is.numeric(expr)) {
    return(term)
  }
  # any other constant is model.frame's to judge
  if (!is.language(expr)) {
    return(NULL)
  }
  enclos <- environment(formula)
  value <- tryCatch(
    if (missing(data) || is.null(data)) {
      eval(expr, enclos)
    } else if (is.environment(data)) {
      eval(expr, data)
    } else {
      eval(expr, data, enclos)
    },
    error = function(e) NULL
  )
  # a name that reached a function (base's t, say) found no value of the
  # caller's
  if (is.function(value)) NULL else value
}

## An 'offset.test' a fitting function reads before the data object does: its
## value, 'offset' named in it standing for the training offset, as the data
## object reads it. 'expr' is the argument as written in 'env', a wrapper's dots
## included, 'offset' the training offset or NULL, and 'value' the argument
## itself, forced only where no training offset stands for it.
readTestOffset <- function(expr, env, offset, value) {
  if (isDotsReference(expr)) {
    written <- recoverForwardedArgument(expr, env)
    expr <- written$expr
    env <- written$env
  }
  if (is.null(offset) || !("offset" %in% expressionDataNames(expr))) {
    refuseOffsetFunction(value)
    return(value)
  }
  eval(subTermInLanguage(expr, quote(offset), offset), env)
}

## offset.test = offset beside no 'offset' finds stats::offset.
refuseOffsetFunction <- function(offset.test) {
  if (is.function(offset.test)) {
    stop("cannot find test offset 'offset'", call. = FALSE)
  }
}

## The nearest binding of 'name' along env's chain that holds what an offset
## can be - a number, a list or NULL - as list(value =), and NULL when there is
## none. get0() cannot serve: it reports a name bound to NULL as one that is
## not bound at all.
findOffsetBinding <- function(name, env) {
  while (!identical(env, emptyenv())) {
    if (exists(name, envir = env, inherits = FALSE)) {
      value <- get(name, envir = env, inherits = FALSE)
      if (mode(ordinaryValues(value)) %in% c("numeric", "list", "NULL")) {
        return(list(value = value))
      }
    }
    env <- parent.env(env)
  }
  NULL
}

## A block of code rather than a function: evaluating a function this way in
## the caller's frame triggers an R CMD check warning.
getTestOffset <- quote({
  if (is.numeric(ordinaryValues(matchedCall$offset.test))) {
    return(list(offset.test = offset.test, fromOffset = FALSE))
  }
  if (is.null(matchedCall$offset.test)) {
    return(list(offset.test = NULL, fromOffset = FALSE))
  }

  # the training offset as given: one number, or one value - of a multinomial's
  # matrix one row - per row kept
  givenOffset <- if (!is.null(categoryOffset)) {
    if (is.null(countsSubset)) {
      categoryOffset
    } else {
      categoryOffset[countsSubset, , drop = FALSE]
    }
  } else if (isTRUE(offsetGivenAsScalar)) {
    offset[1L]
  } else {
    offset
  }

  # 'offset' named in offset.test is the argument: beside a formula's offset()
  # terms, which the training offset already includes and which are evaluated
  # on 'test' separately, it is the argument's own share - evaluated on 'test'
  # as the default is, or failing that its training value - and 0 when not
  # given
  argumentShare <- if (hasOffsetTerm) {
    testShare <- evaluateOffsetArgument(offsetArgument, test)
    if (is.null(argumentOffset)) {
      0
    } else if (!isFALSE(testShare)) {
      testShare
    } else if (isTRUE(offsetGivenAsScalar)) {
      argumentOffset[1L]
    } else {
      argumentOffset
    }
  }

  if (is.symbol(matchedCall$offset.test)) {
    testOffsetName <- as.character(matchedCall$offset.test)

    if (identical(testOffsetName, "offset") && hasOffsetTerm) {
      return(list(offset.test = argumentShare, fromOffset = FALSE))
    }
    if (identical(testOffsetName, "offset") && !is.null(givenOffset)) {
      return(list(offset.test = givenOffset, fromOffset = TRUE))
    }

    # a test-set column comes first: the test offset belongs to the test
    # rows, as predict.lm evaluates an offset in newdata
    if (
      !testIsMissing &&
        is.data.frame(test) &&
        any(names(test) == testOffsetName)
    ) {
      return(list(
        offset.test = test[[testOffsetName]],
        fromOffset = FALSE
      ))
    }

    if (
      is.formula(formula) &&
        !dataIsMissing &&
        any(names(data) == testOffsetName)
    ) {
      return(list(
        offset.test = data[[testOffsetName]],
        fromOffset = FALSE
      ))
    }
    # then the enclosure model.frame reads it in, and failing that the
    # caller's frame; never this function's own, which would answer a name
    # such as 'x' with the predictors. An offset is a value, so a function
    # met first along either chain - base's t, stats' df or sigma - is passed
    # over for the value it masks, and a name bound to NULL is a NULL offset,
    # as a literal NULL is
    for (env in unique(list(testOffsetEnclos, callerEnv))) {
      found <- findOffsetBinding(testOffsetName, env)
      if (!is.null(found)) {
        return(list(offset.test = found$value, fromOffset = FALSE))
      }
    }

    stop("cannot find test offset '", testOffsetName, "'")
  } else if (is.language(matchedCall$offset.test)) {
    ## offset.test could have been something like (offset + 0.5), or (offset + variable)
    baseOffset <- if (hasOffsetTerm) {
      argumentShare
    } else if (is.null(givenOffset)) {
      NA_real_
    } else {
      givenOffset
    }

    if (identical(matchedCall$offset.test, quote(offset))) {
      return(list(
        offset.test = baseOffset,
        fromOffset = !hasOffsetTerm
      ))
    }

    testOffset <- subTermInLanguage(
      matchedCall$offset.test,
      quote(offset),
      baseOffset
    )

    # in 'test', then 'data', each with the enclosure model.frame reads an
    # expression in for every name it does not carry; then that enclosure and
    # the caller's frame alone
    places <- c(
      if (
        !testIsMissing &&
          is.data.frame(test) &&
          any(all.vars(testOffset) %in% names(test))
      ) {
        rowPlaces(test, testOffsetEnclos)
      },
      if (is.formula(formula) && !dataIsMissing) {
        rowPlaces(data, testOffsetEnclos)
      },
      rowPlaces(NULL, testOffsetEnclos, callerEnv)
    )
    read <- readInPlaces(testOffset, places)
    if (!is.null(read$place)) {
      return(list(offset.test = read$value, fromOffset = FALSE))
    }
  }

  stop("cannot construct test offset")
})

# Classify a raw response for family routing. A factor/ordered/logical/
# character response declares a classification model; numeric passes through.
# The level count drives the 2 -> probit vs 3+ -> multinomial (bart2) / refusal
# (single-forest) split downstream. Shared by dbartsData's response coding and
# bart2's family = "auto" peek.
classifyResponse <- function(y) {
  if (is.factor(y)) {
    list(
      type = if (is.ordered(y)) "ordered factor" else "factor",
      n.levels = nlevels(y)
    )
  } else if (is.logical(y) && !is.matrix(y)) {
    list(type = "logical", n.levels = 2L)
  } else if (is.character(y) && !is.matrix(y)) {
    list(type = "character", n.levels = length(unique(y[!is.na(y)])))
  } else {
    list(type = "numeric", n.levels = NA_integer_)
  }
}

# Code a raw response to the doubles the engine reads and report its original
# type. A factor (or a character coerced with factor(), or a logical) becomes
# 0-based codes; a numeric response passes through as.double. The original
# levels are returned alongside so an ordinal fit can round-trip them; they
# are NULL for a numeric response (a numeric ordinal derives sort(unique(y))
# itself).
# codeResponse flattens any matrix response with as.double(), column-major,
# to length ncol(y) * nrow(y); called on a Surv object or an n x K matrix
# without this guard first, it silently produces a length mismatch against
# 'x' rather than naming the response shape dbartsData() cannot ingest.
## The attribute dbarts() sets on a formula it hands the data object under a
## logistic family.
binomialResponseAttr <- "dbartsBinomialResponse"

## The attribute dbarts() sets on a formula it hands the data object: the names
## that the forests' bases read, which the test rows keep or at() may set.
basisNamesAttr <- "dbartsBasisNames"

## The attribute a fit's entry point sets on the formula it hands the data
## object, so that a refusal there can advise what a fit's caller can do and a
## bare dbartsData() call's cannot.
fitDoorAttr <- "dbartsFitDoor"
markFitDoor <- function(formula) {
  if (is.formula(formula)) {
    attr(formula, fitDoorAttr) <- TRUE
  }
  formula
}

## A data frame as the matrix interface's response, one rule for every
## family: an all-numeric frame is its numeric matrix (a single column its
## vector, as d[[1]] is), which the family then reads as it reads any matrix
## of that width; a frame with a column that is not numeric is refused,
## advising the vector, which says what the column is. A one-column character
## matrix is its vector of labels, as a one-column basis is its vector, so the
## vector's rules apply to it at every door, and so is a matrix of one row of
## the 'n' values that a response of n rows has. Anything else is returned as it
## is.
readResponseFrame <- function(y, n) {
  y <- ordinaryValues(y)
  if (is.matrix(y) && !inherits(y, "Surv")) {
    aRow <- nrow(y) == 1L
    return(if (aRow || is.character(y)) rowValues(y, n) else y)
  }
  if (!is.data.frame(y)) {
    return(y)
  }
  if (length(y) == 0L) {
    stop("'y' is a data frame with no columns", call. = FALSE)
  }
  numeric <- vapply(y, is.numeric, NA)
  if (!all(numeric)) {
    stop(
      "'y' is a data frame with a column that is not numeric ('",
      names(y)[!numeric][1L],
      "'); give the response as a vector, d$y or d[[1]]",
      call. = FALSE
    )
  }
  y <- as.matrix(y)
  if (ncol(y) == 1L) {
    return(y[, 1L])
  }
  attr(y, "fromDataFrame") <- TRUE
  y
}

refuseMultiColumnResponse <- function(y) {
  if (inherits(y, "Surv")) {
    stop(
      "'y' is a survival response (Surv); dbartsData() takes a single-",
      "column response - fit through dbarts()/bart() with family = ",
      "\"aft\" or \"hazard\", which extract time and status first"
    )
  }
  if (is.matrix(y) && ncol(y) > 1L) {
    # classed so that dbarts() and xbart() can restate the refusal in terms
    # of the entry the caller used, which dbartsData() cannot know
    text <- if (ncol(y) == 2L) {
      paste0(
        "'y' is an n x 2 matrix; dbartsData() takes a single-column ",
        "response - successes and failures and per-category counts go to ",
        "dbartsData(counts = ), a (time, status) pair to dbarts()/bart() ",
        "with family = \"aft\"/\"hazard\""
      )
    } else {
      paste0(
        "'y' is an n x ",
        ncol(y),
        " matrix; dbartsData() takes a single-column response - pass per-",
        "category counts as dbartsData(counts = ) and fit with family = ",
        "\"multinomial\""
      )
    }
    stop(structure(
      class = c("dbartsMatrixResponseError", "error", "condition"),
      list(message = text, call = NULL, y = y)
    ))
  }
  invisible(NULL)
}

# TRUE for an n x K (K >= 3) numeric matrix whose complete rows hold only
# non-negative whole numbers: what family = "auto" reads as multinomial
# counts. A row with a missing cell is a missing response, left to
# na.action exactly as the explicit multinomial path leaves it.
isAutoCountMatrix <- function(y) {
  if (!is.matrix(y) || !is.numeric(y) || inherits(y, "Surv") || ncol(y) < 3L) {
    return(FALSE)
  }
  !any(notCounts(y))
}

# Restates a matrix-response refusal from dbartsData() for the entry the
# caller used: what to write there, under the family they wrote. 'entry' is
# "bart()/dbarts()" or "xbart()"; 'family' is the family token as requested.
restateMatrixResponseError <- function(e, entry, family) {
  y <- e$y
  K <- ncol(y)
  # a pair is the successes and failures of a binomial response, which a
  # single-column family and the BayesTree-style doors name too
  otherReadings <- paste0(
    "per-category counts need family = \"multinomial\"; a (time, status) ",
    "pair needs a survival::Surv response (which \"auto\" reads as ",
    "survival) or family = \"aft\" / \"hazard\""
  )
  readings <- if (K == 2L) {
    paste0("successes and failures need family = binomial; ", otherReadings)
  } else {
    otherReadings
  }
  text <- if (
    family == "probit" && K == 2L && entry %in% c("bart()/dbarts()", "xbart()")
  ) {
    probitBinomialMessage
  } else if (identical(entry, "xbart()")) {
    paste0(
      "xbart() takes a single-column response or, under family = binomial, ",
      "cbind(successes, failures); 'y' is an n x ",
      K,
      " matrix, and it cross-validates neither multinomial counts nor a ",
      "survival response; use bart() instead - ",
      otherReadings
    )
  } else if (entry %in% c("bartBT()", "rbart_vi()")) {
    paste0(
      entry,
      " takes a single-column response but 'y' is an n x ",
      K,
      " matrix, and it ",
      if (identical(entry, "xbart()")) "cross-validates" else "fits",
      " neither multinomial counts nor a survival response; use bart() ",
      "instead - ",
      readings
    )
  } else if (
    family %in% c("aft", "hazard", "hazard.probit", "hazard.logistic")
  ) {
    # the caller already named the survival family; what is wrong is the
    # spelling of the response, which a formula writes as Surv()
    paste0(
      "family = \"",
      family,
      "\" takes a formula response written survival::Surv(time, status); ",
      "'y' is an n x ",
      K,
      " matrix, and cbind() on the left of a formula is not read as a ",
      "time and a status"
    )
  } else if (family == "logistic") {
    binomialCountColumnsMessage(K, "the response is")
  } else if (family != "auto") {
    paste0(
      "family = \"",
      family,
      "\" takes a single-column response but 'y' is an n x ",
      K,
      " matrix - ",
      readings
    )
  } else if (K == 2L) {
    paste0(
      "'y' is an n x 2 matrix, which family = \"auto\" leaves ambiguous - ",
      "successes and failures need family = binomial; ",
      otherReadings
    )
  } else if (isAutoCountMatrix(y)) {
    paste0(
      "an n x ",
      K,
      " count matrix as a formula response is fit by bart(cbind(c1, c2, ",
      "c3) ~ x, data), which needs 'data'; dbarts() takes counts on the ",
      "matrix interface, dbarts(x, counts, family = \"multinomial\")"
    )
  } else {
    paste0(
      "'y' is an n x ",
      K,
      " matrix with negative, fractional or non-numeric entries, which ",
      "family = \"auto\" does not read as multinomial counts; per-category ",
      "counts must be non-negative whole numbers (NA marks a missing row)"
    )
  }
  # a matrix that was a data frame is called one
  if (isTRUE(attr(y, "fromDataFrame", exact = TRUE))) {
    text <- gsub(
      paste0("an n x ", K, " matrix"),
      paste0("a data frame of ", K, " columns"),
      text,
      fixed = TRUE
    )
  }
  # classed, and carrying the response, so a door that wraps this one can
  # restate it once more in its own words
  stop(structure(
    class = c("dbartsMatrixResponseRestated", "error", "condition"),
    list(message = text, call = NULL, y = y)
  ))
}

withMatrixResponseRestated <- function(entry, family, expr) {
  tryCatch(
    expr,
    dbartsMatrixResponseError = function(e) {
      restateMatrixResponseError(e, entry, family)
    }
  )
}

codeResponse <- function(y) {
  info <- classifyResponse(y)
  coded <- if (info$type == "numeric" || info$type == "logical") {
    as.double(y)
  } else {
    as.double(as.integer(if (is.character(y)) factor(y) else y) - 1L)
  }
  levels <- if (is.factor(y)) {
    levels(y)
  } else if (info$type == "character") {
    levels(factor(y))
  } else {
    NULL
  }
  list(y = coded, type = info$type, n.levels = info$n.levels, levels = levels)
}

# Resolve family for a categorical (factor/logical/character) response ahead
# of a single-forest fit: a 2-level response is a binary classification
# (family = "auto" fits probit); 3+ levels is multinomial, which none of
# dbarts()/xbart() implement (only bart2(family = "multinomial")
# does). A numeric response is returned unchanged - a caller that also
# resolves the 0/1-vs-continuous ambiguity for numeric responses does so
# itself afterward (dbarts()/xbart() do).
#
# `caller` names the entry point for the 2-level conflict message and the
# non-split multinomial message ("CALLER does not fit a K-level ..."), used
# as-is by xbart(): it is reached only directly, so the
# auto/explicit distinction adds nothing at K >= 3 (every family choice is
# equally invalid). dbarts() passes splitMultinomialMessage = TRUE instead,
# because it is also reached anonymously through bart() (which never sets an
# explicit family): its auto-branch message cannot name a single caller and
# instead lists every single-forest entry point (passed via `caller`), while
# its explicit-family branch echoes the conflicting family like the 2-level
# message does. `shownFamily` is the family those two messages name: the
# caller's own token where the entry point has remapped it ("student" fits
# as "gaussian"). `door` is the function the auto message says cannot fit the
# response: the one that was called, dbarts() or dbartsSpec(); bart() fits a
# factor of 3 or more levels as multinomial and never reaches it.
resolveClassificationFamily <- function(
  data,
  family,
  caller,
  incompatibleFamilies,
  splitMultinomialMessage = FALSE,
  allowOrdinal = FALSE,
  shownFamily = family,
  door = "dbarts()",
  response = "y"
) {
  responseType <- data@response.type
  K <- data@response.n.levels
  # ordinal (cumulative probit): only
  # dbarts()/bart() pass allowOrdinal = TRUE. family = "ordinal" is the
  # explicit primitive and forces the model on any response (numeric levels are
  # sort(unique(y)), resolved later); family = "auto" auto-dispatches an ORDERED
  # factor to it, announced. The other single-forest entries leave allowOrdinal
  # FALSE and fall through to their K >= 3 refusals below. is.ordered() is the
  # disjoint key: an unordered K >= 3 factor stays multinomial.
  if (allowOrdinal) {
    if (identical(family, "ordinal")) {
      # text has no order: the sort order, which depends on the locale, would
      # make one
      if (responseType == "character") {
        stop(
          ordinalCharacterMessage(data@response.levels, response),
          call. = FALSE
        )
      }
      return("ordinal")
    }
    # a 2-level ordered factor is binary (probit); only a 3+-level ordered
    # factor is a genuine ordinal scale worth auto-dispatching
    if (family == "auto" && responseType == "ordered factor" && K >= 3L) {
      return("ordinal")
    }
  }
  if (responseType == "numeric") {
    return(family)
  }
  if (K >= 3L) {
    # a 3+-level ORDERED factor is ordinal (reached here only from an entry that
    # cannot fit it - xbart; dbarts/bart route ordinal above); every
    # other 3+-level factor/character is unordered multinomial
    isOrdered <- identical(responseType, "ordered factor")
    model <- if (isOrdered) "ordinal" else "multinomial"
    suggestion <- if (isOrdered) {
      "bart(x, y, family = \"ordinal\")"
    } else {
      "bart(x, y, family = \"multinomial\")"
    }
    if (!splitMultinomialMessage) {
      stop(
        caller,
        " does not fit a ",
        K,
        "-level ",
        responseType,
        " response; ",
        model,
        " classification requires ",
        suggestion
      )
    }
    if (family == "auto") {
      stop(
        "a ",
        K,
        "-level ",
        responseType,
        " response is ",
        model,
        "; fit it with ",
        suggestion,
        if (isOrdered) {
          paste0(" - ", caller, " fit only binary and continuous responses")
        } else {
          paste0(
            " or dbarts(x, y, family = \"multinomial\") - ",
            door,
            " fits only binary and continuous responses"
          )
        }
      )
    }
    stop(familyCannotFitMessage(shownFamily, responseType, K))
  }
  if (family == "auto") {
    family <- "probit"
  } else if (family %in% incompatibleFamilies) {
    stop(familyCannotFitMessage(shownFamily, responseType, K))
  }
  if (responseType == "character" && K == 2L) {
    stop(
      characterResponseMessage(data@response.levels, response),
      call. = FALSE
    )
  }
  family
}

## The refusal of a family that cannot fit a categorical response, as
## dbarts() words it and as a sampler's setData words it. A response of three
## or more levels is multinomial, or ordinal if it is an ordered factor.
## Text of two values is told to become a factor or 0/1 for a binary fit; the
## sentence about family = "auto" is for a factor, as auto refuses text.
familyCannotFitMessage <- function(family, responseType, K) {
  if (K >= 3L) {
    isOrdered <- identical(responseType, "ordered factor")
    model <- if (isOrdered) "ordinal" else "multinomial"
    suggestion <- if (isOrdered) {
      "bart(x, y, family = \"ordinal\")"
    } else {
      "bart(x, y, family = \"multinomial\")"
    }
    return(paste0(
      "family \"",
      family,
      "\" cannot fit a ",
      K,
      "-level ",
      responseType,
      " response; a 3+-level ",
      responseType,
      " is ",
      model,
      " (",
      suggestion,
      ")"
    ))
  }
  ending <- if (identical(responseType, "character")) {
    if (identical(K, 2L)) {
      "; for a binary fit, make it a factor or 0/1"
    } else {
      ""
    }
  } else {
    paste0(
      "; a 2-level factor is a binary classification ",
      "(family = \"auto\" fits probit)"
    )
  }
  paste0(
    "family \"",
    family,
    "\" cannot fit a ",
    responseType,
    " response",
    ending
  )
}

## The message of a survival or hazard family given a response that holds no
## survival times.
survivalNeededMessage <- function(family) {
  paste0(
    "family \"",
    family,
    "\" needs a survival::Surv or two-column (time, status) response"
  )
}

## What a sampler's setData does with a data object built from text, as
## dbarts() does it at creation: a multinomial sampler takes it; a survival
## sampler needs survival times; an ordinal one refuses text of any number of
## values; a probit or logistic one refuses two values, whose success the sort
## order would pick; any other family cannot fit it. 'hazard' is TRUE for a
## hazard sampler, whose family is probit or logistic.
refuseCharacterData <- function(data, family, hazard, response = "y") {
  if (!identical(data@response.type, "character")) {
    return(invisible(NULL))
  }
  K <- data@response.n.levels
  message <- if (identical(family, "multinomial")) {
    NULL
  } else if (hazard || identical(family, "aft")) {
    survivalNeededMessage(if (hazard) "hazard" else "aft")
  } else if (identical(family, "ordinal")) {
    ordinalCharacterMessage(data@response.levels, response)
  } else if (family %in% c("probit", "logistic")) {
    if (identical(K, 2L)) {
      characterResponseMessage(data@response.levels, response)
    } else if (K >= 3L) {
      familyCannotFitMessage(family, "character", K)
    }
  } else {
    familyCannotFitMessage(family, "character", K)
  }
  if (!is.null(message)) {
    stop(message, call. = FALSE)
  }
  invisible(NULL)
}

## The refusal of a two-value character response in a binary fit, written from
## its values: a character vector does not say which value is the success, and
## its sort order, which depends on the locale, would decide. 'levels' are the
## two values, listed in code point order so the message is the same in every
## locale, and 'response' is the response as the caller wrote
## it.
characterResponseMessage <- function(levels, response = "y") {
  code <- function(x) paste0(deparse(x), collapse = "")
  levels <- sort(levels, method = "radix")
  paste0(
    "the response must be binary, and a character response does not say ",
    "which value is the success: write factor(",
    response,
    ", levels = ",
    code(rev(levels)),
    ") if ",
    code(levels[1L]),
    " is the success, or factor(",
    response,
    ", levels = ",
    code(levels),
    ") if ",
    code(levels[2L]),
    " is, or 0/1"
  )
}

## The refusal of a character response in an ordinal fit, whatever its number
## of values, written from its values in code point order (the same in every
## locale). Past five values the call lists five and ends with "...".
ordinalCharacterMessage <- function(levels, response = "y") {
  levels <- sort(unique(levels), method = "radix")
  n <- length(levels)
  shown <- paste0(
    vapply(utils::head(levels, 5L), function(x) deparse(x), ""),
    collapse = ", "
  )
  paste0(
    response,
    " is text, so its categories have no order. For an ordinal fit, make it ",
    "a factor with the levels from lowest to highest: factor(",
    response,
    ", levels = c(",
    shown,
    if (n > 5L) ", ...",
    ")), ",
    if (n > 5L) {
      paste0("with all ", n, " values, reordered as needed.")
    } else {
      "reordered as needed."
    }
  )
}

## The response as a call wrote it, for a message: the left side of a formula,
## else the argument y where it is a name or a short call, else "y".
responseWrittenAs <- function(matchedCall, env = parent.frame()) {
  short <- function(expr) {
    text <- paste0(deparse(expr, backtick = TRUE), collapse = "")
    if (nchar(text) <= 60L && !grepl("<", text, fixed = TRUE)) text else NULL
  }
  fit <- matchedCall[["formula"]]
  if (is.symbol(fit) || isHandedOn(fit)) {
    fit <- tryCatch(eval(fit, env), error = function(e) NULL)
  }
  if (
    (is.call(fit) && identical(fit[[1L]], as.symbol("~"))) ||
      inherits(fit, "formula")
  ) {
    if (length(fit) == 3L) {
      left <- short(fit[[2L]])
      return(if (is.null(left)) "y" else left)
    }
    return("y")
  }
  # the x/y form: the response is the second argument, named y or, as bart()
  # and dbarts() take it, in the place of data
  y <- if (!is.null(matchedCall[["y"]])) {
    matchedCall[["y"]]
  } else {
    matchedCall[["data"]]
  }
  if (
    (is.symbol(y) || is.call(y)) &&
      !is.null(short(y)) &&
      is.character(tryCatch(eval(y, env), error = function(e) NULL))
  ) {
    return(short(y))
  }
  "y"
}

# Resolve the ordered category structure for an ordinal (cumulative-probit) fit
# from a dbartsData whose family has resolved to "ordinal". Returns the
# ONE-based category codes the engine reads
# (its y_ holds 1..K), the count K, and the ordered level labels for the
# round-trip. A factor/character response takes its stored level order - an
# UNORDERED one with an informational note, since the factor default
# (alphabetical) is rarely the intended scale; a numeric/integer/logical
# response uses sort(unique(y)) as the ordered levels. Called once, where the
# recoding happens (dbarts()), so the note fires once.
resolveOrdinalResponse <- function(data) {
  labels <- data@response.levels
  if (is.null(labels)) {
    # numeric/integer/logical: the distinct sorted values are the ordered
    # levels, so a continuous response would silently become one category per
    # distinct value; only a whole-number response names a plausible set of
    # ordered categories
    if (any(dataResponse(data) != round(dataResponse(data)))) {
      stop(
        "family \"ordinal\" requires a factor or an integer-valued ",
        "response, not continuous values"
      )
    }
    levels <- sort(unique(dataResponse(data)))
    codes <- match(dataResponse(data), levels)
    labels <- as.character(levels)
  } else {
    # the response holds 0-based factor codes (codeResponse) where the engine
    # wants 1..K, unless it is a sampler's, whose codes are the engine's
    # already (its slot ordinal.codes) and whose category order is settled
    held <- data@ordinal.codes
    codes <- as.integer(dataResponse(data)) + if (held) 0L else 1L
    if (!held && data@response.type != "ordered factor") {
      message(
        "family = \"ordinal\": the ",
        data@response.type,
        " response is unordered; its category order is taken from the level ",
        "order (",
        paste(labels, collapse = " < "),
        ")"
      )
    }
  }
  K <- length(labels)
  if (K < 2L) {
    stop(
      "family = \"ordinal\" requires a response with at least 2 categories; ",
      "to declare categories that no row takes, give the response as ",
      "factor(y, levels = ...)"
    )
  }
  list(y = as.double(codes), K = as.integer(K), levels = labels)
}

# Resolve the negative-binomial shape argument to the length-1 real the C
# bridge reads off the model's shape slot. NA (the
# default) estimates r, encoded as a non-positive spec; a supplied value holds
# r at that positive number.
resolveShape <- function(shape) {
  if (length(shape) != 1L) {
    stop("'shape' must be a single value")
  }
  if (is.na(shape)) {
    return(-1) # a non-positive spec estimates r
  }
  if (!is.numeric(shape) || shape <= 0) {
    stop("'shape' must be a positive number")
  }
  as.double(shape)
}

# Validate and subset a user-supplied weights vector for the x/y interfaces
# (the sparse dgCMatrix branch and the numeric/data.frame/factor branch carry
# byte-identical validation): a NULL passes through, otherwise the vector is
# numeric-checked, length-1 recycled to the observation count, length-validated
# against 'y', and finally restricted to 'subset'. The missing(weights) guard
# that produces the NULL stays inline at each call site, since missing() must
# reference the dbartsData formal.
validateXYWeights <- function(weights, initialNumObservations, subset) {
  if (is.null(weights)) {
    return(NULL)
  }
  weights <- valuePerRow(weights, "weights", initialNumObservations)
  if (!is.numeric(weights)) {
    stop("'weights' must be a numeric vector")
  }
  weights <- as.double(weights)
  if (length(weights) == 1L) {
    weights <- rep_len(weights, initialNumObservations)
  }
  if (length(weights) != initialNumObservations) {
    stop("'weights' must have the same length as 'y'")
  }
  weights[subset]
}

# Validate and subset a user-supplied list of per-forest amplitude bases, the
# matrices a multi-forest fit combines its forests through. A NULL passes
# through; otherwise every non-null element is read by class (basisClass): one
# of a class a basis does not take is refused, numbers are coerced to a
# numeric matrix and a factor, a character vector or a logical vector stays as
# it is. Only the length is checked, against 'numRows', and 'subset', if
# given, is applied as it is; what the kept rows hold, a missing value among
# it, is judged where they are final (finishBasisRows). 'argument' names the
# surface the value came from and 'rows' what the row count is checked
# against.
validateForestBases <- function(
  bases,
  numRows,
  subset = NULL,
  argument = "bases",
  rows = "'y'"
) {
  if (is.null(bases)) {
    return(NULL)
  }
  if (!is.list(bases)) {
    stop("'", argument, "' must be a list of per-forest basis matrices")
  }
  labels <- attr(bases, "forest.labels", exact = TRUE)
  lapply(seq_along(bases), function(i) {
    basis <- readBasisValue(bases[[i]], argument, forestName(i, labels))
    if (is.null(basis)) {
      return(NULL)
    }
    if (NROW(basis) != numRows) {
      stop("'", argument, "' must have the same length as ", rows)
    }
    if (!is.null(subset)) {
      basis <- cutBasisRows(basis, subset)
    }
    basis
  })
}

# A basis handed over as a value, read by class (basisClass): one of a class a
# basis does not take is refused, naming 'forest', and numbers become a
# numeric matrix.
readBasisValue <- function(basis, argument, forest) {
  if (is.null(basis)) {
    return(NULL)
  }
  read <- basisClass(basis)
  if (is.na(read$kind)) {
    refuseBasisClass(read, argument, forest, NCOL(basis))
  }
  if (read$kind == "numeric") {
    basis <- as.matrix(basis)
    storage.mode(basis) <- "double"
  }
  basis
}

# An integer means what the same number as a double does; a factor is not one.
integerToDouble <- function(x) {
  if (is.integer(x)) {
    storage.mode(x) <- "double"
  }
  x
}

# Validate and subset a user-supplied offset vector for the x/y interfaces
# (shared by both x/y branches): a NULL passes through unchanged, otherwise
# the vector is numeric-checked, length-1 recycled (which
# sets offsetGivenAsScalar = TRUE, a longer vector FALSE), length-validated
# against 'y', and restricted to 'subset'. offsetGivenAsScalar is threaded in
# and back out so a NULL offset leaves it untouched. The offsetIsMissing guard
# that produces the NULL stays inline at each call site.
validateXYOffset <- function(
  offset,
  initialNumObservations,
  subset,
  offsetGivenAsScalar
) {
  if (!is.null(offset)) {
    if (!is.numeric(offset)) {
      stop("'offset' must be numeric")
    }
    if (length(offset) == 1L) {
      offset <- rep_len(offset, initialNumObservations)
      offsetGivenAsScalar <- TRUE
    } else {
      offsetGivenAsScalar <- FALSE
    }
    if (length(offset) != initialNumObservations) {
      stop("'offset' must have the same length as 'y'")
    }
    offset <- offset[subset]
  }
  list(offset = offset, offsetGivenAsScalar = offsetGivenAsScalar)
}

# The refusal for a multinomial response that is neither labels nor counts,
# said by bart() and dbarts() alike: a bare number is not a category label.
multinomialResponseMessage <- paste0(
  "family = \"multinomial\" requires a factor (or character) response, ",
  "or an n x K count matrix"
)

# The refusal for a multinomial response of labels with fewer than two levels,
# said by bart() and dbarts() alike.
multinomialOneLevelMessage <- paste0(
  "family = \"multinomial\" requires a response with at least 2 levels; ",
  "to declare levels that no row takes, give the response as ",
  "factor(y, levels = ...)"
)

# The shapes a multinomial response is written in, read alike by bart() and
# dbarts(): a data frame is the numeric matrix of its columns (one that is
# not numeric is refused, a column of labels included), and a character matrix
# of one column, or of one row of the 'n' labels of n rows, is its vector.
# Returns a numeric matrix, or a vector for the caller's label path.
readMultinomialShape <- function(y, n = NA) {
  refuse <- function(type) {
    stop(
      "a multinomial count-matrix response must be numeric, not ",
      type,
      "; give labels as a vector, or as a one-column matrix of labels",
      call. = FALSE
    )
  }
  y <- ordinaryValues(y)
  if (is.data.frame(y)) {
    if (!all(vapply(y, is.numeric, NA))) {
      # a factor column reads as the factor it is, not the text as.matrix
      # makes of it
      refuse(
        if (any(vapply(y, is.factor, NA))) "factor" else typeof(as.matrix(y))
      )
    }
    y <- as.matrix(y)
  }
  if (is.character(y)) {
    y <- rowValues(y, n)
  }
  if (is.matrix(y) && !is.numeric(y)) {
    refuse(typeof(y))
  }
  y
}

# Coerce a raw multinomial response to the n x K count matrix the softmax
# engine's response is. Two shapes arrive: an
# n x K matrix (or data frame) of non-negative integer counts, whose trials are
# its row sums, and a length-n vector of labels - a factor or character - which
# is the single-trial special case, one-hot expanded with every trial 1. A
# number or a logical is refused: neither names a category, and reading whole
# numbers as codes would build an empty category for y in 1, 2, 3. The
# category labels ride the result's COLUMN NAMES, the carrier that survives
# both serialization and the engine's re-creation; the engine reads neither.
# A missing label one-hot-expands to an all-NA row rather than erroring: a
# single-trial spike has no cell to put a missing category in, so the row
# itself is what is missing, exactly as a count-matrix row is missing when
# any of its cells is NA (validateMultinomialCounts). na.action reads that
# row downstream, as it does for every other family's response.
resolveMultinomialCounts <- function(y) {
  y <- readMultinomialShape(y)
  if (is.matrix(y)) {
    return(y)
  }
  if (is.character(y)) {
    y <- factor(y)
  }
  if (!is.factor(y)) {
    stop(multinomialResponseMessage)
  }
  codes <- as.integer(y)
  levels <- levels(y)
  K <- length(levels)
  if (K < 2L) {
    stop(multinomialOneLevelMessage, call. = FALSE)
  }
  counts <- matrix(0L, length(codes), K, dimnames = list(NULL, levels))
  complete <- !is.na(codes)
  counts[cbind(seq_along(codes)[complete], codes[complete])] <- 1L
  counts[!complete, ] <- NA_integer_
  counts
}

# Whether a data object's response is labels a multinomial sampler can read as
# its categories: a factor, ordered or not, or a character vector. A logical
# names no category and is not.
dataCarriesLabels <- function(data) {
  data@response.type %in% c("factor", "ordered factor", "character")
}

# A data object whose response is labels (dataCarriesLabels) as the one a
# multinomial sampler takes: the single-trial count matrix, one column per
# entry of 'categories' in that order, each label matched to its column by
# name, y the trials, and the response recorded as written as a factor. A data
# object holds no missing response, so every row has a label. A label not among
# 'categories' is refused by name, after 'where'.
dataLabelsAsCounts <- function(data, categories, where) {
  labels <- data@response.levels[dataResponse(data) + 1]
  foreign <- setdiff(unique(labels), categories)
  if (length(foreign) > 0L) {
    stop(
      where,
      "the response has the labels ",
      quotedLabels(foreign),
      " that the sampler lacks; its categories are ",
      quotedLabels(categories)
    )
  }
  counts <- resolveMultinomialCounts(factor(labels, levels = categories))
  data@counts <- counts
  data@counts.as.factor <- TRUE
  dataResponse(data) <- as.double(rowSums(counts))
  data@response.type <- "numeric"
  data@response.levels <- NULL
  data@response.n.levels <- NA_integer_
  data
}

# Validate and subset a multinomial count response for dbartsData: an n x K
# matrix of non-negative whole numbers with at least two categories. A row with
# no trial is accepted, entering no likelihood, and this stays silent about it:
# the warning is warnZeroTrials', raised where a sampler takes the matrix. The
# engine re-derives the trials and re-checks every invariant; this is the R
# layer's own (safe over fast) refusal, and the one that names the argument
# the caller wrote. 'subset' already reflects na.action's own row selection
# when allowMissing is TRUE (dbartsData's own ingestion): a row dropped there
# (every na.action but na.pass) is gone after the subset below, and na.pass
# keeps it, all-NA, for the generic missing-response check downstream to
# name. allowMissing is FALSE for every
# other caller ($setResponse mutates a live sampler's response outright, with
# no na.action of its own to defer to), where any NA is refused here by name.
validateMultinomialCounts <- function(
  counts,
  initialNumObservations,
  subset,
  allowMissing = FALSE
) {
  if (is.null(counts)) {
    return(NULL)
  }
  if (is.data.frame(counts)) {
    counts <- as.matrix(counts)
  }
  if (!is.matrix(counts) || !is.numeric(counts)) {
    stop("'counts' must be a numeric matrix")
  }
  if (nrow(counts) != initialNumObservations) {
    stop("'counts' must have the same number of rows as 'y' has elements")
  }
  if (ncol(counts) < 2L) {
    stop("'counts' must have at least two categories")
  }
  counts <- validateCounts(counts, "'counts'", rows = subset)
  kept <- counts[subset, , drop = FALSE]
  if (!allowMissing && anyNA(kept)) {
    stop("'counts' cannot be NA")
  }
  kept
}

# Evaluates expr, a re-creation of a sampler that already exists, with the
# zero-trial warning held off: re-creating introduces no rows, so it neither
# warns nor spends the key.
withoutZeroTrialsWarning <- function(expr) {
  keys <- c("multinomialZeroTrials", "binomialZeroTrials")
  spent <- mget(keys, envir = onceWarnState, ifnotfound = list(NULL))
  for (key in keys) {
    onceWarnState[[key]] <- TRUE
  }
  on.exit(
    for (key in keys) {
      onceWarnState[[key]] <- spent[[key]]
    }
  )
  expr
}

# Warns, once per session, that a count matrix a sampler has just taken has
# rows with no trial, under a key of the model's own so that one model's
# notice never hides the other's. Called only after the creation, $setResponse
# or $setData .Call has returned, so a refused call never spends the key; NULL
# (a sampler that carries no counts) and a matrix without such a row are
# silent.
warnZeroTrials <- function(counts, binomial = FALSE) {
  if (is.null(counts)) {
    return(invisible(NULL))
  }
  numEmpty <- sum(rowSums(counts) == 0L, na.rm = TRUE)
  if (numEmpty > 0L) {
    warnOnce(
      if (binomial) "binomialZeroTrials" else "multinomialZeroTrials",
      sprintf(
        paste0(
          if (binomial) "binomial rows" else "multinomial count rows",
          " with zero trials (%d of %d) contribute nothing to the ",
          "likelihood and still receive fitted probabilities"
        ),
        numEmpty,
        nrow(counts)
      )
    )
  }
  invisible(NULL)
}

# A vector or a matrix of the Matrix package, which Z %*% b is where Z is sparse,
# as the ordinary one; anything else as it is.
ordinaryValues <- function(value) {
  if (!isS4(value)) {
    value
  } else if (methods::is(value, "Matrix")) {
    as.matrix(value)
  } else if (methods::is(value, "sparseVector")) {
    as.vector(value)
  } else {
    value
  }
}

# A value for each of 'n' rows, given as an array: a matrix of one column, which
# scale(x) is, a matrix of one row that holds exactly n values, which
# t(b) %*% t(x) is, and an array of one dimension are their vector, of any type,
# which is the caller's to take or refuse as it does a vector's. Anything else
# is returned as it is. 'n' is read for a matrix of one row alone.
rowValues <- function(value, n) {
  if (is.null(attributes(value))) {
    return(value)
  }
  value <- ordinaryValues(value)
  shape <- dim(value)
  isVector <- length(shape) == 1L ||
    (length(shape) == 2L &&
      (shape[2L] == 1L || (shape[1L] == 1L && isTRUE(shape[2L] == n))))
  if (is.atomic(value) && isVector) as.vector(value) else value
}

# The same where a vector is what is taken: any other shape is refused.
# 'single' is whether one number stands for every row. 'rows', the word for a
# row, has the length held to one or 'n' and the values to numbers, a missing
# one being its row's na.action's to answer; without it both are the caller's
# to refuse.
valuePerRow <- function(value, argument, n, single = TRUE, rows = NULL) {
  value <- rowValues(value, n)
  if (length(dim(value)) > 1L) {
    refuseMatrixValues(value, argument, multinomial = FALSE, single = single)
  }
  if (is.null(rows) || is.null(value)) {
    return(value)
  }
  isNumber <- is.numeric(value) || (is.logical(value) && all(is.na(value)))
  if (!isNumber || !(length(value) %in% c(1L, n))) {
    stop(
      "'",
      argument,
      "' must be one number or one per ",
      rows,
      " (",
      n,
      ")",
      call. = FALSE
    )
  }
  value
}

# New rows in the form that every reader of them takes, whoever holds them: a
# plain list of columns is a data frame, as predict.lm reads one, and a column of
# a list or a data frame is ordinary (rowValues), or as given where it is sparse.
# In a list one value stands for every row, as in data.frame(). A matrix and a
# vector, which is one row, stay as they are, and so does a data frame's own
# matrix of one column, which the fit may read as X[, 1]. A list's rows have no
# names.
# 'argument' is what a refusal calls the rows.
newRows <- function(rows, argument = "newdata") {
  refuseAt(
    rows,
    "'",
    argument,
    "' takes the rows themselves here, not at(); change them first, as in ",
    argument,
    " = transform(rows, z = 1)"
  )
  if (inherits(rows, "dbartsAtRows")) {
    rows <- rows$rows
  }
  if (is.data.frame(rows)) {
    for (j in which(vapply(rows, isS4, NA))) {
      if (!isSparseDataFrameColumn(rows[[j]])) {
        rows[[j]] <- rowValues(rows[[j]], nrow(rows))
      }
    }
    return(rows)
  }
  if (!is.list(rows) || is.object(rows)) {
    return(rows)
  }
  if (length(rows) == 0L) {
    stop("'", argument, "' must be a data frame, a matrix or a vector")
  }
  n <- numListRows(rows)
  rows <- lapply(rows, function(column) {
    if (isSparseDataFrameColumn(column) && NROW(column) == n) {
      return(column)
    }
    column <- rowValues(column, n)
    if (is.null(dim(column)) && is.atomic(column) && length(column) == 1L) {
      rep(column, n)
    } else {
      column
    }
  })
  if (any(vapply(rows, NROW, 0L) != n)) {
    stop(
      "the columns of '",
      argument,
      "' do not all have the same number of rows",
      call. = FALSE
    )
  }
  # as.data.frame() would refuse a sparse column and take a matrix apart
  whole <- vapply(rows, function(v) isS4(v) || length(dim(v)) > 1L, NA)
  frame <- as.data.frame(rows[!whole], optional = TRUE)
  if (any(whole)) {
    if (is.null(names(rows))) {
      names(rows) <- rep("", length(rows))
    }
    rows[!whole] <- frame
    frame <- structure(
      rows,
      class = "data.frame",
      row.names = .set_row_names(n)
    )
  }
  attr(frame, "unnamed") <- TRUE
  frame
}

# The number of rows that a plain list of columns has. A matrix of one row is a
# row, or a value for each row that a longer column shows there to be; where
# every column is one, of the same width, they are values.
numListRows <- function(columns) {
  rows <- vapply(columns, NROW, 0L)
  widths <- vapply(columns, NCOL, 0L)
  if (all(rows == 1L) && all(widths == widths[1L])) widths[1L] else max(rows)
}

# The number of rows of new data (newRows).
numNewRows <- function(rows) {
  if (is.numeric(rows) && is.null(dim(rows))) 1L else NROW(rows)
}

# The names of the columns of new data (newRows), NULL where they have none.
newRowsNames <- function(rows) {
  if (is.environment(rows)) {
    NULL
  } else if (is.data.frame(rows) || is.null(dim(rows))) {
    names(rows)
  } else {
    colnames(rows)
  }
}

# The columns of new data (newRows) for an expression to be evaluated on, as a
# data frame, those named in 'read' ordinary. The others are there for one read
# by get("w"), and are left out where they would be a sparse matrix written out.
readColumns <- function(rows, read) {
  n <- numNewRows(rows)
  names <- newRowsNames(rows)
  columns <- if (is.null(names)) {
    structure(list(), names = character())
  } else if (is.data.frame(rows)) {
    withReadColumnsDense(rows, read)
  } else if (is.null(dim(rows))) {
    rows
  } else {
    if (isSparseDataFrameColumn(rows)) {
      rows <- rows[, names %in% read, drop = FALSE]
    }
    as.data.frame(as.matrix(rows), optional = TRUE)
  }
  structure(
    as.list(columns),
    class = "data.frame",
    row.names = .set_row_names(n)
  )
}

# The refusal of a matrix where a value for each row is taken. A matrix 'offset'
# of several columns is only ever meaningful on a counts-carrying (multinomial)
# data object, where it is the n x K category shift. 'argument' is the spelling
# the caller used, which is the only one they can act on, and 'multinomial'
# whether the caller can still choose that family.
refuseMatrixValues <- function(
  value,
  argument,
  multinomial = TRUE,
  single = TRUE
) {
  shape <- dim(value)
  stop(
    "'",
    argument,
    "' must be a numeric vector of length n",
    if (single) " or a single number",
    "; a ",
    paste(shape, collapse = " x "),
    if (is.data.frame(value)) {
      " data frame"
    } else if (length(shape) == 2L) {
      " matrix"
    } else {
      " array"
    },
    " was supplied",
    if (multinomial && length(shape) == 2L && all(shape > 1L)) {
      ", which only family = \"multinomial\" accepts"
    }
  )
}

# A flat (per-observation) offset is the softmax's own null direction - a
# constant added to every category of a row leaves every reported
# probability unchanged - so it carries no information a multinomial fit can
# use; the meaningful shift is the n x K category offset instead.
refuseFlatOffsetOnMultinomial <- function(offset, argument = "offset") {
  stop(
    "family = \"multinomial\" requires an n x K matrix \"",
    argument,
    "\", one column per category; a length-",
    length(offset),
    " vector was supplied, and a common per-observation shift is the ",
    "softmax's own null direction - it cancels"
  )
}

# Validate (and, for the training-row twin, subset) a category offset ARRIVING
# ON A DATA OBJECT: the n x K matrix added to the raw per-category fits before
# the softmax. 'rows' is NULL for the test twin, whose row count belongs to the
# test store and is pinned by the validity method instead. Distinct from
# validateCategoryOffset, which checks a matrix arriving at a bartcore HANDLE
# against that handle's own already-fixed n and K.
validateDataCategoryOffset <- function(
  offset,
  rows,
  subset,
  argument,
  categories = NULL
) {
  if (is.null(offset)) {
    return(NULL)
  }
  offset <- ordinaryValues(offset)
  if (is.data.frame(offset)) {
    offset <- as.matrix(offset)
  }
  if (!is.matrix(offset) || !is.numeric(offset)) {
    stop("'", argument, "' must be a numeric matrix")
  }
  # checked here rather than left to the class's validity method, which can
  # only name the slot the value lands in and not the argument it arrived as
  if (!is.null(categories) && ncol(offset) != categories) {
    stop(
      "'",
      argument,
      "' must have one column per category (K = ",
      categories,
      "); a ",
      nrow(offset),
      " x ",
      ncol(offset),
      " matrix was supplied"
    )
  }
  if (anyNA(offset) || !all(is.finite(offset))) {
    stop("'", argument, "' values must all be finite")
  }
  storage.mode(offset) <- "double"
  if (is.null(rows)) {
    return(offset)
  }
  if (nrow(offset) != rows) {
    stop(
      "'",
      argument,
      "' must have the same number of rows as 'y' has elements"
    )
  }
  offset[subset, , drop = FALSE]
}

## A data object with a cut count stated on it, as written. A count over every
## column is read here. One a hazard fit's sampler could read, over the columns
## before the period it appends, which dbartsData() cannot know, is held as
## written for the sampler that reads it, and a sampler of any other kind
## refuses it there. One no sampler could read is refused here, with the
## message of the plain reading. `x` is the predictors the count is read over.
stateDataCuts <- function(data, counts, x = dataPredictors(data)) {
  data@n.cuts <- tryCatch(
    readCutCounts(counts, x),
    error = function(plain) {
      tryCatch(
        readCutCounts(counts, x, hazard = TRUE),
        error = function(hazard) stop(plain)
      )
    }
  )
  dataWritten(data, "n.cuts") <- counts
  data
}

## The helpers below read a formula's 'weights' and 'subset' for every
## model frame this package builds, so that each is read one way.

## 'subset' and 'weights' are read in the data and the formula's environment, as
## a model frame reads them. One forwarded through a wrapper's dots arrives as
## ..N, which a model frame cannot read: the expression it was written as is
## read in the same place, and failing that in the data and the place it was
## written. In both functions 'data' is NULL where there is none, 'formulaEnv'
## is the formula's environment and 'callerEnv' the frame that called the
## function 'matchedCall' matched; each returns the call.
##
## A forwarded 'subset' is read when a reader first asks for it.
recoverForwardedSubset <- function(matchedCall, data, formulaEnv, callerEnv) {
  if (!isDotsReference(matchedCall$subset)) {
    return(matchedCall)
  }
  written <- recoverForwardedArgument(matchedCall$subset, callerEnv)
  matchedCall["subset"] <- list(written$expr)
  if (!is.language(written$expr)) {
    return(matchedCall)
  }
  handOnReading(matchedCall, "subset", function() {
    read <- readInPlaces(
      written$expr,
      forwardedRowPlaces(written, data, formulaEnv),
      written$env
    )
    if (is.null(read$place)) {
      stop(read$error)
    }
    read$value
  })
}

## The environment of the place that gave a reading; `formulaEnv` where the data
## are an environment, the one place.
placeRead <- function(read, places, formulaEnv) {
  env <- places[[read$place]]$env
  if (is.null(env)) formulaEnv else env
}

## What reads an argument again on an object that keeps its frame: the expression
## or, where it was read outside the formula's environment, its `value`, since a
## name of its could be found holding another there.
readAgainBy <- function(expr, place, formulaEnv, value) {
  if (identical(place, formulaEnv)) expr else value
}

## The places a recovered 'subset', 'weights' or 'offset' is read in: the data
## and the formula's environment, as lm reads one written directly, and then
## the data and where the argument was written. A reference that
## could not be recovered (..N) is one only its own frame can read.
forwardedRowPlaces <- function(written, data, formulaEnv) {
  if (isDotsReference(written$expr)) {
    rowPlaces(NULL, written$env)
  } else {
    rowPlaces(data, formulaEnv, written$env)
  }
}

## 'weights' is read here and its value handed on. Forwarded weights that cannot
## be read fail here, as a forwarded 'subset' does. Any others, and a name that
## reaches a function, are left for the model frame to refuse. The expression is
## kept beside the value (writtenCall), as written, for the rows of a test set
## and new rows. Returns the 'call' and 'place', the environment that read the
## weights, the formula's where they were not read here.
readWeightsOnce <- function(matchedCall, formula, data, callerEnv) {
  formulaEnv <- environment(formula)
  unread <- function() list(call = matchedCall, place = formulaEnv)
  if (isHandedOn(matchedCall$weights)) {
    return(unread())
  }
  if (isDotsReference(matchedCall$weights)) {
    written <- recoverForwardedArgument(matchedCall$weights, callerEnv)
    matchedCall["weights"] <- list(written$expr)
    places <- forwardedRowPlaces(written, data, formulaEnv)
  } else {
    written <- NULL
    places <- rowPlaces(data, formulaEnv)
  }
  expr <- matchedCall$weights
  # a constant that is no number is the model frame's to judge
  if (!(is.language(expr) || is.numeric(ordinaryValues(expr)))) {
    return(unread())
  }
  read <- readInPlaces(expr, places, written$env)
  if (is.null(read$place) && !is.null(written)) {
    stop(read$error)
  }
  if (is.null(read$place) || is.function(read$value)) {
    return(unread())
  }
  matchedCall <- handOn(
    matchedCall,
    list(
      weights = valuePerRow(
        read$value,
        "weights",
        formulaRowsTotal(formula, data)
      )
    ),
    # a reference that could not be recovered (..N) has nothing to keep
    if (!isDotsReference(expr)) list(weights = expr)
  )
  list(call = matchedCall, place = placeRead(read, places, formulaEnv))
}

## 'subset' is evaluated once, here, as the model frame would evaluate it, in
## the one value of 'data' and then the formula's environment, and every
## reader is given that value: the model frame, the range check and the rows
## a basis is cut to. A subset that draws its rows, or has a side effect, is
## then one draw for all of them. One that cannot be evaluated here is left
## for the model frame to refuse in R's own words. An out-of-range one would
## otherwise reach the na.action as a set of all-NA rows and be dropped in
## silence. Returns the model frame's call.
readSubsetOnce <- function(
  modelFrameCall,
  subset,
  data,
  formulaEnv,
  dataIsMissing = FALSE
) {
  if (is.null(subset)) {
    return(modelFrameCall)
  }
  data <- if (!dataIsMissing) data
  read <- readInPlaces(subset, rowPlaces(data, formulaEnv))
  if (is.null(read$place)) {
    return(modelFrameCall)
  }
  if (is.data.frame(data)) {
    refuseOutOfRangeSubset(read$value, nrow(data), rownames(data))
  }
  handOn(modelFrameCall, list(subset = read$value))
}

## The source row of each frame row, as a column of the model frame, which
## 'subset' and the na.action shape as they shape the frame, so that the rows
## kept are the frame's whatever the na.action records: the frame's row names
## cannot serve, since a repeated row is renamed ("1.1"). Data that are not a
## data frame are counted where the frame reads them, after its variables
## (rowIndexColumn). 'rowCount$total' receives the number of rows.
addRowIndex <- function(
  modelFrameCall,
  data,
  formula,
  rowCount,
  dataIsMissing = FALSE
) {
  rowCount$total <- NA_integer_
  if (!dataIsMissing && is.data.frame(data)) {
    rowCount$total <- nrow(data)
    handOn(modelFrameCall, list(dbartsRowIndex = seq_len(nrow(data))))
  } else {
    modelFrameCall$dbartsRowIndex <- rowIndexColumn(formula, rowCount)
    modelFrameCall
  }
}

## Whether an 'na.action' is one of R's or this package's, which drop rows and
## change no value, or stands for one already applied (settledNaAction).
onlyDropsRows <- function(na.action) {
  is.null(na.action) ||
    !is.null(attr(na.action, "dbartsSettled")) ||
    identical(naActionFunction(na.action), na.keepPredictors) ||
    !is.null(droppingRuleName(na.action))
}

## The name of an 'na.action' of R's that drops rows, and NULL for any other.
droppingRuleName <- function(na.action) {
  na.action <- naActionFunction(na.action)
  known <- c("na.omit", "na.exclude", "na.pass", "na.fail")
  is <- vapply(
    known,
    function(name) identical(na.action, getExportedValue("stats", name)),
    NA
  )
  if (any(is)) known[is]
}

naActionFunction <- function(na.action) {
  if (is.character(na.action)) {
    get(na.action, globalenv(), mode = "function")
  } else {
    na.action
  }
}

## The 'na.action' for a model frame that carries addRowIndex's column. A
## caller's own function is given, in its place, the 'sparse' columns lifted out
## of the frame, with every value written out, where the formula's 'variables'
## have them. The column then gives the rows of the data that the rows returned
## are, each NA where nothing tells. 'told' receives whether every value is as it
## was, `intact`, and what was returned for each sparse column, `sparse`.
##
## model.frame() puts the attributes a column had on what the function returns
## for it, so that one made a factor, or a factor with other levels, would be
## read wrongly. Such a column goes to 'told$columns', for frameColumnsPut,
## and a blank one takes its place.
besideRowIndex <- function(na.action, told, sparse = list(), variables = NULL) {
  if (onlyDropsRows(na.action)) {
    return(na.action)
  }
  function(object, ...) {
    index <- "(dbartsRowIndex)"
    rows <- object[[index]]
    object[[index]] <- NULL
    given <- c(
      as.list(object),
      lapply(sparse, function(column) cutBasisRows(denseColumn(column), rows))
    )
    given <- given[order(match(names(given), variables))]
    attributes(given) <- c(
      list(names = names(given)),
      attributes(object)[names(attributes(object)) != "names"]
    )
    taken <- callNaAction(na.action, given)
    told$intact <- taken$intact
    kept <- taken$frame
    told$sparse <- Map(sparseAgain, as.list(kept)[names(sparse)], sparse)
    kept[names(sparse)] <- NULL
    recast <- setdiff(taken$recast, names(sparse))
    told$columns <- as.list(kept)[recast]
    kept[recast] <- logical(taken$n)
    if (!is.null(rows)) {
      kept[[index]] <- if (is.null(taken$at)) NA_integer_ else rows[taken$at]
    }
    kept
  }
}

## A caller's own 'na.action' called, once, on a model frame, as lm calls it;
## stan4bart and bartCause call it here too. 'ifNone' is for no row returned.
## Returns the frame it gave, of `n` rows, with the columns in the order given;
## `at`, which rows of 'given' its rows are (rowsReturned), and `left`, those
## that it left out, each NULL where nothing tells; whether it holds what the
## rows `at` did, `intact`; and the names of the columns of another class,
## levels or width, `recast`. The frame's record of the rows left out is `left`.
callNaAction <- function(
  na.action,
  given,
  ifNone = function() stop("'na.action' dropped every row", call. = FALSE)
) {
  if (is.character(na.action)) {
    na.action <- get(na.action, globalenv(), mode = "function")
  }
  # as text, so that numbers set in their place are told from these
  attr(given, "row.names") <- row.names(given)
  # where a function sees none of the variables here
  kept <- eval(as.call(list(na.action, given)), globalenv())
  if (!is.data.frame(kept)) {
    stop(
      "'na.action' must return a data frame, but it returned an object of ",
      "class \"",
      class(kept)[1L],
      "\"",
      call. = FALSE
    )
  }
  if (!setequal(names(given), names(kept))) {
    listed <- function(what, names) {
      if (length(names) > 0L) {
        paste0(what, " ", paste0("'", names, "'", collapse = ", "))
      }
    }
    did <- c(
      listed("left out", setdiff(names(given), names(kept))),
      listed("added", setdiff(names(kept), names(given)))
    )
    stop(
      "'na.action' must return the columns it is given, but it ",
      paste(did, collapse = " and "),
      call. = FALSE
    )
  }
  n <- nrow(given)
  count <- nrow(kept)
  if (count == 0L) {
    ifNone()
  }
  # in the order given, by which model.frame() puts attributes back
  held <- attributes(kept)
  held[c("names", "class")] <- list(names(given), "data.frame")
  kept <- as.list(kept)[names(given)]
  attributes(kept) <- held

  # a column's values alone, in the rows `at`; one column at a time, since a
  # copy of them all can be very large
  read <- function(column, at) {
    column <- cutBasisRows(column, at)
    if (is.numeric(column)) as.double(column) else as.vector(column)
  }
  every <- seq_len(count)
  # whether each row holds every value that was there in the row of 'given' at
  # its place in `from`, where it has one
  agrees <- function(from) {
    alike <- function(was, is) {
      if (length(was) != length(is) || !is.atomic(was) || !is.atomic(is)) {
        return(rep_len(FALSE, count))
      }
      alike <- is.na(was) | (!is.na(is) & was == is)
      rowSums(!matrix(alike, count)) == 0
    }
    result <- rep_len(TRUE, count)
    for (name in names(given)) {
      result <- result &
        alike(read(given[[name]], from), read(kept[[name]], every))
    }
    result
  }
  record <- attr(kept, "na.action")
  # one that says of each row whether it was left out, and of no other
  accounts <- count < n &&
    is.numeric(record) &&
    length(record) == n - count &&
    all(record %in% seq_len(n)) &&
    !anyDuplicated(record)
  place <- if (accounts) {
    seq_len(n)[-record]
  } else if (count == n) {
    seq_len(n)
  }
  at <- rowsReturned(attr(kept, "row.names"), row.names(given), place, agrees)
  left <- if (!is.null(at)) {
    seq_len(n)[seq_len(n) %not_in% at]
  } else if (accounts) {
    sort(as.integer(record))
  }
  attr(kept, "na.action") <- if (length(left) > 0L) {
    structure(
      left,
      names = row.names(given)[left],
      class = if (inherits(record, "exclude")) "exclude" else "omit"
    )
  } else if (is.null(left) && !is.null(record)) {
    # nothing can be padded by it
    structure(record, class = "omit")
  }
  kind <- function(column) list(oldClass(column), levels(column), ncol(column))
  recast <- !mapply(identical, lapply(given, kind), lapply(kept, kind))
  list(
    frame = kept,
    n = count,
    at = at,
    left = left,
    intact = !is.null(at) &&
      !any(recast) &&
      all(vapply(
        names(given),
        function(name) {
          identical(read(given[[name]], at), read(kept[[name]], every))
        },
        NA
      )),
    recast = names(given)[recast]
  )
}

## The rows of those named 'given' that an 'na.action' returned with these
## 'names', numbers where they were set anew; NULL where nothing tells. The names
## say which. Where they are numbers, or name no rows, or one twice, it is the
## rows whose values were kept: 'place', those that its own record leaves, or all
## where as many came back. 'agrees' says of each row returned whether it kept
## the values.
rowsReturned <- function(names, given, place, agrees) {
  told <- match(names, if (is.character(names)) given)
  if (!anyNA(told) && !anyDuplicated(told)) {
    told
  } else if (!is.null(place) && all(agrees(place))) {
    place
  }
}

## A model frame with 'columns', a named list, in the place of its own of those
## names, and their classes in its terms.
frameColumnsPut <- function(modelFrame, columns) {
  for (name in names(columns)) {
    modelFrame[[name]] <- columns[[name]]
    attr(attr(modelFrame, "terms"), "dataClasses")[[name]] <-
      stats::.MFclass(columns[[name]])
  }
  modelFrame
}

## Takes addRowIndex's column back off a model frame and its terms. Returns
## the frame and the rows, NULL where the frame had no such column.
dropRowIndex <- function(modelFrame) {
  rows <- modelFrame[["(dbartsRowIndex)"]]
  modelFrame[["(dbartsRowIndex)"]] <- NULL
  frameTerms <- attr(modelFrame, "terms")
  attr(frameTerms, "dataClasses") <- attr(frameTerms, "dataClasses")[
    names(attr(frameTerms, "dataClasses")) != "(dbartsRowIndex)"
  ]
  attr(modelFrame, "terms") <- frameTerms
  list(frame = modelFrame, rows = rows)
}

dbartsData <- function(
  formula,
  data,
  test,
  subset,
  weights,
  offset,
  offset.test = offset,
  factors = c("categorical", "indicators"),
  na.action = dbarts::na.keepPredictors,
  counts = NULL,
  n.cuts = NULL,
  useQuantiles = NULL,
  keep.data = TRUE
) {
  refuseAtAsData(formula, data)
  keep.data <- checkFlag(keep.data, "keep.data")
  stated <- checkFlatCopies(n.cuts = n.cuts, useQuantiles = useQuantiles)
  # set by dbarts() on a formula under a logistic family, whose two-column
  # response is then a binomial's successes and failures
  binomialResponse <- isTRUE(attr(formula, binomialResponseAttr, exact = TRUE))
  fitDoor <- isTRUE(attr(formula, fitDoorAttr, exact = TRUE))
  basisNames <- attr(formula, basisNamesAttr, exact = TRUE)
  if (!is.null(basisNames)) {
    attr(formula, basisNamesAttr) <- NULL
  }
  formulaCounts <- NULL
  dataIsMissing <- missing(data)
  testIsMissing <- missing(test)
  offsetIsMissing <- missing(offset)
  testOffsetIsMissing <- missing(offset.test)
  matchedCall <- match.call()
  # where the caller's own expressions are evaluated when no formula supplies
  # an environment for them, as model.frame falls back; never this function's
  # frame, whose locals ('x', 'data', 'offset') would shadow the caller's names
  # nolint next: object_usage_linter. getTestOffset reads it, through eval.
  callerEnv <- parent.frame()
  # an offset.test forwarded through a wrapper's dots arrives as ..N: the
  # expression it was written as stands in its place, and the names in it are
  # read where it was written, as the training offset's are
  if (isDotsReference(matchedCall$offset.test)) {
    written <- recoverForwardedArgument(matchedCall$offset.test, callerEnv)
    matchedCall["offset.test"] <- list(written$expr)
    callerEnv <- written$env
  }
  # a matrix-shaped 'offset'/'offset.test' declares a multinomial category
  # shift (one column per category), never a flat per-row one; the matrix
  # interface branches below set these aside as they resolve the ordinary
  # flat offset, and validateDataCategoryOffset installs them once 'counts'
  # is known. Without counts, or with a binomial's two columns of them, an
  # offset of one column or one row is for each row
  categoryOffset <- NULL
  categoryTestOffset <- NULL
  counts <- ordinaryValues(counts)
  readOffset <- if (is.null(counts) || NCOL(counts) == 2L) {
    rowValues
  } else {
    function(offset, n) ordinaryValues(offset)
  }

  # "indicators" dummy-expands factor columns as always; "categorical" keeps
  # them as single columns split by category subset, which only the bartcore
  # engine runs
  factors <- match.arg(factors)
  makeModelMatrix <- if (factors == "categorical") {
    makeCategoricalModelMatrix
  } else {
    makeIndicatorModelMatrix
  }
  # the rows an incomplete case costs, and the record of them the training
  # fits pad through; NULL until an na.action drops something
  naOmitted <- NULL
  # the kept rows' names, captured from the raw inputs as they are subset
  # (dataRowNames); NULL for unnamed rows
  trainRowNames <- NULL

  # a Surv formula response's raw event/censoring time and 0/1 status, parked
  # in the returned object's survival slot - dbartsData() has no family
  # vocabulary to log-transform or person-period expand it itself, so dbarts()
  # decodes them once the caller's requested family is known. NULL for every
  # response that is not Surv.
  survivalRecord <- NULL

  offsetGivenAsScalar <- NA
  # whether the test offset was taken from the training one, by default or as
  # offset.test = offset, and is the same there
  testOffsetFromOffset <- FALSE
  # a formula's offset() terms, and the 'offset' argument's own share of the
  # training offset beside them (set in the formula branch)
  hasOffsetTerm <- FALSE
  # nolint next: object_usage_linter. getTestOffset reads it, through eval.
  argumentOffset <- NULL
  # the 'offset' argument as written, re-evaluated on new rows
  # (offsetArgumentRecord)
  offsetArgument <- NULL
  # the 'weights' argument as written when it names data columns, re-read from
  # new rows (weightsArgumentRecord)
  weightsArgument <- NULL
  # what a formula's matrix terms were, for the object's slot of the name
  termTemplates <- NULL
  # the response's original type, recorded on the result so the fitters can
  # route family = "auto" and reject a categorical response an unsupported
  # family cannot fit; each y-producing branch below refreshes it
  responseInfo <- list(type = "numeric", n.levels = NA_integer_, levels = NULL)
  # the frame handed over and what reads it again (dataFrame.R); the positions
  # of the rows kept, and the names of the data's columns
  frameData <- NULL
  formulaBuild <- FALSE
  rowsKept <- NULL
  rowsTotal <- NA_integer_
  frameColumns <- NULL
  offsetExpression <- NULL
  # the two as a kept frame reads them again (readAgainBy)
  weightsKept <- NULL
  offsetKept <- NULL
  # whether the build drew from R's generator where a frame is read again
  drawsAtBuild <- FALSE

  if (missing(formula)) {
    stop("first argument to dbartsData - 'formula'/'x.train' - must be present")
  }

  if (inherits(formula, "dbartsData")) {
    refuseObjectSavedBy09x(formula)
    ignored <- c(
      "data",
      "test",
      "subset",
      "weights",
      "offset",
      "offset.test",
      "factors",
      "na.action",
      "counts"
    )
    ignored <- ignored[ignored %in% names(matchedCall)]
    if (length(ignored) > 0L) {
      warning(
        "if data supplied as dbartsData, remaining arguments are ignored: ",
        paste0("'", ignored, "'", collapse = ", "),
        call. = FALSE
      )
    }
    # the count and the rule belong to the data object: a copy with them
    # stated, its grid derived again where either is
    if (length(stated) > 0L) {
      if (!is.null(stated$n.cuts)) {
        # a frame-keeping object holds no predictors: they are read from a
        # copy that does
        formula <- stateDataCuts(
          formula,
          stated$n.cuts,
          dataPredictors(resolveDataObject(formula))
        )
      }
      if (!is.null(stated$useQuantiles)) {
        formula <- stateDataRule(formula, stated$useQuantiles)
      }
      formula@cutPoints <- NULL
    }
    return(formula)
  }
  if (!is.formula(formula)) {
    matchedCall <- takeOwnNaAction(matchedCall)
    formula <- asNumericPredictors(formula)
  }

  if (is.formula(formula)) {
    # a hurdle fit reads its zero part's offset rows through a formula that
    # names no predictor, marked so; that data object never reaches a sampler
    readsRowsOnly <- isTRUE(attr(formula, "readsRowsOnly", exact = TRUE))
    # the fitting functions hand over a formula whose forest() terms they have
    # already read; one arriving here was given to a door that reads none
    refuseForestTerm(formula, "dbartsData")
    formulaGiven <- formula
    formulaBuild <- TRUE
    if (
      !dataIsMissing &&
        !is.data.frame(data) &&
        !is.list(data) &&
        !is.environment(data)
    ) {
      stop(
        "for formula/data specification, data must be a data frame, list, or environment"
      )
    }

    # The formula and 'data' are each evaluated once, when this function first
    # reads them, and that value is handed on (handOn) in the caller's
    # expression's place in every call built from the matched one below: the
    # model frame and the readings of 'weights' and 'test'. Evaluated again by
    # one of them, a 'data' that draws its rows would give that reader other
    # rows than the ones 'subset' was read against. What else is put in the
    # model frame's call below is handed on the same way, so that the call
    # names no row.
    matchedCall <- handOn(matchedCall, list(formula = formula))
    if (!dataIsMissing) {
      if (is.list(data) && !is.data.frame(data)) {
        # a plain list may hold a value for each row as a matrix of one row
        total <- formulaRowsTotal(formula, data)
        data[] <- lapply(data, function(column) {
          if (NROW(column) == 1L) rowValues(column, total) else column
        })
      }
      matchedCall <- handOn(matchedCall, list(data = data))
      frameData <- data
      frameColumns <- if (is.environment(data)) {
        ls(data, all.names = TRUE)
      } else {
        names(data)
      }
    }
    matchedCall <- recoverForwardedSubset(
      matchedCall,
      if (!dataIsMissing) data,
      environment(formula),
      parent.frame()
    )
    modelFrameArgs <- c("formula", "data", "subset", "weights", "offset")

    # whether the expressions a frame-keeping object reads again draw from R's
    # generator (the formula, the weights and the offset; not 'data', which
    # is kept, nor 'subset', whose rows are): a frame that cannot give the
    # same values twice is not kept
    seedBefore <- readGlobalSeed()

    ## extract offset prematurely, if necessary
    if (offsetIsMissing) {
      offset <- NULL
      modelFrameArgs <- c("formula", "data", "subset", "weights")
    } else {
      # as model.frame evaluates an offset: data columns first, every other
      # name from the formula's environment, or failing that the place it was
      # written; a name found in none of them is an error, never a dropped
      # offset
      written <- recoverForwardedArgument(matchedCall$offset, parent.frame())
      offsetExpression <- written$expr
      places <- forwardedRowPlaces(
        written,
        if (!dataIsMissing) data,
        environment(formula)
      )
      offsetRead <- readInPlaces(offsetExpression, places, written$env)
      if (is.null(offsetRead$place)) {
        stop(
          "'offset' cannot be evaluated: ",
          conditionMessage(offsetRead$error),
          call. = FALSE
        )
      }
      offset <- readOffset(
        offsetRead$value,
        formulaRowsTotal(formula, if (!dataIsMissing) data)
      )
      offsetPlace <- placeRead(offsetRead, places, environment(formula))
      offsetKept <- readAgainBy(
        offsetExpression,
        offsetPlace,
        environment(formula),
        offsetRead$value
      )

      if (is.null(offset)) {
        modelFrameArgs <- c("formula", "data", "subset", "weights")
      }
      # a matrix-shaped offset declares a multinomial category shift, one
      # column per category, never a flat per-row one; set it aside before the
      # model frame is built (which would read it as a per-row term) and
      # refuse it where there is no 'counts' for it to belong to
      if (!is.null(offset) && (is.matrix(offset) || is.data.frame(offset))) {
        if (is.null(counts)) {
          refuseMatrixValues(offset, "offset")
        }
        categoryOffset <- if (is.data.frame(offset)) {
          as.matrix(offset)
        } else {
          offset
        }
        offset <- NULL
        modelFrameArgs <- c("formula", "data", "subset", "weights")
      }

      if (!is.null(offset)) {
        offsetArgument <- offsetArgumentRecord(
          written$expr,
          offsetPlace,
          if (!dataIsMissing) data,
          offset
        )
        offsetGivenAsScalar <- length(offset) == 1
        if (offsetGivenAsScalar) {
          modelFrameArgs <- c("formula", "data", "subset", "weights")
        }
      }
    }

    # pre-validate lengths against a known y/data length so a mismatch reads
    # as our own message rather than model.frame's "variable lengths differ
    # (found for '(weights)')"; a data.frame is the only case where the
    # eventual length is known this early without duplicating model.frame's
    # own work
    dataLength <- if (!dataIsMissing && is.data.frame(data)) {
      nrow(data)
    } else {
      NA_integer_
    }
    if (!is.na(dataLength)) {
      if (
        !is.null(offset) &&
          !isTRUE(offsetGivenAsScalar) &&
          length(offset) != dataLength
      ) {
        stop("'offset' must have the same length as 'y'")
      }
    }
    if (!missing(weights)) {
      weightsRead <- readWeightsOnce(
        matchedCall,
        formula,
        if (!dataIsMissing) data,
        parent.frame()
      )
      matchedCall <- weightsRead$call
      weightsKept <- readAgainBy(
        writtenCall(matchedCall)$weights,
        weightsRead$place,
        environment(formula),
        eval(matchedCall$weights)
      )
      if (!is.na(dataLength) && isHandedOn(matchedCall$weights)) {
        weightsValue <- eval(matchedCall$weights)
        if (!is.null(weightsValue) && length(weightsValue) != dataLength) {
          stop("'weights' must have the same length as 'y'")
        }
      }
      weightsArgument <- weightsArgumentRecord(
        writtenCall(matchedCall)$weights,
        weightsRead$place,
        if (!dataIsMissing) data
      )
    }

    modelFrameCall <- matchedCall
    modelFrameCall <- modelFrameCall[c(
      1L,
      match(modelFrameArgs, names(modelFrameCall), nomatch = 0L)
    )]
    modelFrameCall$drop.unused.levels <- FALSE
    modelFrameCall[[1L]] <- quote(stats::model.frame)
    ## this allows subset to be applied to offset, even if offset was a language construct (e.g. off + 0.1)
    if (identical(offsetGivenAsScalar, FALSE)) {
      modelFrameCall <- handOn(modelFrameCall, list(offset = offset))
    }

    # model.frame has no place for a sparse column, so a data frame's are
    # lifted out here and put back by row below
    sparseColumns <- list()
    lifted <- NULL
    if (!dataIsMissing && (is.list(data) || is.environment(data))) {
      lifted <- liftSparseFormulaColumns(formula, data)
      if (!is.null(lifted)) {
        formula <- lifted$formula
        data <- lifted$data
        sparseColumns <- lifted$columns
        modelFrameCall$formula <- formula
        modelFrameCall <- handOn(modelFrameCall, list(data = data))
      }
    }

    drawsAtBuild <- !identical(readGlobalSeed(), seedBefore)
    modelFrameCall <- readSubsetOnce(
      modelFrameCall,
      matchedCall$subset,
      data,
      environment(formula),
      dataIsMissing
    )

    # terms.formula() before R 4.3 refuses a plain list holding a bare
    # classed matrix
    if (!dataIsMissing && is.list(data) && !is.data.frame(data)) {
      data <- asDataFrameableList(data)
      modelFrameCall <- handOn(modelFrameCall, list(data = data))
    }
    # a lifted sparse column never reaches model.frame, so where one holds a
    # missing value a numeric column, NA at those rows, stands for it there,
    # which the na.action and 'subset' treat as any other predictor. A caller's
    # own function is given each such column (besideRowIndex)
    ownAction <- !onlyDropsRows(na.action)
    if (!ownAction) {
      modelFrameCall <- handOn(
        modelFrameCall,
        sparseMissingColumn(sparseColumns, nrow(data))
      )
    }
    rowCount <- new.env(parent = emptyenv())
    modelFrameCall <- addRowIndex(
      modelFrameCall,
      data,
      formula,
      rowCount,
      dataIsMissing
    )
    if (!dataIsMissing) {
      formulaVars <- all.vars(formula)
      refusePOSIXltColumns(
        data,
        if ("." %in% formulaVars) NULL else formulaVars
      )
    }
    # the one site the caller's own na.action governs; every other model
    # frame this function builds is a re-read of columns these rows already
    # settled, so those keep na.pass and align to whatever this frame kept
    # a NULL is the caller's: no action, as model.frame reads it, and `$<-`
    # would remove it and leave the option's default to run
    modelFrameCall["na.action"] <- list(
      besideRowIndex(na.action, rowCount, sparseColumns, lifted$variables)
    )
    seedBefore <- readGlobalSeed()
    modelFrame <- eval(modelFrameCall, parent.frame())
    modelFrame <- frameColumnsPut(modelFrame, rowCount$columns)
    # nor is a frame kept whose values the na.action changed, or that nothing
    # tells the rows of
    drawsAtBuild <- drawsAtBuild ||
      isFALSE(rowCount$intact) ||
      !identical(readGlobalSeed(), seedBefore)
    # the test frame is built from this call again, against rows these vectors
    # do not cover
    modelFrameCall$dbartsSparseMissing <- NULL
    modelFrameCall$dbartsRowIndex <- NULL
    naOmitted <- attr(modelFrame, "na.action")
    rowsTotal <- rowCount$total
    dropped <- dropRowIndex(modelFrame)
    modelFrame <- dropped$frame
    framePositions <- dropped$rows
    frameTerms <- attr(modelFrame, "terms")
    rowsKept <- if (
      !is.null(framePositions) &&
        !identical(framePositions, seq_len(rowsTotal))
    ) {
      framePositions
    }
    # a model frame always names its rows, "1".."n" when the data has none,
    # as lm does
    trainRowNames <- rownames(modelFrame)
    # the test frame built from this call below re-reads the test data, whose
    # rows this na.action never saw
    modelFrameCall$na.action <- stats::na.pass
    if (NROW(modelFrame) == 0) {
      if (!is.null(matchedCall$subset)) {
        stop("empty 'subset' specified")
      }
      stop("cannot construct model matrices from formula")
    }

    # model.frame puts the weights and offset in columns of these names, and
    # reads an offset from there only when one is given
    if (
      attr(frameTerms, "response") > 0L &&
        (names(modelFrame)[1L] == "(weights)" ||
          (names(modelFrame)[1L] == "(offset)" &&
            (!is.na(offsetGivenAsScalar) ||
              !is.null(attr(frameTerms, "offset")))))
    ) {
      stop(
        "the response cannot be named '",
        names(modelFrame)[1L],
        "'; rename the column",
        call. = FALSE
      )
    }

    ## pull out y - NO type coercion, so a factor response keeps its levels
    ## (model.response(., "numeric") would leave it a factor and warn, then
    ## trip "range not meaningful for factors" downstream); codeResponse then
    ## routes it exactly as the x/y path does
    y <- model.response(modelFrame)
    # a Surv response short-circuits codeResponse, which has no vocabulary
    # for it: the working response becomes the log event/censoring time (the
    # aft transform, extractSurvivalResponse's own), and the raw time/status
    # ride in the returned object's survival slot for whichever family
    # dbarts() resolves this into - aft reads status directly, a hazard
    # token additionally re-expands x/y by the raw time (R/dbarts.R). Read
    # off THIS already-model.frame-subsetted response - subset and na.action
    # both already applied - never re-evaluated.
    if (inherits(y, "Surv")) {
      survival <- extractSurvivalTimes(y)
      survivalRecord <- survival[c("status", "time")]
      # a hazard fit expands only the kept subjects, and its na.action record
      # has to name the person-period rows the dropped ones would have had,
      # which their own times decide
      if (!is.null(naOmitted)) {
        survivalRecord$omitted <- as.double(unclass(model.response(
          eval(modelFrameCall, parent.frame())
        ))[, 1L][unclass(naOmitted)])
      }
      # a status missing beside a time is a missing response, which only
      # na.pass lets reach here
      y <- log(survival$time)
      y[is.na(survival$status)] <- NA_real_
      responseInfo <- list(
        type = "numeric",
        n.levels = NA_integer_,
        levels = NULL
      )
    } else if (binomialResponse && is.matrix(y) && ncol(y) == 2L) {
      # a binomial's successes and failures, the rows the model frame kept;
      # its trials are the response the data object holds. A factor or
      # character column the expression reads is no count, whatever cbind
      # made of it
      refuseNonNumericBinomialColumns(
        formula[[2L]],
        if (dataIsMissing) NULL else data,
        environment(formula)
      )
      formulaCounts <- validateCounts(y, binomialCountsWhat)
      y <- as.double(rowSums(formulaCounts))
      responseInfo <- list(
        type = "numeric",
        n.levels = NA_integer_,
        levels = NULL
      )
    } else {
      if (is.null(y)) {
        y <- rep(0, NROW(modelFrame))
      }
      # the same by-kind guard the matrix branches carry: codeResponse
      # flattens a multi-column response column-major, and the row count
      # then reads as a mismatch against 'x' rather than naming the shape. A
      # Surv left-hand side takes its own branch just above.
      refuseMultiColumnResponse(y)
      coded <- codeResponse(y)
      y <- coded$y
      responseInfo <- coded[c("type", "n.levels", "levels")]
    }
    numObservations <- NROW(y)
    # the count response is the model's response, and a formula already names
    # one on its left-hand side; taking both would silently discard whichever
    # lost. dbarts() refuses the same combination at its own entry, this being
    # the layer that owns response ingestion. 'subset' is why the refusal
    # matters twice over: the model frame has already applied it here, so a
    # count matrix at the caller's full row count could not be aligned to the
    # rows it kept the way 'weights' is.
    if (!is.null(counts)) {
      stop(
        "'counts' is a response and cannot be given with a formula, which ",
        "names one; use the matrix interface - dbartsData(x.train, ",
        "counts = )"
      )
    }
    counts <- formulaCounts
    countsRows <- numObservations
    countsSubset <- seq_len(numObservations)

    ## weights
    weights <- as.vector(model.weights(modelFrame))
    if (!is.null(weights)) {
      if (!is.numeric(weights)) {
        stop("'weights' must be a numeric vector")
      }
      weights <- as.double(weights)
    }

    ## offset: every offset() term plus the 'offset' argument, as in lm. The
    ## argument's own share is kept apart, since its default test offset
    ## follows its own rule (below), where the terms are evaluated on 'test'
    hasOffsetTerm <- !is.null(attr(terms(modelFrame), "offset"))
    if (identical(offsetGivenAsScalar, FALSE)) {
      argumentOffset <- as.vector(modelFrame[["(offset)"]])
      offset <- as.vector(model.offset(modelFrame))
    } else if (identical(offsetGivenAsScalar, TRUE)) {
      argumentOffset <- offset
      offset <- rep_len(offset, numObservations)
      if (hasOffsetTerm) {
        offset <- offset + as.vector(model.offset(modelFrame))
      }
    } else if (hasOffsetTerm) {
      offset <- as.vector(model.offset(modelFrame))
    }

    ## predictors
    modelTerms <- terms(modelFrame)
    # no term label is no predictor, an intercept or an offset() term
    # notwithstanding (y ~ 1, y ~ offset(o), y ~ . less every column); a
    # formula naming only sparse predictors rewrites to a dense-only RHS with
    # no terms of its own (above), empty here but not of predictors
    if (
      !readsRowsOnly &&
        length(attr(modelTerms, "term.labels")) == 0L &&
        length(sparseColumns) == 0L
    ) {
      stop("predictors must be specified for regression tree analysis")
    }

    refuseInteractionTerms(modelTerms)
    predictorFrame <- formulaPredictorFrame(modelFrame, modelTerms)
    if (length(sparseColumns) > 0L) {
      # a sparse column is indexed by the source rows the frame carries,
      # which 'subset' and na.action have already shaped; a caller's own
      # na.action returned the column itself
      predictorFrame <- putBackSparseColumns(
        predictorFrame,
        if (ownAction) {
          rowCount$sparse
        } else {
          lapply(sparseColumns, subsetSparseColumn, framePositions)
        },
        lifted$sparseTerms
      )
    }
    x <- makeModelMatrix(predictorFrame)
    # what a matrix term (poly(), scale(), a matrix variable) was, its columns'
    # names and attributes, which a sampler's model frame holds it whole by
    matrixTerms <- vapply(
      predictorFrame,
      function(column) is.matrix(column) && !isS4(column),
      NA
    )
    if (any(matrixTerms) && inherits(x, "dbartsMixedMatrix")) {
      termTemplates <- lapply(
        predictorFrame[matrixTerms],
        function(column) {
          kept <- attributes(column)
          kept$dim <- NULL
          list(width = ncol(column), attributes = kept)
        }
      )
    }
    termTemplates <- c(termTemplates, columnTemplates(predictorFrame))
    x <- takeTerms(
      x,
      withLiftedVariables(
        predictorTerms(modelTerms, if (!dataIsMissing) data),
        lifted
      ),
      predictorFrame
    )

    if (!testIsMissing) {
      testCall <- matchedCall
      testCall <- testCall[c(
        1L,
        match(c("formula", "data", "test"), names(testCall), nomatch = 0L)
      )]
      names(testCall)[which(names(testCall) == "test")] <- "term"
      testCall[[1L]] <- quoteInNamespace(findTermInFormulaData)

      # at() is a call like any other and no expression over the data's columns
      atGiven <- if (
        isDotsReference(matchedCall$test) || !is.symbol(matchedCall$test)
      ) {
        readAtTest(matchedCall$test, parent.frame())
      }
      temp <- if (is.null(atGiven)) {
        eval(testCall, parent.frame())
      } else {
        atGiven
      }
      if (!is.null(temp)) test <- temp
    }
  } else if (
    is.numeric(formula) ||
      is.data.frame(formula) ||
      is.factor(formula) ||
      inherits(formula, "dgCMatrix")
  ) {
    ## backwards compatibility of bart(x.train, y.train, x.test); the columns
    ## of a sparse matrix are all ordinal, and its missing values are stored NaN
    ## entries (the Matrix convention)
    if (missing(data) || is.null(data)) {
      data <- rep(0, NROW(formula))
    }
    data <- ordinaryValues(data)
    if (
      !is.numeric(data) &&
        !is.data.frame(data) &&
        !is.factor(data) &&
        !is.logical(data) &&
        !is.character(data)
    ) {
      stop(
        "when 'formula' is ",
        if (isS4(formula)) "a sparse matrix" else "numeric",
        ", 'data' must be numeric, a factor, logical, or character"
      )
    }

    data <- readResponseFrame(data, NROW(formula))
    refuseMultiColumnResponse(data)
    coded <- codeResponse(
      textOfKeptRows(data, if (!missing(subset)) subset)
    )
    y <- coded$y
    responseInfo <- coded[c("type", "n.levels", "levels")]
    if (NROW(formula) != NROW(y)) {
      stop("'x' must have the same number of observations as 'y'")
    }
    initialNumObservations <- NROW(y)
    # an empty training set has no cut grid to quantize and would fault deeper
    # (a subscript-out-of-bounds subsetting the zero rows below); name it here,
    # as the formula path already rejects an empty model frame
    if (initialNumObservations == 0L) {
      stop("data has zero rows")
    }
    if (NCOL(formula) == 0L) {
      stop("predictors must be specified for regression tree analysis")
    }

    # a data frame's automatic names stay a deferred string until indexed,
    # so they are indexed only when rows are dropped
    trainRowNames <- observationRowNames(formula)
    if (missing(subset) || is.null(subset)) {
      subset <- seq.int(length(y))
      x <- formula
    } else {
      refuseOutOfRangeSubset(subset, initialNumObservations)
      trainRowNames <- trainRowNames[subset]
      x <- cutPredictorRows(formula, subset)
    }
    y <- y[subset]
    countsRows <- initialNumObservations
    countsSubset <- subsetPositions(subset, countsRows)

    if (missing(weights)) {
      weights <- NULL
    }
    weights <- validateXYWeights(weights, initialNumObservations, subset)

    offset <- if (!offsetIsMissing) readOffset(offset, initialNumObservations)
    if (is.matrix(offset) || is.data.frame(offset)) {
      if (is.null(counts)) {
        refuseMatrixValues(offset, "offset")
      }
      categoryOffset <- if (is.data.frame(offset)) as.matrix(offset) else offset
      offset <- NULL
    }
    if (!is.null(offset)) {
      offsetArgument <- offsetArgumentRecord(
        writtenCall(matchedCall)$offset,
        parent.frame(),
        NULL,
        offset,
        as.character(colnames(formula))
      )
    }
    offsetResult <- validateXYOffset(
      offset,
      initialNumObservations,
      subset,
      offsetGivenAsScalar
    )
    offset <- offsetResult$offset
    offsetGivenAsScalar <- offsetResult$offsetGivenAsScalar

    # the (y, x) pair the matrix interface supplies is the model frame the
    # na.action reads
    naResult <- applyNaActionToXY(
      na.action,
      multinomialResponseNA(counts, y, countsSubset, countsRows),
      x,
      weights,
      offset
    )
    # NULL means nothing was missing anywhere (applyNaActionToXY's own
    # contract), and an all-TRUE mask selects every row: either way the row
    # selection would copy y, x, the weights and the offset to no effect. x is
    # n*p doubles, the largest transient ingestion has
    if (!is.null(naResult)) {
      naOmitted <- nameOmittedRows(naResult$na.action, trainRowNames)
      if (!all(naResult$keep)) {
        keep <- naResult$keep
        trainRowNames <- trainRowNames[keep]
        y <- y[keep]
        x <- cutPredictorRows(x, keep)
        weights <- weights[keep]
        offset <- offset[keep]
        # 'counts' (family = "multinomial") is validated and row-selected
        # against this same subset, below, once it is known; it loses
        # exactly the rows y and x did
        countsSubset <- countsSubset[keep]
      }
    }
    if (is.data.frame(x)) {
      # coded once its rows are cut, so that text brings only the values of
      # the rows kept, as on a formula. A formula fit's predictor frame handed
      # on by bart()'s multinomial door carries its terms
      # (extractMultinomialFormulaData)
      termTemplates <- columnTemplates(x)
      x <- takeTerms(makeModelMatrix(x), attr(formula, "dbartsTerms"), x)
      frameColumns <- attr(formula, "dbartsColumns")
    } else if (!isS4(x) && !inherits(x, "dbartsMixedMatrix")) {
      for (attributeName in names(attributes(formula))) {
        # the cut has already left a vector's names those of its rows
        if (attributeName %in% c("dim", "names")) {
          next
        }
        if (attributeName == "dimnames" && !identical(dim(formula), dim(x))) {
          next
        }
        # an assignment copies x, even one of what x carries already, as it
        # does wherever no row was cut
        value <- attr(formula, attributeName)
        if (!identical(attr(x, attributeName), value)) {
          attr(x, attributeName) <- value
        }
      }
    }
  } else {
    stop(
      "unrecognized 'formula' type; must be coercible to numeric or a valid formula object"
    )
  }

  if (is.vector(x)) {
    x <- as.matrix(x)
  }

  x.test <- NULL
  testRowNames <- NULL
  # what the data are made from and the formula's response of counts, by which
  # a variable is kept that is read only in what is computed of it
  source <- if (!is.formula(formula)) {
    attr(formula, "dbartsRead")
  } else if (is.null(frameData)) {
    environment(formula)
  } else {
    frameData
  }
  trials <- if (!is.formula(formula)) {
    attr(formula, "dbartsTrials")
  } else if (!is.null(formulaCounts)) {
    responseFormula(formula)
  }
  # at() is evaluated in the rows kept, and its rows are then a test set as any
  # other is, whose offset and weights are the training rows' own where those
  # are its rows
  atTest <- NULL
  if (!testIsMissing && isAt(test)) {
    atTest <- resolveAtTest(
      test,
      parts = namedList(y, x, weights, offset),
      kept = list(
        term.templates = termTemplates,
        rows = if (is.formula(formula)) {
          rowsKept
        } else if (!identical(as.integer(countsSubset), seq_len(countsRows))) {
          as.integer(countsSubset)
        },
        rows.total = if (is.formula(formula)) rowsTotal else countsRows,
        frame.columns = frameColumns,
        row.names = trainRowNames
      ),
      written = list(offset = offsetArgument, weights = weightsArgument),
      offset.test = if (!testOffsetIsMissing) list(matchedCall$offset.test),
      counts = counts,
      trials.response = trials,
      family = if (is.null(counts) || binomialResponse) {
        "gaussian"
      } else {
        "multinomial"
      },
      source = source,
      basisNames = basisNames
    )
    test <- atTest$rows
  }
  atOwnRows <- isTRUE(atTest$base$own)
  if (!testIsMissing && !is.null(test)) {
    test <- newRows(test, "test")
    testRowNames <- if (is.null(atTest)) {
      observationRowNames(test)
    } else {
      atTest$base$names
    }
    refuseMatrixOfCodes(test, x, "'test'")
    x.test <- validateXTest(test, x, computed = atTest$rows$computed)
  }

  if (!is.null(x.test)) {
    if (testOffsetIsMissing && atOwnRows) {
      offset.test <- atTest$offset
      testOffsetFromOffset <- !is.null(offset.test)
    } else if (testOffsetIsMissing) {
      ## the 'offset' argument re-evaluated on 'test', as predict re-evaluates
      ## it on newdata, plus the offset() terms evaluated there
      if (!is.null(categoryOffset)) {
        offsetArgument <- matrixOffsetArgument
      }
      argumentTest <- evaluateOffsetArgument(offsetArgument, test)
      if (isFALSE(argumentTest)) {
        refuseOffsetElsewhere(
          offsetArgument,
          "test",
          "give 'offset.test' for them",
          sameRows = sameTestRows,
          value = argumentTest
        )
      }
      offset.test <- addFormulaTermOffset(
        x,
        test,
        argumentTest,
        "offset",
        "test"
      )
      if (!is.null(offset.test)) {
        offset.test <- rep_len(offset.test, nrow(x.test))
      }
      # 0.9-x moved such a default with $setOffset, which is told
      testOffsetFromOffset <- !is.null(argumentTest)
    } else {
      # nolint next: object_usage_linter. getTestOffset reads it, through eval.
      testOffsetEnclos <- if (is.formula(formula)) {
        environment(formula)
      } else {
        callerEnv
      }
      testOffsetInfo <- eval(getTestOffset)

      if (!is.null(atTest)) {
        testOffsetInfo$offset.test <- atPerRow(
          testOffsetInfo$offset.test,
          atTest$base$n,
          length(atTest$settings$labels),
          grid = is.null(counts) || binomialResponse
        )
      }
      offset.test <- readOffset(testOffsetInfo$offset.test, nrow(x.test))
      testOffsetFromOffset <- testOffsetInfo$fromOffset

      if (
        !is.null(offset.test) &&
          !is.matrix(offset.test) &&
          !is.data.frame(offset.test)
      ) {
        # one number recycles; anything else is one per test row, refused
        # rather than recycled or cut, as predict refuses its 'offset'
        if (length(offset.test) != 1L && length(offset.test) != nrow(x.test)) {
          stop("'offset.test' must have the same number of rows as 'test'")
        }
        offset.test <- rep_len(offset.test, nrow(x.test))
      }
      if (
        hasOffsetTerm && !is.matrix(offset.test) && !is.data.frame(offset.test)
      ) {
        offset.test <- addFormulaTermOffset(
          x,
          test,
          offset.test,
          "offset.test",
          "test"
        )
        testOffsetFromOffset <- FALSE
      }
    }
  } else {
    if (testOffsetIsMissing) offset.test <- NULL
  }
  if (
    !is.null(offset.test) &&
      (is.matrix(offset.test) || is.data.frame(offset.test))
  ) {
    if (is.null(counts)) {
      refuseMatrixValues(offset.test, "offset.test")
    }
    categoryTestOffset <- if (is.data.frame(offset.test)) {
      as.matrix(offset.test)
    } else {
      offset.test
    }
    offset.test <- NULL
  }

  weights.test <- NULL
  # 'weights' bound to NULL gave the training rows none, so there are none to
  # look for in the test rows
  # a multinomial fit's test weights are read where its formula is, before
  # the count response reaches here; a binomial's are read here, as a binary
  # fit's are
  # (a matrix interface reads none: its test rows carry no weights)
  if (
    !is.null(x.test) &&
      !is.null(matchedCall$weights) &&
      !is.null(weights) &&
      (is.null(counts) || binomialResponse)
  ) {
    if (!is.null(atTest)) {
      weights.test <- atTest$weights
    } else if (is.formula(formula)) {
      weights.test <- readRowWeights(weightsArgument, test, "test")
    }
  }

  # missingness is a predictor-only feature: rules route NAs in x, but the
  # response side must be complete. In a sparse x, NAs live only among the
  # stored entries and implicit zeros are observed values, so the checks work
  # off the slots without densifying. An out-of-range 'subset' is one way to
  # reach this silently: data.frame row-indexing pads unmatched rows with NA
  # rather than erroring, so a NA response here can be that instead of a
  # genuinely incomplete row - naming 'subset' when it was given is a cheap,
  # cause-agnostic hint rather than a claim of certainty. The multinomial
  # response: the n x K count matrix IS the response, and 'y' is its trials
  # vector n_i = sum_k counts[i, k], which is what keeps every reader of the
  # response's length meaningful on such an object. DERIVED rather than taken,
  # so the two cannot disagree and a caller supplying 'counts' supplies no
  # separate response.
  counts <- validateMultinomialCounts(
    counts,
    countsRows,
    countsSubset,
    allowMissing = TRUE
  )
  if (!is.null(counts)) {
    y <- as.double(rowSums(counts))
    # a flat offset was already refused at the point it was set aside if
    # 'counts' was absent there; this is the twin case, a flat offset
    # alongside counts that WAS supplied. Two columns may be a binomial's,
    # whose offset is flat; the family, resolved later, refuses it on a
    # multinomial
    if (!is.null(offset) && ncol(counts) != 2L) {
      refuseFlatOffsetOnMultinomial(offset)
    }
    if (!is.null(offset.test) && ncol(counts) != 2L) {
      refuseFlatOffsetOnMultinomial(offset.test, "offset.test")
    }
  }
  offset.category <- validateDataCategoryOffset(
    categoryOffset,
    countsRows,
    countsSubset,
    "offset",
    if (is.null(counts)) NULL else ncol(counts)
  )
  # the test twin's rows are the TEST rows, so it is not subset with the
  # training ones and its row count is pinned by the validity method
  offset.category.test <- validateDataCategoryOffset(
    categoryTestOffset,
    NULL,
    NULL,
    "offset.test",
    if (is.null(counts)) NULL else ncol(counts)
  )
  # matched to the categories by name, as the sampler's setters and predict
  # match them
  if (!is.null(counts)) {
    offset.category <- alignSamplerCategoryColumns(
      offset.category,
      counts,
      "offset"
    )
    offset.category.test <- alignSamplerCategoryColumns(
      offset.category.test,
      counts,
      "offset.test"
    )
  }
  if (atOwnRows && testOffsetIsMissing && !is.null(offset.category)) {
    index <- atStackIndex(atTest$base, atTest$settings)
    offset.category.test <- offset.category[index, , drop = FALSE]
  }
  if (!is.null(offset.category.test) && is.null(x.test)) {
    stop("'offset.test' must be null when 'test' is null")
  }

  if (anyNA(y)) {
    if (!is.null(matchedCall$subset)) {
      stop(
        "response contains missing values; check that 'subset' selects ",
        "rows within range"
      )
    }
    stop("response contains missing values")
  }
  # Inf/-Inf survive the anyNA check (NaN does not), then poison the
  # precision-degeneracy ratio below into an NA condition; reject them here
  # with a named error instead.
  if (any(is.infinite(y))) {
    stop("response contains non-finite values")
  }
  # an infinite offset poisons sigma and every fit the same way, and the
  # sampler's offset swap refuses one too
  if (!is.null(offset) && any(is.infinite(offset))) {
    stop("'offset' contains non-finite values")
  }

  # Precision-degenerate response: a large magnitude but tiny spread
  # quantizes to (near-)identical doubles before the engine ever sees it,
  # e.g. y in [1e15, 1e15 + 1e-3] rounds to one representable double. Doubles
  # near magnitude s are spaced ~2.22e-16 * s apart, so the 1e-10 threshold is
  # ~1e6x the ulp spacing, clear of legitimately discrete (binary, counts,
  # ordinal) responses. max(abs(y)) == 0 is guarded to avoid a 0/0. A
  # multinomial 'y' is the trials vector, not a modeled response, so the
  # check is skipped whenever 'counts' is carried, keyed on the data object
  # rather than on a family dbartsData has no formal for.
  yRange <- diff(range(y))
  yScale <- max(abs(y))
  if (is.null(counts) && yScale > 0 && yRange / yScale < 1e-10) {
    warning(
      paste0(
        responsePrecisionWarningStem,
        ", or nearly so, at double precision (",
        length(unique(y)),
        " distinct value(s) among ",
        length(y),
        " observations); center and/or rescale the response before fitting"
      ),
      call. = FALSE
    )
  }

  sparseAllMissingCheck <- function(x.sparse) {
    columnNnz <- diff(x.sparse@p)
    columnNumNA <- vapply(
      seq_len(ncol(x.sparse)),
      function(j) {
        sum(is.na(sparseValues(x.sparse)[seq.int(
          x.sparse@p[j] + 1L,
          length.out = columnNnz[j]
        )]))
      },
      0L
    )
    if (any(columnNnz == nrow(x.sparse) & columnNumNA == nrow(x.sparse))) {
      stop("predictor columns cannot be entirely missing")
    }
  }
  if (is.matrix(x)) {
    xHasNA <- anyNA(x)
    if (xHasNA && any(colSums(!is.na(x)) == 0L)) {
      stop("predictor columns cannot be entirely missing")
    }
  } else if (inherits(x, "dbartsMixedMatrix")) {
    # both flavors hold dense columns as a per-column list; the mixed flavor
    # adds a sparse part
    denseColumns <- if (is.null(x$dense)) list() else x$dense
    denseHasNA <- any(vapply(denseColumns, anyNA, FALSE))
    sparseHasNA <- !is.null(x$sparse) && anyNA(sparseValues(x$sparse))
    xHasNA <- denseHasNA || sparseHasNA
    if (xHasNA) {
      denseAllMissing <- vapply(
        denseColumns,
        function(column) all(is.na(column)),
        FALSE
      )
      if (any(denseAllMissing)) {
        stop("predictor columns cannot be entirely missing")
      }
      if (!is.null(x$sparse)) {
        sparseAllMissingCheck(x$sparse)
      }
    }
  } else {
    xHasNA <- anyNA(sparseValues(x))
    if (xHasNA) sparseAllMissingCheck(x)
  }
  if (!is.null(offset) && anyNA(offset)) {
    stop("'offset' cannot be NA; use na.action = na.omit to drop those rows")
  }
  if (!is.null(offset.test) && anyNA(offset.test)) {
    stop("'offset.test' contains missing values")
  }
  # a test weight is held as a training weight is: a missing one is refused
  # here as every door refuses the object, and a negative or infinite one
  if (!is.null(weights.test)) {
    refuseMissingTestWeights(weights.test, fit = fitDoor)
    if (any(weights.test < 0)) {
      stop("'weights.test' must all be non-negative", call. = FALSE)
    }
    if (!all(is.finite(weights.test))) {
      stop("'weights.test' must all be finite", call. = FALSE)
    }
  }

  # the mark of the indicator builder, its own or on a design handed back, is
  # the object's record and not the design's
  fromIndicators <- isTRUE(attr(x, "sparse.from.indicators"))
  if (fromIndicators) {
    attr(x, "sparse.from.indicators") <- NULL
  }
  result <- newValidated(
    "dbartsData",
    modelMatrices = namedList(
      y,
      x,
      x.test,
      weights,
      weights.test,
      offset,
      offset.test,
      counts,
      offset.category,
      offset.category.test
    ),
    n.cuts = NA_integer_,
    sigma = NA_real_
  )
  result@term.templates <- termTemplates
  result@sparse.from.indicators <- fromIndicators
  if (!is.null(stated$n.cuts)) {
    result <- stateDataCuts(result, stated$n.cuts)
  }
  if (!is.null(stated$useQuantiles)) {
    result@useQuantiles <- stated$useQuantiles
  }
  result@na.action <- naOmitted
  settled <- attr(na.action, "dbartsSettled")
  if (!is.formula(formula) && !is.null(settled)) {
    result@na.action <- settled$omitted
    rowsKept <- settled$rows
    countsRows <- settled$total
  } else if (!is.formula(formula)) {
    rowsKept <- if (identical(as.integer(countsSubset), seq_len(countsRows))) {
      NULL
    } else {
      as.integer(countsSubset)
    }
  }
  result@rows <- rowsKept
  if (!is.null(rowsKept)) {
    result@rows.total <- as.integer(
      if (is.formula(formula)) rowsTotal else countsRows
    )
  }
  result@frame.columns <- frameColumns
  if (!is.null(frameColumns)) {
    result@frame.source <- if (is.environment(frameData)) {
      "environment"
    } else {
      "frame"
    }
  }
  # a value the predictors keep is read from the fit's rows
  if (!is.null(offsetArgument$training)) {
    offsetArgument$training <- valuesNotKept(
      offsetArgument$training,
      attr(x, "outside.values")
    )
  }
  dataWritten(result, "offset") <- offsetArgument
  if (testOffsetFromOffset && !is.null(result@offset.test)) {
    dataWritten(result, "offset.test") <- "offset"
  } else if (
    !testOffsetIsMissing &&
      is.null(result@offset.test) &&
      is.null(result@offset.category.test) &&
      !identical(matchedCall$offset.test, quote(offset))
  ) {
    # given as NULL: warnTestOffsetMissing says nothing of such rows
    dataWritten(result, "offset.test") <- "none"
  }
  dataWritten(result, "weights") <- weightsArgument
  if (formulaBuild && !fitDoor) {
    # a fit's own call says it, where it was not given to this function
    dataWritten(result, "na.action") <- droppingRuleName(na.action)
  }
  result <- withReadValues(result, variablesRead(result, trials), source)
  if (!is.null(x.test)) {
    # an object that keeps its frame, or has no formula to say what is read,
    # keeps what a basis stated later may read
    if (keep.data || !is.formula(formula)) {
      result <- withTestValues(result, test, newRowsNames(test))
    } else if (!is.null(basisNames)) {
      result <- withTestValues(result, test, testVariables(result, basisNames))
    }
  }
  if (!is.null(trainRowNames) || !is.null(testRowNames)) {
    result@rowNames <- list(train = trainRowNames, test = testRowNames)
  }
  result@response.type <- responseInfo$type
  result@response.n.levels <- as.integer(responseInfo$n.levels)
  result@response.levels <- responseInfo$levels
  result@survival <- survivalRecord
  if (!is.null(atTest)) {
    result <- putAtRows(result, x.test, atTest$record)
  }
  if (
    keep.data &&
      (is.data.frame(frameData) || is.list(frameData)) &&
      !drawsAtBuild
  ) {
    environment(formulaGiven) <- frozenBuildEnvironment(
      formulaGiven,
      list(weightsKept, offsetKept),
      frameColumns,
      callerEnv
    )
    result <- keepFrameInObject(
      result,
      frameData,
      list(
        formula = formulaGiven,
        weights = weightsKept,
        offset = offsetKept,
        factors = factors
      )
    )
  } else if (
    keep.data &&
      formulaBuild &&
      !is.data.frame(frameData) &&
      !is.list(frameData)
  ) {
    # the variables came from an environment: the object holds the model frame
    result <- samplerFrameData(result, hazard = FALSE)
  }
  result
}

## A ':'/'*' term expands to a label like "x1:x2" in term.labels, a column
## the model frame never carries (only the individual predictors it names);
## passed through unchecked, makeModelMatrix dies on "undefined columns
## selected", naming neither the term nor the unsupported syntax. The terms'
## order reads an interaction of terms and nothing else: a ':' inside
## backticks, brackets or a call's parentheses (x[, 1:3], I(a:b)) or the
## '::' of a package-qualified call is part of one term.
refuseInteractionTerms <- function(modelTerms) {
  if (any(attr(modelTerms, "order") > 1L)) {
    stop(
      "interaction terms (a:b, a*b, a/b, a %in% b, (a + b)^2) are not ",
      "supported in 'formula'; write each predictor as its own term - ",
      "poly(), ns(), log(), and offset() are supported",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## A formula that names a matrix prefixes its columns with the term (X gives
## X.a, X.b), so a matrix of the unprefixed columns fails to match by name.
## When every missing name is a test column's name behind one common prefix,
## says so and says the two ways out; otherwise nothing is added.
formulaPrefixHint <- function(missingNames, testNames, argument) {
  prefixes <- vapply(
    missingNames,
    function(name) {
      stripped <- testNames[
        endsWith(name, testNames) & nchar(name) > nchar(testNames)
      ]
      if (length(stripped) != 1L) {
        return(NA_character_)
      }
      substr(name, 1L, nchar(name) - nchar(stripped))
    },
    ""
  )
  if (anyNA(prefixes) || length(unique(prefixes)) != 1L) {
    return("")
  }
  paste0(
    "; a formula prefixes the columns of a matrix with its term, here '",
    prefixes[[1L]],
    "', so name the columns of '",
    argument,
    "' as the fit's (",
    toString(missingNames),
    "), or pass '",
    argument,
    "' as an unnamed matrix to match by position"
  )
}
