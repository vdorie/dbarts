## The one place that reads or writes the x, y, weights and offset slots of a
## data object, and a sparse matrix's or sparse vector's own values. The lint
## rule in .lintr refuses a read or a write of those slots anywhere else in
## R/, so a change in how a data object holds them touches only this file.
##
## A data object holds its values in one of three ways. A block-holding object
## (the kind a user's keep.data = FALSE object and the matrix interface's
## object are) holds them in the slots. A frame-keeping object holds the
## caller's frame and stand-ins in the slots (dataFrame.R). The data a sampler
## holds keeps a model frame, one data frame whose columns are the response, the
## predictors, '(weights)', '(offset)', '(status)' and '(offset.category)', and
## its slots hold stand-ins, the one in x carrying the record of how the
## frame's columns make the engine's. Every accessor below answers in the
## engine's layout whichever way the object holds them.

dataHoldsModelFrame <- function(data) {
  is.data.frame(attr(data, "model.frame", exact = TRUE))
}

## Sets a slot as `@<-` does, without its class check, which the setters and
## the engine view pay for at every call. NULL is the symbol a slot holds for
## it.
nullSlot <- as.name("\001NULL\001")
putSlot <- function(object, name, value) {
  attr(object, name) <- if (is.null(value)) nullSlot else value
  object
}

## The slot itself, a stand-in on an object that keeps a frame, and the four
## slots set from another object's.
dataStandIn <- function(data, which) methods::slot(data, which)

copyBlockSlots <- function(to, from) {
  for (name in c("x", "y", "weights", "offset", "varTypes")) {
    methods::slot(to, name) <- methods::slot(from, name)
  }
  to
}

## The predictors as the engine reads them: the matrix, mixed matrix or sparse
## matrix the object holds, or made from the model frame.
dataPredictors <- function(data) {
  if (dataHoldsModelFrame(data)) engineX(data) else data@x
}

`dataPredictors<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(absorbPredictors(data, value, NULL))
  }
  data@x <- value
  data
}

## The predictors as a numeric matrix of codes, a factor as its integer codes:
## the form a tree's split variables index.
dataPredictorMatrix <- function(data) {
  x <- dataPredictors(data)
  if (inherits(x, "dbartsMixedMatrix")) as.matrix(x) else x
}

## What the engine reads as the response, weights and offset; NULL for no
## weights or offset. A count response is its row sums, the trials.
dataResponse <- function(data) {
  if (dataHoldsModelFrame(data)) {
    response <- data@model.frame[[1L]]
    return(if (is.matrix(response)) as.double(rowSums(response)) else response)
  }
  data@y
}

`dataResponse<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    if (is.matrix(data@model.frame[[1L]])) {
      stop("internal error: the trials of a count response are derived")
    }
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, 1L, value)
    )
    return(data)
  }
  data@y <- value
  data
}

dataWeights <- function(data) {
  if (dataHoldsModelFrame(data)) {
    data@model.frame[["(weights)"]]
  } else {
    data@weights
  }
}

`dataWeights<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, "(weights)", value)
    )
    data <- putSlot(
      data,
      "weights",
      if (is.null(value)) NULL else frameStandIn("weights")
    )
    return(data)
  }
  data@weights <- value
  data
}

dataOffset <- function(data) {
  if (dataHoldsModelFrame(data)) data@model.frame[["(offset)"]] else data@offset
}

`dataOffset<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, "(offset)", value)
    )
    data <- putSlot(
      data,
      "offset",
      if (is.null(value)) NULL else frameStandIn("offset")
    )
    return(data)
  }
  data@offset <- value
  data
}

## The response of a multinomial or binomial object, its n x K counts, the
## aft status, and the multinomial category offset: slots on a block-holding
## object, columns of a model frame.
dataCounts <- function(data) {
  if (dataHoldsModelFrame(data)) {
    response <- data@model.frame[[1L]]
    return(if (is.matrix(response)) response)
  }
  data@counts
}

`dataCounts<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, 1L, value)
    )
    return(data)
  }
  data@counts <- value
  data
}

dataStatus <- function(data) {
  if (dataHoldsModelFrame(data)) data@model.frame[["(status)"]] else data@status
}

`dataStatus<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, "(status)", value)
    )
    return(data)
  }
  data@status <- value
  data
}

dataCategoryOffset <- function(data) {
  if (dataHoldsModelFrame(data)) {
    data@model.frame[["(offset.category)"]]
  } else {
    data@offset.category
  }
}

`dataCategoryOffset<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    data@model.frame <- setFrameColumn(
      data@model.frame,
      "(offset.category)",
      value
    )
    return(data)
  }
  data@offset.category <- value
  data
}

## The number of observations, without making any column.
dataNumObservations <- function(data) {
  if (dataHoldsModelFrame(data)) {
    nrow(data@model.frame)
  } else {
    length(data@y)
  }
}

## An attribute of the coding record the predictors carry: "term.labels",
## "terms", "factor.levels" or "varTypes".
predictorAttr <- function(data, which) {
  if (dataHoldsModelFrame(data)) {
    attr(data@x, which, exact = TRUE)
  } else {
    attr(data@x, which)
  }
}

`predictorAttr<-` <- function(data, which, value) {
  attr(data@x, which) <- value
  data
}

## The stored values of a dgCMatrix or a sparse vector.
sparseValues <- function(sparse) sparse@x

`sparseValues<-` <- function(sparse, value) {
  sparse@x <- value
  sparse
}

## A model frame with one column set (NULL removes it), whatever the column is,
## by the list underneath, so a matrix column or a sparse matrix needs no
## data-frame method.
setFrameColumn <- function(frame, which, value) {
  class <- oldClass(frame)
  frame <- unclass(frame)
  if (is.null(value)) {
    frame[[which]] <- NULL
  } else {
    frame[[which]] <- value
  }
  class(frame) <- class
  frame
}

## The data a sampler holds, as the engine reads a block-holding object: the
## slots made from the model frame, which a bridge call takes. A block-holding
## object is its own view.
engineData <- function(data) {
  if (!dataHoldsModelFrame(data)) {
    return(data)
  }
  frame <- unclass(data@model.frame)
  view <- data
  view <- putSlot(view, "x", engineX(data))
  response <- frame[[1L]]
  if (is.matrix(response)) {
    view <- putSlot(view, "counts", response)
    view <- putSlot(view, "y", as.double(rowSums(response)))
  } else {
    view <- putSlot(view, "y", response)
  }
  view <- putSlot(view, "weights", frame[["(weights)"]])
  view <- putSlot(view, "offset", frame[["(offset)"]])
  view <- putSlot(view, "status", frame[["(status)"]])
  view <- putSlot(view, "offset.category", frame[["(offset.category)"]])
  view <- putSlot(view, "model.frame", NULL)
  view <- putSlot(view, "x.sparse", NULL)
  view
}

## The coding record of a sampler's data: the attributes its predictors carry
## in the engine's layout, and the layout itself, which says how the model
## frame's columns make the engine's columns.
predictorLayout <- function(data) attr(data@x, "layout", exact = TRUE)

## The engine's predictors from the model frame and the layout. A matrix the
## object holds whole is the column itself; otherwise the columns the layout
## names are put in the engine's order, a matrix term split into its columns,
## an integer or logical column turned to doubles.
engineX <- function(data) {
  standIn <- data@x
  layout <- attr(standIn, "layout", exact = TRUE)
  frame <- unclass(data@model.frame)
  if (identical(layout$kind, "matrix")) {
    return(frame[[layout$column]])
  }
  record <- attributes(standIn)
  record <- record[setdiff(names(record), c("class", "layout"))]
  if (identical(layout$kind, "columns")) {
    x <- do.call(cbind, lapply(layout$names, function(name) frame[[name]]))
    dimnames(x) <- layout$dimnames
    for (name in names(record)) {
      attr(x, name) <- record[[name]]
    }
    return(x)
  }
  map <- layout$rest$map
  dense <- if (any(map > 0L)) {
    columns <- vector("list", max(map))
    for (j in which(map > 0L)) {
      columns[[map[j]]] <- engineColumn(frame, layout, j)
    }
    columns
  }
  parts <- layout$rest
  parts["dense"] <- list(dense)
  parts["sparse"] <- list(data@x.sparse)
  parts$numObservations <- .row_names_info(data@model.frame, 2L)
  x <- parts[layout$fields]
  class(x) <- "dbartsMixedMatrix"
  for (name in names(record)) {
    attr(x, name) <- record[[name]]
  }
  x
}

## The dense column the engine reads for the engine's column j.
engineColumn <- function(frame, layout, j) {
  column <- frame[[layout$source[j]]]
  if (layout$part[j] > 0L) {
    column <- unclass(column)[, layout$part[j]]
  }
  if (is.factor(column)) column else as.double(column)
}

## The model frame with the engine's predictors `x` put in: every column, or
## those named in `columns` (positions among the engine's). A matrix the frame
## holds whole is replaced; a column of a matrix term is written into a copy of
## the term.
absorbPredictors <- function(data, x, columns) {
  layout <- attr(data@x, "layout", exact = TRUE)
  frame <- data@model.frame
  if (identical(layout$kind, "matrix")) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(frame, layout$column, x)
    )
    return(data)
  }
  if (is.null(columns)) {
    columns <- seq_along(layout$source)
  }
  if (identical(layout$kind, "columns")) {
    for (j in columns) {
      frame <- setFrameColumn(frame, layout$names[j], x[, j])
    }
    data <- putSlot(data, "model.frame", frame)
    return(data)
  }
  map <- layout$rest$map
  held <- list()
  for (j in columns) {
    if (map[j] < 0L) {
      data@x.sparse <- x$sparse
      next
    }
    column <- x$dense[[x$map[j]]]
    source <- layout$source[j]
    if (layout$part[j] == 0L) {
      frame <- setFrameColumn(frame, source, column)
    } else {
      term <- if (is.null(held[[source]])) frame[[source]] else held[[source]]
      numObservations <- nrow(frame)
      kept <- attributes(term)
      values <- as.vector(term)
      values[
        seq.int(
          (layout$part[j] - 1L) * numObservations + 1L,
          length.out = numObservations
        )
      ] <- as.double(column)
      attributes(values) <- kept
      held[[source]] <- values
    }
  }
  for (source in names(held)) {
    frame <- setFrameColumn(frame, source, held[[source]])
  }
  data <- putSlot(data, "model.frame", frame)
  data
}

## A block-holding object made frame-holding: the model frame, the sparse
## columns beside it, the coding record and layout the x stand-in carries, and
## a stand-in for each of the response, weights and offset the frame holds. The
## slots the frame now holds are cleared.
holdModelFrame <- function(block, frame, sparse, record, layout) {
  out <- block
  out@model.frame <- frame
  out@x.sparse <- sparse
  standIn <- frameStandIn("x")
  for (name in names(record)) {
    attr(standIn, name) <- record[[name]]
  }
  attr(standIn, "layout") <- layout
  out@x <- standIn
  out@y <- frameStandIn("y")
  out@weights <- if (is.null(frame[["(weights)"]])) {
    NULL
  } else {
    frameStandIn("weights")
  }
  out@offset <- if (is.null(frame[["(offset)"]])) {
    NULL
  } else {
    frameStandIn("offset")
  }
  out@counts <- NULL
  out@status <- NULL
  out@offset.category <- NULL
  out
}

## The model frame with a plain matrix of the engine's codes `x` put in as every
## predictor column: a matrix the frame holds whole is replaced, and for the
## other kinds each column is written, a factor column from its codes by the
## levels the record keeps.
absorbMatrix <- function(data, x) {
  layout <- attr(data@x, "layout", exact = TRUE)
  if (identical(layout$kind, "matrix")) {
    data <- putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, layout$column, x)
    )
    return(data)
  }
  levels <- attr(data@x, "factor.levels", exact = TRUE)
  frame <- data@model.frame
  held <- list()
  for (j in seq_len(ncol(x))) {
    column <- x[, j]
    declared <- if (j <= length(levels)) levels[[j]]
    if (!is.null(declared)) {
      column <- factor(declared[column + 1L], levels = declared)
    }
    if (identical(layout$kind, "columns")) {
      frame <- setFrameColumn(frame, layout$names[j], column)
      next
    }
    source <- layout$source[j]
    if (layout$part[j] == 0L) {
      frame <- setFrameColumn(frame, source, column)
    } else {
      term <- if (is.null(held[[source]])) frame[[source]] else held[[source]]
      kept <- attributes(term)
      values <- as.vector(term)
      numObservations <- nrow(frame)
      values[
        seq.int(
          (layout$part[j] - 1L) * numObservations + 1L,
          length.out = numObservations
        )
      ] <- column
      attributes(values) <- kept
      held[[source]] <- values
    }
  }
  for (source in names(held)) {
    frame <- setFrameColumn(frame, source, held[[source]])
  }
  data <- putSlot(data, "model.frame", frame)
  data
}
