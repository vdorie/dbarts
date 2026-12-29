## The one place that reads or writes the x, y, weights, offset and x.test slots
## of a data object, and a sparse matrix's or sparse vector's own values. The
## lint rule in .lintr refuses a read or a write of those slots anywhere else in
## R/, so a change in how a data object holds them touches only this file.
##
## A data object holds its values in one of three ways. A block-holding object
## (the kind a user's keep.data = FALSE object and the matrix interface's
## object are) holds them in the slots. A frame-keeping object holds the
## caller's frame and stand-ins in the slots (dataFrame.R). The data a sampler
## holds keeps a model frame, one data frame whose columns are the response, the
## predictors, '(weights)', '(offset)', '(status)', '(offset.category)',
## '(active)', and for a sampler of several forests '(basis.<label>)' and
## '(forest.weights.<label>)', its 'layout' slot says how the frame's columns
## make the engine's and keeps what the predictors' builders recorded of them,
## and its slots hold stand-ins. Every accessor below answers in the engine's
## layout whichever way the object holds them.

dataHoldsModelFrame <- function(data) {
  # a data frame is a list; an empty slot is not, and an object without the
  # slot has no such attribute
  is.list(attr(data, "model.frame", exact = TRUE))
}

## Sets a slot as `@<-` does, without its class check, which the setters and
## the engine view pay for at every call. A slot that is not NULL is the
## attribute of its name, which `attr<-` sets at less than half the cost of
## `slot<-`; a NULL slot is stored as a marker only `slot<-` writes.
putSlot <- function(object, name, value) {
  if (is.null(value)) {
    methods::slot(object, name, check = FALSE) <- value
  } else {
    attr(object, name) <- value
  }
  object
}

## The slot itself, a stand-in on an object that keeps a frame, and the four
## slots set from another object's, with the records made beside them.
dataStandIn <- function(data, which) methods::slot(data, which)

copyBlockSlots <- function(to, from) {
  for (name in c(
    "x",
    "y",
    "weights",
    "offset",
    "varTypes",
    "term.templates"
  )) {
    methods::slot(to, name) <- methods::slot(from, name)
  }
  to
}

## The predictors as the engine reads them: the matrix, mixed matrix or sparse
## matrix the object holds, or made from the model frame.
dataPredictors <- function(data) {
  if (dataHoldsModelFrame(data)) {
    engineX(if (!is.null(data@pending$whole)) foldPending(data) else data)
  } else {
    data@x
  }
}

`dataPredictors<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(absorbPredictors(data, value, NULL))
  }
  data@x <- value
  data
}

## The predictors' names, types, levels and terms, and of a matrix that is held
## whole its values too: what new rows are read against, which makes no copy of
## the training rows.
predictorShape <- function(data) {
  if (dataHoldsModelFrame(data)) engineX(data, values = FALSE) else data@x
}

## The predictors as a numeric matrix of codes, a factor as its integer codes:
## the form a tree's split variables index.
dataPredictorMatrix <- function(data) {
  x <- dataPredictors(data)
  if (inherits(x, "dbartsMixedMatrix")) as.matrix(x) else x
}

## The weights or the offset of a sampler's data, by the slot's name: the
## frame's column, and beside it the slot, which holds a stand-in where the frame
## has the column and is written only where that changes.
putRowValues <- function(data, slot, value) {
  column <- paste0("(", slot, ")")
  frame <- data@model.frame
  if (is.null(.subset2(frame, column)) != is.null(value)) {
    data <- putSlot(data, slot, if (!is.null(value)) frameStandIn(slot))
  }
  putSlot(data, "model.frame", setFrameColumn(frame, column, value))
}

## What the engine reads as the response, weights and offset; NULL for no
## weights or offset. A count response is its row sums, the trials.
dataResponse <- function(data) {
  if (dataHoldsModelFrame(data)) {
    response <- .subset2(data@model.frame, 1L)
    return(if (is.matrix(response)) as.double(rowSums(response)) else response)
  }
  data@y
}

`dataResponse<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    if (is.matrix(.subset2(data@model.frame, 1L))) {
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
    .subset2(data@model.frame, "(weights)")
  } else {
    data@weights
  }
}

`dataWeights<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(putRowValues(data, "weights", value))
  }
  data@weights <- value
  data
}

dataOffset <- function(data) {
  if (dataHoldsModelFrame(data)) {
    .subset2(data@model.frame, "(offset)")
  } else {
    data@offset
  }
}

`dataOffset<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(putRowValues(data, "offset", value))
  }
  data@offset <- value
  data
}

## The response of a multinomial or binomial object, its n x K counts, which no
## other object carries, the aft status, and the multinomial category offset:
## slots on a block-holding object, columns of a model frame.
dataCounts <- function(data) {
  if (dataHoldsModelFrame(data)) {
    response <- .subset2(data@model.frame, 1L)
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
  if (dataHoldsModelFrame(data)) {
    .subset2(data@model.frame, "(status)")
  } else {
    data@status
  }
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
    .subset2(data@model.frame, "(offset.category)")
  } else {
    data@offset.category
  }
}

`dataCategoryOffset<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, "(offset.category)", value)
    ))
  }
  data@offset.category <- value
  data
}

## The 0/1 mask of the rows a data object keeps, NULL where every row is in: a
## slot on a block-holding object, which the engine view of a sampler's data
## sets from the '(active)' column, so that the doors that take the data read
## the mask where they read the rest.
dataActive <- function(data) {
  if (dataHoldsModelFrame(data)) {
    .subset2(data@model.frame, "(active)")
  } else {
    data@active
  }
}

`dataActive<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    return(putSlot(
      data,
      "model.frame",
      setFrameColumn(data@model.frame, "(active)", value)
    ))
  }
  data@active <- value
  data
}

## The data without the mask they carry.
withoutMask <- function(data) {
  dataActive(data) <- NULL
  data
}

## The data with the mask folded into the weights, and no mask: a row is in
## where its weight is positive and the mask keeps it. For a door that has no
## mask of its own to take, and for the starting sigma's regression, which reads
## its rows off the weights.
withMaskAsWeights <- function(data) {
  mask <- dataActive(data)
  if (is.null(mask)) {
    return(data)
  }
  weights <- dataWeights(data)
  dataWeights(data) <- (if (is.null(weights)) 1 else weights) * mask
  withoutMask(data)
}

## The names of the columns of a sampler's frame that start with any of
## `prefixes`: the sampler's own per-row columns, '(active)', '(basis.<label>)'
## and '(forest.weights.<label>)', and no predictor that is named as one.
samplerColumnNames <- function(data, prefixes) {
  layout <- data@layout
  names <- setdiff(
    names(data@model.frame),
    c(layout$column, layout$names, layout$source)
  )
  names[Reduce(
    `|`,
    lapply(prefixes, function(prefix) startsWith(names, prefix))
  )]
}

## The data `to`, a sampler's, with the mask and the forests' weights `from`, a
## sampler's too, holds: the columns no engine keeps, which a copy puts back.
takeSamplerColumns <- function(to, from) {
  # a data object that holds blocks has no such columns
  if (is.null(from@model.frame)) {
    return(to)
  }
  held <- unclass(from@model.frame)
  frame <- to@model.frame
  for (name in samplerColumnNames(from, c("(active)", "(forest.weights."))) {
    frame <- setFrameColumn(frame, name, held[[name]])
  }
  putSlot(to, "model.frame", frame)
}

## The column of the frame holding a forest's per-observation weight, by the
## forest's name, which is its label or "forest<i>".
forestWeightsColumn <- function(name) paste0("(forest.weights.", name, ")")

## The weight installed on the forest `name`, NULL where none is.
dataForestWeights <- function(data, name) {
  .subset2(data@model.frame, forestWeightsColumn(name))
}

`dataForestWeights<-` <- function(data, name, value) {
  putSlot(
    data,
    "model.frame",
    setFrameColumn(data@model.frame, forestWeightsColumn(name), value)
  )
}

## Whether the object carries several forests' bases, without making any.
dataHasBases <- function(data) {
  !is.null(if (dataHoldsModelFrame(data)) data@layout$bases else data@bases)
}

## The forests' bases, one entry for each forest: its matrix, n x 1 for numbers
## and one column for each level of a factor, NULL for a forest with none; NULL
## where the object carries no forests. A slot on a block-holding object, and
## made from the model frame's '(basis.<label>)' columns on a sampler's data.
dataBases <- function(data) {
  if (!dataHoldsModelFrame(data)) {
    return(data@bases)
  }
  held <- data@layout$bases
  if (is.null(held)) {
    return(NULL)
  }
  frame <- unclass(data@model.frame)
  blocks <- vector("list", length(held$columns))
  for (index in which(!is.na(held$columns))) {
    blocks[index] <- list(basisBlock(
      frame[[held$columns[[index]]]],
      held$dimnames[[index]]
    ))
  }
  blocks
}

`dataBases<-` <- function(data, value) {
  if (dataHoldsModelFrame(data)) {
    stop("internal error: a forest's basis is written with putBasis()")
  }
  data@bases <- value
  data
}

## One forest's basis written as a column of the frame: the number as a vector
## (a matrix of more columns whole), the levels as a factor of them, which the
## block's indicator columns say.
basisColumn <- function(block, levels) {
  if (!is.null(levels)) {
    return(factor(
      levels[drop(block %*% seq_len(ncol(block)))],
      levels = levels
    ))
  }
  dimnames(block) <- NULL
  if (ncol(block) == 1L) as.vector(block) else block
}

## The block a forest's engine takes from the column that holds its basis.
basisBlock <- function(column, dimnames) {
  if (is.factor(column)) {
    codes <- as.integer(column)
    block <- matrix(0, length(codes), nlevels(column))
    block[cbind(seq_along(codes), codes)] <- 1
  } else {
    block <- as.matrix(column)
  }
  dimnames(block) <- dimnames
  block
}

## Forest `index`'s basis as the object holds it, making no block of a column.
heldBasis <- function(data, index) {
  if (dataHoldsModelFrame(data)) {
    .subset2(data@model.frame, data@layout$bases$columns[[index]])
  } else {
    data@bases[[index]]
  }
}

## The basis of forest `index` replaced by `block`, written in its column.
putBasis <- function(data, index, block) {
  if (!dataHoldsModelFrame(data)) {
    data@bases[[index]] <- block
    return(data)
  }
  held <- data@layout$bases
  levels <- dataBasisLevels(data)
  putSlot(
    data,
    "model.frame",
    setFrameColumn(
      data@model.frame,
      held$columns[[index]],
      basisColumn(block, if (index <= length(levels)) levels[[index]])
    )
  )
}

## The test rows as the engine reads them, a matrix or a mixed container, NULL
## where the data have none. Rows written here are rows like any other: what they
## were of an at() object goes.
dataTestRows <- function(data) data@x.test

`dataTestRows<-` <- function(data, value) {
  if (!is.null(dataAt(data))) {
    data <- dropAt(data)
  }
  putSlot(data, "x.test", value)
}

## Whether the data have test rows, and how many.
dataHasTestRows <- function(data) !is.null(data@x.test)

dataNumTestRows <- function(data) NROW(data@x.test)

## The number of observations, without making any column.
dataNumObservations <- function(data) {
  if (dataHoldsModelFrame(data)) {
    nrow(data@model.frame)
  } else {
    length(data@y)
  }
}

## The attributes the predictors' builders record of them on what they make.
predictorAttrNames <- c(
  "term.labels",
  "drop",
  "varTypes",
  "factor.levels",
  "indicator.levels",
  "terms",
  "outside.values",
  "date.columns"
)

## The attributes the predictors' stand-in on a sampler's data carries, and the
## only ones: code written for dbarts 0.9-34 reads them off s$data@x.
standInAttrs <- c("term.labels", "drop")

## What the predictors' builders recorded of them: "term.labels", "terms",
## "factor.levels", and for a design of indicators "drop" and
## "indicator.levels", its factor levels, and "outside.values" and
## "date.columns" (takeTerms). The predictors carry it as attributes
## on a block-holding object. A sampler's data keep standInAttrs on the
## stand-in in x and the rest in the layout, for its model frame does not
## answer for them: a sparse factor's column is not in it, nor is any
## predictor's while a whole new matrix is pending, a factor's indicators are
## numbers there, and the terms model.frame() gives have the response, a hazard
## fit's period and the sparse columns put in and the offset() terms taken out.
## The column types are not asked for here: they are the varTypes slot.
predictorAttr <- function(data, which) {
  if (dataHoldsModelFrame(data) && which %not_in% standInAttrs) {
    data@layout$coding[[which]]
  } else {
    attr(data@x, which, exact = TRUE)
  }
}

## The predictors `x`, made from a sampler's data, with what their builders
## recorded of them, as the ones the data were made from have it.
withPredictorAttrs <- function(x, data) {
  standIn <- data@x
  attr(x, "term.labels") <- attr(standIn, "term.labels", exact = TRUE)
  attr(x, "drop") <- attr(standIn, "drop", exact = TRUE)
  coding <- data@layout$coding
  # the builder that leaves factors whole marks the types beside the levels
  if (!is.null(coding$factor.levels)) {
    attr(x, "varTypes") <- data@varTypes
  }
  for (name in names(coding)) {
    attr(x, name) <- coding[[name]]
  }
  x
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
  if (!is.null(data@pending)) {
    data <- foldPending(data)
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
  view <- putSlot(view, "time", frame[["(time)"]])
  view <- putSlot(view, "offset.category", frame[["(offset.category)"]])
  view <- putSlot(view, "bases", dataBases(data))
  view <- putSlot(view, "active", frame[["(active)"]])
  view <- putSlot(view, "model.frame", NULL)
  view <- putSlot(view, "layout", NULL)
  view <- putSlot(view, "x.sparse", NULL)
  view
}

## The data a setter's bridge call is handed: the bridge reads the predictors'
## names there and nothing else, to word a refusal, so the matrix is made of
## the names alone.
namesOnlyData <- function(data) {
  if (!dataHoldsModelFrame(data)) {
    return(data)
  }
  layout <- data@layout
  names <- switch(
    layout$kind,
    matrix = colnames(.subset2(data@model.frame, layout$column)),
    columns = layout$dimnames[[2L]],
    layout$rest$columnNames
  )
  x <- if (identical(layout$kind, "container")) {
    structure(list(columnNames = names), class = "dbartsMixedMatrix")
  } else {
    matrix(0, 0L, length(names), dimnames = list(NULL, names))
  }
  putSlot(data, "x", x)
}

## The engine's predictors from the model frame and the layout. A matrix the
## object holds whole is the column itself; otherwise the columns the layout
## names are put in the engine's order, a matrix term split into its columns,
## an integer or logical column turned to doubles. Where 'values' is FALSE,
## columns that would be copied are left out.
engineX <- function(data, values = TRUE) {
  layout <- data@layout
  frame <- unclass(data@model.frame)
  if (identical(layout$kind, "matrix")) {
    return(frame[[layout$column]])
  }
  if (identical(layout$kind, "columns")) {
    x <- if (values) {
      do.call(cbind, lapply(layout$names, function(name) frame[[name]]))
    } else {
      matrix(0, 0L, length(layout$names))
    }
    dimnames(x) <- if (values || is.null(layout$dimnames)) {
      layout$dimnames
    } else {
      list(NULL, layout$dimnames[[2L]])
    }
    return(withPredictorAttrs(x, data))
  }
  map <- layout$rest$map
  dense <- if (values && any(map > 0L)) {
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
  withPredictorAttrs(x, data)
}

## The dense column the engine reads for the engine's column j.
engineColumn <- function(frame, layout, j) {
  column <- frame[[layout$source[j]]]
  if (layout$part[j] > 0L) {
    column <- unclass(column)[, layout$part[j]]
  }
  if (is.factor(column)) column else as.double(column)
}

## The values of the engine's column j, one that waits to be written among them
## (deferColumns), a factor as its codes.
waitingColumn <- function(data, j) {
  pending <- data@pending
  layout <- data@layout
  column <- if (!is.null(pending$columns[[as.character(j)]])) {
    pending$columns[[as.character(j)]]
  } else if (!is.null(pending$whole)) {
    pending$whole[, j]
  } else if (identical(layout$kind, "columns")) {
    .subset2(data@model.frame, layout$names[j])
  } else if (identical(layout$kind, "matrix")) {
    .subset2(data@model.frame, layout$column)[, j]
  } else if (layout$rest$map[j] < 0L) {
    stored <- sparseBlockColumn(data@x.sparse, -layout$rest$map[j], 0)
    reference <- layout$rest$sparseReference[-layout$rest$map[j]]
    values <- rep(if (is.na(reference)) 0 else reference, nrow(data@x.sparse))
    values[stored$i + 1L] <- stored$x
    values
  } else {
    engineColumn(data@model.frame, layout, j)
  }
  if (is.factor(column)) as.integer(column) - 1 else as.double(column)
}

## The model frame with the engine's predictors `x` put in: every column, or
## those named in `columns` (positions among the engine's). A matrix the frame
## holds whole is replaced; a column of a matrix term is written into a copy of
## the term, and a factor's column is made from its codes by the levels the
## record keeps. `recorded`, a list of vectors named by the column's position,
## stands for `x` where given, and `shapes`, the attributes of each matrix term
## by its column's name, stands for a term the frame no longer holds.
absorbPredictors <- function(
  data,
  x,
  columns,
  recorded = NULL,
  shapes = NULL
) {
  layout <- data@layout
  frame <- data@model.frame
  if (identical(layout$kind, "matrix")) {
    data <- putSlot(data, "pending", NULL)
    if (!is.null(recorded)) {
      x <- frame[[layout$column]]
      for (name in names(recorded)) {
        x[, as.integer(name)] <- recorded[[name]]
      }
    }
    return(putSlot(
      data,
      "model.frame",
      setFrameColumn(frame, layout$column, x)
    ))
  }
  if (is.null(columns)) {
    columns <- if (identical(layout$kind, "columns")) {
      seq_along(layout$names)
    } else {
      seq_along(layout$source)
    }
  }
  levels <- layout$coding$factor.levels
  container <- inherits(x, "dbartsMixedMatrix")
  map <- layout$rest$map
  held <- list()
  for (j in columns) {
    if (container && map[j] < 0L) {
      data <- putSlot(data, "x.sparse", x$sparse)
      next
    }
    column <- if (!is.null(recorded)) {
      recorded[[as.character(j)]]
    } else if (container) {
      x$dense[[x$map[j]]]
    } else {
      x[, j]
    }
    declared <- if (j <= length(levels)) levels[[j]]
    if (!is.null(declared) && !is.factor(column)) {
      column <- structure(
        as.integer(column) + 1L,
        levels = declared,
        class = "factor"
      )
    }
    if (identical(layout$kind, "columns")) {
      frame <- setFrameColumn(frame, layout$names[j], column)
    } else if (layout$part[j] == 0L) {
      frame <- setFrameColumn(frame, layout$source[j], column)
    } else {
      source <- layout$source[j]
      term <- if (!is.null(held[[source]])) {
        held[[source]]
      } else if (!is.null(frame[[source]])) {
        frame[[source]]
      } else {
        # the term was put aside with its shape: its values come from `column`s
        structure(
          double(prod(shapes[[source]]$dim)),
          dim = shapes[[source]]$dim
        )
      }
      kept <- if (is.null(frame[[source]]) && !is.null(shapes[[source]])) {
        shapes[[source]]
      } else {
        attributes(term)
      }
      numObservations <- .row_names_info(frame, 2L)
      flat <- as.vector(term)
      flat[
        seq.int(
          (layout$part[j] - 1L) * numObservations + 1L,
          length.out = numObservations
        )
      ] <- as.double(column)
      attributes(flat) <- kept
      held[[source]] <- flat
    }
  }
  for (source in names(held)) {
    frame <- setFrameColumn(frame, source, held[[source]])
  }
  putSlot(data, "model.frame", frame)
}

## The deferral. A setter that would copy a whole matrix term or the matrix
## interface's matrix, or split a whole new matrix into columns, records its
## values on the data the sampler holds instead, in `pending`: the whole matrix
## given (`whole`, the frame's predictor columns then put aside, with their
## order and the shape of each matrix term) and, after it, the newest vector for
## each engine column (`columns`, named by the column's position). A read that
## needs the values folds them in first.

## The environment that holds a sampler's fields. `$` on a sampler costs several
## microseconds a read and one of the environment a tenth of that, which a
## sampling loop's calls pay for each.
samplerFields <- function(sampler) sampler@.xData

## The sampler's engine, as $getPointer() gives it, which a sampler whose engine
## is gone goes through to make a new one.
samplerPointer <- function(sampler) {
  pointer <- samplerFields(sampler)$pointer
  if (.Call(C_dbarts_bartcore_isValidPointer, pointer)) {
    pointer
  } else {
    sampler$getPointer()
  }
}

## The data the sampler holds as they stand: a reader of this one reads no
## predictor values, and no predictor structure while a whole matrix is
## pending. A sampler saved by 0.9-x holds no such field, and `$` refuses it.
heldData <- function(sampler) {
  held <- samplerFields(sampler)$dataHeld
  if (is.null(held)) sampler$dataHeld else held
}

## The data the sampler holds replaced by `data`.
putHeldData <- function(sampler, data) {
  fields <- samplerFields(sampler)
  fields$dataHeld <- data
  invisible(NULL)
}

## Copies into the data the sampler holds the response and the offsets, of the
## training rows and the test rows, the flat C API has set on its engine since
## they were last copied, and the response range in force, each as the R setter
## of the same values leaves it. The reads of the data's values call this first,
## the `data` field and storeState(); heldData() does not, so a caller that
## keeps what it gives and writes it back must not read the field in between.
## The engine's marks are cleared last, so an error or an interrupt leaves the
## whole copy to the next read.
takeFlatSets <- function(sampler, pointer) {
  sets <- .Call(C_dbarts_bartcore_flatSets, pointer)
  if (is.null(sets)) {
    return(invisible(NULL))
  }
  data <- heldData(sampler)
  if ("response" %in% names(sets)) {
    dataResponse(data) <- sets[["response"]]
  }
  if ("offset" %in% names(sets)) {
    dataOffset(data) <- sets[["offset"]]
  }
  if ("offset.test" %in% names(sets)) {
    data <- atOffsetGiven(putTestOffset(data, sets[["offset.test"]]))
  }
  if ("offset" %in% names(sets)) {
    data <- withFollowedOffset(data)
  }
  putHeldData(sampler, data)
  recordResponseRange(sampler, pointer)
  .Call(C_dbarts_bartcore_clearFlatSets, pointer)
  invisible(NULL)
}

## Writes a sigma the sampler holds fixed, which is part of the model, into its
## model; a drawn sigma is the chains' and is left.
recordFixedSigma <- function(sampler, sigma) {
  fields <- samplerFields(sampler)
  if (inherits(fields$modelHeld@resid.prior, "dbartsFixedPrior")) {
    fields$modelHeld@resid.prior@value <- sigma * sigma
  }
  invisible(NULL)
}

## Writes the sigma the flat C API was last handed into the model the sampler
## holds, as $setSigma does with its own. Every read and write of the model
## field calls it first, and the methods that copy, store or replace the model
## do too. The mark is cleared last, as takeFlatSets clears its own.
takeFlatSigma <- function(sampler, pointer) {
  sigma <- .Call(C_dbarts_bartcore_flatSigma, pointer)
  if (is.null(sigma)) {
    return(invisible(NULL))
  }
  recordFixedSigma(sampler, sigma)
  .Call(C_dbarts_bartcore_clearFlatSigma, pointer)
  invisible(NULL)
}

## The data the sampler holds with the pending values folded in, and kept so.
currentData <- function(sampler) {
  held <- heldData(sampler)
  if (is.null(held@pending)) {
    return(held)
  }
  held <- foldPending(held)
  putHeldData(sampler, held)
  held
}

## The data with the pending values in the frame and the slot empty.
foldPending <- function(data) {
  pending <- data@pending
  data <- putSlot(data, "pending", NULL)
  if (!is.null(pending$whole)) {
    data <- absorbPredictors(
      data,
      pending$whole,
      NULL,
      shapes = pending$shapes
    )
    frame <- data@model.frame
    kept <- attributes(frame)
    # the columns put aside go back where they were, a column added since
    # (the mask, the weights) after them
    order <- c(
      intersect(pending$order, names(frame)),
      setdiff(names(frame), pending$order)
    )
    frame <- unclass(frame)[order]
    attributes(frame) <- c(
      list(names = order),
      kept[setdiff(names(kept), "names")]
    )
    data <- putSlot(data, "model.frame", frame)
  }
  if (length(pending$columns) > 0L) {
    data <- absorbPredictors(
      data,
      NULL,
      as.integer(names(pending$columns)),
      recorded = pending$columns
    )
  }
  data
}

## Whether a setter of the engine's columns `columns` defers: each sits in a
## matrix-valued column of the frame, the matrix the matrix interface holds or
## a column of a matrix term.
columnsDefer <- function(data, columns) {
  layout <- data@layout
  switch(
    layout$kind,
    matrix = !inherits(
      .subset2(data@model.frame, layout$column),
      "sparseMatrix"
    ),
    container = all(layout$part[columns] > 0L),
    FALSE
  )
}

## Whether a whole new matrix defers: the frame holds the predictors as columns
## of their own, which it would split the matrix into.
wholeDefers <- function(data) {
  data@layout$kind %in% c("columns", "container")
}

## The data with `values`, one vector per engine column in `columns`, recorded
## after what is pending.
deferColumns <- function(data, columns, values) {
  pending <- if (is.null(data@pending)) list() else data@pending
  pending$columns <- recordColumns(pending$columns, columns, values)
  putSlot(data, "pending", pending)
}

## `recorded`, a list of vectors named by the engine's column, with those of
## `columns` replaced by `values`, one column after another.
recordColumns <- function(recorded, columns, values) {
  values <- matrix(values, ncol = length(columns))
  for (k in seq_along(columns)) {
    recorded[[as.character(columns[k])]] <- values[, k]
  }
  recorded
}

## The data with `values` written for the engine's columns `columns` of a frame
## with no sparse one.
writeColumns <- function(data, columns, values) {
  recorded <- recordColumns(list(), columns, values)
  absorbPredictors(data, NULL, columns, recorded = recorded)
}

## Whether the frame holds the predictors as columns or matrix terms, none of
## them sparse.
layoutIsDenseColumns <- function(layout) {
  identical(layout$kind, "columns") ||
    (identical(layout$kind, "container") && all(layout$rest$map > 0L))
}

## The pending whole matrix given the names and records of the predictors, as
## far as the setter's checks read them; NULL where the layout needs the frame.
pendingStandIn <- function(data) {
  whole <- data@pending$whole
  layout <- data@layout
  if (
    is.null(whole) ||
      !is.matrix(whole) ||
      !layoutIsDenseColumns(layout)
  ) {
    return(NULL)
  }
  # set only where they differ: the matrix is the one recorded, and a write to
  # it copies it, which the recorded matrix, carrying the names and record the
  # setter gave it, does not need
  columnNames <- if (identical(layout$kind, "columns")) {
    layout$dimnames
  } else {
    list(NULL, layout$rest$columnNames)
  }
  if (!identical(dimnames(whole), columnNames)) {
    dimnames(whole) <- columnNames
  }
  record <- attributes(withPredictorAttrs(list(), data))
  for (name in names(record)) {
    if (!identical(attr(whole, name, exact = TRUE), record[[name]])) {
      attr(whole, name) <- record[[name]]
    }
  }
  whole
}

## The data with the whole matrix `x` recorded and the frame's predictor columns
## put aside, whatever was pending before it gone.
deferWhole <- function(data, x) {
  if (!is.null(data@pending$whole)) {
    pending <- data@pending
    pending$whole <- x
    pending$columns <- NULL
    return(putSlot(data, "pending", pending))
  }
  layout <- data@layout
  frame <- data@model.frame
  held <- if (identical(layout$kind, "columns")) {
    layout$names
  } else {
    unique(layout$source[!is.na(layout$source)])
  }
  terms <- if (identical(layout$kind, "container")) {
    unique(layout$source[layout$part > 0L])
  } else {
    character()
  }
  shapes <- lapply(
    stats::setNames(terms, terms),
    function(name) attributes(frame[[name]])
  )
  pending <- list(
    whole = x,
    order = names(frame),
    shapes = shapes
  )
  for (name in held) {
    frame <- setFrameColumn(frame, name, NULL)
  }
  data <- putSlot(data, "model.frame", frame)
  data <- putSlot(data, "x.sparse", NULL)
  putSlot(data, "pending", pending)
}

## The data with a whole new matrix `x` of predictors in: recorded where the
## frame holds the predictors as columns of their own, written where it holds
## one matrix.
putWholePredictors <- function(data, x) {
  if (wholeDefers(data)) {
    deferWhole(data, x)
  } else {
    absorbPredictors(data, x, NULL)
  }
}

## The data with no value pending for the engine columns `columns`, which a
## write has just replaced.
dropPending <- function(data, columns) {
  pending <- data@pending
  if (is.null(pending)) {
    return(data)
  }
  pending$columns[as.character(columns)] <- NULL
  putSlot(
    data,
    "pending",
    if (length(pending$columns) > 0L || !is.null(pending$whole)) pending
  )
}

## A block-holding object made frame-holding: the model frame, the sparse
## columns and the layout beside it, what the predictors' builders recorded
## (`record`) where predictorAttr() reads it, and a stand-in for each of the
## predictors, response, weights and offset the frame holds. The slots the frame
## now holds are cleared.
holdModelFrame <- function(block, frame, sparse, record, layout) {
  out <- block
  out@model.frame <- frame
  out@x.sparse <- sparse
  layout$coding <- record[names(record) %not_in% c(standInAttrs, "varTypes")]
  out@layout <- layout
  standIn <- frameStandIn("x")
  for (name in names(record)[names(record) %in% standInAttrs]) {
    attr(standIn, name) <- record[[name]]
  }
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
  out@time <- NULL
  out@offset.category <- NULL
  out@bases <- NULL
  out@active <- NULL
  out
}
