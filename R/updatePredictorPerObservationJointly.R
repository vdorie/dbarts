# Joint per-observation update of a single shared column across several
# samplers. Following dbartsSampler convention, a NULL updateState pulls from
# the sampler's control; if it's a logical scalar, that value is used.
updatePredictorPerObservationJointly <- function(
  samplers,
  x,
  column,
  updateState = NULL
) {
  updateState <- checkUpdateState(updateState)
  if (inherits(samplers, "dbartsSampler")) {
    samplers <- list(samplers)
  }
  if (!is.list(samplers) || length(samplers) == 0L) {
    stop(
      "'samplers' must be a dbartsSampler or non-empty list of dbartsSampler ",
      "objects"
    )
  }
  for (sampler in samplers) {
    if (!inherits(sampler, "dbartsSampler")) {
      stop(
        "'samplers' must be a dbartsSampler or list of dbartsSampler objects"
      )
    }
  }

  if (missing(column)) {
    stop("joint updates require a single 'column' to be specified")
  }
  if (length(column) != 1L) {
    stop("joint updates can only be applied to a single column")
  }

  # resolve the (single, shared) column to a per-sampler index by NAME, since
  # the same variable can sit at different positions in each sampler's design
  # matrix
  if (is.character(column)) {
    columnName <- column
  } else {
    columnNames <- colnames(dataPredictors(samplers[[1L]]$data))
    if (is.null(columnNames)) {
      stop(
        "column names not specified at initialization, so a numeric column ",
        "cannot be matched across samplers"
      )
    }
    column <- coerceOrError(column, "integer")
    if (is.na(column) || column < 1L || column > length(columnNames)) {
      stop("column is out of range")
    }
    columnName <- columnNames[column]
  }

  columnIndices <- integer(length(samplers))
  for (i in seq_along(samplers)) {
    columnNames <- colnames(dataPredictors(samplers[[i]]$data))
    if (is.null(columnNames)) {
      stop(
        "column names not specified at initialization, so cannot be replaced ",
        "by name"
      )
    }
    columnIndex <- match(columnName, columnNames)
    if (is.na(columnIndex)) {
      stop(sprintf(
        "column name '%s' not found in names of X for sampler %d",
        columnName,
        i
      ))
    }
    columnIndices[i] <- columnIndex
  }

  x <- as.double(codeJointColumnUpdate(samplers, x, columnIndices, columnName))
  for (i in seq_along(samplers)) {
    refusePeriodUpdate(
      samplers[[i]]$model,
      dataPredictors(samplers[[i]]$data),
      x,
      columnIndices[i],
      "updatePredictorPerObservationJointly(): "
    )
  }

  before <- lapply(samplers, followedAt)
  for (i in seq_along(samplers)) {
    refuseLostColumn(samplers[[i]], before[[i]], x, columnIndices[i])
  }
  ptrs <- lapply(samplers, function(sampler) sampler$getPointer())
  columnData <- lapply(samplers, function(sampler) namesOnlyData(sampler$data))
  new <- lapply(seq_along(samplers), function(i) {
    held <- samplers[[i]]$dataHeld
    new <- newPredictors(
      samplers[[i]],
      held,
      computedReads(held, columnIndices[i])
    )
    new$old <- waitingColumn(held, columnIndices[i])
    new
  })
  holdInterrupts({
    installed <- .Call(
      C_dbarts_bartcore_updatePredictorPerObservationJointly,
      ptrs,
      columnData,
      x,
      as.integer(columnIndices)
    )

    # the engine keeps no predictor matrix, so maintain each sampler's predictors
    # R-side for the observations the shared scan installed; install by
    # reference - each sampler merges its own slice of the shared installed
    # mask into its old column
    for (i in seq_along(samplers)) {
      if (!identical(new[[i]]$old[installed], x[installed])) {
        new[[i]]$data <- absorbPredictors(
          new[[i]]$data,
          installPredictorColumns(
            dataPredictors(samplers[[i]]$data),
            installed,
            columnIndices[i],
            x[installed]
          ),
          columnIndices[i]
        )
        putNewPredictors(samplers[[i]], new[[i]])
      }
      recordMissingSeen(samplers[[i]], ptrs[[i]])
    }
    for (sampler in samplers) {
      if (resolveUpdateState(updateState, sampler$control)) {
        sampler$storeState()
      }
    }
  })
  for (i in seq_along(samplers)) {
    followAtRows(samplers[[i]], before[[i]])
  }

  installed
}
