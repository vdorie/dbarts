## Internal containers for predictor sets that stay columnar instead of
## materializing one cbound double matrix. Both flavors hold their dense
## columns as a per-column list (one element per predictor column, factors
## keeping their integer codes and everything else held as doubles), told
## apart by the "sparse" field:
##
## - the dense flavor (sparse = NULL): built for a data frame of ordinary
##   columns; the map is all positive, so column j reads dense[[map[j]]].
## - the mixed flavor (sparse = a dgCMatrix): built when a data frame holds
##   Matrix::sparseVector, dgCMatrix, or sparseFactor columns alongside
##   ordinary ones. The map carries positive k for dense column k and
##   negative -k for sparse column k.
##
## Either way the contiguous coded block the engine quantizes is assembled
## transiently - by the bridge inside create/setData calls, and by as.matrix
## for R-side consumers - so no dense block stays resident in the container.
## The model-matrix builders attach "varTypes"/"factor.levels"/
## "term.labels"/"drop" exactly as they do on matrices. A plain R list
## underneath, so serialization and sampler re-creation work unchanged.

isSparseDataFrameColumn <- function(column) {
  isS4(column) &&
    (methods::is(column, "sparseVector") ||
      methods::is(column, "sparseMatrix") ||
      methods::is(column, "sparseFactor"))
}

## None of sparseVector, dgCMatrix, or sparseFactor survive stats::model.frame
## (a bare S4 column raw-errors there). A data frame's are lifted out ahead of
## it (liftSparseFormulaColumns, below); a plain list or an environment has no
## rows to put a lifted column back by, so those of its columns that the
## formula names are refused.
refuseSparseFormulaColumns <- function(formula, data) {
  for (variableName in intersect(all.vars(formula), names(data))) {
    column <- data[[variableName]]
    if (isSparseDataFrameColumn(column)) {
      kind <- if (methods::is(column, "sparseVector")) {
        "sparseVector"
      } else {
        class(column)[1L]
      }
      stop(
        "sparse predictors must be specified through the x/y interface; '",
        variableName,
        "' is a ",
        kind
      )
    }
  }
}

## Pulls every sparse (Matrix::sparseVector, dgCMatrix, or sparseFactor)
## column out of a data frame BEFORE model.frame ever sees it - one of them
## would die there with a bare S4 type error. Scans ALL of 'data' by class,
## not just the names a formula happens to mention, since '.' must be able
## to reach a sparse column too; the caller expands '.' afterward against a
## placeholder frame built from this same split (dbartsData's formula
## branch, R/data.R). Returns the data with those columns removed
## (denseData, safe for model.frame) and the removed columns themselves, in
## their original left-to-right order, keyed by name (sparseColumns, later
## row-subset by subsetSparseColumn and re-attached to the assembled
## predictor matrix).
pullOutSparseFormulaColumns <- function(data) {
  isSparse <- vapply(data, isSparseDataFrameColumn, FALSE)
  if (!any(isSparse)) {
    return(list(denseData = data, sparseColumns = list()))
  }
  list(denseData = data[!isSparse], sparseColumns = as.list(data[isSparse]))
}

## Takes the sparse columns of a formula's 'data' out of the way of
## model.frame: the formula without them, the data without them, and the
## columns the formula used, by name, for the caller to put back in the
## predictor frame at the rows model.frame kept. NULL where there is none to
## lift; a list or an environment holding one that the formula names is
## refused.
liftSparseFormulaColumns <- function(formula, data) {
  if (!is.data.frame(data)) {
    refuseSparseFormulaColumns(formula, data)
    return(NULL)
  }
  pulledOut <- pullOutSparseFormulaColumns(data)
  if (length(pulledOut$sparseColumns) == 0L) {
    return(NULL)
  }
  denseData <- pulledOut$denseData
  sparseColumns <- pulledOut$sparseColumns
  usedSparseNames <- character(0)

  # '.' has to be able to reach a sparse name too, so it is expanded
  # by hand against a placeholder frame naming every column of the
  # ORIGINAL 'data' - dense ones densely, sparse ones as zero-length
  # stand-ins terms() never reads the values of, only the names -
  # before 'formula' is rewritten to name only its dense terms
  # explicitly
  placeholderFrame <- denseData[0L, , drop = FALSE]
  for (sparseName in names(sparseColumns)) {
    placeholderFrame[[sparseName]] <- numeric(0)
  }
  expandedTerms <- terms(formula, data = placeholderFrame)
  denseTermLabels <- character(0)
  expandedNames <- termNames(expandedTerms)
  for (i in seq_along(expandedNames)) {
    label <- attr(expandedTerms, "term.labels")[i]
    sparseHits <- intersect(
      all.vars(str2lang(label)),
      names(sparseColumns)
    )
    if (length(sparseHits) == 0L) {
      denseTermLabels <- c(denseTermLabels, label)
    } else if (expandedNames[i] %in% names(sparseColumns)) {
      usedSparseNames <- c(usedSparseNames, expandedNames[i])
    } else {
      stop(
        "sparse predictor '",
        sparseHits[1L],
        "' cannot appear inside '",
        label,
        "'; a sparse column must be its own term, not wrapped in ",
        "poly(), ns(), log(), offset(), or a ':'/'*' interaction"
      )
    }
  }
  # offset() terms never reach term.labels (they carry their own
  # "offset" attribute instead, a 1-based position over the response
  # plus predictors that "variables" also carries - but "variables"
  # is the UNEVALUATED call list(response, ...), so its own [[1]] is
  # the "list" symbol and a given position's element is at [[position
  # + 1]]). A sparse name inside one is checked separately, and a
  # dense one is carried into the rewritten formula's term list
  # explicitly - reformulate has no separate 'offset' argument, but
  # the deparsed offset(...) call is valid syntax as a term label
  # like any other
  offsetPositions <- attr(expandedTerms, "offset")
  if (!is.null(offsetPositions)) {
    variables <- attr(expandedTerms, "variables")
    for (position in offsetPositions) {
      offsetTerm <- variables[[position + 1L]]
      offsetHits <- intersect(
        all.vars(offsetTerm),
        names(sparseColumns)
      )
      if (length(offsetHits) > 0L) {
        stop(
          "sparse predictor '",
          offsetHits[1L],
          "' cannot appear inside 'offset()'; a sparse column must ",
          "be its own term"
        )
      }
      denseTermLabels <- c(denseTermLabels, deparse(offsetTerm))
    }
  }
  # reformulate refuses an empty term list before R 4.3
  formula <- if (length(denseTermLabels) > 0L) {
    stats::reformulate(
      denseTermLabels,
      response = formula[[2L]],
      intercept = attr(expandedTerms, "intercept"),
      env = environment(formula)
    )
  } else {
    # what current R builds for an empty list: y ~ 1, or y ~ -1
    stats::reformulate(
      if (isTRUE(attr(expandedTerms, "intercept") == 1L)) "1" else "-1",
      response = formula[[2L]],
      env = environment(formula)
    )
  }

  list(
    formula = formula,
    data = denseData,
    columns = sparseColumns[unique(usedSparseNames)]
  )
}

## What stands for lifted columns with a missing value in the model frame of
## 'n' rows, which 'subset' and an na.action of R's or this package's treat as
## any other predictor: NA in the rows where one is missing; an empty list where
## none is.
sparseMissingColumn <- function(columns, n) {
  rows <- unique(unlist(
    lapply(columns, sparseColumnMissingRows),
    use.names = FALSE
  ))
  if (length(rows) == 0L) {
    return(list())
  }
  list(dbartsSparseMissing = replace(as.double(seq_len(n)), rows, NA_real_))
}

## What a caller's own 'na.action' is shown for the sparse 'column': the numbers
## that its rows have in the data, 'rows', NA where it is missing.
sparseRowNumbers <- function(column, rows) {
  missing <- rows %in% sparseColumnMissingRows(column)
  replace(as.double(rows), missing, NA)
}

## The rows of 'given', the numbers a caller's own 'na.action' was shown for the
## sparse column 'name' (sparseRowNumbers), that the rows it returned are in
## 'returned', what it made of them: a number is that of its row, wherever the
## function put it, and a missing value that of the row 'told' says, by its name
## or its place, or else of any row the column is missing in, unless the column
## is a matrix, whose other values differ. 'told' has an NA for a row that
## nothing says.
##
## Refused are a value that is no number given; fewer missing values than the
## rows 'told' had, as one filled in can be the number of another row; and a
## number that came back more often than it was given, unless it is in copies of
## one row: 'alike' says whether the rows at the places it is given hold the same
## in every column. So are a number in a row that holds what the row 'told' did in
## every other column, and not what the row of that number did, and a row that
## nothing tells, where one may have been filled in, that does not hold what the
## row of its number did: 'agrees' says which rows do.
sparseRowsReturned <- function(
  name,
  given,
  returned,
  told,
  isMatrix,
  alike,
  agrees
) {
  missing <- is.na(returned)
  from <- match(as.vector(returned), given)
  times <- function(v) tabulate(match(v, given), length(given))
  wasMissing <- !is.na(told) & is.na(given[told])
  if (
    length(from) != length(told) ||
      anyNA(from) ||
      sum(missing) < sum(wasMissing)
  ) {
    refuseChangedSparse(name)
  }
  if (any(times(returned[!missing]) > times(given[!is.na(given)]))) {
    first <- replace(match(from, from), missing, which(missing))
    if (!anyNA(told) || !alike(first)) {
      refuseChangedSparse(name)
    }
    # it may have been filled in, in a row like the one of that number
    if (all(is.na(told)) && sum(missing) < sum(is.na(given))) {
      knownRows(NA)
    }
  }
  moved <- !missing & !is.na(told) & from != told
  if (any(moved) && any(moved & agrees(told, name) & !agrees(from, name))) {
    refuseChangedSparse(name)
  }
  mayBeFilled <- if (all(is.na(told))) {
    sum(missing) < sum(is.na(given))
  } else {
    anyNA(given)
  }
  if (mayBeFilled) {
    unlike <- is.na(told) & !agrees(replace(from, missing, NA))
    if (any(unlike)) {
      knownRows(NA)
    }
  }
  if (isMatrix && any(missing & !wasMissing)) {
    knownRows(NA)
  }
  ifelse(missing & wasMissing, told, from)
}

## Stops for a caller's 'na.action' that changed values of the sparse predictor
## 'name'.
refuseChangedSparse <- function(name) {
  stop(
    "'na.action' changed values of '",
    name,
    "', which is sparse; fill in the values before the call",
    call. = FALSE
  )
}

## The 1-based rows a pulled-out sparse column holds a missing value at, read
## from its stored entries (never densified): NA in a sparseFactor's values, in
## a sparseVector's x (a pattern vector has none), or in the stored entries of
## any column of a dgCMatrix.
sparseColumnMissingRows <- function(column) {
  if (methods::is(column, "sparseFactor")) {
    return(column@i[is.na(column@values)])
  }
  if (methods::is(column, "sparseVector")) {
    if (!methods::.hasSlot(column, "x")) {
      return(integer(0L))
    }
    return(as.integer(column@i[is.na(sparseValues(column))]))
  }
  if (methods::.hasSlot(column, "x")) {
    return(unique(column@i[is.na(sparseValues(column))] + 1L))
  }
  integer(0L)
}

## Row-subsets one sparseFactor column by 1-based positions 'pos' into its
## CURRENT rows (repeats allowed; the '[' method's worker), re-deriving
## i/values/length for the subsetted object rather than materializing a
## dense intermediate.
subsetSparseFactorRows <- function(column, pos) {
  matchIndex <- match(pos, column@i)
  # an NA position (a missing or out-of-range index) is a stored NA entry,
  # not an unstored row
  keep <- which(!is.na(matchIndex) | is.na(pos))
  newValidated(
    "sparseFactor",
    i = as.integer(keep),
    values = as.integer(column@values[matchIndex[keep]]),
    levels = column@levels,
    reference = column@reference,
    length = length(pos)
  )
}

## Row-subsets any pulled-out sparse column by the SAME 'pos' (1-based
## positions into the column's current rows) - dispatched once here so a
## caller does not need to know which of the three kinds a given column is.
subsetSparseColumn <- function(column, pos) {
  if (methods::is(column, "sparseFactor")) {
    return(subsetSparseFactorRows(column, pos))
  }
  # not every version of the Matrix package takes an NA position; the row it
  # pads has no response and is dropped, whatever it holds here
  pos <- replace(pos, is.na(pos), 1L)
  if (methods::is(column, "sparseMatrix")) {
    column[pos, , drop = FALSE]
  } else {
    column[pos]
  }
}

## The 0-based row indices and values of each predictor column a sparse
## data-frame column contributes - a sparseVector or sparseFactor
## contributes one, a dgCMatrix its columns. Missing entries are stored
## NaNs, the Matrix convention. Per contributed column the result also
## carries "reference" and "K": for a sparseFactor the 0-based level-order
## code of the implicit level and the level count, and NA/0 for an ordinal
## sparse column (whose implicit rows are numeric zero).
sparseColumnSlices <- function(column, name, numObservations) {
  if (methods::is(column, "sparseFactor")) {
    if (length(column) != numObservations) {
      stop(
        "sparse column '",
        name,
        "' must have length equal to the ",
        "number of observations"
      )
    }
    # the engine reads 0-based rows and level codes, while the slots count
    # from 1; subtract one from each here, where they reach the engine.
    # The reference level's own level-order code is the implicit rows' code.
    # A stored NA arrives as a NaN code, the engine's missing value; a vector
    # with no levels has no reference (NA) and K = 0.
    return(list(
      i = list(as.integer(column@i) - 1L),
      x = list(as.double(column@values) - 1),
      names = name,
      reference = match(column@reference, column@levels) - 1L,
      K = length(column@levels)
    ))
  }
  if (methods::is(column, "sparseVector")) {
    if (length(column) != numObservations) {
      stop(
        "sparse column '",
        name,
        "' must have length equal to the ",
        "number of observations"
      )
    }
    values <- if (methods::.hasSlot(column, "x")) {
      as.double(sparseValues(column))
    } else {
      rep_len(1.0, length(column@i))
    }
    return(list(
      i = list(as.integer(column@i) - 1L),
      x = list(values),
      names = name,
      reference = NA_integer_,
      K = 0L
    ))
  }
  if (!inherits(column, "dgCMatrix")) {
    stop("sparse matrix column '", name, "' must be a Matrix::dgCMatrix")
  }
  if (nrow(column) != numObservations) {
    stop(
      "sparse column '",
      name,
      "' must have rows equal to the number ",
      "of observations"
    )
  }
  columnNnz <- diff(column@p)
  i <- vector("list", ncol(column))
  values <- vector("list", ncol(column))
  for (k in seq_len(ncol(column))) {
    range <- seq.int(column@p[k] + 1L, length.out = columnNnz[k])
    i[[k]] <- column@i[range]
    values[[k]] <- sparseValues(column)[range]
  }
  columnNames <- paste(
    name,
    if (!is.null(colnames(column))) colnames(column) else seq_len(ncol(column)),
    sep = "."
  )
  list(
    i = i,
    x = values,
    names = columnNames,
    reference = rep(NA_integer_, ncol(column)),
    K = rep(0L, ncol(column))
  )
}

## Assemble expanded per-input-column blocks - dense numeric matrices or
## sparseColumnSlices results, flagged by columnIsSparse - into the mixed
## container, preserving the input order. blockNames supplies the overall
## column names per block.
assembleMixedMatrix <- function(
  columns,
  columnIsSparse,
  blockNames,
  numObservations
) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("sparse predictor columns require the Matrix package")
  }

  widths <- integer(length(columns))
  for (j in seq_along(columns)) {
    widths[j] <- if (columnIsSparse[j]) {
      length(columns[[j]]$i)
    } else if (is.matrix(columns[[j]])) {
      ncol(columns[[j]])
    } else {
      1L
    }
  }

  map <- integer(sum(widths))
  numDense <- 0L
  numSparse <- 0L
  offset <- 0L
  for (j in seq_along(columns)) {
    if (widths[j] == 0L) {
      next
    }
    map[offset + seq_len(widths[j])] <- if (columnIsSparse[j]) {
      -(numSparse + seq_len(widths[j]))
    } else {
      numDense + seq_len(widths[j])
    }
    if (columnIsSparse[j]) {
      numSparse <- numSparse + widths[j]
    } else {
      numDense <- numDense + widths[j]
    }
    offset <- offset + widths[j]
  }

  # the dense columns as a per-column list (matrices spliced per column,
  # factors and vectors kept whole), aligned with the map's positive values
  dense <- if (numDense > 0L) {
    denseList <- vector("list", numDense)
    denseOffset <- 0L
    for (j in seq_along(columns)) {
      if (columnIsSparse[j] || widths[j] == 0L) {
        next
      }
      block <- columns[[j]]
      if (is.matrix(block)) {
        for (k in seq_len(ncol(block))) {
          denseList[[denseOffset + k]] <- block[, k]
        }
      } else {
        denseList[[denseOffset + 1L]] <- block
      }
      denseOffset <- denseOffset + widths[j]
    }
    denseList
  } else {
    NULL
  }

  rowIndices <- unlist(lapply(columns[columnIsSparse], `[[`, "i"))
  if (is.null(rowIndices)) {
    rowIndices <- integer(0)
  }
  values <- unlist(lapply(columns[columnIsSparse], `[[`, "x"))
  if (is.null(values)) {
    values <- double(0)
  }
  entryCounts <- unlist(lapply(columns[columnIsSparse], function(slices) {
    lengths(slices$i)
  }))
  pointers <- c(0L, cumsum(as.integer(entryCounts)))
  sparse <- methods::new(
    "dgCMatrix",
    i = as.integer(rowIndices),
    p = as.integer(pointers),
    x = as.double(values),
    Dim = c(as.integer(numObservations), numSparse)
  )

  # per sparse column (aligned with the assembled dgCMatrix columns), the
  # reference level's 0-based code and the level count K; both carry the
  # ordinal sparse columns' NA/0, and the bridge reads them only for the
  # CSC-backed columns the varTypes flag categorical
  sparseReference <- unlist(lapply(columns[columnIsSparse], `[[`, "reference"))
  if (is.null(sparseReference)) {
    sparseReference <- integer(0)
  }
  sparseCategoryCount <- unlist(lapply(columns[columnIsSparse], `[[`, "K"))
  if (is.null(sparseCategoryCount)) {
    sparseCategoryCount <- integer(0)
  }

  result <- list(
    dense = dense,
    sparse = sparse,
    map = map,
    sparseReference = as.integer(sparseReference),
    sparseCategoryCount = as.integer(sparseCategoryCount),
    numObservations = as.integer(numObservations),
    columnNames = unlist(blockNames)
  )
  class(result) <- "dbartsMixedMatrix"
  result
}

## Wrap a bare Matrix::dgCMatrix 'test' set as an all-sparse mixed container,
## so it takes exactly the resident path a mixed-container test set's sparse
## columns already do (validateXTest's xTestIsSparseContainer branch, the
## bridge's parseTestContainer) instead of densifying. All columns map
## negative (CSC-sourced); a bare numeric sparse matrix carries no factor
## levels, so it is all-ordinal by construction - validateXTest refuses it
## against a categorical training design before this runs. Column names come
## from x.test itself (NULL when unnamed, matching a plain matrix's
## colnames()), not synthesized, so the unnamed-test position-matching
## warning still fires when appropriate.
wrapSparseTestMatrix <- function(x.test) {
  p <- ncol(x.test)
  result <- list(
    dense = NULL,
    sparse = x.test,
    map = -seq_len(p),
    sparseReference = rep(NA_integer_, p),
    sparseCategoryCount = rep(0L, p),
    numObservations = as.integer(nrow(x.test)),
    columnNames = colnames(x.test)
  )
  class(result) <- "dbartsMixedMatrix"
  result
}

## Assemble per-input-column blocks - factors, double vectors, or double
## matrices (spliced per column) - into the dense columnar flavor.
assembleDenseColumnMatrix <- function(columns, blockNames, numObservations) {
  widths <- vapply(
    columns,
    function(block) if (is.matrix(block)) ncol(block) else 1L,
    0L
  )
  dense <- vector("list", sum(widths))
  offset <- 0L
  for (j in seq_along(columns)) {
    block <- columns[[j]]
    if (is.matrix(block)) {
      for (k in seq_len(ncol(block))) {
        dense[[offset + k]] <- block[, k]
      }
    } else {
      dense[[offset + 1L]] <- block
    }
    offset <- offset + widths[j]
  }
  result <- list(
    dense = dense,
    sparse = NULL,
    map = seq_along(dense),
    numObservations = as.integer(numObservations),
    columnNames = unlist(blockNames)
  )
  class(result) <- "dbartsMixedMatrix"
  result
}

dim.dbartsMixedMatrix <- function(x) {
  n <- if (!is.null(x$numObservations)) {
    x$numObservations
  } else {
    nrow(x$sparse)
  }
  c(n, length(x$map))
}

dimnames.dbartsMixedMatrix <- function(x) {
  if (is.null(x$columnNames)) NULL else list(NULL, x$columnNames)
}

## Row subsetting keeps the container (and its builder attributes); any
## column selection densifies, with matrix drop semantics.
`[.dbartsMixedMatrix` <- function(x, i, j, drop = TRUE) {
  if (!missing(j)) {
    return(as.matrix(x)[if (missing(i)) TRUE else i, j, drop = drop])
  }
  if (missing(i)) {
    return(x)
  }
  result <- x
  if (is.list(result$dense)) {
    result$dense <- lapply(result$dense, function(column) column[i])
  }
  if (!is.null(result$sparse)) {
    result$sparse <- result$sparse[i, , drop = FALSE]
  }
  result$numObservations <- if (!is.null(result$sparse)) {
    nrow(result$sparse)
  } else {
    length(result$dense[[1L]])
  }
  result
}

as.matrix.dbartsMixedMatrix <- function(x, ...) {
  result <- matrix(0, nrow(x), ncol(x), dimnames = dimnames(x))
  denseColumns <- x$map > 0L
  # every dense column is vector-backed (a factor materializing as its
  # zero-based codes); the map's positive value indexes the dense list
  if (any(denseColumns)) {
    for (j in which(denseColumns)) {
      column <- x$dense[[x$map[j]]]
      result[, j] <- if (is.factor(column)) {
        as.double(as.integer(column) - 1L)
      } else {
        column
      }
    }
  }
  # a sparse column's implicit rows are numeric zero, except a
  # sparse-categorical column's, whose implicit rows are the reference
  # code - possibly itself zero, so the fill has to happen before the
  # explicit entries scatter over it, not after (an explicit entry can
  # legitimately be code 0 too)
  if (any(!denseColumns)) {
    p <- x$sparse@p
    rowIndex <- x$sparse@i
    values <- sparseValues(x$sparse)
    for (j in which(!denseColumns)) {
      k <- -x$map[j]
      implicitValue <- if (!is.na(x$sparseReference[k])) {
        x$sparseReference[k]
      } else {
        0
      }
      result[, j] <- implicitValue
      entries <- seq.int(p[k] + 1L, length.out = p[k + 1L] - p[k])
      if (length(entries) > 0L) {
        result[rowIndex[entries] + 1L, j] <- values[entries]
      }
    }
  }
  result
}

## The predictors as a data frame, the form predict() and setTestPredictor
## take as new data: numeric columns stay numeric and a factor column is a
## factor over its declared levels, whether or not every level occurs in the
## rows. A sparse column is read through as.matrix, one dense copy of the
## whole container, and takes its levels from the container's "factor.levels"
## where it has them. Row names are a data frame's default; the container
## has none.
as.data.frame.dbartsMixedMatrix <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  numColumns <- ncol(x)
  declaredLevels <- attr(x, "factor.levels", exact = TRUE)
  codes <- if (any(x$map < 0L)) as.matrix(x) else NULL
  columns <- vector("list", numColumns)
  for (j in seq_len(numColumns)) {
    column <- if (x$map[j] > 0L) x$dense[[x$map[j]]] else codes[, j]
    levelsOfColumn <- if (j <= length(declaredLevels)) declaredLevels[[j]]
    if (!is.null(levelsOfColumn) && !is.factor(column)) {
      column <- factor(levelsOfColumn[column + 1L], levels = levelsOfColumn)
    }
    columns[[j]] <- column
  }
  names(columns) <- if (is.null(x$columnNames)) {
    paste0("V", seq_len(numColumns))
  } else {
    x$columnNames
  }
  attr(columns, "row.names") <- if (is.null(row.names)) {
    .set_row_names(nrow(x))
  } else {
    row.names
  }
  class(columns) <- "data.frame"
  columns
}

## The k-th column of a column-major replacement block of numColumns columns
## over numObservations rows. A single-column call hands back the supplied
## vector itself, so the reference install below stays a pointer swap.
predictorColumnSlice <- function(values, k, numColumns, numObservations) {
  if (numColumns == 1L) {
    values
  } else {
    values[seq.int(
      (k - 1L) * numObservations + 1L,
      length.out = numObservations
    )]
  }
}

## The entries dgCMatrix column `rank` (1-based) stores, paired with the value
## its unstored rows read.
sparseBlockColumn <- function(sparse, rank, implicit) {
  entries <- seq.int(
    sparse@p[rank] + 1L,
    length.out = sparse@p[rank + 1L] - sparse@p[rank]
  )
  list(
    implicit = implicit,
    i = sparse@i[entries],
    x = sparseValues(sparse)[entries]
  )
}

## Column k (1-based) of a replacement block, described by its storage: a
## sparse-stored column as list(implicit, i = 0-based rows, x = values), any
## other as a plain double vector. Reading the block one column at a time is
## what keeps a sparse-valued replacement off the O(n x p) densification its
## caller would otherwise have to perform.
predictorSourceColumn <- function(values, k, numColumns, numObservations) {
  if (inherits(values, "dbartsMixedMatrix")) {
    source <- values$map[k]
    if (source > 0L) {
      column <- values$dense[[source]]
      return(
        if (is.factor(column)) {
          as.double(as.integer(column) - 1L)
        } else {
          as.double(column)
        }
      )
    }
    rank <- -source
    return(sparseBlockColumn(
      values$sparse,
      rank,
      if (!is.na(values$sparseReference[rank])) {
        values$sparseReference[rank]
      } else {
        0
      }
    ))
  }
  if (inherits(values, "dgCMatrix")) {
    return(sparseBlockColumn(values, k, 0))
  }
  as.double(predictorColumnSlice(values, k, numColumns, numObservations))
}

## The dense double vector a source column describes.
materializeSourceColumn <- function(column, numObservations) {
  if (!is.list(column)) {
    return(column)
  }
  result <- rep(as.double(column$implicit), numObservations)
  result[column$i + 1L] <- column$x
  result
}

## The 0-based rows and values a source column contributes to a dgCMatrix
## column whose unstored rows read `implicit`: an entry is stored iff it is NA
## or differs from that value, the pattern rule the engine applies
## (mutateCscColumnFromCsc and mutateCscColumnFromDense,
## src/bartcore/data.hpp). A sparse-stored column
## that already reads the same implicit contributes its own entries, but must
## still be canonicalized - Matrix keeps explicit entries this rule drops, and
## leaving them would diverge the container's pattern from the store's.
sparseEntriesForColumn <- function(column, implicit, numObservations) {
  if (is.list(column) && isTRUE(column$implicit == implicit)) {
    stored <- is.na(column$x) | column$x != implicit
    return(list(
      i = as.integer(column$i[stored]),
      x = as.double(column$x[stored])
    ))
  }
  values <- materializeSourceColumn(column, numObservations)
  stored <- is.na(values) | values != implicit
  list(i = as.integer(which(stored) - 1L), x = as.double(values[stored]))
}

## Replace one column of a dgCMatrix in place by DIRECT SLOT SURGERY on
## @i/@p/@x: splice the column's entries out and the replacement's in, shifting
## the pointers of every column after it. Matrix's `[<-` is disqualified here -
## it runs drop0 MATRIX-WIDE, so writing one column strips the explicit zeros
## every OTHER column holds, and a categorical column whose reference level is
## not levels[1] stores code 0 explicitly. rank is the 1-based column index
## within the sparse block; implicit is the value the column's unstored rows
## read (numeric zero for an ordinal column, the reference level's code for a
## categorical one), so the stored entries are the cells that differ from it,
## missing values included - the engine's own pattern rule
## (mutateCscColumnFromCsc and mutateCscColumnFromDense,
## src/bartcore/data.hpp), mirrored.
replaceSparseColumn <- function(sparse, rank, implicit, values) {
  entries <- sparseEntriesForColumn(values, implicit, nrow(sparse))
  newRows <- entries$i
  newValues <- entries$x

  numEntries <- length(sparse@i)
  start <- sparse@p[rank]
  end <- sparse@p[rank + 1L]
  prefix <- seq_len(start)
  suffix <- if (end < numEntries) seq.int(end + 1L, numEntries) else integer(0)

  sparse@i <- c(sparse@i[prefix], newRows, sparse@i[suffix])
  sparseValues(sparse) <- c(
    sparseValues(sparse)[prefix],
    newValues,
    sparseValues(sparse)[suffix]
  )
  shifted <- seq.int(rank + 1L, length(sparse@p))
  sparse@p[shifted] <-
    sparse@p[shifted] + (length(newRows) - (end - start))
  # any cached factorization describes the pre-change values
  sparse@factors <- list()
  sparse
}

## Replace SEVERAL columns of a dgCMatrix in ONE pass over @i/@p/@x, the plural
## form of replaceSparseColumn: splicing them one at a time would rebuild the
## whole entry vector per column, so a whole-matrix replacement would cost
## O(p * nnz) rather than O(nnz). ranks are the 1-based column indices within
## the sparse block, implicits the value each one's unstored rows read, and
## values a list of replacement vectors parallel to ranks. Matrix's `[<-` is
## disqualified here for the same matrix-wide drop0 reason the singular form
## records.
replaceSparseColumns <- function(sparse, ranks, implicits, values) {
  numColumns <- length(sparse@p) - 1L
  numObservations <- nrow(sparse)
  entryRows <- vector("list", numColumns)
  entryValues <- vector("list", numColumns)
  counts <- integer(numColumns)
  for (k in seq_len(numColumns)) {
    index <- match(k, ranks)
    if (is.na(index)) {
      # untouched: carry the column's stored entries across verbatim
      start <- sparse@p[k]
      end <- sparse@p[k + 1L]
      keep <- if (end > start) seq.int(start + 1L, end) else integer(0)
      entryRows[[k]] <- sparse@i[keep]
      entryValues[[k]] <- sparseValues(sparse)[keep]
    } else {
      entries <- sparseEntriesForColumn(
        values[[index]],
        implicits[index],
        numObservations
      )
      entryRows[[k]] <- entries$i
      entryValues[[k]] <- entries$x
    }
    counts[k] <- length(entryRows[[k]])
  }
  sparse@i <- as.integer(unlist(entryRows, use.names = FALSE))
  sparseValues(sparse) <- as.double(unlist(entryValues, use.names = FALSE))
  sparse@p <- as.integer(c(0L, cumsum(counts)))
  # any cached factorization describes the pre-change values
  sparse@factors <- list()
  sparse
}

## Sparse column `rank` (1-based) of a container re-coded by label from the
## level table `given` onto `table`, with the labels its rows hold that `table`
## lacks. The stored codes, the reference code and the level count lift
## together and the stored pattern is left alone, re-coding being one to one on
## levels. A stored number that is no code of `given` becomes -1, which the
## bridge refuses, and a reference that no row takes, which is no level of the
## data, may become any code.
recodeSparseColumn <- function(x, rank, given, table) {
  pointers <- x$sparse@p
  entries <- seq.int(
    pointers[rank] + 1L,
    length.out = pointers[rank + 1L] - pointers[rank]
  )
  stored <- sparseValues(x$sparse)[entries]
  recoded <- match(given, table) - 1L
  place <- match(stored + 1, seq_along(given))
  reference <- x$sparseReference[rank] + 1L
  taken <- unique(place[!is.na(place)])
  if (length(entries) < nrow(x$sparse)) {
    taken <- c(taken, reference)
  }
  codes <- recoded[place]
  codes[is.na(place) & !is.na(stored)] <- -1L
  # slot surgery, never Matrix's `[<-`: its drop0 is matrix-wide and would
  # strip the explicit zeros the container's other columns hold
  sparseValues(x$sparse)[entries] <- as.double(codes)
  reference <- recoded[reference]
  x$sparseReference[rank] <- if (is.na(reference)) 0L else reference
  x$sparseCategoryCount[rank] <- length(table)
  list(x = x, unknown = given[taken[is.na(recoded[taken])]])
}

## Install a block of predictor columns into a sampler's stored source BY
## REFERENCE - keeps the predictors current under mutation without adding an
## R-side copy on top of R's own copy-on-write. rows = NULL replaces columns
## whole; rows given merges only the addressed rows. Per-observation mutation of
## a CSC-backed column is refused upstream, so the partial-row merge below only
## ever addresses dense-backed columns.
installPredictorColumns <- function(x, rows, columns, values) {
  if (is.matrix(x)) {
    if (is.null(rows)) {
      x[, columns] <- values
    } else {
      x[rows, columns] <- values
    }
    return(x)
  }
  # a pure dgCMatrix design (the sparse-column in-place mutation extension):
  # every column is CSC-backed and ordinal, so
  # the implicit rows read numeric zero
  if (inherits(x, "dgCMatrix")) {
    numObservations <- nrow(x)
    if (length(columns) == 1L) {
      return(replaceSparseColumn(
        x,
        columns,
        0,
        predictorSourceColumn(values, 1L, 1L, numObservations)
      ))
    }
    columnValues <- lapply(
      seq_along(columns),
      function(k) {
        predictorSourceColumn(values, k, length(columns), numObservations)
      }
    )
    return(replaceSparseColumns(
      x,
      columns,
      rep(0, length(columns)),
      columnValues
    ))
  }
  numObservations <- x$numObservations
  if (is.null(rows)) {
    sparseRanks <- integer(0)
    sparseImplicits <- numeric(0)
    sparseValues <- list()
    for (k in seq_along(columns)) {
      column <-
        predictorSourceColumn(values, k, length(columns), numObservations)
      source <- x$map[columns[k]]
      if (source > 0L) {
        x$dense[[source]] <- materializeSourceColumn(column, numObservations)
      } else {
        rank <- -source
        sparseRanks <- c(sparseRanks, rank)
        sparseImplicits <- c(
          sparseImplicits,
          if (!is.na(x$sparseReference[rank])) x$sparseReference[rank] else 0
        )
        sparseValues[[length(sparseValues) + 1L]] <- column
      }
    }
    if (length(sparseRanks) == 1L) {
      x$sparse <- replaceSparseColumn(
        x$sparse,
        sparseRanks,
        sparseImplicits,
        sparseValues[[1L]]
      )
    } else if (length(sparseRanks) > 1L) {
      x$sparse <- replaceSparseColumns(
        x$sparse,
        sparseRanks,
        sparseImplicits,
        sparseValues
      )
    }
    return(x)
  }
  values <- matrix(as.double(values), ncol = length(columns))
  for (k in seq_along(columns)) {
    sourceIndex <- x$map[columns[k]]
    column <- x$dense[[sourceIndex]]
    if (is.factor(column)) {
      column <- as.double(as.integer(column) - 1L)
    }
    column[rows] <- values[, k]
    x$dense[[sourceIndex]] <- column
  }
  x
}
