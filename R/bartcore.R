# The bartcore engine behind dbartsSampler. The dbartsSampler methods
# delegate to the bartcoreSamplerRun and bartcoreSamplerSet* functions below;
# the C side copies what the setters hand it and holds, in the external
# pointer's protection slot, the sparse vectors a CSC build points into.
#
# Not supported (methods error): weights with binary responses (weighted
# probit has no coherent latent-variable form), and setControl changes to
# anything fixed at creation (chain/tree counts, generators, and the cut
# grid).
#
# keepTrees/getTrees/predict use test-pinned formats. State serialization
# (storeState/setState, or runs with updateState) produces an engine-specific
# opaque object; restoring it into a sampler over the same data - including
# the transparent re-creation getPointer performs after save/load - continues
# the chains bitwise identically.

# A public dbartsSampler created through the forests = spec branch carries
# its forests' amplitude bases on the data's bases, mirroring the weights; this
# is the R-level capability probe, cheaper than
# a round trip through the bridge's own. It is a
# CAPABILITY test - "carries amplitudes" - and deliberately not a forest count:
# a K-forest multinomial carries several forests and no amplitudes at all, so a
# numForests probe would misfire on it, as the bridge and the flat C entry each
# record independently.
samplerCarriesAmplitudes <- function(sampler) {
  !is.null(dataBases(heldData(sampler)))
}

# Capability-specific wording for a mutation the bridge refuses through a guard
# shared with every multi-forest model (refuseMultiForestMutation and its
# siblings in R_interface_bartcore.cpp also cover the multinomial creation
# route, so their own message cannot name the amplitudes by itself). Raised
# R-side, before the .Call, so an amplitude-carrying sampler never reaches the
# bridge's generic "multi-forest" phrasing. The message names the CAPABILITY
# rather than the argument that declared it: a forest() formula term reaches
# the same samplers without a forests = declaration.
refuseAmplitudeMutation <- function(sampler, what, ...) {
  if (samplerCarriesAmplitudes(sampler)) {
    stop(
      what,
      " does not support a sampler that carries forest amplitudes: ",
      ...
    )
  }
}

# The multinomial capability probe on a SAMPLER, the counts analog of
# samplerCarriesAmplitudes: a K-forest softmax sampler is exactly the one whose
# data object carries the n x K count response under a family other than
# logistic, whose two columns are a binomial's (samplerHoldsTrials).
# A CAPABILITY test, deliberately not a forest count, for the reason the
# amplitude probe is one - the two multi-forest models are indistinguishable by
# numForests. The read goes through the migration guard, so a sampler restored
# from a fit saved before the slot existed answers FALSE rather than raising.
samplerCarriesCounts <- function(sampler) {
  !is.null(dataCounts(heldData(sampler))) &&
    !identical(samplerFields(sampler)$modelHeld@family, "logistic")
}

# A binomial sampler: a logistic one whose data object carries the n x 2
# successes and failures, the trials their row sums.
samplerHoldsTrials <- function(sampler) {
  !is.null(dataCounts(heldData(sampler))) &&
    identical(samplerFields(sampler)$modelHeld@family, "logistic")
}

# Capability-specific wording for a channel the K-forest softmax gives no
# meaning to. Raised R-side, before the .Call, so a multinomial sampler never
# reaches the bridge's generic multi-forest phrasing, and so the R-canonical
# message can name the R5 method that DOES serve the caller. The message names
# the CAPABILITY, never a C entry point: those are not callable from R.
refuseCountsMutation <- function(sampler, what, ...) {
  if (samplerCarriesCounts(sampler)) {
    stop(what, " is not available on a multinomial sampler: ", ...)
  }
}

# The inverse probe: a channel only the K-forest softmax has, named on a
# sampler that carries no count response for it to write.
requireCountsCapability <- function(sampler, what) {
  if (!samplerCarriesCounts(sampler)) {
    stop(
      what,
      " is not available on a sampler that carries no count response: only a ",
      "multinomial (softmax) sampler has one"
    )
  }
}

# The three multinomial response channels, R5-side. Each mirrors its argument
# into the data object as setWeights mirrors weights: those slots are what
# CREATION reads, so getPointer's re-creation branch, setState's, and a
# save/load round trip all carry the current value with no reapply step of
# their own. Validation is R-side (safe over fast) and total before the .Call,
# which itself refuses before it installs anything, so the mirror runs only on
# a write that took.
bartcoreSamplerSetCounts <- function(
  sampler,
  counts,
  asFactor = FALSE,
  store = FALSE
) {
  current <- dataCounts(heldData(sampler))
  if (!is.matrix(counts) && !is.data.frame(counts)) {
    stop(
      "$setResponse: a multinomial sampler's response is the n x K count ",
      "matrix; a vector cannot say how each row's trials split among the ",
      "categories"
    )
  }
  # K is the forest count, so a wrong category count is a different sampler,
  # not a malformed matrix; ask that before any per-row invariant, which a
  # truncated matrix would fail first and misattribute
  if (NCOL(counts) != ncol(current)) {
    stop("'counts' must have ", ncol(current), " categories")
  }
  counts <- validateMultinomialCounts(
    counts,
    nrow(current),
    seq_len(nrow(current))
  )
  counts <- matchCountColumns(counts, colnames(current))
  ptr <- sampler$getPointer()
  holdInterrupts(sampler = sampler, store = store, {
    .Call(C_dbarts_bartcore_setCounts, ptr, counts)
    # the trials are what the counts imply, never an independent quantity
    dataCounts(sampler$dataHeld) <- counts
    # the form the response was written in just now, whatever it was first
    sampler$dataHeld@counts.as.factor <- asFactor
  })
  # after the mirror, so a warning promoted to an error leaves them in step
  warnZeroTrials(counts)
  invisible(NULL)
}

## Category names that name every category, each by its own: none NA, none
## empty, none repeated.
validCategoryNames <- function(names) {
  !anyNA(names) && all(names != "") && anyDuplicated(names) == 0L
}

## The columns of a count matrix handed to a multinomial sampler, in the order
## of the categories the sampler records, 'recorded' being their names (NULL
## where it records none). A matrix that names every column, each by its own
## name, is matched by name in any order, and a name the sampler lacks is
## refused by name, as a factor's labels are; read by position and renamed to
## the sampler's names where it names none; and read by position and its names
## recorded where the sampler has none. A matrix that names some of its columns
## or repeats a name is refused, as is one handed to a sampler whose own names
## are partial or repeat (a hand-built data object) unless it carries those
## names in their places. The sampler's record is only ever written with the
## names it already holds, so a reordered or renamed matrix cannot relabel its
## categories. 'order' is countColumnOrder's, for a caller that puts other
## matrices in the same order.
matchCountColumns <- function(
  counts,
  recorded,
  order = countColumnOrder(counts, recorded)
) {
  counts <- counts[, order, drop = FALSE]
  if (is.null(colnames(counts))) {
    colnames(counts) <- recorded
  }
  counts
}

## The columns of 'counts' in the order of the categories the sampler records,
## by matchCountColumns' rule: their positions, or a permutation where the
## matrix is matched by name.
countColumnOrder <- function(counts, recorded) {
  given <- colnames(counts)
  positions <- seq_len(ncol(counts))
  if (is.null(given)) {
    return(positions)
  }
  # a record that is itself partial or repeats a name has no names to match
  # by: the matrix must be its own names in their places
  if (!is.null(recorded) && !validCategoryNames(recorded)) {
    if (!identical(given, recorded)) {
      stop(
        "'counts' must carry the sampler's category names in their places, ",
        "or none"
      )
    }
    return(positions)
  }
  if (!validCategoryNames(given)) {
    stop(
      "'counts' must name all ",
      ncol(counts),
      " columns with distinct category names, or none"
    )
  }
  if (is.null(recorded)) {
    return(positions)
  }
  foreign <- setdiff(given, recorded)
  if (length(foreign) > 0L) {
    stop(
      "'counts' has the categories ",
      quotedLabels(foreign),
      " that the sampler lacks; its categories are ",
      quotedLabels(recorded)
    )
  }
  match(recorded, given)
}

## The data object a multinomial sampler's $setData takes, the number of rows
## free: its n x K counts, or labels read as one trial per row in the column
## of the sampler's category of that name, refused where it carries neither,
## held to the rules $setResponse holds a count matrix to and put in the
## sampler's category order, both category offsets put in that same order, as
## dbartsData() lines them up with the counts' own columns, and y their row
## sums. The object's record of how the response was written is its own.
takeDataCounts <- function(sampler, newData) {
  current <- dataCounts(heldData(sampler))
  if (is.null(dataCounts(newData)) && dataCarriesLabels(newData)) {
    if (is.null(colnames(current))) {
      stop(
        "$setData: this sampler records no category names to match a ",
        "factor's labels to; give the n x K count matrix"
      )
    }
    newData <- dataLabelsAsCounts(newData, colnames(current), "$setData: ")
  }
  counts <- dataCounts(newData)
  if (is.null(counts)) {
    stop(
      "$setData: a multinomial sampler's data carry its response as the ",
      "n x K count matrix or a factor of its categories, which 'newData' ",
      "does not; build it with dbartsData(x, counts = ) or with a factor ",
      "response"
    )
  }
  if (ncol(counts) != ncol(current)) {
    stop("$setData: 'counts' must have ", ncol(current), " categories")
  }
  counts <- validateMultinomialCounts(
    counts,
    nrow(dataPredictors(newData)),
    seq_len(nrow(dataPredictors(newData)))
  )
  order <- countColumnOrder(counts, colnames(current))
  newData@counts <- matchCountColumns(counts, colnames(current), order)
  if (!is.null(newData@offset.category)) {
    newData@offset.category <- newData@offset.category[, order, drop = FALSE]
  }
  if (!is.null(newData@offset.category.test)) {
    newData@offset.category.test <-
      newData@offset.category.test[, order, drop = FALSE]
  }
  dataResponse(newData) <- as.double(rowSums(newData@counts))
  newData
}

## 'labels' as a quoted, comma-separated list for a refusal
quotedLabels <- function(labels) {
  paste0("'", labels, "'", collapse = ", ")
}

## The labels of a factor (or a character vector read as one) handed to
## $setResponse, refused when one is NA, when it is not one per row, or when a
## label is not among 'levels', the sampler's own, matched by name and never
## by position.
responseLabels <- function(y, levels, n, where, kind) {
  labels <- as.character(y)
  if (length(labels) != n) {
    stop(
      "$setResponse: ",
      where,
      " takes one label per row, ",
      n,
      "; got ",
      length(labels)
    )
  }
  if (anyNA(labels)) {
    stop("$setResponse: a factor response contains missing values")
  }
  foreign <- setdiff(unique(labels), levels)
  if (length(foreign) > 0L) {
    stop(
      "$setResponse: the response has the labels ",
      quotedLabels(foreign),
      " that the sampler lacks; its ",
      kind,
      " are ",
      quotedLabels(levels)
    )
  }
  labels
}

## A factor handed to a multinomial sampler's $setResponse as its n x K count
## matrix of one trial per row, its labels matched by name to the categories
## the sampler records. Where any row holds more than one trial, or the
## sampler records no category names, the trials cannot be read off a label
## and the count matrix is named.
factorAsCounts <- function(sampler, y) {
  current <- dataCounts(heldData(sampler))
  levels <- colnames(current)
  trials <- rowSums(current)
  if (any(trials != 1L)) {
    notOne <- which(trials != 1L)
    stop(
      "$setResponse: a factor gives one trial to each row, and this ",
      "sampler's ",
      rowsNamed(notOne),
      " hold ",
      paste(utils::head(trials[notOne], 5L), collapse = ", "),
      if (length(notOne) > 5L) ", ...",
      " trials; give the n x K count matrix"
    )
  }
  if (is.null(levels)) {
    stop(
      "$setResponse: this sampler records no category names to match a ",
      "factor's labels to; give the n x K count matrix"
    )
  }
  labels <- responseLabels(
    y,
    levels,
    nrow(current),
    "a multinomial sampler",
    "categories"
  )
  counts <- matrix(
    0L,
    nrow(current),
    length(levels),
    dimnames = dimnames(current)
  )
  counts[cbind(seq_along(labels), match(labels, levels))] <- 1L
  counts
}

## A factor handed to a probit or logistic sampler's $setResponse as its 0/1
## codes: the first level the sampler recorded is 0 and the second 1, the
## labels matched by name, so a factor that lists its levels in another order
## does not flip the model. A sampler whose response was not given as a factor
## (numbers, a logical, a hazard fit's survival data) recorded no levels and
## takes only 0 and 1.
factorAsBinaryCodes <- function(sampler, y) {
  levels <- heldData(sampler)@response.levels
  if (length(levels) != 2L || !is.character(levels)) {
    stop(
      "$setResponse: this sampler's response was not given as a factor, so it ",
      "records no levels to match a factor to; give 0 and 1"
    )
  }
  labels <- responseLabels(
    y,
    levels,
    length(dataResponse(heldData(sampler))),
    "a binary sampler",
    "levels"
  )
  as.double(match(labels, levels) - 1L)
}

# A binomial sampler's response replaced: an n x 2 matrix of successes and
# failures, or a vector of successes against each row's trials as they stand,
# a count above its row's trials refused. Mirrored into data@counts, and the
# trials into the response, as the multinomial counts are.
bartcoreSamplerSetBinomialResponse <- function(
  sampler,
  y,
  store = FALSE
) {
  current <- dataCounts(heldData(sampler))
  n <- nrow(current)
  trials <- rowSums(current)
  # labels give no count: a factor stands for one trial a row, and the rows
  # that hold others are named, as a multinomial sampler's refusal names them
  if (is.factor(y) || (is.character(y) && !is.matrix(y))) {
    notOne <- which(trials != 1L)
    stop(
      "$setResponse: a binomial sampler's response is counts, not labels",
      if (length(notOne) > 0L) {
        paste0(
          "; a factor gives one trial to each row, and this sampler's ",
          rowsNamed(notOne),
          " hold ",
          paste(utils::head(trials[notOne], 5L), collapse = ", "),
          if (length(notOne) > 5L) ", ...",
          " trials"
        )
      },
      "; give an n x 2 matrix of successes and failures, or a vector of ",
      "successes",
      call. = FALSE
    )
  }
  if (is.data.frame(y)) {
    y <- as.matrix(y)
  }
  y <- rowValues(y, n)
  if (is.matrix(y)) {
    if (!is.numeric(y) || nrow(y) != n || ncol(y) != 2L) {
      stop(
        "$setResponse: a binomial sampler's response is an n x 2 matrix of ",
        "successes and failures, n = ",
        n,
        ", or a vector of successes against each row's trials"
      )
    }
    counts <- y
  } else {
    if (!is.numeric(y) || length(y) != n) {
      stop(
        "$setResponse: a binomial sampler's successes must be numeric, one ",
        "per row (",
        n,
        "), or an n x 2 matrix of successes and failures"
      )
    }
    counts <- cbind(y, trials - y)
  }
  bad <- which(
    rowSums(!is.finite(counts)) > 0L |
      rowSums(counts < 0 | counts != round(counts), na.rm = TRUE) > 0L
  )
  if (!is.matrix(y)) {
    over <- which(is.finite(y) & y > trials)
    if (length(over) > 0L) {
      stop(
        "$setResponse: a vector gives a binomial sampler's successes, each ",
        "row's trials held; ",
        rowsNamed(over),
        " hold more successes than trials"
      )
    }
  }
  if (length(bad) > 0L) {
    stop(
      "$setResponse: a binomial response's successes and failures must be ",
      "non-negative whole numbers; ",
      rowsNamed(bad)
    )
  }
  if (any(counts > .Machine$integer.max)) {
    stop(
      "$setResponse: a binomial response's successes and failures must be ",
      "representable as integers"
    )
  }
  counts <- unname(counts)
  storage.mode(counts) <- "integer"
  dimnames(counts) <- dimnames(current)
  ptr <- sampler$getPointer()
  holdInterrupts(sampler = sampler, store = store, {
    .Call(C_dbarts_bartcore_setCounts, ptr, counts)
    dataCounts(sampler$dataHeld) <- counts
  })
  # after the mirror, as the multinomial setter's is
  warnZeroTrials(counts, binomial = TRUE)
  invisible(NULL)
}

# 'row(s) i, j, ...' for a refusal, the first five named
rowsNamed <- function(rows) {
  paste0(
    "row(s) ",
    paste(utils::head(rows, 5L), collapse = ", "),
    if (length(rows) > 5L) ", ..."
  )
}

# The sampler's own category names are its counts' column names, or "1".."K"
# (synthesized) when the counts carry none; the matching rule is
# alignCategoryColumns's.
alignSamplerCategoryColumns <- function(offset, counts, argument) {
  nms <- colnames(counts)
  synthesized <- is.null(nms)
  if (synthesized) {
    nms <- as.character(seq_len(ncol(counts)))
  }
  alignCategoryColumns(offset, nms, argument, synthesized)
}

bartcoreSamplerSetCategoryOffset <- function(
  sampler,
  offset,
  store = FALSE
) {
  current <- dataCounts(heldData(sampler))
  offset <- validateDataCategoryOffset(
    offset,
    nrow(current),
    seq_len(nrow(current)),
    "offset"
  )
  if (!is.null(offset) && ncol(offset) != ncol(current)) {
    stop("'offset' must have ", ncol(current), " categories")
  }
  offset <- alignSamplerCategoryColumns(offset, current, "offset")
  if (!is.null(offset)) {
    held <- heldData(sampler)
    refuseResponseOverflow(0, offset, dataWeights(held), dataActive(held))
  }
  ptr <- sampler$getPointer()
  holdInterrupts(sampler = sampler, store = store, {
    .Call(C_dbarts_bartcore_setCategoryOffset, ptr, offset)
    dataCategoryOffset(sampler$dataHeld) <- offset
    record <- dataAt(heldData(sampler))
    if (followsOffset(record)) {
      rows <- rep(seq_len(record$n), length(record$labels))
      bartcoreSamplerSetCategoryTestOffset(
        sampler,
        if (!is.null(offset)) offset[rows, , drop = FALSE]
      )
    }
  })
  invisible(NULL)
}

bartcoreSamplerSetCategoryTestOffset <- function(sampler, offset.test) {
  current <- dataCounts(heldData(sampler))
  offset.test <- validateDataCategoryOffset(
    offset.test,
    NULL,
    NULL,
    "offset.test"
  )
  if (!is.null(offset.test) && ncol(offset.test) != ncol(current)) {
    stop("'offset.test' must have ", ncol(current), " categories")
  }
  offset.test <- alignSamplerCategoryColumns(
    offset.test,
    current,
    "offset.test"
  )
  ptr <- sampler$getPointer()
  holdInterrupts({
    .Call(C_dbarts_bartcore_setCategoryTestOffset, ptr, offset.test)
    sampler$dataHeld <- putTestOffset(
      sampler$dataHeld,
      offset.test,
      "offset.category.test"
    )
  })
  invisible(ptr)
}

# Checks a compiled callback and its two companion arguments where they are
# given, before a sampler is built or run, and returns the run's form of them:
# NULL without a callback, else list(pointer, count, channels). The pointer and
# the channel names are checked in C (C_dbarts_checkFitCallback), which keeps
# the one list of the draw's channels; the count goes only with a callback.
validateCallback <- function(
  callback,
  n.callback.values = NULL,
  callback.channels = NULL
) {
  if (is.null(callback)) {
    if (!is.null(n.callback.values)) {
      stop("'n.callback.values' is given with no callback", call. = FALSE)
    }
    if (!is.null(callback.channels)) {
      stop("'callback.channels' is given with no callback", call. = FALSE)
    }
    return(NULL)
  }
  .Call(C_dbarts_checkFitCallback, callback, callback.channels)
  if (is.null(n.callback.values)) {
    stop(
      "a compiled callback requires 'n.callback.values', the count of ",
      "values it writes at each draw",
      call. = FALSE
    )
  }
  count <- n.callback.values
  if (
    !is.numeric(count) ||
      length(count) != 1L ||
      is.na(count) ||
      count < 1 ||
      count != round(count) ||
      count > .Machine$integer.max
  ) {
    stop("'n.callback.values' must be one positive whole number", call. = FALSE)
  }
  list(
    pointer = callback,
    count = as.integer(count),
    channels = callback.channels
  )
}

# Drives a dbartsSampler (the R-level sampler layer), reading its control
# defaults and delegating through its external pointer; cf. bartcoreRun,
# which drives a low-level bartcore handle directly. 'callback' is
# validateCallback's result, and 'layout' fitLayout's, for the draws in the
# order a fit stores them, or NULL for the order $run returns. 'call' is the
# user's, which a sweep check's error names; evaluated only for one.
bartcoreSamplerRun <- function(
  sampler,
  numBurnIn,
  numSamples,
  callback = NULL,
  layout = NULL,
  call = NULL
) {
  fields <- samplerFields(sampler)
  control <- fields$control
  numBurnIn <- coerceOrError(numBurnIn, "integer")
  numSamples <- coerceOrError(numSamples, "integer")
  if (length(numBurnIn) != 1L) {
    stop("'numBurnIn' must be a single integer", call. = FALSE)
  }
  if (length(numSamples) != 1L) {
    stop("'numSamples' must be a single integer", call. = FALSE)
  }
  if (is.na(numBurnIn)) {
    numBurnIn <- control@n.burn
  }
  if (is.na(numSamples)) {
    numSamples <- control@n.samples
  }
  if (is.na(numSamples)) {
    stop("bartcore engine samplers require 'numSamples' to be specified")
  }
  # as 0.9-x refused them: a negative count would otherwise reach the engine
  # as a wrapped size and report draws it never recorded
  if (numBurnIn < 0L) {
    stop(
      "number of burn-in steps must be greater than or equal to 0",
      call. = FALSE
    )
  }
  if (numSamples < 0L) {
    stop("number of samples must be greater than or equal to 0", call. = FALSE)
  }
  if (numBurnIn == 0L && numSamples == 0L) {
    stop("either number of burn-in or samples must be positive", call. = FALSE)
  }

  # ahead of the draws, so that a warning turned into an error leaves the
  # sampler as it was; a run that keeps no draws has none of the test rows
  if (fields$testOffsetNoted && numSamples > 0L) {
    warnTestOffsetMissing(sampler)
  }

  # keepFits is a per-RUN argument at the .Call boundary, but this layer's
  # own callers all read it off the control slot rather than passing an
  # independent value: the sampler's run method takes 'callback' but not
  # its own 'keepFits', so the control's own value is always what a run
  # honors
  result <- .Call(
    C_dbarts_bartcore_run,
    samplerPointer(sampler),
    numBurnIn,
    numSamples,
    callback$pointer,
    callback$count,
    callback$channels,
    control@keepFits,
    layout
  )
  # what there is to say of a run rides its result as attributes: most have
  # nothing to say, and return draws with only their names or, burning in, NULL
  if (is.null(result) || identical(names(attributes(result)), "names")) {
    return(result)
  }
  stopOnNonFiniteSweep(result, call)
  warnOfRun(result)
  if (length(result) > 0L) result
}

# bartcoreSamplerRun, and then the sampler's state stored where 'updateState',
# or the control where it is NULL, asks for it.
runStoringState <- function(
  sampler,
  numBurnIn,
  numSamples,
  updateState = NULL,
  callback = NULL,
  layout = NULL,
  call = NULL
) {
  samples <- bartcoreSamplerRun(
    sampler,
    numBurnIn,
    numSamples,
    callback,
    layout,
    call
  )
  if (resolveUpdateState(updateState, samplerFields(sampler)$control)) {
    sampler$storeState()
  }
  samples
}

# The layout a fit stores its draws in, for bartcoreSamplerRun, which returns
# them so and named, each array the only copy of its draws. A channel is
# draws x values where 'combineChains' merges the chains, one chain's draws
# after another's, and otherwise chains x draws x values; a scalar per draw is
# a vector, or chains x draws. One chain has a chain margin only where the
# values have two margins. The second of those is the forests', named by their
# labels, or a multinomial sampler's categories, named by 'levels'. The
# variance forest's channels come as standard deviations, "s.train" and
# "s.test", and the forests' own fits on the response's scale.
fitLayout <- function(sampler, combineChains, levels = NULL) {
  data <- sampler$data
  forests <- levels
  # the response transform is fixed when the data are given and every chain
  # shares it, so one forest's reading of it is the whole fit's
  forest.fits.scale <- 1
  numForests <- length(dataBases(data))
  if (numForests > 1L) {
    forests <- forestMarginNames(sampler$model, numForests)
    forest.fits.scale <- sampler$getLeafPrior(1L)$response.scale
  }
  list(
    merge.chains = combineChains,
    train = dataRowNames(data, "train"),
    # the names of at()'s rows are put on with the settings
    test = if (is.null(dataAt(data))) dataRowNames(data, "test"),
    predictors = colnames(dataPredictors(data)),
    forests = forests,
    forest.fits.scale = forest.fits.scale
  )
}

# The warnings of a run, from what the engine attached to its result.
warnOfRun <- function(result) {
  warnOnSlowCount(result)
  warnOnKDivergence(result)
  warnOnCloseCalls(result)
}

# The warnings collected so far with one more. A warning whose words state a
# total is held once, its total added to: the slow counts and the close calls.
# Any other is held once for each distinct class and message. They stay in the
# order first raised.
addWarning <- function(collected, w) {
  slowCount <- inherits(w, "dbartsSlowCountWarning")
  closeCalls <- inherits(w, "dbartsCloseCallWarning")
  key <- if (slowCount || closeCalls) {
    class(w)[1L]
  } else {
    paste(c(class(w), conditionMessage(w)), collapse = "\n")
  }
  held <- collected[[key]]
  if (is.null(held)) {
    held <- w
  } else if (slowCount) {
    held$tally <- mergeSlowCountTallies(held$tally, w$tally)
  } else if (closeCalls) {
    held$count <- held$count + w$count
  }
  collected[[key]] <- held
  collected
}

# The value of 'expr', with the warnings of 'classes' that it raises held and
# handed to 'release', as addWarning collects them, after it or before the error
# or interrupt that ends it. Under options(warn = 2) none is held: a warning
# stops 'expr' where it is raised. A held one loses its call, which names the
# package's own code and can carry a frame too large to send from a worker.
withWarningsHeld <- function(
  expr,
  classes = "warning",
  release = signalCollected
) {
  held <- list()
  end <- function(e) release(held)
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      if (inherits(w, classes) && getOption("warn") < 2L) {
        w$call <- NULL
        held <<- addWarning(held, w)
        invokeRestart("muffleWarning")
      }
    },
    error = end,
    interrupt = end
  )
  release(held)
  value
}

# Signals what addWarning collected, a total in words that state it.
signalCollected <- function(collected) {
  for (w in collected) {
    if (inherits(w, "dbartsSlowCountWarning")) {
      warnOnSlowCount(structure(list(), slow.count = w$tally))
    } else if (inherits(w, "dbartsCloseCallWarning")) {
      warnOnCloseCalls(structure(list(), close.calls = w$count))
    } else {
      warning(w)
    }
  }
  invisible(NULL)
}

# Under monotone(prior = "leaf") every structure move counts its tree's leaf
# order, with no limit, so a large tree's count can take seconds and a lot of
# memory. The engine records the counts over about a second and attaches them
# to the run; this warns once per run, and a caller of several runs holds
# these (withWarningsHeld). The tally rides the condition.
warnOnSlowCount <- function(result) {
  tally <- attr(result, "slow.count")
  if (is.null(tally) || tally[["counts"]] <= 0) {
    return(invisible(NULL))
  }
  warning(warningCondition(
    sprintf(
      paste0(
        "%d monotone leaf-order count%s took more than about a second ",
        "(the slowest %.1f seconds, over %d leaves): under prior = \"leaf\" ",
        "a large tree's leaf order is costly to count, in time and in ",
        "memory; use more trees, which keeps trees small, or ",
        "monotone(prior = \"joint\"), which counts nothing"
      ),
      as.integer(tally[["counts"]]),
      if (tally[["counts"]] == 1) "" else "s",
      tally[["slowest.seconds"]],
      as.integer(tally[["slowest.leaves"]])
    ),
    class = c("dbartsSlowCountWarning", "dbartsWarning"),
    tally = tally
  ))
  invisible(NULL)
}

# A Polya-Gamma latent whose draw rounding left undecided keeps its previous
# value, or is drawn again where it has none that may stand (a multinomial fit,
# dbartsDrawLatents); either is counted and never silent. The engine attaches a
# run's count of them; this warns once per run, and a caller of several runs
# holds these (withWarningsHeld). The count rides the condition.
warnOnCloseCalls <- function(result) {
  count <- attr(result, "close.calls")
  if (is.null(count) || count <= 0) {
    return(invisible(NULL))
  }
  warning(warningCondition(
    paste0(
      if (count == 1) {
        "1 random draw was"
      } else {
        sprintf("%.0f random draws were", count)
      },
      " left undecided by rounding error; this is rare and has a negligible ",
      "effect on the result"
    ),
    class = c("dbartsCloseCallWarning", "dbartsWarning"),
    count = count
  ))
  invisible(NULL)
}

# Forces the method a sampler's Polya-Gamma latents are drawn by, on every
# chain, or restores the rule; for gates that compare the methods. Not carried
# by a copy.
setLatentMethod <- function(
  sampler,
  method = c("rule", "step", "rejection", "split")
) {
  method <- match.arg(method)
  .Call(
    C_dbarts_bartcore_setLatentMethod,
    sampler$getPointer(),
    match(method, c("rule", "step", "rejection", "split")) - 1L
  )
  invisible(NULL)
}

# The Polya-Gamma draws' test-only settings, so tests can reach what fits
# make too rare to see: 'widen' widens every enclosure the draws decide on by
# that much on each side, provoking close calls; 'regionScale' scales the shape
# the rule reads its step region at, moving the region's edges into a fixture's
# shapes (the least shape that steps from 1,000 to 1,000 over regionScale);
# 'stepKeep' is the chance a step keeps its row without proposing, a lazy step
# that keeps every distribution the step keeps, so a row stepped from a value
# that is not a draw of its conditional stays there where a joint check sees
# it. The defaults restore the draws every fit uses. Not carried by a copy.
setLatentTestSettings <- function(
  sampler,
  widen = 0,
  regionScale = 1,
  stepKeep = 0
) {
  if (
    !is.numeric(widen) || length(widen) != 1L || is.na(widen) || !(widen >= 0)
  ) {
    stop("'widen' must be a single non-negative number")
  }
  if (
    !is.numeric(regionScale) ||
      length(regionScale) != 1L ||
      !is.finite(regionScale) ||
      !(regionScale > 0)
  ) {
    stop("'regionScale' must be a single positive finite number")
  }
  if (
    !is.numeric(stepKeep) ||
      length(stepKeep) != 1L ||
      is.na(stepKeep) ||
      !(stepKeep >= 0 && stepKeep <= 1)
  ) {
    stop("'stepKeep' must be a single number from 0 to 1")
  }
  .Call(
    C_dbarts_bartcore_setLatentTestSettings,
    sampler$getPointer(),
    as.double(widen),
    as.double(regionScale),
    as.double(stepKeep)
  )
  invisible(NULL)
}

# The test-only settings of the rows of large totals, whose latents make a sweep
# of the trees a block that is kept or refused: 'leastTotal' is the least total
# of such a row, NULL for every fit's and Inf for no such row, and 'excess'
# moves the normals that stand in for the latents by about that many of the
# latents' sds, so that more blocks are refused, the draws no less exact. The
# defaults restore every fit's. Not carried by a copy.
setGammaRowTestSettings <- function(sampler, leastTotal = NULL, excess = 0) {
  if (
    !is.null(leastTotal) &&
      (!is.numeric(leastTotal) ||
        length(leastTotal) != 1L ||
        is.na(leastTotal) ||
        !(leastTotal >= 1))
  ) {
    stop("'leastTotal' must be a single number of at least 1 or NULL")
  }
  if (!is.numeric(excess) || length(excess) != 1L || !is.finite(excess)) {
    stop("'excess' must be a single finite number")
  }
  .Call(
    C_dbarts_bartcore_setGammaRowTestSettings,
    sampler$getPointer(),
    if (!is.null(leastTotal)) as.double(leastTotal),
    as.double(excess)
  )
  invisible(NULL)
}

# How many sweeps of each chain were such a block, and how many were refused.
gammaBlockCounts <- function(sampler) {
  counts <- .Call(C_dbarts_bartcore_getGammaBlockCounts, sampler$getPointer())
  dimnames(counts) <- list(NULL, c("blocks", "refused"))
  counts
}

# A sweep that leaves a chain's fitted values, sigma, fitted variances or the
# statistic k is drawn from not finite, or draws a linear leaf at a k too small
# for its values to be computed accurately, stops the run, and the bridge
# hands back what the engine reported on an empty list's "nonfinite.sweep"
# attribute: the message, the chain counted from 1, the sweep, whether it was
# a grow sweep, and the quantity. This raises it as a classed error carrying
# those, with 'call' as its call; the flat C API raises it with none.
stopNonFiniteSweep <- function(info, call = NULL) {
  stop(structure(
    class = c("dbartsNonFiniteSweepError", "error", "condition"),
    list(
      message = info[["message"]],
      call = call,
      chain = info[["chain"]],
      sweep = info[["sweep"]],
      grow = info[["grow"]],
      quantity = info[["quantity"]]
    )
  ))
}

stopOnNonFiniteSweep <- function(result, call = NULL) {
  info <- attr(result, "nonfinite.sweep")
  if (!is.null(info)) {
    stopNonFiniteSweep(info, call)
  }
  invisible(NULL)
}

# Evaluates 'expr', giving a sweep check's error raised in it 'call', the call
# of the function the user called. A calling handler, so traceback() and
# recover() still reach the frames that raised it; nested, the outermost call
# is the one shown.
withFitCall <- function(expr, call) {
  withCallingHandlers(
    expr,
    dbartsNonFiniteSweepError = function(e) {
      e$call <- call
      stop(e)
    }
  )
}

# Under a k prior of infinite scale, a sweep whose leaves are all exactly 0
# leaves k no finite draw, and the chain holds every leaf at 0 from then on.
# The engine reports the chains that reached it, once per sampler and again
# after a change to k's prior, and this says so. The report rides the
# condition.
warnOnKDivergence <- function(result) {
  report <- attr(result, "k.diverged")
  if (is.null(report)) {
    return(invisible(NULL))
  }
  chains <- report[["chains"]]
  where <- if (length(chains) == report[["n.chains"]]) {
    "k grew without bound, so the trees add nothing to the fit."
  } else if (length(chains) == 1L) {
    sprintf(
      "k grew without bound in chain %d, so its trees add nothing to the fit.",
      chains
    )
  } else {
    sprintf(
      paste0(
        "k grew without bound in chains %s and %d, so their trees add ",
        "nothing to the fit."
      ),
      paste(chains[-length(chains)], collapse = ", "),
      chains[length(chains)]
    )
  }
  warning(warningCondition(
    paste0(
      where,
      " k's prior, chi(",
      format(report[["df"]]),
      ", Inf), is improper; give it a finite scale, such as chi(",
      format(report[["df"]]),
      ", 2)."
    ),
    class = c("dbartsKDivergenceWarning", "dbartsWarning"),
    report = report
  ))
  invisible(NULL)
}

# What the bridge evaluates once a canceled run has joined its workers and
# left nothing live: the interrupt condition, as base R signals one, handed to
# any calling or exiting handler for "interrupt". Only an interrupt nothing
# handled gets what follows, as R's own would: options("interrupt"), the blank
# line, options("error") (unless an interrupt function took its place), then
# the first of the "browser", "tryRestart" and "abort" restarts. (The poll's
# own check runs under an exiting handler, so R has done none of that already.)
# It is not an error, so try() and error handlers leave it alone. Unlike a
# real one it offers no "resume" restart: the run is over.
signalInterrupt <- function() {
  signalCondition(structure(class = c("interrupt", "condition"), list()))
  handler <- getOption("interrupt")
  if (is.function(handler)) {
    handler()
  }
  cat("\n", file = stderr())
  # as R's own, an options("interrupt") function stands in for options("error")
  handler <- getOption("error")
  if (!is.function(getOption("interrupt")) && !is.null(handler)) {
    eval(handler, globalenv())
  }
  for (restart in computeRestarts()) {
    if (restart[[1L]] %in% c("browser", "tryRestart", "abort")) {
      invokeRestart(restart)
    }
  }
}

# Sums slow-count tallies: counts add, the slowest count wins, and a tally
# that has noted no count takes the other's, as the engine's own sum does.
mergeSlowCountTallies <- function(a, b) {
  merged <- if (
    a[["counts"]] == 0 || b[["slowest.seconds"]] > a[["slowest.seconds"]]
  ) {
    b
  } else {
    a
  }
  merged[["counts"]] <- a[["counts"]] + b[["counts"]]
  merged
}

# Resolves a character 'column' against source's colnames into a 1-based
# integer index (or indices); NULL or an already-numeric 'column' passes
# through unchanged. 'what' names source for the not-found message. A missing
# index is refused by name here, ahead of the range checks it would otherwise
# reach as a bare missing condition. A logical 'column' would be read as the
# codes 1 and 0, not as base R reads a logical index, and a column given
# twice would take the last of its values, so both are refused.
resolveColumnIndex <- function(source, column, what) {
  if (anyNA(column)) {
    stop("'column' contains missing values", call. = FALSE)
  }
  if (is.logical(column)) {
    stop(
      "'column' takes column numbers or names, not TRUE/FALSE",
      call. = FALSE
    )
  }
  if (!is.null(column) && is.character(column)) {
    if (is.null(colnames(source))) {
      stop(
        "column names not specified at initialization, so cannot be ",
        "replaced by name"
      )
    }
    named <- column
    column <- match(column, colnames(source))
    if (anyNA(column)) {
      stop("column '", named[is.na(column)][1L], "' not found in ", what)
    }
  } else {
    named <- NULL
  }
  repeated <- anyDuplicated(column)
  if (repeated > 0L) {
    stop(
      "'column' names column ",
      if (is.null(named)) {
        column[repeated]
      } else {
        paste0("'", named[repeated], "'")
      },
      " more than once",
      call. = FALSE
    )
  }
  column
}

checkColumnRange <- function(column, x) {
  outside <- column < 1L | column > ncol(x)
  if (any(outside)) {
    stop(
      "column '",
      column[which(outside)[1L]],
      "' is out of range",
      call. = FALSE
    )
  }
  column
}

# New predictors for a design with a factor column come as a data frame, coded
# by label (dec-B359, dec-B360); a numeric matrix is taken only where every
# predictor column is numeric, judged by the column types, and is refused by
# name otherwise. The one place a matrix of codes is read as codes is this
# package's own code, which holds codes it made: it runs under
# withCodedPredictors().
codedPredictorState <- new.env(parent = emptyenv())
codedPredictorState$allowed <- FALSE

withCodedPredictors <- function(expr) {
  previous <- codedPredictorState$allowed
  codedPredictorState$allowed <- TRUE
  on.exit(codedPredictorState$allowed <- previous)
  expr
}

# the names of the training design's columns coded from a factor
factorPredictorNames <- function(x.train) {
  factorLevels <- attr(x.train, "factor.levels")
  if (is.null(factorLevels)) {
    return(character())
  }
  index <- which(!vapply(factorLevels, is.null, NA))
  names <- colnames(x.train)
  if (is.null(names)) paste0("column ", index) else names[index]
}

refuseMatrixOfCodes <- function(x, x.train, what) {
  if (
    codedPredictorState$allowed ||
      is.null(x) ||
      is.data.frame(x) ||
      !is.numeric(x) ||
      !(is.matrix(x) || is.null(dim(x)))
  ) {
    return(invisible(NULL))
  }
  factors <- factorPredictorNames(x.train)
  if (length(factors) > 0L) {
    stop(
      what,
      " is a numeric matrix, but the predictor",
      if (length(factors) > 1L) "s",
      " ",
      paste0("'", factors, "'", collapse = ", "),
      if (length(factors) > 1L) " are factors" else " is a factor",
      "; give a data frame, whose factor columns are coded by label",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# How the columns of data handed to $setData, $setPredictor or a column update
# of $setTestPredictor are read against the sampler's (dec-B478), those of its
# predictors 'x.train' that 'column' numbers, all of them when it is NULL: by
# name, the data's names being the sampler's. Names that are not the sampler's
# are refused, as predict refuses them. NULL
# when the columns are read by position, where either side has no names (a
# side with none has length 0) or they are the same in the same places;
# otherwise the order that puts the data's columns in the sampler's, which a
# name that repeats cannot give, since it names two places.
matchSamplerNames <- function(x.train, newNames, caller, given, column = NULL) {
  names <- colnames(x.train)
  tables <- attr(x.train, "factor.levels")
  if (!is.null(column)) {
    # one column for one has no order to mistake, so its name is not read
    if (length(column) == 1L && length(newNames) == 1L) {
      return(NULL)
    }
    names <- names[column]
    tables <- tables[column]
  }
  if (length(names) != length(newNames) || identical(names, newNames)) {
    return(NULL)
  }
  if (!all(names %in% newNames) || !all(newNames %in% names)) {
    stop(
      caller,
      ": names that are not ",
      if (is.null(column)) "the sampler's" else "those of 'column'",
      ": ",
      given,
      " are ",
      quotedNameList(newNames),
      " and ",
      if (is.null(column)) "the sampler's are " else "'column' asks for ",
      quotedNameList(names),
      "; columns are matched by name, so name them as the sampler does",
      # a matrix is refused for a factor column
      if (all(vapply(tables, is.null, NA))) {
        ", or give a matrix with no column names to read them by position"
      },
      call. = FALSE
    )
  }
  if (anyDuplicated(names) || anyDuplicated(newNames)) {
    place <- which(names != newNames)[1L]
    stop(
      caller,
      ": ",
      given,
      " cannot be matched by name, a name repeating: the column '",
      newNames[place],
      "' is in the place of the sampler's '",
      names[place],
      "'; give them in the sampler's order",
      call. = FALSE
    )
  }
  match(names, newNames)
}

# A matrix's columns put in the order of the design's by name; one with no
# column names is read by position.
matchMatrixColumns <- function(x.train, x, caller, column = NULL) {
  if (!is.matrix(x) && !inherits(x, "Matrix")) {
    return(x)
  }
  order <- matchSamplerNames(
    x.train,
    colnames(x),
    caller,
    "the columns given",
    column
  )
  if (is.null(order)) x else x[, order, drop = FALSE]
}

# The values given for the design's columns 'column', as a sampler takes them.
# 'held' is the predictors they go into, the design's or the test rows'.
codeColumnUpdate <- function(
  x.train,
  x,
  column,
  caller,
  held = x.train,
  test = FALSE
) {
  if (length(column) == 0L) {
    stop("'column' is empty", call. = FALSE)
  }
  # a one-dimensional array, as table() returns, is its vector
  if (is.atomic(x) && length(dim(x)) == 1L) {
    x <- as.vector(x)
  }
  # a date or a date-time is read as a frame's column is, by which it is
  if (inherits(x, c("Date", "POSIXct"))) {
    x <- list(x)
  }
  if (isColumnTable(x)) {
    readSetterFrame(x.train, x, column, held, test)
  } else {
    x <- matchMatrixColumns(x.train, x, caller, column)
    codeCategoricalColumnUpdate(x.train, x, column, test)
  }
}

# A data frame, or a plain list of columns, given to a predictor setter for the
# design's columns 'column', all of them when it is NULL: read as every frame of
# new rows is, which leaves alone the columns the design has no use for. 'held'
# is as codeColumnUpdate takes it, and a sparse column stays sparse where those
# predictors hold one so; anything else is a numeric matrix of codes.
readSetterFrame <- function(
  x.train,
  x,
  column = NULL,
  held = x.train,
  test = FALSE
) {
  whole <- is.null(column)
  if (whole) {
    column <- seq_len(ncol(x.train))
  } else {
    names <- colnames(x.train)[column]
    # one column for one has no order to mistake, so its name is not read,
    # unless it is numbers and names a variable that the column is computed from:
    # labels are factor(g)'s own
    computed <- attr(attr(x.train, "terms"), "needs")$computed
    reads <- unlist(computed$reads[computed$columns %in% column])
    if (
      length(column) == 1L &&
        length(x) == 1L &&
        !is.null(names) &&
        (is.factor(x[[1L]]) ||
          is.character(x[[1L]]) ||
          !any(names(x) %in% reads))
    ) {
      names(x) <- names
    }
    # the design of those columns alone, for what is read of it
    x.train <- structure(
      matrix(0, 0L, length(column), dimnames = list(NULL, names)),
      factor.levels = attr(x.train, "factor.levels")[column],
      varTypes = attr(x.train, "varTypes")[column],
      date.columns = attr(x.train, "date.columns")
    )
  }
  read <- function() {
    validateXTest(
      x,
      x.train,
      refuseMissing = FALSE,
      argument = if (test) "x.test" else "x",
      training = !test,
      whole = whole
    )
  }
  # a design with no names is read by place, and says nothing of it
  x <- if (is.null(colnames(x.train))) {
    suppressTestMatchWarnings(read())
  } else {
    read()
  }
  keepSparse <- predictorSourceIsSparse(held) &&
    any(vapply(
      column,
      function(j) predictorColumnIsSparseBacked(held, j),
      NA
    ))
  if (keepSparse) x else unname(as.matrix(x))
}

# The names of the columns of 'x', a table by columns, that the reader of new
# predictors leaves out: those that are no predictor of the design 'x.train' and
# that none is computed from. A design with no names is read by place.
columnsLeftOut <- function(x, x.train) {
  names <- colnames(x.train)
  if (is.null(names)) {
    return(character())
  }
  terms <- attr(x.train, "terms")
  labels <- attr(x.train, "term.labels")
  read <- c(
    "",
    names,
    labels,
    if (!is.null(terms)) {
      columnsRead(dropOffsetTerms(terms))
    }
  )
  others <- setdiff(names(x), read)
  if (is.null(labels)) {
    # a matrix column and a factor's indicators are named 'column.part'
    isWhole <- vapply(paste0(others, "."), FUN.VALUE = NA, function(prefix) {
      any(startsWith(names, prefix))
    })
    others <- others[!isWhole]
  }
  others
}

# Whether 'x' is a table by columns, a data frame or a plain list of them.
isColumnTable <- function(x) is.data.frame(x) || (is.list(x) && !is.object(x))

# Whether 'value' is labels no number column takes: a factor, a sparseFactor,
# or text that is not numerals (numerals as text read as numbers).
labelsForNumericColumn <- function(value) {
  is.factor(value) ||
    inherits(value, "sparseFactor") ||
    (is.character(value) &&
      any(is.na(suppressWarnings(as.double(value))) & !is.na(value)))
}

# A column update addressing a column the training design coded from a factor
# takes that column's labels: a factor, character vector or sparseFactor,
# matched by label against the training levels and installed as the engine's
# 0-based codes, as a whole-frame update installs them. A missing label is a
# missing value, which the column takes whether or not it has held one. A
# label the column does not declare is refused by name; so is a number, which
# could only be read as a code, and a coded matrix or container. A column of
# numbers refuses labels and takes numerals written as text. A test column's
# refusal is the one a whole test table gets; a training column's is the
# sampler's own, which has no refit to advise.
codeCategoricalColumnUpdate <- function(x.train, x, column, test = FALSE) {
  tables <- attr(x.train, "factor.levels")
  if (is.null(tables) && is.numeric(x)) {
    return(x)
  }
  name <- function(j) {
    if (is.null(colnames(x.train))) j else colnames(x.train)[j]
  }
  coded <- column[
    column <= length(tables) & !vapply(tables[column], is.null, NA)
  ]
  isVector <- length(column) == 1L && is.null(dim(x))
  if (length(coded) == 0L) {
    # never read through their codes
    if (isVector && labelsForNumericColumn(x)) {
      stop(labelsForNumberMessage(name(column)))
    }
    return(x)
  }
  if (!isVector) {
    stop(
      "column '",
      name(coded[1L]),
      "' is categorical; give its values as a factor or character vector of ",
      "its labels, or a data frame for several columns"
    )
  }
  if (!is.factor(x) && !is.character(x) && !methods::is(x, "sparseFactor")) {
    stop(numbersForFactorMessage(name(column)))
  }
  codes <- codeLabelsOnTable(x, tables[[column]]) - 1L
  unknown <- as.character(x)[!is.na(x) & is.na(codes)]
  if (length(unknown) > 0L) {
    stop(unseenLevelsMessage(
      name(column),
      unknown,
      "x.test",
      training = !test
    ))
  }
  as.double(codes)
}

# $setData's data read as the sampler, whose data are 'held', reads them
# (dec-B454): columns matched by
# name, the names being the sampler's (dec-B478) and data with no names read by
# position, a carried grid record moving with its columns, and a column the
# sampler has a level table for
# re-coded by label onto it, training and test rows (the test rows coded, as
# dbartsData codes them, by the training table),
# a factor column with no table refused (dec-B360). Text, or a factor of the
# other kind, is then a factor of the sampler's kind, ordered or not. A column
# is moved and re-coded in the storage it has. Data with the sampler's names,
# tables and kinds come back untouched.
alignDataFactorLevels <- function(newData, held) {
  x.train <- dataPredictors(held)
  x <- dataPredictors(newData)
  x.test <- dataTestRows(newData)
  names <- colnames(x.train)
  refuseOtherDates(attr(x, "date.columns"), attr(x.train, "date.columns"))
  newNames <- namesAsHeld(x, x.train)
  isRenamed <- !identical(newNames, colnames(x))
  order <- matchSamplerNames(
    x.train,
    newNames,
    "$setData",
    "the data's columns"
  )
  if (isRenamed) {
    # with the sampler's record of its terms, in their places too
    if (is.null(order)) {
      order <- seq_along(names)
    }
    newData@term.templates <- held@term.templates
  }
  if (!is.null(order)) {
    x <- permutePredictorColumns(x, order, x.train)
    x.test <- permutePredictorColumns(x.test, order, x.train)
    newData@varTypes <- newData@varTypes[order]
    # a grid record is one entry per column, so it moves with the columns;
    # one of another length is the check's to refuse
    grids <- dataCutPoints(newData)
    if (length(grids) == length(order)) {
      newData@cutPoints <- grids[order]
    }
    # and so do a count and the records of what the columns have held
    if (length(newData@n.cuts) == length(order)) {
      newData@n.cuts <- newData@n.cuts[order]
    }
    for (name in c("varied", "levels.seen")) {
      record <- recordedSlot(newData, name)
      if (length(record) == length(order)) {
        newData <- putSlot(newData, name, record[order])
      }
    }
    newNames <- names
  }
  tables <- attr(x.train, "factor.levels")
  given <- attr(x, "factor.levels")
  label <- function(j) if (is.null(names)) j else paste0("'", names[j], "'")
  for (j in which(!vapply(tables, is.null, NA))) {
    table <- tables[[j]]
    if (j > length(given) || is.null(given[[j]])) {
      subject <- paste0("factor ", label(j))
      if (
        !is.null(newNames) &&
          nzchar(newNames[j]) &&
          !identical(newNames[j], names[j])
      ) {
        subject <- paste0(
          "the data's column '",
          newNames[j],
          "', in the place of ",
          subject,
          ","
        )
      }
      stop(
        "$setData: ",
        subject,
        if (inherits(x, "dbartsMixedMatrix")) {
          " holds numbers; give it as a factor of the sampler's labels"
        } else {
          paste0(
            " holds numbers with no level table; give dbartsData a data ",
            "frame, whose factor columns are coded by label"
          )
        },
        call. = FALSE
      )
    }
    type <- attr(x.train, "varTypes")[j]
    if (
      !identical(newData@varTypes[j], type) &&
        !predictorColumnIsSparseBacked(x, j)
    ) {
      newData@varTypes[j] <- type
      x <- withFactorType(x, j, type)
      x.test <- withFactorType(x.test, j, type)
    }
    if (identical(given[[j]], table)) {
      next
    }
    train <- recodePredictorColumn(x, j, given[[j]], table)
    test <- recodePredictorColumn(x.test, j, given[[j]], table)
    refuseNewDataLabels(label(j), c(train$unknown, test$unknown))
    x <- train$x
    x.test <- test$x
    # the record of the levels held is in the data's table, not the sampler's
    if (!is.null(seen <- recordedSlot(newData, "levels.seen"))) {
      seen[j] <- list(NULL)
      newData <- putSlot(newData, "levels.seen", seen)
    }
  }
  dataPredictors(newData) <- x
  record <- dataAt(newData)
  if (is.null(record)) {
    dataTestRows(newData) <- x.test
    newData
  } else {
    putAtRows(newData, x.test, record)
  }
}

# Stops where new data hold date-times for a column of dates, or the reverse:
# their numbers are of other units. Each is a list of columns by name.
refuseOtherDates <- function(given, held) {
  for (name in intersect(names(given), names(held))) {
    isDate <- inherits(given[[name]], "Date")
    if (isDate != inherits(held[[name]], "Date")) {
      kinds <- c("date-times", "dates")
      stop(
        "$setData: column '",
        name,
        "' holds ",
        kinds[1L + isDate],
        " and the sampler's holds ",
        kinds[2L - isDate],
        "; convert it with ",
        if (isDate) "as.POSIXct()" else "as.Date()",
        call. = FALSE
      )
    }
  }
}

# The names of the columns of 'x', the predictors of new data, with the sampler's
# for a term that is one column of numbers in both: a vector's is its term's, and
# that of a matrix of one column, as scale() gives, has a suffix.
namesAsHeld <- function(x, x.train) {
  # the place of each such column, by its term
  places <- function(x) {
    labels <- attr(x, "term.labels")
    blocks <- termColumnBlocks(colnames(x), labels)
    drop <- attr(x, "drop")
    single <- lengths(blocks) == 1L
    if (is.list(drop)) {
      # a factor's one indicator is no column of numbers
      single <- single & !vapply(drop, is.integer, NA)
    }
    structure(as.integer(unlist(blocks[single])), names = labels[single])
  }
  given <- places(x)
  held <- places(x.train)
  terms <- intersect(names(given), names(held))
  names <- colnames(x)
  names[given[terms]] <- colnames(x.train)[held[terms]]
  names
}

# Column j of a predictor source, a factor, as one of type 'type', ordered or
# not. A sparse column is of no other kind than unordered.
withFactorType <- function(x, j, type) {
  if (is.null(x) || predictorColumnIsSparseBacked(x, j)) {
    return(x)
  }
  if (!is.null(attr(x, "varTypes"))) {
    attr(x, "varTypes")[j] <- type
  }
  if (inherits(x, "dbartsMixedMatrix")) {
    class(x$dense[[x$map[j]]]) <- c(
      if (type == ORDERED_FACTOR_VARIABLE) "ordered",
      "factor"
    )
  }
  x
}

# The one refusal of a label the sampler never had, on a training or a test row
# (dec-B454), as predict refuses one (dec-A85).
refuseNewDataLabels <- function(column, unknown) {
  if (length(unknown <- unique(unknown)) > 0L) {
    stop(
      samplerLabelsMessage(paste0("$setData: column ", column), unknown),
      call. = FALSE
    )
  }
}

# A sampler's refusal of labels its columns never had, on a training or a
# test update: the labels named, at most a few, and the two ways out - the
# sampler takes a level its factor declared, whether or not a row held it, so
# a sampler made from a factor that declares the level takes it.
samplerLabelsMessage <- function(subject, unknown) {
  them <- if (length(unknown) > 1L) "them" else "it"
  paste0(
    subject,
    if (length(unknown) > 1L) " has labels " else " has label ",
    quotedLevelList(unknown),
    " not among its training levels. Recode ",
    them,
    " to levels the sampler has, or create the sampler from a factor that ",
    "declares ",
    them
  )
}

# Column j of a predictor source re-coded by label from 'given' onto 'table', NA
# level to NA level, with the labels its rows hold that 'table' lacks; a number
# that is no code of 'given' becomes -1, which the bridge refuses. The source's
# level tables, where it has them, take the column's new one.
recodePredictorColumn <- function(x, j, given, table) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.null(attr(x, "factor.levels"))) {
    attr(x, "factor.levels")[j] <- list(table)
  }
  if (predictorColumnIsSparseBacked(x, j)) {
    return(recodeSparseColumn(x, -x$map[j], given, table))
  }
  container <- inherits(x, "dbartsMixedMatrix")
  column <- if (container) x$dense[[x$map[j]]] else x[, j]
  if (is.factor(column)) {
    given <- levels(column)
    codes <- as.integer(column)
  } else {
    codes <- match(column, seq_along(given) - 1)
  }
  recoded <- match(given, table)[codes]
  unknown <- given[codes[!is.na(codes) & is.na(recoded)]]
  if (is.factor(column)) {
    recoded <- structure(recoded, levels = table, class = class(column))
  } else {
    recoded <- as.double(recoded - 1L)
    recoded[!is.na(column) & is.na(codes)] <- -1
  }
  if (container) {
    x$dense[[x$map[j]]] <- recoded
  } else {
    x[, j] <- recoded
  }
  list(x = x, unknown = unknown)
}

# A predictor source's columns in the order 'order', with their builder
# attributes, and the sampler's design attributes, whose names they now carry.
# The sampler's terms take the data's predvars, matched by variable, since the
# columns hold the data's basis of a term such as poly() or ns().
permutePredictorColumns <- function(x, order, x.train) {
  if (is.null(x)) {
    return(NULL)
  }
  if (inherits(x, "dbartsMixedMatrix")) {
    result <- x
    # the dense columns go in their new order, as a build puts them, and the
    # sparse ones stay where they are
    result$map <- x$map[order]
    dense <- result$map > 0L
    if (any(dense)) {
      result$dense <- x$dense[result$map[dense]]
      result$map[dense] <- seq_len(sum(dense))
    }
    result$columnNames <- colnames(x.train)
  } else {
    result <- x[, order, drop = FALSE]
    colnames(result) <- colnames(x.train)
  }
  for (name in c("varTypes", "factor.levels")) {
    if (!is.null(attr(x, name))) attr(result, name) <- attr(x, name)[order]
  }
  for (name in c(
    "term.labels",
    "terms",
    "drop",
    "indicator.levels",
    "date.columns"
  )) {
    if (!is.null(attr(x, name))) attr(result, name) <- attr(x.train, name)
  }
  newTerms <- attr(x, "terms")
  if (!is.null(newTerms) && !is.null(attr(result, "terms"))) {
    variables <- function(terms) {
      vapply(as.list(attr(terms, "variables"))[-1L], deparse1, "")
    }
    index <- match(variables(attr(result, "terms")), variables(newTerms))
    attr(attr(result, "terms"), "predvars") <- as.call(c(
      quote(list),
      as.list(attr(newTerms, "predvars"))[-1L][index]
    ))
    # and with them what they are evaluated with (storeTerms)
    needs <- attr(newTerms, "needs")
    needs$columns <- needs$columns[index]
    needs$computed <- attr(attr(result, "terms"), "needs")$computed
    attr(attr(result, "terms"), "needs") <- needs
    attr(result, "outside.values") <- attr(x, "outside.values")
  }
  result
}

# The joint row-by-row update's values for its one shared column, as the one
# vector every sampler installs. One vector is one level in every sampler only
# if they hold the column with the same level table, so samplers that hold it
# coded from a factor with different levels are refused, for numbers as for
# labels. Then labels - a factor, character vector or sparseFactor - are
# matched to the levels by codeCategoricalColumnUpdate, in its words, with a
# refusal raised by a later sampler naming it; a number for a categorical
# column is refused in the words setPredictor uses, as is anything else that
# is not labels, where as.double would read a logical as two codes. Labels for
# a column only some samplers hold as a factor are refused. A column no
# sampler holds as a factor takes numbers, and a factor, a sparseFactor or
# text that is not numerals is refused for it.
codeJointColumnUpdate <- function(samplers, x, columnIndices, columnName) {
  levelTables <- lapply(seq_along(samplers), function(i) {
    factorLevels <- predictorAttr(samplers[[i]]$data, "factor.levels")
    if (columnIndices[i] <= length(factorLevels)) {
      factorLevels[[columnIndices[i]]]
    }
  })
  categorical <- !vapply(levelTables, is.null, FALSE)
  isLabels <- is.factor(x) ||
    is.character(x) ||
    methods::is(x, "sparseFactor")
  if (!any(categorical)) {
    if (labelsForNumericColumn(x)) {
      stop(labelsForNumberMessage(columnName))
    }
    return(x)
  }
  first <- which(categorical)[1L]
  for (i in which(categorical)) {
    if (!identical(levelTables[[i]], levelTables[[first]])) {
      stop(
        "the samplers hold column '",
        columnName,
        "' with different levels (sampler ",
        i,
        " differs from sampler ",
        first,
        "), so one value would be a different level in each; create them ",
        "with the same levels in the same order, or update them in separate ",
        "calls, which gives up the joint acceptance of each row"
      )
    }
  }
  if (is.numeric(x) && is.null(dim(x)) && !all(categorical)) {
    stop(
      "column '",
      columnName,
      "' is categorical in sampler ",
      first,
      " and not in sampler ",
      which(!categorical)[1L],
      ", so numbers cannot be installed in both; update them in separate calls"
    )
  }
  if (!isLabels || !is.null(dim(x))) {
    stop(
      "column '",
      columnName,
      "' is categorical; give its values as a factor or character vector of ",
      "its labels",
      if (is.numeric(x) && is.null(dim(x))) ", not numbers"
    )
  }
  if (!all(categorical)) {
    stop(
      "column '",
      columnName,
      "' is categorical in sampler ",
      first,
      " and not in sampler ",
      which(!categorical)[1L],
      ", so its labels cannot be installed in both; update them in separate ",
      "calls"
    )
  }
  codes <- NULL
  for (i in seq_along(samplers)) {
    codesHere <- tryCatch(
      codeCategoricalColumnUpdate(
        dataPredictors(samplers[[i]]$data),
        x,
        columnIndices[i]
      ),
      error = function(e) {
        stop(
          conditionMessage(e),
          if (length(samplers) > 1L) paste0(" (sampler ", i, ")"),
          call. = FALSE
        )
      }
    )
    if (is.null(codes)) {
      codes <- codesHere
    }
  }
  codes
}

## What a change of a column's cut grid does to the grid and to the splits
## on it, in the words setPredictor's updateCutPoints and setCutPoints' splits
## take and the codes the bridge reads: "none" keeps the grid, "position"
## keeps each split's position on the new one, rescaled when its count
## changes, and "value" moves each split to the new point nearest its
## threshold.
cutPointRuleCodes <- c(none = 0L, position = 1L, value = 2L)

## One word of choices, matched as match.arg matches; anything else is
## refused by the argument's name.
matchCutPointRule <- function(x, choices, name) {
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    matched <- pmatch(x, choices)
    if (!is.na(matched)) {
      return(choices[[matched]])
    }
  }
  stop(
    "'",
    name,
    "' must be one of ",
    paste0('"', choices, '"', collapse = ", "),
    call. = FALSE
  )
}

## The predictor setters' work, returning
## list(value, visible, kept, units, ignored):
## the method's value, whether it is returned visibly, the labels of the leaf
## covariates whose center and scale updateStandardization kept, given only
## on the sampler's first keep, for the method to warn of last,
## rowSetterUnits's answer, which keeps every replaced covariate, and the
## columns of a data frame that were left out, until a warning has named some.
bartcoreSamplerSetPredictor <- function(
  sampler,
  x,
  column,
  forceUpdate,
  updateCutPoints,
  updateStandardization = FALSE,
  store = FALSE
) {
  # before the data are read: a value computed from the sampler can write them
  force(x)
  force(column)
  updateCutPoints <- matchCutPointRule(
    resolveUpdateCutPoints(updateCutPoints),
    names(cutPointRuleCodes),
    "updateCutPoints"
  )
  updateStandardization <- checkUpdateStandardization(updateStandardization)

  # the predictor setters read the data as held, once, into a local, and write
  # from it: a read of the field takes a few microseconds, against a rejected
  # update's whole cost of about a hundred. They fold only where they read
  # values: a partial update merges into the column, and a pending whole matrix
  # has put the frame's columns aside, unless a whole new matrix replaces it,
  # which needs only the structure. A column or a whole matrix that defers is
  # recorded, not written. Nothing below writes the predictors before its last
  # read.
  partialUpdate <- !is.null(forceUpdate) &&
    is.character(forceUpdate) &&
    length(forceUpdate) == 1L &&
    !is.na(forceUpdate) &&
    forceUpdate == "partial"
  # test rows that follow the training rows are made again; read first, for that
  # may write the data held
  before <- followedAt(sampler)
  held <- heldData(sampler)
  standIn <- if (is.null(column) && !partialUpdate) pendingStandIn(held)
  if (is.null(standIn) && (partialUpdate || !is.null(held@pending$whole))) {
    held <- currentData(sampler)
  }
  # a frame's columns are bound into a matrix only for the updates that read
  # their values: a partial one, and one of a hazard fit, whose period column
  # is compared
  model <- samplerFields(sampler)$modelHeld
  numRows <- dataNumObservations(held)
  denseColumns <- layoutIsDenseColumns(held@layout)
  currentX <- if (!is.null(standIn)) {
    standIn
  } else if (denseColumns && !partialUpdate && is.null(model@hazard.periods)) {
    predictorShape(held)
  } else {
    dataPredictors(held)
  }

  # A sparse design - a pure dgCMatrix or a mixed dense/sparse container -
  # accepts column-granular and whole-matrix mutation, maintained R-side by
  # installPredictorColumns rather than by the dense branch's pointer swap;
  # only per-observation replacement of a sparse-backed column stays fixed at
  # creation. Read before the predictors are swapped.
  sparseSource <- predictorSourceIsSparse(currentX)

  # no BCF pre-check on the partial path either: the session's cell guard
  # caches every forest, pruned to the trees the column can move, so a row
  # installs only if it empties no leaf anywhere and a two-forest sampler
  # takes it
  given <- NULL
  ignored <- NULL
  column <- resolveColumnIndex(currentX, column, "current X")
  if (!is.null(column)) {
    column <- checkColumnRange(coerceOrError(column, "integer"), currentX)
    x <- codeColumnUpdate(currentX, x, column, "$setPredictor")
  } else if (isColumnTable(x)) {
    given <- x
    x <- readSetterFrame(currentX, x)
    fields <- samplerFields(sampler)
    taken <- fields$columnsTaken
    # not worked out for each call of a loop
    if (!isTRUE(taken) && !identical(names(given), taken)) {
      ignored <- columnsLeftOut(given, currentX)
      if (length(ignored) == 0L) {
        fields$columnsTaken <- names(given)
      }
    }
  } else {
    refuseMatrixOfCodes(x, currentX, "'x'")
    x <- matchMatrixColumns(currentX, x, "$setPredictor")
  }

  # a triplet, row-compressed, symmetric, triangular, logical or pattern
  # sparse argument becomes the dgCMatrix the sparse path takes, rather than
  # densifying below
  x <- asDgCMatrix(x)

  ptr <- samplerPointer(sampler)

  if (partialUpdate) {
    if (is.null(column)) {
      stop("partial updates require a single 'column' to be specified")
    }
    if (length(column) != 1L) {
      stop("partial updates can only be applied to a single column")
    }
    # a CSC-backed column's rank storage cannot take a cell-at-a-time write
    # without an O(nnz) shift per cell; a DENSE-backed column of a mixed design
    # can, and is the motivating IRT latent case, so the refusal is per
    # column rather than per design
    if (predictorColumnIsSparseBacked(currentX, column)) {
      stop(
        "a sparse column cannot be updated one row at a time; replace the ",
        "whole column instead"
      )
    }
    if (updateCutPoints != "none") {
      stop("partial updates cannot also update cut points")
    }
    if (updateStandardization) {
      stop("partial updates cannot also update the standardization")
    }

    x <- as.double(x)
    refusePeriodUpdate(
      model,
      currentX,
      x,
      column,
      "$setPredictor: "
    )
    # the engine keeps no predictor matrix, so maintain the predictors R-side
    # for the observations the scan installed; install by reference - the merge
    # starts from the old column and overwrites only the installed rows
    refuseLostColumn(sampler, before, x, column)
    new <- newPredictors(sampler, held, computedReads(held, column))
    old <- waitingColumn(held, column)
    holdInterrupts(sampler = sampler, store = store, {
      installed <- .Call(
        C_dbarts_bartcore_updatePredictorPerObservation,
        ptr,
        namesOnlyData(held),
        x,
        as.integer(column)
      )
      if (!identical(old[installed], x[installed])) {
        new$data <- absorbPredictors(
          new$data,
          installPredictorColumns(currentX, installed, column, x[installed]),
          column
        )
        putNewPredictors(sampler, new)
      }
      recordColumnFlags(sampler, ptr)
    })
    followAtRows(sampler, before)
    return(list(value = installed, visible = TRUE, kept = NULL))
  }

  forceUpdate <- if (is.null(forceUpdate)) {
    is.null(column)
  } else {
    # "partial" took its own path above; what remains is a flag
    if (
      !(is.logical(forceUpdate) || is.numeric(forceUpdate)) ||
        length(forceUpdate) != 1L ||
        is.na(forceUpdate)
    ) {
      stop("'forceUpdate' must be TRUE, FALSE or \"partial\"", call. = FALSE)
    }
    as.logical(forceUpdate)
  }
  updateCutPoints <- cutPointRuleCodes[[updateCutPoints]]
  # a hazard fit's subjects, counted over the rows in, which the update
  # leaves as they are, before anything moves
  units <- rowSetterUnits(
    sampler,
    dataWeights(held),
    dataActive(held),
    updateStandardization,
    "$setPredictor: "
  )
  tooFew <- if (!is.null(units)) TRUE

  # no BCF pre-check here either: a transactional whole-matrix or column
  # update revalidates every forest and rolls the whole change back if any
  # leaf of any tree of any forest would empty, so a two-forest sampler takes
  # it - the same as the per-observation session above.

  # dim(), not is.matrix(): the latter is FALSE for every Matrix class, so a
  # transposed dgCMatrix argument (same total length, wrong shape) fell
  # through to the length-only check below and was silently reinterpreted
  # column-major
  xDim <- dim(x)
  if (is.null(column)) {
    if (!is.null(xDim)) {
      if (xDim[2L] != ncol(currentX)) {
        stop(
          "dimension of x must be equal to ",
          ncol(currentX),
          ": a full update takes one column per predictor, and 'column' ",
          "updates one"
        )
      }
      if (xDim[1L] != numRows) {
        stop("dimension of x must be equal to ", numRows)
      }
    } else if (length(x) != numRows * ncol(currentX)) {
      stop("'x' must have length ", numRows * ncol(currentX))
    }
    # a sparse-valued argument onto a sparse-backed design rides to the bridge
    # as supplied: the bridge hands its sparse columns to the engine as stored
    # entries, under the store's own implicit rule. Every other argument - a
    # plain vector or a sparseVector - keeps the as.double path, as does a
    # plain-matrix design.
    if (!(sparseSource && predictorSourceIsSparse(x))) {
      # matrix(as.double(x), ...) strips every attribute, so the incoming
      # dimnames would otherwise vanish; carry them onto the replacement,
      # falling back to the sampler's current names when x supplies none -
      # the shapes already agree by the checks above
      xDimnames <- dimnames(x)
      x <- if (!is.null(xDim)) {
        matrix(as.double(x), xDim[1L])
      } else {
        matrix(as.double(x), numRows)
      }
      dimnames(x) <- if (!is.null(xDimnames)) {
        xDimnames
      } else {
        dimnames(currentX)
      }
      # the design's builder attributes describe its columns, which a
      # replacement of the rows does not change. A re-creation reads a
      # factor's declared levels from them, and counting levels from the
      # codes instead comes up short when the new rows miss the top one,
      # leaving the sampler's own state unbuildable on its copy or reload.
      for (name in predictorAttrNames) {
        if (is.null(attr(x, name))) {
          attr(x, name) <- attr(currentX, name)
        }
      }
    }
    refusePeriodUpdate(
      model,
      currentX,
      x,
      NULL,
      "$setPredictor: "
    )
    # a container takes the replacement columns BEFORE the engine is asked, as
    # below. A replaced sparse column stays sparse: the engine and the splice
    # both keep only the entries that differ from its implicit value.
    newX <- if (sparseSource) {
      installPredictorColumns(currentX, NULL, seq_len(ncol(currentX)), x)
    } else {
      x
    }
  } else {
    # length() counts a container's fields rather than its cells, so the shape
    # check reads dim() wherever the argument carries one; only a dimensionless
    # argument falls back to the total-length check
    if (!is.null(xDim)) {
      if (xDim[2L] != length(column)) {
        stop("'x' must have ", length(column), " column(s)")
      }
      if (xDim[1L] != numRows) {
        stop("'x' must have ", numRows, " row(s)")
      }
    } else if (length(x) != numRows * length(column)) {
      stop("'x' must have length ", numRows * length(column))
    }
    if (!(sparseSource && predictorSourceIsSparse(x))) {
      x <- as.double(x)
    }
    refusePeriodUpdate(
      model,
      currentX,
      x,
      column,
      "$setPredictor: "
    )
    # a column of the matrix interface's matrix or of a matrix term is
    # recorded, not written: writing it copies the whole matrix
    defer <- is.double(x) && columnsDefer(held, column)
    # A container alone is built BEFORE the engine is asked: a CSC-backed
    # column's install rewrites the container's sparse slots, and a throw there
    # after acceptance would leave the predictors describing the old design
    # (sampler re-creation after save/load reads it). A column recorded, or
    # written into a dense one's place, has no such step and waits.
    newX <- if (!defer && !denseColumns) {
      installPredictorColumns(currentX, NULL, column, x)
    }
  }

  # the engine copies the values and keeps no predictor matrix, so the
  # predictors are the sampler's to write, once the engine has accepted them:
  # an update it rolls back leaves both as they were. A forced one is accepted
  # or refused with an error. What is written is made first, so that where it
  # cannot be nothing has changed.
  updated <- if (is.null(column)) {
    putWholePredictors(held, newX)
  } else if (defer) {
    deferColumns(held, column, x)
  } else if (denseColumns) {
    dropPending(writeColumns(held, column, x), column)
  } else {
    dropPending(absorbPredictors(held, newX, column), column)
  }
  new <- newPredictors(
    sampler,
    updated,
    changedReads(held, updated, column, given)
  )
  # as are the test rows that follow the training rows
  followed <- if (!is.null(before)) {
    followedSet(sampler, before, foldPending(new$data))
  }
  holdInterrupts(sampler = sampler, store = store, {
    updateSuccessful <- if (is.null(column)) {
      .Call(
        C_dbarts_bartcore_setPredictor,
        ptr,
        namesOnlyData(held),
        x,
        forceUpdate,
        updateCutPoints,
        updateStandardization,
        tooFew
      )
    } else {
      .Call(
        C_dbarts_bartcore_updatePredictor,
        ptr,
        namesOnlyData(held),
        x,
        column,
        forceUpdate,
        updateCutPoints,
        updateStandardization,
        tooFew
      )
    }
    if (isTRUE(updateSuccessful)) {
      putNewPredictors(sampler, new)
      if (!is.null(followed)) {
        putAtSet(sampler, followed, keeps = TRUE)
      }
    }
    recordColumnFlags(sampler, ptr)
    # a grid or a standardization derived again for the new values is the
    # sampler's record, written where a call could have derived one
    if (
      updateCutPoints != cutPointRuleCodes[["none"]] || updateStandardization
    ) {
      recordDerived(sampler, ptr)
    }
  })
  # the leaf covariates whose numbers were kept, the rows in holding too
  # little of them, named where the bridge says to warn now
  kept <- attr(updateSuccessful, "standardization.kept", exact = TRUE)
  if (!isTRUE(attr(updateSuccessful, "warn", exact = TRUE))) {
    kept <- NULL
  }
  attributes(updateSuccessful) <- NULL

  # a forced update always installs, and what it returns says nothing of
  # validity (dec-B310): NULL, invisibly, as 0.9-34's did
  list(
    value = if (!forceUpdate) updateSuccessful,
    visible = !forceUpdate,
    kept = if (!is.null(kept)) {
      leafCovariateLabels(model, currentData(sampler))[kept]
    },
    units = units,
    ignored = ignored
  )
}

# The response conduits' updateScale: a single TRUE or FALSE. NA or 1 would
# otherwise skip the isTRUE pre-checks below and reach the engine as a
# different answer than the R side acted on.
checkUpdateScale <- function(updateScale) {
  checkFlag(updateScale, "updateScale")
}

# updateStandardization on setPredictor, setWeights and setActiveRows, by the
# same rule as updateScale; setData's, which may be NULL, is resolved apart.
checkUpdateStandardization <- function(updateStandardization) {
  checkFlag(updateStandardization, "updateStandardization")
}

bartcoreSamplerSetResponse <- function(
  sampler,
  y,
  updateScale = FALSE,
  status = NULL,
  store = FALSE
) {
  # before the data are read: a value computed from the sampler can write them
  force(status)
  # first: an engine made again here folds what the data hold pending
  ptr <- samplerPointer(sampler)
  held <- heldData(sampler)
  n <- length(dataResponse(held))
  # a pair of successes and failures is a binomial sampler's response, which
  # reaches here only from a sampler that is not one
  if (is.matrix(y) && ncol(y) == 2L) {
    stop(
      "y must be of length equal to ",
      n,
      ", one value per observation; a two-column y, the successes and ",
      "failures of a binomial response, is not this sampler's response"
    )
  }
  y <- as.double(valuePerRow(y, "y", n, single = FALSE))
  # another length is the bridge's to refuse
  if (length(y) == n && !farFromOverflow(y, dataOffset(held))) {
    # an infinite value is refused as creation refuses one: it leaves sigma and
    # every fit NaN, even after the response is put back
    refuseNonFinite(y, "response")
    refuseResponseOverflow(
      y,
      dataOffset(held),
      dataWeights(held),
      dataActive(held)
    )
  }
  if (!is.null(status)) {
    status <- as.double(status)
    if (anyNA(status)) {
      stop("survival status cannot be NA")
    }
  }
  if (updateScale) {
    refuseAmplitudeMutation(
      sampler,
      "setResponse(updateScale = TRUE)",
      "every forest keeps its leaf calibration stated against the scale ",
      "fixed at creation; use updateScale = FALSE instead"
    )
  }
  # validate (the C length, family and support checks) before installing, so a
  # rejected y or status never leaves the response or the status holding the bad
  # replacement
  holdInterrupts(sampler = sampler, store = store, {
    scaleKept <- .Call(
      C_dbarts_bartcore_setResponse,
      ptr,
      y,
      updateScale,
      status
    )
    dataResponse(held) <- y
    if (!is.null(status)) {
      # re-creation after save and load rebuilds the sampler from the control,
      # model and data it holds, so the status it reads must be the current
      # one, as the response is
      dataStatus(held) <- status
    }
    putHeldData(sampler, held)
    if (updateScale) {
      recordResponseRange(sampler, ptr)
    }
  })
  invisible(scaleKept)
}

## Raised by the setters that re-derive as their last act, so a warning
## turned into an error leaves the object and its stored state agreeing with
## the engine. 'first' is the bridge's answer: TRUE on the sampler's first
## re-derivation that kept the scale or a leaf covariate's numbers, FALSE on
## every other call. 'covariates', the labels of the leaf covariates kept,
## gives the leaf's words; with 'scale', the response's scale kept and every
## covariate with it, one text naming the response as the cause and the
## covariates beside its scale, as the creation's fallback names them; NULL
## the response's words alone. 'units', a hazard fit's subjects counted
## where fewer than two are in (likelihoodUnits), every covariate kept for
## it, counts them in the leaf's words.
warnScaleKept <- function(
  first,
  covariates = NULL,
  scale = is.null(covariates),
  units = NULL
) {
  if (!isTRUE(first)) {
    return(invisible(NULL))
  }
  if (!scale && !is.null(units)) {
    warnClassed(
      "dbartsScaleFallbackWarning",
      fewRowsInLead(units$n, units$numIn, subjects = TRUE),
      ", so ",
      leafCentersAndScales(covariates),
      " are kept as they were (said once per sampler)"
    )
  } else if (scale) {
    warnClassed(
      "dbartsScaleFallbackWarning",
      fewValuesLead(),
      ", so ",
      scalesNamed(
        if (!is.null(covariates)) leafCentersAndScales(covariates),
        range = TRUE
      ),
      " are kept as they were (said once per sampler)"
    )
  } else {
    several <- length(covariates) > 1L
    warnClassed(
      "dbartsScaleFallbackWarning",
      "over the rows in the likelihood, ",
      if (several) {
        paste0(
          "each of the leaf covariates ",
          paste(covariates[-length(covariates)], collapse = ", "),
          " and ",
          covariates[[length(covariates)]]
        )
      } else {
        paste0("the leaf covariate ", covariates)
      },
      " holds one value, no observed value, values whose spread about ",
      "their center is under 64 times machine precision of their size ",
      "(||z - center|| < 64 * .Machine$double.eps * ||z||), or values a ",
      "scale taken there cannot standardize, so ",
      if (several) "their centers and scales" else "its center and scale",
      " are kept as they were (said once per sampler)"
    )
  }
  invisible(NULL)
}

## warnScaleKept for a setter of rows, from the bridge's answer: TRUE on the
## sampler's first keep, carrying, where a leaf covariate was kept, their
## positions and whether the response's scale was kept with them; 'units' as
## rowSetterUnits answered the call.
warnRowsKept <- function(sampler, answer, units = NULL) {
  kept <- attr(answer, "standardization.kept", exact = TRUE)
  if (is.null(kept)) {
    return(warnScaleKept(answer))
  }
  warnScaleKept(
    isTRUE(as.vector(answer)),
    leafCovariateLabels(sampler$model, sampler$data)[kept],
    scale = isTRUE(attr(answer, "scale.kept", exact = TRUE)),
    units = units
  )
}

## What a row setter or setPredictor that re-derives a leaf covariate's
## standardization tells the engine (dec-B490, dec-B491): a hazard fit's
## subjects counted over 'weights' and the mask 'active' in force after the
## call, where fewer than two are in (tooFewUnitsIn), which keeps every
## covariate the call re-derives; NULL otherwise, the rows being the engine's
## to count, and where the leaf takes no covariate. 'prefix' names the caller.
rowSetterUnits <- function(
  sampler,
  weights,
  active,
  updateStandardization,
  prefix
) {
  if (!updateStandardization) {
    return(NULL)
  }
  leaf <- sampler$model@leaf.prior
  if (!methods::is(leaf, "dbartsLinearPrior")) {
    return(NULL)
  }
  units <- likelihoodUnits(
    sampler$model,
    currentData(sampler),
    active,
    prefix,
    weights = weights
  )
  if (tooFewUnitsIn(units)) units
}

bartcoreSamplerSetOffset <- function(
  sampler,
  offset,
  updateScale,
  store = FALSE
) {
  # before the data are read: a value computed from the sampler can write them
  force(offset)
  if (updateScale) {
    refuseAmplitudeMutation(
      sampler,
      "setOffset(updateScale = TRUE)",
      "every forest keeps its leaf calibration stated against the scale ",
      "fixed at creation; use updateScale = FALSE instead"
    )
  }
  # first: an engine made again here folds what the data hold pending
  ptr <- samplerPointer(sampler)
  held <- heldData(sampler)
  # the test offset is its own from the start, but for at() rows; a caller
  # whose test offset was the training one is told once that it stays behind,
  # comparing the two as they are, with what the flat C API has set of either
  isLeftBehind <- function(data) {
    identical(dataWritten(data, "offset.test"), "offset") &&
      !followsOffset(dataAt(data))
  }
  fromTraining <- isLeftBehind(held)
  if (fromTraining) {
    takeFlatSets(sampler, ptr)
    held <- heldData(sampler)
    fromTraining <- isLeftBehind(held)
  }
  y <- dataResponse(held)
  if (!is.null(offset)) {
    offset <- as.double(valuePerRow(offset, "offset", length(y)))
    if (length(offset) == 1L) {
      offset <- rep_len(offset, length(y))
    } else if (length(offset) != length(y)) {
      stop(
        "length of replacement offset is not equal to number of observations"
      )
    }
  }
  if (!farFromOverflow(y, offset)) {
    refuseNonFinite(offset, "'offset'")
    refuseResponseOverflow(y, offset, dataWeights(held), dataActive(held))
  }

  leftBehind <- fromTraining &&
    !is.null(held@offset.test) &&
    !identical(dataOffset(held), offset)
  # the engine copies the offset, so the mirror is installed only once the
  # engine has taken it: a refused swap leaves the offset what the live
  # sampler holds, which a save and load re-creates from
  holdInterrupts(sampler = sampler, store = store, {
    scaleKept <- .Call(C_dbarts_bartcore_setOffset, ptr, offset, updateScale)
    dataOffset(held) <- offset
    putHeldData(sampler, withFollowedOffset(held))
    if (updateScale) {
      recordResponseRange(sampler, ptr)
    }
  })

  list(scaleKept = scaleKept, leftBehind = leftBehind)
}

## Puts a sampler on a response range its caller states, as updateScale = TRUE
## puts it on one read from the response. The range is written on the data the
## sampler holds, which a copy, a reload and $setData go by.
bartcoreSamplerSetResponseRange <- function(sampler, range, store = FALSE) {
  if (samplerFields(sampler)$modelHeld@family %not_in% c("gaussian", "aft")) {
    stop(
      "$setResponseRange: only gaussian and aft (survival) samplers have a ",
      "response range"
    )
  }
  refuseAmplitudeMutation(
    sampler,
    "$setResponseRange",
    "every forest keeps its leaf calibration stated against the scale fixed ",
    "at creation"
  )
  width <- if (is.numeric(range) && length(range) == 2L) {
    range <- as.double(range)
    range[2L] - range[1L]
  }
  if (is.null(width) || !is.finite(width) || width <= 0) {
    stop(
      "'range' must be c(lower, upper), lower below upper, with a finite width"
    )
  }
  ptr <- samplerPointer(sampler)
  holdInterrupts(sampler = sampler, store = store, {
    .Call(C_dbarts_bartcore_anchor, ptr, range)
    recordResponseRange(sampler, ptr)
  })
  invisible(NULL)
}

## Said of the first $setOffset of a session that leaves behind a test offset
## taken from the training one, which 0.9-x moved with it.
warnTestOffsetKept <- function() {
  warnOnce(
    "testOffsetKept",
    "$setOffset changes the offset of the training rows only, and the test ",
    "rows keep theirs; in dbarts 0.9-x it changed both. Use $setTestOffset to ",
    "change the test rows' offset. Shown once per session.",
    class = "dbartsTestOffsetKeptWarning"
  )
}

## setData's choice for each value a sampler derives from its data, in the
## words the bridge reads (dec-B460): an argument given is followed, TRUE,
## "position" or "value" deriving and FALSE or "none" keeping the sampler's
## own; NULL takes the record the data object carries, by presence alone
## (dec-B458). One it lacks is derived, the grid's splits then moving by value
## as they always have, except the response's scale, which the sampler keeps,
## as setResponse keeps it.
setDataChoices <- function(
  newData,
  updateCutPoints,
  updateScale,
  updateStandardization
) {
  choose <- function(value, name, record, absent = "derive") {
    if (is.null(value)) {
      return(if (is.null(record)) absent else "record")
    }
    if (
      !(is.logical(value) || is.numeric(value)) ||
        length(value) != 1L ||
        is.na(value)
    ) {
      stop("'", name, "' must be TRUE, FALSE or NULL", call. = FALSE)
    }
    if (as.logical(value)) "derive" else "keep"
  }
  grid <- if (!is.null(updateCutPoints)) {
    matchCutPointRule(
      updateCutPoints,
      names(cutPointRuleCodes),
      "updateCutPoints"
    )
  } else if (is.null(dataCutPoints(newData))) {
    "value"
  } else {
    "record"
  }
  list(
    grid = grid,
    range = choose(
      updateScale,
      "updateScale",
      dataResponseRange(newData),
      absent = "keep"
    ),
    standardization = choose(
      updateStandardization,
      "updateStandardization",
      dataStandardization(newData)
    )
  )
}

## The count and the rule a sampler goes on with from a data object handed to
## $setData, what a later refresh derives by. What the object states wins. One
## carrying a grid brings what made it, an unstated rule reading as even. One
## stating nothing, and a call that keeps the grid in force, keep the sampler's.
takeDataCutSettings <- function(newData, own, carriesGrid, keepsGrid) {
  statesCount <- length(newData@n.cuts) > 0L && !anyNA(newData@n.cuts)
  if (!statesCount || keepsGrid) {
    newData@n.cuts <- own@n.cuts
  }
  if (!keepsGrid && dataStatesRule(newData)) {
    return(newData)
  }
  if (!keepsGrid && carriesGrid) {
    return(holdDataRule(newData))
  }
  newData@useQuantiles <- own@useQuantiles
  dataWritten(newData, "useQuantiles") <- dataWritten(own, "useQuantiles")
  newData
}

bartcoreSamplerSetData <- function(
  sampler,
  newData,
  updateCutPoints = NULL,
  updateScale = NULL,
  updateStandardization = NULL,
  store = FALSE
) {
  if (!inherits(newData, "dbartsData")) {
    stop("'data' must inherit from dbartsData")
  }
  # the engine reads, and the checks below read, the layout of a
  # block-holding object, which a sampler's own data are made into
  newData <- engineData(newData)
  refuseAmplitudeMutation(
    sampler,
    "setData",
    "every forest is calibrated against the data at creation; make a new ",
    "sampler instead"
  )
  # a hazard sampler's survival data are spread onto its own periods, as
  # dbarts() spreads them at creation, and are the rows from here on
  if (!is.null(sampler$model@hazard.periods)) {
    newData <- spreadSurvivalOnPeriods(newData, sampler)
  }
  # the data of a sampler of several forests are rows, as at dbarts(): a
  # sampler of one forest takes them with the bases and their records dropped
  if (dataHasBases(newData)) {
    newData <- installFitBases(newData, NULL)
  }
  newData <- withoutTestBases(newData)
  # a record that names levels for a block the data lack is
  # refused before anything is stored, as it is where a sampler is made, and
  # so are derived values recorded in a form that fits no data, held to the
  # columns once they are in the sampler's order
  checkBasisRecord(newData)
  refuseUnnamedPeriod(
    newData,
    !is.null(sampler$model@hazard.periods),
    "$setData"
  )
  if (ncol(dataPredictors(newData)) != ncol(dataPredictors(sampler$data))) {
    stop("$setData: requires the same predictors")
  }
  if (samplerCarriesCounts(sampler)) {
    newData <- takeDataCounts(sampler, newData)
  }
  newData <- restateCount(newData, !is.null(sampler$model@hazard.periods))
  newData <- alignDataFactorLevels(newData, sampler$data)
  # the columns are the sampler's once aligned, by name or else by position,
  # so a standardization is matched to its leaf covariates by the sampler's
  # names
  newData <- readDerivedRecord(
    newData,
    sampler$model,
    leafCovariateNames(sampler$model, sampler$data)
  )
  # an ordered factor's cut points are fixed by its levels, which the
  # sampler's record holds, so other ones hide a mistake, whatever the call
  # takes
  refuseCarriedOrderedGrid(newData, list(cutPoints = sampler$data@cutPoints))
  # read off the checked record: a standardization the leaves take nothing
  # from is NULL there, and derives
  choices <- setDataChoices(
    newData,
    updateCutPoints,
    updateScale,
    updateStandardization
  )
  newData <- takeDataCutSettings(
    newData,
    sampler$data,
    !is.null(dataCutPoints(newData)),
    choices$grid == "none"
  )
  # a record the call does not take is not handed on; the sampler's own is
  # written after it
  if (choices$grid != "record") {
    newData@cutPoints <- NULL
  }
  if (choices$range != "record") {
    newData@response.range <- NULL
  }
  if (choices$standardization != "record") {
    newData@standardization <- NULL
  }
  newData@forest.calibration <- NULL

  newData@sigma <- sampler$data@sigma
  # the censoring status the sampler was created with stays its own
  dataStatus(newData) <- dataStatus(sampler$data)

  # a latent family's 0/1 weights name the rows in the data set: they ride
  # the replacement, which the engine composes with any mask installed after
  # the swap (the swap clears the one in force, n possibly changing); the
  # bridge hands the engine none where they are all ones
  if (
    isMaskedWeightFamily(sampler$model@family) && !is.null(dataWeights(newData))
  ) {
    w <- dataWeights(newData)
    if (identical(sampler$model@family, "nbinom")) {
      refuseNonCountFamilyWeights(w, "nbinom")
    } else if (anyNA(w) || any(w != 0 & w != 1)) {
      stop(
        sampler$model@family,
        " models do not support case weights other than 0 and 1, which mark ",
        "rows in and out of the likelihood: a weighted truncated-normal ",
        "latent likelihood is not a coherent model"
      )
    }
  }

  refuseDataOverflow(newData)

  ptr <- sampler$getPointer()
  # a hazard fit's subjects in, which the engine cannot count, refused before
  # anything moves where the rows do not say who they belong to
  mask <- dataActive(newData)
  tooFew <- tooFewUnitsIn(likelihoodUnits(
    sampler$model,
    newData,
    mask,
    "$setData: "
  ))

  framed <- samplerFrameData(
    newData,
    length(sampler$model@hazard.periods)
  )
  holdInterrupts(sampler = sampler, store = store, {
    # the engine takes the data first: refused, the record is left as it was
    .Call(
      C_dbarts_bartcore_setData,
      ptr,
      newData,
      choices$grid,
      choices$range,
      choices$standardization,
      if (!is.null(mask)) as.double(mask),
      if (tooFew) TRUE
    )
    linkTestRows(ptr, framed)
    sampler$dataHeld <- framed
    # the records are the sampler's, whatever the object handed in carried
    recordColumnFlags(sampler, ptr)
    records <- .Call(C_dbarts_bartcore_derivedRecords, ptr, TRUE)
    recordDerived(sampler, ptr, records)
    sampler$control <- mirrorControl(
      sampler$control,
      sampler$model,
      sampler$data
    )
    # the swap cleared whatever mask was in force; the data's own, which a
    # sampler's data carry, goes in after it and moves no scale, the swap
    # having read any it derived over the rows the mask keeps
    if (!is.null(mask)) {
      bartcoreSamplerSetActiveRows(sampler, mask, FALSE)
    }
  })
  # a derived range and a derived standardization are read as creation reads
  # them. Whether either had too little to read, and so was read from every
  # row, is the caller's to say, last: the record and the stored state are
  # still the replaced data's here
  invisible(list(
    range = choices$range == "derive" &&
      scaleRowsFallBack(newData, sampler$model@family, mask, warn = FALSE),
    leaf = leafFromAllRows(sampler, records)
  ))
}

## The labels of the leaf covariates whose center and scale the engine just
## read from every row, fewer than two rows being in the likelihood or fewer
## than two distinct response values, from its records
## (C_dbarts_bartcore_derivedRecords); empty where none was.
leafFromAllRows <- function(sampler, records) {
  flags <- records$standardization.all.rows
  if (is.null(flags)) {
    return(character())
  }
  leafCovariateLabels(sampler$model, sampler$data)[flags]
}

## A data object built from a Surv response (its time and status are in its
## survival slot), expanded onto a hazard sampler's own periods as dbarts() expands
## at creation: one row per period at risk, the period column last and ordinal,
## the offset and weights repeated per subject, held-out subjects at every
## period, and the names and the na.action record restated over the rows. A
## time past the last period leaves its subject at risk through every period
## with no event, as at creation for a subject out of the likelihood. A data
## object with no survival response is returned as it is. The memory of the
## sampler's runs over the rows is projected and warned of before they are
## built, as at creation, from the sampler's control and its trees.
spreadSurvivalOnPeriods <- function(data, sampler) {
  survival <- data@survival
  if (is.null(survival)) {
    return(data)
  }
  status <- survival$status
  periods <- sampler$model@hazard.periods
  ptr <- sampler$getPointer()
  numTrees <- sum(vapply(
    seq_len(bartcoreNumForests(ptr)) - 1L,
    function(forest) bartcoreForestTreeCount(ptr, forest),
    0L
  ))
  time <- survival$time
  timeOmitted <- survival$omitted
  data@survival <- NULL
  termVars <- predictorVariables(data)
  if ("period" %in% termVars) {
    stop(
      "$setData: a hazard fit appends its own 'period' column; rename the ",
      "predictor 'period'",
      call. = FALSE
    )
  }
  expansion <- expandDiscreteTimeHazard(
    dataPredictors(data),
    time,
    status,
    hazardRunSettings(sampler$control, numTrees, setData = TRUE),
    offset = dataOffset(data),
    weights = dataWeights(data),
    periods = periods,
    n.test = dataNumTestRows(data)
  )
  dataPredictors(data) <- expansion$x
  data@varTypes <- c(data@varTypes, ORDINAL_VARIABLE)
  dataResponse(data) <- expansion$y
  dataOffset(data) <- expansion$offset
  dataWeights(data) <- expansion$weights
  K <- length(periods)
  names <- hazardRowNames(
    dataRowNames(data, "train"),
    expansion$subject,
    dataRowNames(data, "test"),
    K
  )
  if (!is.null(data@na.action)) {
    omitted <- hazardOmittedRows(
      data@na.action,
      timeOmitted,
      expansion,
      dataRowNames(data, "train")
    )
    data@na.action <- omitted$record
    names$train <- omitted$names
  }
  data <- expandHazardTest(data, K)
  data <- setDataRowNames(data, "train", names$train)
  setDataRowNames(data, "test", names$test)
}

## A hazard fit's subject for each person-period row, as the expansion lays
## the rows out: each subject's rows together, at periods 1, 2, 3 and on in
## the period column, the data's last, so that a subject starts at its row at
## period 1; NULL off a hazard fit. Rows laid out otherwise are refused
## (refuseHazardLayout); 'prefix' opens the refusal.
hazardRowSubjects <- function(model, data, prefix = "") {
  column <- hazardPeriodColumn(model, dataPredictors(data))
  if (is.null(column)) {
    return(NULL)
  }
  period <- as.vector(dataPredictors(data)[, column])
  refuseHazardLayout(period, prefix)
  cumsum(period == 1)
}

## A hazard fit's period column, the last of 'x'; NULL off a hazard fit.
hazardPeriodColumn <- function(model, x) {
  if (is.null(model@hazard.periods)) {
    return(NULL)
  }
  ncol(x)
}

## Refuses, before anything moves, a predictor update that changes a hazard
## fit's period column: the column is dbarts()'s expansion of each subject's
## time at risk, set with the response, so an update takes it only where every
## occurrence of it among 'columns', every column where NULL, holds the values
## in force; a changed history goes through setData. 'x' holds the new values
## of 'columns' of 'currentX', as a matrix or as one vector column after column.
## A vector of another length is no update of 'columns': the door's own length
## check refuses it, in its own words, before anything moves.
refusePeriodUpdate <- function(model, currentX, x, columns, prefix) {
  periodColumn <- hazardPeriodColumn(model, currentX)
  if (is.null(periodColumn)) {
    return(invisible(NULL))
  }
  n <- nrow(currentX)
  width <- if (is.null(columns)) ncol(currentX) else length(columns)
  if (is.null(dim(x)) && length(x) != n * width) {
    return(invisible(NULL))
  }
  occurrences <- if (is.null(columns)) {
    periodColumn
  } else {
    which(columns == periodColumn)
  }
  current <- as.vector(currentX[, periodColumn])
  for (k in occurrences) {
    values <- as.vector(
      if (is.null(dim(x))) x[(k - 1L) * n + seq_len(n)] else x[, k]
    )
    if (!isTRUE(all(values == current))) {
      stop(
        prefix,
        "the period column of a hazard fit is its expansion of each ",
        "subject's time at risk, set with the response, so it can only be ",
        "handed back unchanged; replace the data with setData to change it",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## Refuses a hazard fit's period column out of the expansion's layout, each
## subject's rows together at periods 1, 2, 3 and on, which every reader of a
## fit's rows takes them in (the subject count, partial dependence's default
## time, survivalProbabilities), naming the first row out of it, 'prefix'
## opening the text.
refuseHazardLayout <- function(period, prefix = "") {
  if (length(period) == 0L) {
    return(invisible(NULL))
  }
  laidOut <- c(
    period[1L] == 1,
    period[-1L] == 1 | period[-1L] == period[-length(period)] + 1
  )
  row <- match(FALSE, laidOut %in% TRUE)
  if (is.na(row)) {
    return(invisible(NULL))
  }
  stop(
    prefix,
    "the rows of a hazard fit's data hold each subject's rows together, at ",
    "periods 1, 2, 3 and on in order, as dbarts() expands them, which is ",
    "how its subjects are counted; row ",
    row,
    " is at period ",
    period[row],
    if (row == 1L) {
      ", not 1"
    } else {
      paste0(" after a row at period ", period[row - 1L])
    },
    call. = FALSE
  )
}

## What a creation, a setData, a row setter or setPredictor counts in the
## likelihood for the trigger of dec-B485: the rows of positive weight, under
## 'weights', that the mask 'active' keeps, or, under a hazard fit, the
## subjects with such a row (dec-B489). 'n' is the rows or the subjects,
## 'numIn' those in, 'allIn' whether every row is; 'prefix' opens a refusal of
## rows whose subjects cannot be counted (hazardRowSubjects).
likelihoodUnits <- function(
  model,
  data,
  active,
  prefix = "",
  weights = dataWeights(data)
) {
  n <- length(dataResponse(data))
  rowsIn <- rowsInLikelihood(weights, active, n)
  subject <- hazardRowSubjects(model, data, prefix)
  if (is.null(subject)) {
    return(list(n = n, numIn = sum(rowsIn), subjects = FALSE))
  }
  list(
    n = length(unique(subject)),
    numIn = length(unique(subject[rowsIn])),
    allIn = all(rowsIn),
    subjects = TRUE
  )
}

## Whether the engine is told that fewer than two of a hazard fit's subjects
## are in: a creation or a setData that derives then reads every row, however
## many periods they span, and a row setter or setPredictor that re-derives
## keeps every covariate it re-derives (dec-B490, dec-B491); the rows the
## engine counts itself. A fit of one subject with every row in has nothing
## left out to fall back from, as one row of a one-row store has not, and is
## not told; with any of its rows out it is, as any other fit.
tooFewUnitsIn <- function(units) {
  units$subjects && units$numIn < 2L && !units$allIn
}

## A leaf covariate as a message names it: its column's name, quoted, where it
## has a usable one, or its column's position.
leafCovariateLabels <- function(model, data) {
  columns <- model@leaf.prior@columns
  names <- colnames(dataPredictors(data))[columns]
  if (is.null(names)) {
    names <- rep_len(NA_character_, length(columns))
  }
  ifelse(
    !is.na(names) & nzchar(names),
    paste0('"', names, '"'),
    paste("in column", columns)
  )
}

## The leaf covariates' part of a fallback text, "the center and scale of
## x1" or of several, an unnamed column being "the leaf covariate in column j".
leafCentersAndScales <- function(leaf) {
  leaf <- sub("^in column", "the leaf covariate in column", leaf)
  if (length(leaf) == 1L) {
    return(paste0("the center and scale of ", leaf))
  }
  paste0(
    "the centers and scales of ",
    paste(leaf[-length(leaf)], collapse = ", "),
    " and ",
    leaf[[length(leaf)]]
  )
}

## 'rowsIn of n units are in it', the count a fallback text gives, singular
## where one is in or the fit has one.
countInLikelihood <- function(rowsIn, n, unit) {
  paste0(
    rowsIn,
    " of ",
    n,
    " ",
    unit,
    if (n != 1L) "s",
    if (rowsIn == 1L || n == 1L) " is in it" else " are in it"
  )
}

## Whether a fallback reads a leaf covariate's or a basis's numbers from every
## row at its weight's count, a weight of 0 read as 1, rather than from every
## row alike: weights read as counts, not all 0 and 1 (which read as the mask
## does there). A gaussian sampler's response scale and prior center are a
## range, read from every row alike; an nbinom sampler's center reads the
## counts too (fallbackCountsRange). A binomial row's count is its trials
## times its weight ('counts', the data object's successes and failures),
## and the answer is then "trials", which the text names.
fallbackCountsRows <- function(model, weights, counts = NULL) {
  if (identical(model@family, "logistic") && !is.null(counts)) {
    rowCounts <- as.double(rowSums(counts)) *
      (if (is.null(weights)) 1 else weights)
    return(
      if (any(rowCounts != 0 & rowCounts != 1, na.rm = TRUE)) {
        "trials"
      } else {
        FALSE
      }
    )
  }
  identical(model@weights.type, "frequency") &&
    !(model@family %in% c("probit", "ordinal")) &&
    holdsCounts(weights)
}

## Whether weights read as counts hold one other than 0 and 1.
holdsCounts <- function(weights) {
  !is.null(weights) && any(weights != 0 & weights != 1, na.rm = TRUE)
}

## Whether a fallback reads the response's center from every row at its
## weight's count, as fallbackCountsRows reads a leaf's numbers: nbinom's,
## whose weights are always counts.
fallbackCountsRange <- function(family, weights) {
  identical(family, "nbinom") && holdsCounts(weights)
}

## Where a fallback text says numbers are taken from, at the rows' counts:
## their weights', or, where 'counted' is "trials", a binomial's trials
## times its weights.
atTheirCounts <- function(from, counted = TRUE) {
  if (identical(counted, "trials")) {
    return(paste0(
      from,
      " at their trials times their weights, a count of 0 read as 1"
    ))
  }
  paste0(from, " at their weights' counts, a weight of 0 read as 1")
}

## Where a fallback text says numbers are taken from: all n rows, or the
## fit's one.
takenFromAll <- function(n, unit = "observation") {
  if (n == 1L) paste0("the fit's one ", unit) else paste0("all ", n)
}

## What leaves rows out of the likelihood, for a fallback text to name:
## "weights" where the mask 'active' (NULL for none) puts out no row of
## positive weight, "mask" where no weight is 0, and "both".
rowsOutBy <- function(weights, active, n) {
  weighted <- rowsInLikelihood(weights, NULL, n)
  if (sum(rowsInLikelihood(weights, active, n)) == sum(weighted)) {
    "weights"
  } else if (all(weighted)) {
    "mask"
  } else {
    "both"
  }
}

## The opening of a fallback text where fewer than two rows are in the
## likelihood and nothing is read from the response: 'rowsIn' of 'n', 0 or 1,
## counted as 'outBy' names what leaves the others out (rowsOutBy); with
## 'subjects', a hazard fit's subjects, as its periods' warning counts them.
fewRowsInLead <- function(n, rowsIn, outBy = "weights", subjects = FALSE) {
  one <- rowsIn == 1L
  if (subjects) {
    return(paste0(
      if (one) "one subject is" else "no subject is",
      " in the likelihood (",
      countInLikelihood(rowsIn, n, "subject"),
      ")"
    ))
  }
  singular <- one || n == 1L
  has <- if (singular) "has" else "have"
  is <- if (singular) "is" else "are"
  paste0(
    if (one) "one observation is" else "no observation is",
    " in the likelihood (",
    rowsIn,
    " of ",
    n,
    " ",
    switch(
      outBy,
      weights = paste(has, "a positive weight"),
      mask = paste(is, "kept by the active-row mask"),
      both = paste(
        has,
        "a positive weight and",
        is,
        "kept by the active-row mask"
      )
    ),
    ")"
  )
}

## The opening of a text where the rows in the likelihood hold fewer than two
## distinct values of the response: 'rowsIn' of 'n' observations, or with no
## count where 'n' is NULL.
fewValuesLead <- function(n = NULL, rowsIn = NULL) {
  paste0(
    "fewer than two distinct values of the response are in the likelihood",
    if (!is.null(n)) {
      paste0(" (", countInLikelihood(rowsIn, n, "observation"), ")")
    }
  )
}

## The numbers such a text names, as a sentence lists them: with 'range' the
## response's scale and the prior's center, and the starting sigma where
## 'sigma'; then 'what', the words for a leaf's or a basis's, NULL for none.
scalesNamed <- function(what, range, sigma = FALSE) {
  joinNames(c(
    if (range) {
      c(
        "the response's scale",
        "the prior's center",
        if (sigma) "the starting sigma"
      )
    },
    what
  ))
}

## The text that numbers were read from every row, or hazard subject, of a
## fit's 'n' because of 'lead' (fewValuesLead, fewRowsInLead). 'what',
## 'range' and 'sigma' name them (scalesNamed); 'one' says that 'what' is a
## single number. 'counted' says those of 'what' were read from each row at its
## count (fallbackCountsRows), and 'countedRange' the same of the others
## (fallbackCountsRange), which has those of 'what' read so too; where only
## 'what' was, it is given apart.
readFromAllText <- function(
  lead,
  n,
  what = NULL,
  range = FALSE,
  sigma = FALSE,
  one = FALSE,
  counted = FALSE,
  countedRange = FALSE,
  unit = "observation"
) {
  from <- function(counted) {
    all <- takenFromAll(n, unit)
    if (isFALSE(counted)) all else atTheirCounts(all, counted)
  }
  apart <- range && !is.null(what) && !isFALSE(counted) && !countedRange
  paste0(
    lead,
    ", so ",
    scalesNamed(if (!apart) what, range, sigma),
    if (one && !range) " is" else " are",
    " taken from ",
    from(if (range) countedRange else counted),
    if (apart) paste0(", and ", what, " from ", from(counted))
  )
}

## The warning that the rows in the likelihood left too little to read a
## scale from, so numbers were taken from all n rows, raised once for a
## creation or a setData: 'range' where the response's scale and the prior's
## center were, of 'rowsIn' rows in, and 'leaf' the labels of the leaf
## covariates whose center and scale were, which happens only where fewer
## than two rows are in or fewer than two distinct response values are. One
## text names both; the leaf's alone counts its 0 or 1 rows in as 'outBy'
## says (rowsOutBy), or a hazard fit's subjects where 'subjects', 'n' and
## 'rowsIn' then counting subjects (fewRowsInLead). 'periods', a hazard fit's
## warning that its periods were taken from every subject, folds the leaf's
## into its own. 'counted' and 'countedRange' are readFromAllText's.
## 'response' says the family reads the response: where the data record its
## scale, the leaf's numbers still follow its distinct values, and the text
## names them alone. 'sigmaFromRows' says the starting sigma was estimated
## from every row too.
warnRowsFallBack <- function(
  n,
  rowsIn,
  range,
  leaf,
  periods = NULL,
  response = range,
  outBy = "weights",
  subjects = FALSE,
  counted = FALSE,
  countedRange = FALSE,
  sigmaFromRows = FALSE
) {
  if (!is.null(periods) && length(leaf) > 0L) {
    periods$message <- sub(
      "the hazard periods are taken",
      paste("the hazard periods and", leafCentersAndScales(leaf), "are taken"),
      conditionMessage(periods),
      fixed = TRUE
    )
    leaf <- character()
  }
  if (!is.null(periods)) {
    warning(periods)
  }
  if (!range && length(leaf) == 0L) {
    return(invisible(NULL))
  }
  warnClassed(
    "dbartsScaleFallbackWarning",
    readFromAllText(
      if (response) {
        fewValuesLead(n, rowsIn)
      } else {
        fewRowsInLead(n, rowsIn, outBy, subjects)
      },
      n,
      if (length(leaf) > 0L) leafCentersAndScales(leaf),
      range = range,
      sigma = sigmaFromRows,
      counted = counted,
      countedRange = countedRange,
      unit = if (subjects) "subject" else "observation"
    )
  )
  invisible(NULL)
}

## The mask's install for $setActiveRows and setData, on a mask the
## caller has checked: the engine takes it, then the data's '(active)' column,
## normalized as the engine normalizes (an all-ones vector installs nothing, so
## it is held as no column and not as a vector to re-apply), then the record
## where the call re-derived. With updateScale the engine takes the response's scale or the
## count center, and with updateStandardization every leaf covariate's center
## and scale, over the rows the mask leaves in, in the same call and after
## the install; nothing else is touched: no draw beyond the install's own, no
## column of the data but '(active)', no test offset here or in the engine. 'units',
## rowSetterUnits's answer, keeps every covariate. No store and no warning,
## both being the caller's; the answer is the bridge's, TRUE on the sampler's
## first re-derivation that kept the scale or a covariate's numbers
## (warnRowsKept).
bartcoreSamplerSetActiveRows <- function(
  sampler,
  active,
  updateScale,
  updateStandardization = FALSE,
  units = NULL,
  store = FALSE
) {
  ptr <- sampler$getPointer()
  holdInterrupts(sampler = sampler, store = store, {
    kept <- .Call(
      C_dbarts_bartcore_setActiveRows,
      ptr,
      active,
      updateScale,
      updateStandardization,
      if (!is.null(units)) TRUE
    )
    dataActive(sampler$dataHeld) <- maskOrNone(active)
    if (updateScale || updateStandardization) {
      recordResponseRange(sampler, ptr, updateScale, updateStandardization)
    }
  })
  invisible(kept)
}

bartcoreSamplerSetCutPoints <- function(
  sampler,
  cuts,
  column,
  splits,
  store = FALSE
) {
  splits <- matchCutPointRule(splits, c("position", "value"), "splits")
  # a missing column stays NULL: the bridge then takes one entry per column
  # and skips those of factor columns
  column <- resolveColumnIndex(
    dataPredictors(sampler$data),
    column,
    "current X"
  )
  if (!is.null(column)) {
    column <- coerceOrError(column, "integer")
  }

  # a data frame is a list of columns and is taken as one
  cuts <- if (is.list(cuts)) as.list(cuts) else list(cuts)
  # a list of another length is the bridge's to refuse, and goes to it with
  # no entry read. Of one of the right length, the entries the bridge skips
  # are dropped unread, so nothing in a factor column's place warns or fails,
  # and every other entry is a vector of numbers: as.double would take a
  # factor's codes, a Date or a logical as a grid
  varTypes <- sampler$data@varTypes
  numEntries <- if (is.null(column)) length(varTypes) else length(column)
  if (length(cuts) == numEntries) {
    isRead <- rep_len(TRUE, numEntries)
    if (is.null(column)) {
      isRead <- varTypes == ORDINAL_VARIABLE
    }
    if (!all(vapply(cuts[isRead], is.numeric, NA))) {
      stop("$setCutPoints: 'cuts' must be numeric", call. = FALSE)
    }
    cuts[!isRead] <- list(NULL)
    # a grid is a set of thresholds, so one out of order is sorted; one with a
    # NaN is left for the bridge to refuse, which sort() would drop it from
    cuts[isRead] <- lapply(cuts[isRead], function(grid) {
      grid <- as.double(grid)
      if (!anyNA(grid) && is.unsorted(grid)) sort(grid) else grid
    })
  }

  # the engine re-quantizes the transient borrow of the current predictors
  ptr <- sampler$getPointer()
  predictors <- rawPredictorMatrix(dataPredictors(sampler$data))
  holdInterrupts(sampler = sampler, store = store, {
    .Call(
      C_dbarts_bartcore_setCutPoints,
      ptr,
      cuts,
      column,
      predictors,
      cutPointRuleCodes[[splits]]
    )
    # a column of one code under its old grid may hold several under this one
    recordColumnFlags(sampler, ptr)
    recordDerived(sampler, ptr)
  })
  invisible(NULL)
}

# After a failed install of test rows, sees that the engine and the data hold
# the same ones. Every bridge refusal comes before the install, so the engine
# keeps the previous rows, as the data do. An install that failed part way (an
# allocation) leaves the engine with no test rows: the previous ones are then
# installed again, and if that fails too the data are emptied to match.
restoreTestSet <- function(sampler, ptr) {
  data <- heldData(sampler)
  if (!dataHasTestRows(data)) {
    return(invisible(NULL))
  }
  engineRows <- tryCatch(
    .Call(C_dbarts_bartcore_numTestObservations, ptr),
    error = function(e) NULL
  )
  if (is.null(engineRows) || engineRows > 0) {
    return(invisible(NULL))
  }
  reinstalled <- tryCatch(
    {
      .Call(
        C_dbarts_bartcore_setTestPredictorAndOffset,
        ptr,
        dataTestRows(data),
        data@offset.test
      )
      linkTestRows(ptr, data)
      TRUE
    },
    error = function(e) FALSE
  )
  if (!reinstalled) {
    tryCatch(
      .Call(C_dbarts_bartcore_setTestPredictorAndOffset, ptr, NULL, NULL),
      error = function(e) NULL
    )
    putHeldData(sampler, withoutTestRows(data))
  }
  invisible(NULL)
}

## The data with no test rows, nor anything that is theirs.
withoutTestRows <- function(data) {
  dataTestRows(data) <- NULL
  data <- putSlot(withoutTestBases(data), "offset.test", NULL)
  dataWritten(data, "offset.test") <- NULL
  setDataRowNames(data, "test", NULL)
}

## The data with the test rows that 'from' holds and all that is theirs.
withTestRowsOf <- function(data, from) {
  data <- putAtRows(data, dataTestRows(from), dataAt(from))
  for (name in c(
    "offset.test",
    "weights.test",
    "bases.test",
    "read.values.test"
  )) {
    data <- putSlot(data, name, methods::slot(from, name))
  }
  setDataRowNames(data, "test", dataRowNames(from, "test"))
}

# Installs the test rows of 'data' (withNewTestRows, withoutTestRows) on the
# engine at 'ptr' and then gives the sampler 'data' to hold. An 'offset.test'
# given goes in with them; left out, the engine keeps the one it has, or none
# where the rows are removed.
installTestSet <- function(sampler, ptr, data, offset.test) {
  x.test <- dataTestRows(data)
  installed <- FALSE
  on.exit(if (!installed) restoreTestSet(sampler, ptr))
  holdInterrupts({
    if (missing(offset.test)) {
      .Call(C_dbarts_bartcore_setTestPredictor, ptr, x.test)
    } else {
      .Call(
        C_dbarts_bartcore_setTestPredictorAndOffset,
        ptr,
        x.test,
        offset.test
      )
    }
    if (!is.null(x.test)) {
      if (!missing(offset.test)) {
        data <- putTestOffset(data, offset.test)
      }
      data <- withFollowedOffset(data)
      linkTestRows(ptr, data)
    }
    installed <- TRUE
    putHeldData(sampler, data)
  })
  invisible(NULL)
}

# New rows 'x.test' coded and checked against the predictors of 'data', the data
# a sampler holds with nothing pending. The training values are read only where a
# row is missing one.
codeTestRows <- function(data, x.test) {
  computed <- atOwn(x.test)$computed
  x.test <- newRows(x.test, "x.test")
  x.train <- predictorShape(data)
  refuseMatrixOfCodes(x.test, x.train, "'x.test'")
  x.test <- validateXTest(
    x.test,
    x.train,
    refuseMissing = FALSE,
    argument = "x.test",
    computed = computed
  )
  if (!is.null(x.test)) {
    refuseTestMissingness(
      x.test,
      dataPredictors(data),
      missing.seen = dataMissingSeen(data)
    )
  }
  x.test
}

# 'say' is FALSE for a caller that adds the rows' offset to the draws itself, and
# 'rows' are the rows as the forests' bases read them, where 'x.test' is codes;
# 'bases' gives those of the forests it has one for, as $predict's does.
bartcoreSamplerSetTestPredictor <- function(
  sampler,
  x.test,
  column,
  say = TRUE,
  rows = x.test,
  bases = NULL
) {
  # before the data are read: a value computed from the sampler can write them
  force(x.test)
  force(rows)
  force(column)
  force(bases)
  record <- dataAt(heldData(sampler))
  if (!is.null(column) && (!is.null(record) || isAt(x.test))) {
    stop(
      if (isAt(x.test)) {
        "at() gives whole rows, not the values of one column"
      } else {
        paste0(
          "the test rows are at() settings, which have no column to replace; ",
          "give a new at() or all the rows"
        )
      },
      call. = FALSE
    )
  }
  if (isAt(x.test)) {
    return(installAtRows(sampler, x.test, bases = bases))
  }
  ptr <- samplerPointer(sampler)
  takeFlatSets(sampler, ptr)
  data <- currentData(sampler)
  model <- samplerFields(sampler)$modelHeld
  held <- if (is.null(record)) dataTestRows(data)
  column <- resolveColumnIndex(
    held,
    column,
    "current test predictor matrix"
  )

  if (is.null(column)) {
    # NULL removes the test data; a frame/sparse input becomes a container the
    # bridge codes against the training cuts. The bridge clears any test offset
    # with a NULL removal.
    names <- observationRowNames(x.test)
    x.test <- codeTestRows(data, x.test)
    data <- withNewTestRows(data, model, x.test, rows, names, given = bases)
  } else {
    column <- checkColumnRange(coerceOrError(column, "integer"), held)
    x.test <- codeColumnUpdate(
      predictorShape(data),
      x.test,
      column,
      "$setTestPredictor",
      held = held,
      test = TRUE
    )
    xTestDim <- dim(x.test)
    if (!is.null(xTestDim) && xTestDim[2L] != length(column)) {
      stop("'x.test' must have ", length(column), " column(s)")
    }
    # length() counts a container's fields, so its shape is read from dim()
    size <- if (is.null(xTestDim)) length(x.test) else prod(xTestDim)
    if (size != nrow(held) * length(column)) {
      stop("'x.test' must have length ", nrow(held) * length(column))
    }
    if (inherits(held, "dbartsMixedMatrix")) {
      # a container's per-column storage decision (dense vs CSC-backed) is
      # preserved; installPredictorColumns splices the replacement in place,
      # canonicalizing a CSC-backed target column against its implicit
      x.test <- installPredictorColumns(
        held,
        NULL,
        column,
        x.test
      )
    } else {
      # the engine replaces the whole matrix; column updates copy-modify it
      held[, column] <- as.double(x.test)
      x.test <- held
    }
    # as the whole test set is held: no missing value in a column that has
    # never held one in training, which no rule has a side for
    refuseTestMissingness(
      x.test,
      dataPredictors(data),
      missing.seen = dataMissingSeen(data)
    )
    data <- withTestColumns(data, model, x.test, column, bases)
  }

  if (isTRUE(record$offset)) {
    # the offset was that of at()'s rows and goes with them
    installTestSet(sampler, ptr, data, NULL)
    fields <- samplerFields(sampler)
    dataWritten(fields$dataHeld, "offset.test") <- NULL
    data <- heldData(sampler)
  } else {
    installTestSet(sampler, ptr, data)
  }
  # new rows with no test offset kept for them are noted for the next run to
  # speak of, a later setter being free to give them one; a caller that adds the
  # offset itself drops what was noted of the rows it replaces
  if (is.null(column) && !is.null(x.test) && is.null(data@offset.test)) {
    fields <- samplerFields(sampler)
    fields$testOffsetNoted <- say && !fields$testOffsetSaid
  }
  invisible(NULL)
}

## The data with the test rows' offset, in the slot of its kind, and the record
## of one given as NULL, of which warnTestOffsetMissing says nothing.
putTestOffset <- function(data, offset.test, slot = "offset.test") {
  data <- putSlot(data, slot, offset.test)
  dataWritten(data, "offset.test") <- if (is.null(offset.test)) "none"
  data
}

## Asked before the draws of a run where new test rows were noted: said once a
## sampler, by it or by warnPredictOffsetMissing, where they still have no
## offset, the training rows have one and the test offset was not given as NULL.
warnTestOffsetMissing <- function(sampler) {
  takeFlatSets(sampler, samplerPointer(sampler))
  data <- heldData(sampler)
  fields <- samplerFields(sampler)
  fields$testOffsetNoted <- FALSE
  offset <- dataOffset(data)
  category <- is.null(offset)
  if (category) {
    offset <- dataCategoryOffset(data)
  }
  testOffset <- if (category) data@offset.category.test else data@offset.test
  if (
    !dataHasTestRows(data) ||
      !is.null(testOffset) ||
      is.null(offset) ||
      identical(dataWritten(data, "offset.test"), "none") ||
      !any(offset != 0)
  ) {
    return(invisible(NULL))
  }
  # before the warning, which may be turned into an error
  fields$testOffsetSaid <- TRUE
  setter <- if (category) {
    "$setCategoryTestOffset()"
  } else {
    "$setTestOffset() or $setTestPredictorAndOffset()"
  }
  warnClassed(
    "dbartsTestOffsetMissingWarning",
    "the training rows have an offset and the test rows have none, so the ",
    "test draws leave it out. Give the test rows' offset with ",
    setter,
    ", or NULL if they have none. Shown once per sampler."
  )
  invisible(NULL)
}

## Asked after a $predict() whose 'offset.test' was left out, NULL written out
## not being so: the same warning, for its rows.
warnPredictOffsetMissing <- function(sampler) {
  fields <- samplerFields(sampler)
  if (fields$testOffsetSaid) {
    return(invisible(NULL))
  }
  takeFlatSets(sampler, samplerPointer(sampler))
  offset <- dataOffset(heldData(sampler))
  if (is.null(offset) || !any(offset != 0)) {
    return(invisible(NULL))
  }
  fields$testOffsetSaid <- TRUE
  fields$testOffsetNoted <- FALSE
  warnClassed(
    "dbartsTestOffsetMissingWarning",
    "the training rows have an offset and none is given for 'x.test', so the ",
    "predictions leave it out. Give the offset of the rows of 'x.test' as ",
    "'offset.test', or NULL if they have none. Shown once per sampler."
  )
  invisible(NULL)
}

# A built predictor store (cuts + codes) shared across row-subset samplers;
# internal and unserializable. control contributes the sparse layout's
# density threshold; data contributes x, the column types, n.cuts, the
# quantile rule and any grid it records. leafCovariateColumns names (1-based)
# the columns whose raw values a view's leaf model will read, which a handle on
# dense predictors keeps for those alone, so a constant-leaf caller passes none.
# A view designating a column the handle does not keep is refused when it is
# built.
bartcoreDataHandle <- function(control, data, leafCovariateColumns = NULL) {
  result <- new.env(parent = emptyenv())
  result$ptr <- .Call(
    C_dbarts_bartcore_createDataHandle,
    control,
    engineData(data),
    if (!is.null(leafCovariateColumns)) as.integer(leafCovariateColumns)
  )
  result
}

# A sampler over a row subset of a handle: it copies the handle's cut grid
# and gathers its rows' codes, so folds bin identically to the full data.
# data is the full data object the handle was built from; trainRows and
# testRows index its rows, y/weights/offset are sliced by trainRows, and a
# test offset comes from offset[testRows] (xbart's fold semantics). columns,
# when given, are 1-based indices restricting the view to a column subset (NULL
# spans every column). The result refuses raw-predictor mutation (setPredictor
# and friends, setData, setCutPoints, setState); family overrides the
# response model ("" keeps the bridge's own dispatch, "logistic" selects it
# for a binary response).
bartcoreSamplerFromHandle <- function(
  handle,
  control,
  model,
  data,
  trainRows,
  testRows = NULL,
  family = "",
  columns = NULL
) {
  result <- new.env(parent = emptyenv())
  result$ptr <- .Call(
    C_dbarts_bartcore_createFromHandle,
    control,
    model,
    engineData(data),
    handle$ptr,
    as.integer(trainRows),
    if (!is.null(testRows)) as.integer(testRows),
    as.character(family),
    if (!is.null(columns)) as.integer(columns)
  )
  # a view refuses the raw-predictor and re-quantize surface, and its live-tree
  # getTrees needs no training replay, so it carries no predictor matrix
  result$x <- NULL
  result
}

# The n x K category offset a multinomial predict() validates its own offset
# argument against (generics.R, predict.bartMultinomial): NULL means none,
# anything else must be a numeric n x K matrix with every entry finite (an
# infinite entry propagates through the log-sum-exp margin into a NaN for
# every category of that row). Only the row-centered part of the offset is
# identified - adding a constant to every entry of a row leaves the softmax
# unchanged - so the input is passed through as given rather than silently
# re-centered. `what` names the offset in the refusals, since the train rows
# and the test rows each carry their own.
validateCategoryOffset <- function(offset, n, K, what = "category offset") {
  if (is.null(offset)) {
    return(NULL)
  }
  offset <- as.matrix(offset)
  if (!is.numeric(offset)) {
    stop(sprintf("multinomial %s must be a numeric matrix", what))
  }
  if (nrow(offset) != n || ncol(offset) != K) {
    stop(sprintf(
      "multinomial %s must be a %d x %d matrix",
      what,
      n,
      K
    ))
  }
  if (!all(is.finite(offset))) {
    stop(sprintf("multinomial %s must be finite", what))
  }
  storage.mode(offset) <- "double"
  offset
}

# A string as the code it spells, so that "I(dose / 30)" finds the label
# "I(dose/30)"; NA where it is not one expression of R.
forestLabelCode <- function(text) {
  parsed <- tryCatch(
    parse(text = text, keep.source = FALSE),
    error = function(e) NULL
  )
  if (length(parsed) != 1L) {
    return(NA_character_)
  }
  paste(deparse(parsed[[1L]], width.cutoff = 500L), collapse = " ")
}

# The refusal of a string that is the label of forest `labelAt` and also the
# name forest<i> of position `position`.
forestLabelConflict <- function(text, labelAt, position) {
  paste0(
    "'forest' (",
    encodeString(text, quote = "\""),
    ") is the label of forest ",
    labelAt,
    " and the name of position ",
    position,
    "; select by position, as forest = ",
    labelAt
  )
}

# The refusal of a name in a list given forest by forest that is another
# forest's label where it is also this position's forest<i>; NULL otherwise.
# `labels` is every forest's label, "" or NULL where none is recorded.
# `argument` is the list's own name, which the remedy speaks of: the list is
# read by position and has no forest argument to select by.
forestNameTaken <- function(name, position, labels, argument) {
  other <- setdiff(which(labels == name), position)
  if (length(other) == 0L) {
    return(NULL)
  }
  paste0(
    "'",
    argument,
    "' names forest ",
    position,
    " ",
    encodeString(name, quote = "\""),
    ", which is the label of forest ",
    other[[1L]],
    "; name each entry by its own forest's label, or leave the names off"
  )
}

# The one reader of a 'forest' argument that is not NULL, given the labels
# the model's forests carry (NULL where it has none: a sampler of one forest)
# and the number of forests. A number is a
# position, as `[[` reads one, and is returned untouched for the caller's own
# checks. A string is never a position: it is the forest with that label;
# failing that, the forest whose label is the same code; and "forest<i>" is
# forest i, whatever label the forest carries. A string that
# is one forest's label and another position's name, or is the same code as
# two labels, is refused naming both. NA, an empty string, a factor, a
# logical and a list are refused by name. With `several` a vector of strings
# returns a position for each, in the order given.
selectForest <- function(forest, labels, numForests, several = FALSE) {
  if (is.numeric(forest)) {
    return(forest)
  }
  if (is.logical(forest) && length(forest) == 1L && is.na(forest)) {
    stop("'forest' must not be NA or an empty string")
  }
  if (!is.character(forest)) {
    stop(
      "'forest' must be a number, the forest's position, or a string, its ",
      "label; not ",
      if (is.factor(forest)) {
        "a factor"
      } else if (is.logical(forest)) {
        "a logical"
      } else if (is.list(forest)) {
        "a list"
      } else {
        paste0("a ", class(forest)[[1L]])
      }
    )
  }
  if (anyNA(forest) || any(!nzchar(forest))) {
    stop("'forest' must not be NA or an empty string")
  }
  if (!several && length(forest) != 1L) {
    stop("'forest' must be a single number or a single label")
  }
  # labels and the forest count come from one record, so they agree; this
  # fires only if a record were written with the two out of step (a corrupt
  # restore), when no label can be trusted and forest<i> alone is taken
  if (!is.character(labels) || length(labels) != numForests) {
    labels <- NULL
  }
  codes <- NULL
  quote <- function(text) encodeString(text, quote = "\"")
  listForests <- function(index) {
    if (length(index) == 2L) {
      paste(index, collapse = " and ")
    } else {
      paste0(
        paste(index[-length(index)], collapse = ", "),
        " and ",
        index[length(index)]
      )
    }
  }
  one <- function(text) {
    named <- suppressWarnings(
      if (grepl("^forest[0-9]+$", text)) {
        as.integer(substring(text, 7L))
      } else {
        NA_integer_
      }
    )
    if (!is.na(named) && (named < 1L || named > numForests)) {
      named <- NA_integer_
    }
    exact <- if (!is.null(labels)) which(labels == text)
    if (length(exact) == 1L) {
      if (!is.na(named) && named != exact) {
        stop(forestLabelConflict(text, exact, named))
      }
      return(exact)
    }
    if (!is.na(named)) {
      return(named)
    }
    if (!is.null(labels)) {
      if (is.null(codes)) {
        codes <<- vapply(labels, forestLabelCode, "", USE.NAMES = FALSE)
      }
      target <- forestLabelCode(text)
      hits <- if (!is.na(target)) which(codes == target)
      if (length(hits) == 1L) {
        return(hits)
      }
      if (length(hits) > 1L) {
        stop(
          "'forest' (",
          quote(text),
          ") is the label of forests ",
          listForests(hits),
          " (",
          paste(quote(labels[hits]), collapse = ", "),
          "); give one exactly, or select by position"
        )
      }
    }
    stop(
      "'forest' names no forest of this model: ",
      quote(text),
      if (is.null(labels)) {
        "; this sampler's forests have no labels, so select one by position"
      } else {
        paste0(
          "; its forests are ",
          paste(quote(labels), collapse = ", "),
          if (grepl("^[0-9]+$", text)) {
            paste0("; a position is given as a number, forest = ", text)
          }
        )
      }
    )
  }
  vapply(forest, one, 0L, USE.NAMES = FALSE)
}

# The labels of a sampler's forests: a multinomial model's category forests take
# the response's levels, and a model of several its records' own. NULL where
# there are none: a model of one forest, and a count matrix with no column names.
samplerForestLabels <- function(model, data) {
  # a binomial's two columns are its successes and failures, one forest
  counts <- if (!identical(model@family, "logistic")) dataCounts(data)
  if (!is.null(counts)) {
    colnames(counts)
  } else if (length(model@forests) >= 2L) {
    vapply(model@forests, methods::slot, "", "label")
  }
}

# A sampler's reading of its 'forest' argument: its own labels, and its forest
# count from the engine, asked only when a string needs it. `ptr` is not
# evaluated for a number.
samplerForestIndex <- function(forest, model, data, ptr, several = FALSE) {
  labels <- samplerForestLabels(model, data)
  numForests <- if (is.character(forest)) {
    bartcoreNumForests(ptr)
  } else {
    NA_integer_
  }
  if (several) {
    return(selectForest(forest, labels, numForests, TRUE) - 1L)
  }
  resolveForestIndex(forest, labels, numForests)
}

# The R-level calibration surface indexes forests from 1, as R indexes; the
# bridge and the flat C entries count from 0, as the engine does. A string is
# a label, read by selectForest; `labels` and `numForests` are the sampler's
# and are read only for one.
resolveForestIndex <- function(
  forest,
  labels = NULL,
  numForests = NA_integer_
) {
  forest <- selectForest(forest, labels, numForests)
  forest <- coerceOrError(forest, "integer")
  if (length(forest) != 1L || is.na(forest) || forest < 1L) {
    stop("'forest' must be a single positive integer (1 selects the first)")
  }
  forest - 1L
}

# The sampler's forest count. A COUNT, not a capability probe:
# samplerCarriesAmplitudes and samplerCarriesCounts each answer only for their
# own model, and neither sees a plain single-forest sampler.
bartcoreNumForests <- function(ptr) .Call(C_dbarts_bartcore_numForests, ptr)

# One 0-based forest's own tree count, the engine's authoritative answer
# (getTrees defaults and validates treeNums against it, forest by forest):
# forest 1's count need not equal control@n.trees once a forest() term or a
# forests = entry gives a later forest its own n.trees.
bartcoreForestTreeCount <- function(ptr, forest) {
  .Call(C_dbarts_bartcore_numTreesInForest, ptr, forest)
}

# The forest-count refusal on a DONOR warm start. At more than one forest the
# install would answer rather than raise - the trees arrive from a saved slot
# and the amplitudes from the donor's live state - leaving a legal-looking fit
# with a miscalibrated start that nothing covers. Grow-from-root is NOT held
# to this: it composes through the combiner every sweep and is covered at two
# forests. A COUNT, not a capability probe: the amplitude coupling and the
# K-forest softmax are both uncovered here, and the count is what the message
# can name. Raised R-side so a caller reads the surface it wrote rather than
# the bridge's own entry point name; the bridge keeps the same refusal as a
# backstop for the routes that skip this layer.
refuseMultiForestWarmStart <- function(ptr, what) {
  refuseWarmStartAtForests(bartcoreNumForests(ptr), what)
}

# The refusal itself, for a sampler of numForests forests, built or not: a
# multinomial fit refuses its donor before building a sampler of one forest
# a category.
refuseWarmStartAtForests <- function(numForests, what) {
  if (numForests >= 2L) {
    stop(
      what,
      " does not support a multi-forest sampler: this one carries ",
      numForests,
      " forests, which have no tested warm start from a donor; draw from the ",
      "prior, or grow from the root, instead",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# The control travels with the model: the tree-move mixture is a control slot
# the prior install reads.
bartcoreSetModel <- function(bcSampler, model, data, control) {
  invisible(.Call(
    C_dbarts_bartcore_setModel,
    bcSampler$ptr,
    model,
    namesOnlyData(data),
    control
  ))
}

# Whether $setModel refuses this sampler: its forests carry amplitudes or
# counts, whose leaf scales are calibrated at creation, or its tree prior is
# DART's, whose machinery is fixed then. setControl routes on it.
setModelRefused <- function(sampler) {
  samplerCarriesAmplitudes(sampler) ||
    samplerCarriesCounts(sampler) ||
    is(sampler$model@tree.prior, "dbartsDartPrior")
}

# Whether a model states the kind of its response: a family other than
# "auto", a family token a fitting function recorded, or degrees of freedom.
# One that states none is read as the sampler's own.
modelStatesFamily <- function(model) {
  !identical(model@family, "auto") ||
    !is.null(model@family.spec) ||
    !is.null(model@resid.df)
}

# The kind of response a model states: the family token a fitting function
# recorded, else a Student-t error if the model carries degrees of freedom,
# else the engine family.
modelFamilyKind <- function(model) {
  spec <- model@family.spec
  if (!is.null(spec)) {
    return(spec@token)
  }
  if (!is.null(model@resid.df)) {
    return("student")
  }
  model@family
}

# Whether the family has no residual scale for a prior to describe.
familyHasNoResidualScale <- function(family) {
  family %in% c("probit", "logistic", "ordinal", "nbinom", "multinomial")
}

# What $setModel refuses by name, before anything is stored: a model that
# differs from the sampler's in a structural fact, a residual prior on a
# family with no residual scale, and a raw leaf specification out of step
# with its resolved slots. Messages name the sampler's value and the model's.
modelStructureRefusal <- function(sampler, newModel) {
  fields <- samplerFields(sampler)
  model <- fields$modelHeld
  differs <- function(what, own, given) {
    stop(
      "$setModel cannot change ",
      what,
      ": this sampler's is ",
      own,
      " and the model's is ",
      given,
      "; make a new sampler instead",
      call. = FALSE
    )
  }
  slotDiffers <- function(name) {
    !identical(
      methods::slot(newModel, name),
      methods::slot(model, name)
    )
  }
  quoted <- function(value) paste0("'", value, "'")

  # the family; a model stating none states no change
  ownKind <- modelFamilyKind(model)
  if (modelStatesFamily(newModel)) {
    if (
      !identical(newModel@family, "auto") &&
        !identical(newModel@family, model@family)
    ) {
      differs(
        "the response family",
        quoted(model@family),
        quoted(newModel@family)
      )
    }
    newKind <- modelFamilyKind(newModel)
    if (!identical(ownKind, newKind)) {
      differs("the response family", quoted(ownKind), quoted(newKind))
    }
  }

  # the leaf kind and its columns
  leafKind <- function(prior) {
    if (inherits(prior, "dbartsLinearPrior")) {
      "linear()"
    } else {
      "normal()"
    }
  }
  ownLeaf <- model@leaf.prior
  newLeaf <- newModel@leaf.prior
  if (!identical(leafKind(ownLeaf), leafKind(newLeaf))) {
    differs("the leaf model", leafKind(ownLeaf), leafKind(newLeaf))
  }
  if (!inherits(ownLeaf, "dbartsNormalPrior")) {
    columnsText <- function(prior) {
      paste0("columns ", paste(prior@columns, collapse = ", "))
    }
    if (!identical(ownLeaf@columns, newLeaf@columns)) {
      differs(
        "the leaf covariate columns",
        columnsText(ownLeaf),
        columnsText(newLeaf)
      )
    }
  }

  # interactions and blocks; an empty slot states none
  limitText <- function(m) {
    limit <- m@interaction.max.order
    if (is.null(limit)) "none" else format(limit)
  }
  # the pairs are stored 0-based, one per column
  pairsText <- function(m) {
    pairs <- m@interaction.forbidden
    if (is.null(pairs) || length(pairs) == 0L) {
      return("none")
    }
    pairs <- matrix(pairs, nrow = 2L) + 1L
    paste0(
      "pairs ",
      paste0("(", pairs[1L, ], ", ", pairs[2L, ], ")", collapse = ", ")
    )
  }
  # the block of each column is stored 0-based, negative for a column in none
  blocksText <- function(m) {
    blockOf <- m@block.of.column
    counts <- m@block.tree.counts
    if (is.null(blockOf)) {
      return("none")
    }
    groups <- vapply(
      seq_along(counts),
      function(g) {
        paste0(
          "(",
          paste(which(blockOf == g - 1L), collapse = ", "),
          ") in ",
          counts[[g]],
          " trees"
        )
      },
      ""
    )
    paste0("columns ", paste(groups, collapse = ", "))
  }
  if (slotDiffers("interaction.max.order")) {
    differs("the interaction limit", limitText(model), limitText(newModel))
  }
  if (slotDiffers("interaction.forbidden")) {
    differs(
      "the forbidden interactions",
      pairsText(model),
      pairsText(newModel)
    )
  }
  if (slotDiffers("block.of.column") || slotDiffers("block.tree.counts")) {
    differs("the blocks", blocksText(model), blocksText(newModel))
  }

  # DART against the ordinary tree prior
  ownDart <- inherits(model@tree.prior, "dbartsDartPrior")
  newDart <- inherits(newModel@tree.prior, "dbartsDartPrior")
  if (ownDart != newDart) {
    kind <- function(dart) if (dart) "dart()" else "cgm()"
    differs("the tree prior's kind", kind(ownDart), kind(newDart))
  }

  # the columns a forest may split on: its trees were drawn under them
  if (slotDiffers("forest.columns")) {
    varsText <- function(m) {
      columns <- m@forest.columns
      if (is.null(columns)) {
        "every column"
      } else {
        paste0("columns ", paste(columns, collapse = ", "))
      }
    }
    differs(
      "the columns a forest may split on, its 'vars'",
      varsText(model),
      varsText(newModel)
    )
  }

  # a family with no residual scale has no prior to give one
  if (
    familyHasNoResidualScale(model@family) &&
      !identical(newModel@resid.prior, model@resid.prior)
  ) {
    stop(
      "$setModel: family '",
      ownKind,
      "' has no residual scale to give a prior",
      call. = FALSE
    )
  }

  # the raw leaf specification must resolve to the slots that act, as
  # $setLeafPrior resolves it
  refuseInvalidLeafPrior(newLeaf)
  resolved <- tryCatch(
    resolveLeafPrior(
      newLeaf,
      drawsLeafKByDefault(model@family),
      monotone = !is.null(model@monotone)
    ),
    error = function(e) e
  )
  # a model of several forests in which every forest with no basis states its
  # own size has no forest that takes the fitting function's leaf prior, and
  # carries the one a creation writes there whatever the family: k fixed at 2.
  # The raw specification is then not what the slots were written from, and
  # either reading is the model's own
  agrees <- function(reading) {
    identical(reading$leaf.hyperprior, newModel@leaf.hyperprior) &&
      identical(reading$prior.scale, newModel@prior.scale)
  }
  unclaimed <- function() {
    hasBasis <- !vapply(dataBases(fields$dataHeld), is.null, NA)
    statedSd <- vapply(newModel@forests, methods::slot, 0, "sd")
    length(newModel@forests) > 1L &&
      length(hasBasis) == length(statedSd) &&
      !any(!hasBasis & is.na(statedSd)) &&
      agrees(list(
        leaf.hyperprior = newValidated("dbartsFixedHyperprior", k = 2.0),
        prior.scale = NA_real_
      ))
  }
  if (inherits(resolved, "error") || !(agrees(resolved) || unclaimed())) {
    stop(
      "$setModel: the model's leaf prior specification (its 'k' or 'sd') ",
      "does not resolve to the leaf hyperprior and prior scale it carries; ",
      "restate the leaf prior with $setLeafPrior",
      if (inherits(resolved, "error")) {
        paste0(" (", conditionMessage(resolved), ")")
      },
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Installs the control's move settings on every forest that states none of its
# own, and nothing else: the route setControl takes where the prior install is
# refused or would do more than the change asks.
bartcoreSetMoveSettings <- function(ptr, control, model) {
  invisible(.Call(C_dbarts_bartcore_setMoveSettings, ptr, control, model))
}

# Drives a low-level bartcore handle (a bcSampler env holding $ptr) directly,
# not a dbartsSampler; cf. bartcoreSamplerRun, the R-level sampler-layer entry.
bartcoreRun <- function(bcSampler, numBurnIn = 0L, numSamples = 1L) {
  result <- .Call(
    C_dbarts_bartcore_run,
    bcSampler$ptr,
    as.integer(numBurnIn),
    as.integer(numSamples),
    NULL,
    NULL,
    NULL,
    TRUE,
    NULL
  )
  stopOnNonFiniteSweep(result)
  result
}
