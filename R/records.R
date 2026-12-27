## The records a model and a data object carry of what a sampler runs: each
## mean forest's (dbartsForestRecord), the variance forest's
## (dbartsVarianceRecord), and the values the control mirrors from them.

## The record of a model of one forest: its count, what its caller stated of
## it, and its move settings.
plainForestRecord <- function(n.trees, stated = character(0L), moves = NULL) {
  record <- new("dbartsForestRecord")
  record@n.trees <- coerceOrError(n.trees, "integer")
  record@stated <- stated
  record@moves <- moves
  record
}

## The attribute a control carries beside the slots the sampler writes into
## it from the model and data: the values written.
controlMirrorAttr <- "dbarts.mirror"

controlMirror <- function(control) {
  attr(control, controlMirrorAttr, exact = TRUE)
}

## The names a caller can write on a control for the model and data to hold,
## read for one release: the count and the rule on their slots, and the cut
## count on an attribute, which a control keeps only until a sampler stores it.
controlWrittenNames <- c("n.trees", "n.cuts", "useQuantiles")
controlCutsAttr <- "n.cuts"

## How a control holds its copy of what the model and data hold, n.trees,
## useQuantiles or binary. A copy never states anything; the caller's own value
## does. "written", the caller's
## dbartsControl() call named it or its slot differs from the value the sampler
## last mirrored there, or, on a control with no mirror, from a fresh control's;
## "carried", the slot equals the mirrored value; "silent", a fresh control's
## default. A written value equal to the mirror cannot be told from no edit.
controlValueKind <- function(control, name) {
  if (name %in% controlSuppliedSlots(control)) {
    return("written")
  }
  value <- methods::slot(control, name)
  mirror <- controlMirror(control)
  if (!is.null(mirror)) {
    return(if (identical(value, mirror[[name]])) "carried" else "written")
  }
  if (identical(value, freshControlValue(name))) "silent" else "written"
}

## A fresh control's value of one of those copies.
freshControlValue <- function(name) {
  list(n.trees = 75L, useQuantiles = FALSE, binary = FALSE)[[name]]
}

## What a control holds of controlWrittenNames, by name under `written` and
## `carried`: its slots by their kind, the written cut count on its attribute and
## the carried one in its mirror. A silent value is in neither.
controlCopiesHeld <- function(control, x = NULL, hazard = FALSE) {
  held <- list(written = list(), carried = list())
  for (name in c("n.trees", "useQuantiles")) {
    kind <- controlValueKind(control, name)
    if (!identical(kind, "silent")) {
      held[[kind]][[name]] <- methods::slot(control, name)
    }
  }
  held$written$n.cuts <- attr(control, controlCutsAttr, exact = TRUE)
  if (!is.null(held$written$n.cuts) && !is.null(x)) {
    held$written$n.cuts <- readCutCounts(held$written$n.cuts, x, hazard)
  }
  held$carried$n.cuts <- controlMirror(control)$n.cuts
  held
}

## What the caller wrote on a control of controlWrittenNames, judged as the
## values it stands for: a slot takes any value of its class.
writtenControlCopies <- function(control) {
  written <- controlCopiesHeld(control)$written
  checked <- checkFlatCopies(
    written$n.trees,
    written$n.cuts,
    written$useQuantiles
  )
  checked[names(written)]
}

## The deprecation warning of a value written on a control, once a session per
## name wherever it is written: the constructor, or a slot edited on the way to
## a door.
warnWrittenCopies <- function(names) {
  for (name in names) {
    warnOnce(
      paste0("tombstone.control.", name),
      "dbartsControl(",
      name,
      " = ) is now ",
      if (identical(name, "n.trees")) {
        "dbarts(n.trees = ), dbartsSpec(n.trees = ) or forest(n.trees = )"
      } else {
        paste0("dbarts(", name, " = ) or dbartsData(", name, " = )")
      },
      ": the value was read, and on a control it is refused from dbarts ",
      tombstoneExpiry,
      ".",
      class = "dbartsDeprecatedWarning"
    )
  }
}

## The count, cut count and rule a caller gave as values: each coerced and
## judged, NULL standing for not given and left out of the list returned.
checkFlatCopies <- function(
  n.trees = NULL,
  n.cuts = NULL,
  useQuantiles = NULL,
  orNull = TRUE
) {
  result <- list()
  if (!is.null(n.trees)) {
    n.trees <- coerceOrError(n.trees, "integer")
    if (length(n.trees) != 1L) {
      stop("'n.trees' must be of length 1", call. = FALSE)
    }
    if (is.na(n.trees) || n.trees <= 0L) {
      stop("'n.trees' must be a positive integer", call. = FALSE)
    }
    result$n.trees <- n.trees
  }
  if (!is.null(n.cuts)) {
    spelled <- names(n.cuts)
    n.cuts <- coerceOrError(n.cuts, "integer")
    names(n.cuts) <- spelled
    if (length(n.cuts) == 0L || anyNA(n.cuts) || any(n.cuts <= 0L)) {
      stop("'n.cuts' must contain only positive integers", call. = FALSE)
    }
    result$n.cuts <- n.cuts
  }
  if (!is.null(useQuantiles)) {
    if (length(useQuantiles) != 1L) {
      stop("'useQuantiles' must be of length 1", call. = FALSE)
    }
    result$useQuantiles <- checkFlag(
      useQuantiles,
      "useQuantiles",
      orNull = orNull
    )
  }
  result
}

## A door's reading of what a control has written beside the door's own values
## (checkFlatCopies): a written value stands for one not given, and one given
## beats it, which then waits with the carried ones for the not-used warning.
## Returns the values and that record.
readWrittenCopies <- function(control, flat) {
  written <- writtenControlCopies(control)
  warnWrittenCopies(names(written))
  carried <- attr(control, controlCarriedAttr, exact = TRUE)
  for (name in names(written)) {
    if (is.null(flat[[name]])) {
      flat[[name]] <- written[[name]]
    } else if (!identical(flat[[name]], written[[name]])) {
      carried$values[[name]] <- written[[name]]
    }
  }
  list(flat = flat, carried = carried)
}

## The control a door goes on with, naming nothing of controlWrittenNames: what
## its slots hold the sampler's mirror writes over.
clearWrittenCopies <- function(control) {
  attr(control, controlCutsAttr) <- NULL
  named <- attr(control, controlSuppliedAttr, exact = TRUE)
  if (!is.null(named)) {
    attr(control, controlSuppliedAttr) <-
      named[named %not_in% controlWrittenNames]
  }
  control
}

## The attribute bart() leaves on the control it builds with the count and the
## cut settings it passes flat, for the call that builds the sampler to read.
wrapperCopiesAttr <- "dbarts.flat"

## What dbarts() and dbartsSpec() take of the count and the cut settings: the
## control they go on with, its slot holding the count the forest with no basis
## takes, its plainStatedAttr record what the call stated, and `n.cuts`,
## `useQuantiles` and `stated` for applyCutSettings. A control that holds a
## record comes from a wrapper, which has read its caller's control and passes
## its values flat. `written` holds the names the caller wrote.
readDoorCopies <- function(control, flat, written) {
  flat <- checkFlatCopies(flat$n.trees, flat$n.cuts, flat$useQuantiles)
  stated <- attr(control, plainStatedAttr, exact = TRUE)
  if (is.null(stated)) {
    # a written NULL is the name left out
    stated <- plainForestStated(
      control,
      setdiff(written, setdiff(controlWrittenNames, names(flat)))
    )
    read <- readWrittenCopies(control, flat)
    flat <- read$flat
    control <- clearWrittenCopies(control)
    attr(control, plainStatedAttr) <- stated
    attr(control, controlCarriedAttr) <- read$carried
  }
  if (!is.null(flat$n.trees)) {
    control@n.trees <- flat$n.trees
  }
  list(
    control = control,
    n.cuts = flat$n.cuts,
    useQuantiles = flat$useQuantiles,
    stated = stated
  )
}

## A sampler's data object holds its rule as plain TRUE or FALSE. That no caller
## stated a FALSE is the NA its written slot then holds, read where a rule
## written on a control is used beside one nobody stated and where $setData keeps
## the sampler's beside it. It goes in dbarts 1.1-0 with dbartsControl()'s
## useQuantiles argument.

## Whether a data object's caller stated its rule.
dataStatesRule <- function(data) {
  !is.na(data@useQuantiles) && is.null(dataWritten(data, "useQuantiles"))
}

## A data object with its rule stated.
stateDataRule <- function(data, useQuantiles) {
  data@useQuantiles <- useQuantiles
  dataWritten(data, "useQuantiles") <- NULL
  data
}

## A data object as a sampler holds it: a rule nobody stated reads FALSE.
holdDataRule <- function(data) {
  if (is.na(data@useQuantiles)) {
    data@useQuantiles <- FALSE
    dataWritten(data, "useQuantiles") <- NA
  }
  data
}

## A hazard sampler builds its own person-period rows and its period column is
## the last, named period; a hand-built matrix named otherwise is refused. A
## matrix without names is read by position, as dbarts() leaves one.
refuseUnnamedPeriod <- function(data, hazard, where) {
  nms <- colnames(dataPredictors(data))
  if (hazard && !is.null(nms) && !identical(nms[length(nms)], "period")) {
    stop(
      where,
      ": a hazard sampler builds its own person-period rows, and the last ",
      "column of 'x' must be named 'period'; give the sampler survival data ",
      "(Surv(time, status) ~ ...) at $setData, or fit the rows you built ",
      "with family = \"binomial\", the period a predictor",
      call. = FALSE
    )
  }
  invisible(data)
}

## A data object with its stated count read as a sampler of `hazard` reads it,
## over the columns the sampler holds, a hazard fit's period among them, which
## dbartsData() cannot know.
restateCount <- function(data, hazard) {
  stated <- dataWritten(data, "n.cuts")
  if (!is.null(stated)) {
    data@n.cuts <- readCutCounts(stated, dataPredictors(data), hazard)
    dataWritten(data, "n.cuts") <- NULL
  }
  data
}

## The cut settings a data object goes on with: a stated count or rule is used,
## and beside a grid the data object carries, the grid is derived again at it. A
## count the data object holds otherwise stands, read over the columns of a
## hazard fit, its period among them. With none, an unstated count is 100; an
## unstated rule stays NA.
applyCutSettings <- function(data, copies, hazard = FALSE) {
  data <- restateCount(data, hazard)
  cutsStated <- "n.cuts" %in% names(copies$stated)
  ruleStated <- "useQuantiles" %in% names(copies$stated)
  if (cutsStated) {
    data@n.cuts <- readCutCounts(copies$n.cuts, dataPredictors(data), hazard)
  } else if (length(data@n.cuts) == 0L || anyNA(data@n.cuts)) {
    data@n.cuts <- rep_len(100L, ncol(dataPredictors(data)))
  }
  if (ruleStated) {
    data <- stateDataRule(data, copies$useQuantiles)
  }
  if (cutsStated || ruleStated) {
    data@cutPoints <- NULL
  }
  data
}

## The tree count at the level of the fitting function: the n.trees the call
## gave, the summed counts of the forests with no basis that state no count of
## their own (a stated count sits outside it), NA wherever it reaches no
## forest: every forest with no basis states its own, or every forest has a
## basis. The one forest's on a model of one. NULL on a model recording none.
fittingLevelCount <- function(model, data) {
  counts <- lapply(model@forests, methods::slot, "n.trees")
  if (length(counts) == 0L || any(vapply(counts, is.null, NA))) {
    return(NULL)
  }
  counts <- unlist(counts)
  plain <- forestsWithNoBasis(model, data)
  if (length(counts) == 1L) {
    return(counts[1L])
  }
  if (length(plain) == 0L) {
    return(NA_integer_)
  }
  takes <- vapply(model@forests, methods::slot, NA, "fit.count")
  taking <- plain[takes[plain]]
  if (length(taking) > 0L) sum(counts[taking]) else NA_integer_
}

## Which of a model's forests have no basis, by position.
forestsWithNoBasis <- function(model, data) {
  numForests <- length(model@forests)
  hasBasis <- rep_len(FALSE, numForests)
  bases <- dataBases(data)
  if (!is.null(bases)) {
    hasBasis[seq_along(bases)] <- !vapply(bases, is.null, NA)
  }
  which(!hasBasis[seq_len(numForests)])
}

## What a model and data object hold of what a control copies, as a sampler over
## them runs it: the count at the fitting function's level, the rule, an unstated
## one reading as uniform, and the cut count.
heldCopies <- function(model, data) {
  list(
    n.trees = fittingLevelCount(model, data),
    useQuantiles = isTRUE(data@useQuantiles),
    n.cuts = data@n.cuts
  )
}

## Writes the control's n.trees, useQuantiles and binary from the model and data
## a sampler takes: the count at the fitting function's level, the data object's
## rule, and whether the family is binary, a model whose family is "auto"
## leaving the control's own. The mirror is written beside them, the slots stop
## reading as named by the caller and a written cut count comes off.
## 'copies' is heldCopies' of the two.
mirrorControl <- function(
  control,
  model,
  data,
  copies = heldCopies(model, data)
) {
  if (!is.null(copies$n.trees)) {
    control@n.trees <- copies$n.trees
  }
  control@useQuantiles <- copies$useQuantiles
  if (!identical(model@family, "auto")) {
    control@binary <- isBinaryFamily(model@family)
  }
  control <- clearWrittenCopies(control)
  attr(control, controlMirrorAttr) <- list(
    n.trees = control@n.trees,
    useQuantiles = control@useQuantiles,
    binary = control@binary,
    n.cuts = copies$n.cuts
  )
  control
}

## The attribute a fitting function leaves on a control it took from a fit:
## the door and the copies it set aside, for the not-used warning once the
## call knows what it takes.
controlCarriedAttr <- "dbarts.carried"

## A control a door may read: what a fit carried states nothing, so each
## carried value goes back to a fresh control's and is kept aside, and an edit
## of a fit's value goes on as named by the caller, whatever it equals. The
## mirror comes off. A control handed on by a wrapper keeps the wrapper's record.
releaseCarriedControl <- function(control, door) {
  carried <- attr(control, controlCarriedAttr, exact = TRUE)
  if (is.null(carried)) {
    carried <- list(door = door, values = list())
  }
  if (!is.null(controlMirror(control))) {
    held <- controlCopiesHeld(control)
    carried$values[names(held$carried)] <- held$carried
    for (name in setdiff(names(held$carried), "n.cuts")) {
      methods::slot(control, name) <- freshControlValue(name)
    }
    attr(control, controlSuppliedAttr) <- union(
      controlSuppliedSlots(control),
      setdiff(names(held$written), "n.cuts")
    )
    attr(control, controlMirrorAttr) <- NULL
  }
  attr(control, controlCarriedAttr) <- carried
  control
}

## The not-used warning, on every call: each of `values`, a control's by name,
## that differs from what the call takes, `takes`, gets the door's words, `says`,
## "%s" standing for what the call takes.
warnNotUsed <- function(values, takes, says) {
  shown <- function(value) paste(unique(value), collapse = ", ")
  for (name in names(takes)) {
    # a carried NA is no count: the fit it came from had none for the call
    if (is.null(values[[name]]) || anyNA(values[[name]])) {
      next
    }
    if (!sameRecycled(values[[name]], takes[[name]])) {
      warnClassed(
        "dbartsControlNotUsedWarning",
        "the control's ",
        name,
        " (",
        shown(values[[name]]),
        ") is not used: ",
        sub("%s", shown(takes[[name]]), says[[name]], fixed = TRUE)
      )
    }
  }
  invisible(NULL)
}

## Whether a control's value and what a call takes are one when the shorter is
## recycled: a cut count against a data object's per column, a count against
## xbart's grid.
sameRecycled <- function(value, held) {
  size <- max(length(value), length(held))
  identical(rep_len(as.integer(value), size), rep_len(as.integer(held), size))
}

## What the not-used warning says of each value at a door: "sampler" at
## $setControl, "xbart", "hand" at new("dbartsSampler", ...), or the fitting
## function that names itself in its remedy, where `forests` says whether the
## call can take forest(n.trees = ).
notUsedWords <- function(door, model, data, forests = TRUE) {
  named <- function(words) stats::setNames(as.list(words), controlWrittenNames)
  remedy <- function(name, what) {
    paste0(
      "this fit takes %s; state the ",
      what,
      " as ",
      if (!identical(door, "dbartsSpec")) paste0(door, "(", name, " = ) or "),
      "dbartsData(",
      name,
      " = )"
    )
  }
  switch(
    door,
    sampler = named(rep(
      "this sampler keeps its %s, fixed when it was created",
      length(controlWrittenNames)
    )),
    xbart = named(paste0(
      "this cross-validation takes %s; state it as xbart(",
      controlWrittenNames,
      " = )"
    )),
    hand = c(
      named(paste0(
        "a sampler assembled by hand takes the ",
        c("model's count", "data object's count", "data object's rule"),
        ", %s"
      )),
      list(
        binary = paste0(
          "a sampler assembled by hand takes the model's family, \"",
          model@family,
          "\""
        )
      )
    ),
    list(
      n.trees = fitCountWords(door, model, data, forests),
      n.cuts = remedy("n.cuts", "count"),
      useQuantiles = remedy("useQuantiles", "rule")
    )
  )
}

## What the not-used warning says of a count at a fitting function: where the
## count it takes sits among the forests, and how to state another.
fitCountWords <- function(door, model, data, forests) {
  plain <- length(forestsWithNoBasis(model, data))
  # every forest has a basis only where forests were stated
  if (plain == 0L && length(model@forests) > 1L) {
    return(paste0(
      "every forest of this fit has a basis, so no count is taken; ",
      "state the count as forest(n.trees = )"
    ))
  }
  if (plain == 0L) {
    return(paste0(
      "this fit's forest has %s trees; ",
      "state the count as forest(n.trees = )"
    ))
  }
  if (identical(fittingLevelCount(model, data), NA_integer_)) {
    return(paste0(
      "every forest of this fit with no basis states its own count; ",
      "state the count as forest(n.trees = )"
    ))
  }
  paste0(
    "this fit has %s trees",
    if (length(model@forests) > 1L) {
      paste0(" in its forest", if (plain > 1L) "s", " with no basis")
    },
    "; state the count as ",
    door,
    "(n.trees = )",
    if (forests) " or forest(n.trees = )"
  )
}

## The model and data a sampler takes from a control, a model and a data
## object handed to it. A model that records no count takes the control's. A
## count or rule written on the control is used where the model or the data
## object states none, the grid then derived again under a rule, and refused by
## name where it states another; a count has no forest to go to where every
## forest has a basis. A data object taken from a survival fit keeps its status
## only under a survival model. Anything else the model and data hold stands.
takeControlReadings <- function(control, model, data) {
  if (
    !is.null(model@hazard.periods) &&
      !is.null(data@survival)
  ) {
    stop(
      "new: a sampler is not made from survival data; give them to dbarts() ",
      "at creation, or to $setData on an existing hazard sampler",
      call. = FALSE
    )
  }
  refuseUnnamedPeriod(data, !is.null(model@hazard.periods), "new")
  data <- restateCount(data, !is.null(model@hazard.periods))
  if (!identical(model@family, "aft")) {
    data@status <- NULL
  }
  written <- writtenControlCopies(control)
  if (length(model@forests) == 0L) {
    model@forests <- list(new("dbartsForestRecord"))
  }
  records <- model@forests
  refuse <- function(name, what) {
    stop(
      "the control's '",
      name,
      "' (",
      methods::slot(control, name),
      ") ",
      what,
      "; leave it out of dbartsControl()",
      call. = FALSE
    )
  }
  if (!is.null(written$n.trees)) {
    plain <- forestsWithNoBasis(model, data)
    if (length(plain) == 0L) {
      refuse(
        "n.trees",
        "is the tree count of the forest with no basis, and every forest of this model has a basis"
      )
    }
    own <- records[[plain[1L]]]
    if (!("n.trees" %in% own@stated)) {
      own@n.trees <- written$n.trees
      own@stated <- c(own@stated, "n.trees")
      records[[plain[1L]]] <- own
    } else if (!identical(own@n.trees, written$n.trees)) {
      refuse(
        "n.trees",
        paste0(
          "differs from the count the model states (",
          own@n.trees,
          "), which a sampler assembled by hand takes"
        )
      )
    }
  } else if (is.null(records[[1L]]@n.trees)) {
    records[[1L]]@n.trees <- control@n.trees
  }
  model@forests <- records
  if (!is.null(written$useQuantiles)) {
    if (!dataStatesRule(data)) {
      data <- stateDataRule(data, written$useQuantiles)
      data@cutPoints <- NULL
    } else if (!identical(data@useQuantiles, written$useQuantiles)) {
      refuse(
        "useQuantiles",
        paste0(
          "differs from the rule the data object states (",
          data@useQuantiles,
          "), which a sampler assembled by hand takes"
        )
      )
    }
  }
  list(model = model, data = holdDataRule(data))
}

## The warnings at new("dbartsSampler", control, model, data): the deprecation
## of what the caller wrote, and the not-used warning for what the control
## carries beside the model and data taken, a written cut count, which the data
## object's governs there, and any binary flag beside a model that names its
## family.
warnDirectDoorNotUsed <- function(control, model, data) {
  held <- controlCopiesHeld(
    control,
    dataPredictors(data),
    !is.null(model@hazard.periods)
  )
  warnWrittenCopies(names(held$written))
  values <- held$carried
  if (!is.null(held$written$n.cuts)) {
    values$n.cuts <- held$written$n.cuts
  }
  takes <- heldCopies(model, data)
  if (
    !identical(controlValueKind(control, "binary"), "silent") &&
      !identical(model@family, "auto")
  ) {
    values$binary <- control@binary
    takes$binary <- isBinaryFamily(model@family)
  }
  warnNotUsed(values, takes, notUsedWords("hand", model))
}

## The family the bridge is handed for a model: its own, a model whose family
## is "auto" taking the control's binary flag as probit's.
bridgeFamily <- function(control, model) {
  if (!identical(model@family, "auto")) {
    model@family
  } else if (isTRUE(control@binary)) {
    "probit"
  } else {
    ""
  }
}

## The moved structure of a model given to $setModel against the sampler's, as
## the text of a refusal or NULL: each forest's count, columns, interactions,
## blocks, basis and label, the variance forest's count and columns, the
## category count and the hazard periods. A model recording no forest, one made
## by hand, and a record not stating its count state no change: a count nobody
## stated is a default, and the sampler keeps its own. What else a record holds
## is not structure: a parameter stays the sampler's and a move setting is
## installed (keepModelRecords).
movedStructureRefusal <- function(newModel, model) {
  if (
    length(newModel@forests) == 0L ||
      (identical(newModel@forests, model@forests) &&
        identical(newModel@variance, model@variance) &&
        identical(newModel@n.categories, model@n.categories) &&
        identical(newModel@hazard.periods, model@hazard.periods))
  ) {
    return(NULL)
  }
  # what, this sampler's and the given model's, and whether the refusal shows them
  row <- function(what, own, given, shown = TRUE) {
    list(what = what, own = own, given = given, shown = shown)
  }
  statedCount <- function(given, own) {
    if ("n.trees" %in% given@stated) given@n.trees else own@n.trees
  }
  rows <- list(row(
    "the number of forests",
    length(model@forests),
    length(newModel@forests)
  ))
  if (length(newModel@forests) == length(model@forests)) {
    for (index in seq_along(model@forests)) {
      own <- model@forests[[index]]
      given <- newModel@forests[[index]]
      forest <- paste0(
        forestKnobLabel(
          vapply(model@forests, methods::slot, "", "label"),
          index
        ),
        "'s "
      )
      rows <- c(
        rows,
        list(
          row(
            paste0(forest, "tree count"),
            own@n.trees,
            statedCount(given, own)
          ),
          row(paste0(forest, "'vars'"), own@vars, given@vars),
          row(
            paste0(forest, "'interactions'"),
            own@interactions,
            given@interactions,
            FALSE
          ),
          row(paste0(forest, "'blocks'"), own@blocks, given@blocks, FALSE),
          row(
            paste0(forest, "'basis'"),
            own@basis.term$label,
            given@basis.term$label
          ),
          row(paste0(forest, "label"), own@label, given@label)
        )
      )
    }
  }
  own <- model@variance
  given <- newModel@variance
  rows <- c(
    rows,
    list(row(
      "whether there is a variance forest",
      is.null(own),
      is.null(given),
      FALSE
    )),
    if (!is.null(own) && !is.null(given)) {
      list(
        row(
          "the variance forest's tree count",
          own@n.trees,
          statedCount(given, own)
        ),
        row("the columns of the variance forest", own@columns, given@columns)
      )
    },
    list(
      row(
        "the number of categories",
        model@n.categories,
        newModel@n.categories
      ),
      row(
        "the hazard periods",
        model@hazard.periods,
        newModel@hazard.periods,
        FALSE
      )
    )
  )
  shown <- function(value) {
    if (is.null(value)) "none" else paste(value, collapse = ", ")
  }
  for (moved in rows) {
    if (!identical(moved$own, moved$given)) {
      return(paste0(
        "$setModel cannot change ",
        moved$what,
        if (moved$shown) {
          paste0(
            ": this sampler's is ",
            shown(moved$own),
            " and the model's is ",
            shown(moved$given)
          )
        },
        "; make a new sampler instead"
      ))
    }
  }
  NULL
}

## The model facts a sampler holds for its life, written onto a model given
## to $setModel from the one it replaces: the forests, the variance forest,
## the category count, the shape setting and the hazard periods. The move
## settings the given model's records state are the exception: they are not
## model, and the install takes them.
keepModelRecords <- function(newModel, model) {
  given <- newModel@forests
  variance <- newModel@variance
  for (name in c(
    "forests",
    "variance",
    "n.categories",
    "shape",
    "hazard.periods"
  )) {
    kept <- methods::slot(model, name)
    if (!identical(methods::slot(newModel, name), kept)) {
      newModel <- putSlot(newModel, name, kept)
    }
  }
  if (length(given) > 0L) {
    for (index in seq_along(given)) {
      moves <- given[[index]]@moves
      if (!identical(moves, newModel@forests[[index]]@moves)) {
        newModel@forests[[index]]@moves <- moves
      }
    }
    if (!is.null(variance)) {
      newModel@variance@moves <- variance@moves
    }
  }
  newModel
}
