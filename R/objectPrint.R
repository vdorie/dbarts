## The short summaries that print() gives of a data, control or model object.
## str() still lists every slot.

## `lead`, the items joined by commas and `tail`, on one line no wider than the
## console: items are left off the end, with "...", until it fits. The first
## item always stays.
listLine <- function(lead, items, tail = "") {
  line <- paste0(lead, toString(items), tail)
  keep <- length(items) - 1L
  while (nchar(line, "width") > getOption("width") && keep > 0L) {
    line <- paste0(lead, toString(c(items[seq_len(keep)], "...")), tail)
    keep <- keep - 1L
  }
  line
}

## `lead` and the items joined by commas, over as many lines as they need, a
## line broken only between items; NULL for no items. strwrap() would break an
## item at its spaces.
wrapItems <- function(items, indent, lead = "") {
  if (length(items) == 0L) {
    return(NULL)
  }
  items <- paste0(items, c(rep(",", length(items) - 1L), ""))
  lines <- paste0(strrep(" ", indent), lead, items[1L])
  for (item in items[-1L]) {
    last <- length(lines)
    joined <- paste(lines[last], item)
    if (nchar(joined, "width") <= getOption("width")) {
      lines[last] <- joined
    } else {
      lines <- c(lines, paste0(strrep(" ", indent + 2L), item))
    }
  }
  lines
}

## A value as a call writes it, a whole number without its "L".
valueText <- function(value) {
  deparse1(if (is.integer(value)) as.numeric(value) else value)
}

countText <- function(n, noun) paste0(n, " ", noun, if (n != 1) "s")

andList <- function(items) {
  n <- length(items)
  if (n < 2L) items else paste0(toString(items[-n]), " and ", items[n])
}

## The response's line: its name where the object has one, then what it is
## where that is not plain numbers.
responseLine <- function(data) {
  name <- if (dataKeepsFrame(data)) {
    formula <- data@build$formula
    if (length(formula) == 3L) deparse1(formula[[2L]])
  } else if (dataHoldsModelFrame(data)) {
    names(data@model.frame)[1L]
  }
  counts <- if (!dataKeepsFrame(data)) dataCounts(data)
  levels <- data@response.levels
  status <- dataStatus(data)
  if (is.null(status)) {
    status <- data@survival$status
  }
  censored <- if (!is.null(status)) {
    sum(status == 0, na.rm = TRUE)
  } else if (dataKeepsFrame(data)) {
    data@build$censored
  }

  lead <- paste0("  response: ", if (!is.null(name)) paste0(name, ", "))
  if (!is.null(counts) && !isTRUE(data@counts.as.factor)) {
    trials <- paste0(countText(sum(counts), "trial"), " in all")
    lead <- paste0(lead, "counts in ", ncol(counts), " columns")
    if (is.null(colnames(counts))) {
      return(paste0(lead, ", ", trials))
    }
    lead <- paste0(lead, " (")
    return(listLine(lead, colnames(counts), paste0("), ", trials)))
  }
  if (!is.null(counts)) {
    levels <- colnames(counts)
  }
  if (!is.null(levels)) {
    kind <- switch(
      data@response.type,
      "ordered factor" = "an ordered factor with levels ",
      character = "text with values ",
      "a factor with levels "
    )
    return(listLine(paste0(lead, kind), levels))
  }
  if (!is.null(censored)) {
    return(paste0(
      lead,
      if (is.null(name)) "survival times, ",
      censored,
      " of ",
      summaryRows(data),
      " censored"
    ))
  }
  kind <- if (identical(data@response.type, "logical")) {
    "logical"
  } else if (is.null(name)) {
    "numeric"
  }
  # plain numbers under a name: the name alone, without the comma
  sub(", $", "", paste0(lead, kind))
}

summaryRows <- function(data) {
  if (dataKeepsFrame(data)) data@build$nobs else dataNumObservations(data)
}

dataSummaryLines <- function(data) {
  predictors <- if (dataKeepsFrame(data)) {
    data@build$coding$x
  } else {
    predictorShape(data)
  }
  # a hazard sampler's rows are each subject's at periods 1, 2 and on, the
  # period its data's last column
  periods <- recordedSlot(data, "layout")$hazard
  isHazard <- isTRUE(periods > 0L)
  size <- if (isHazard) {
    x <- dataPredictors(data)
    subjects <- sum(as.vector(x[, ncol(x)]) == 1)
    paste0(
      countText(subjects, "subject"),
      " over ",
      countText(periods, "period")
    )
  } else {
    countText(summaryRows(data), "observation")
  }
  lead <- paste0(
    "dbarts data: ",
    size,
    ", ",
    countText(ncol(predictors), "predictor")
  )
  header <- if (is.null(colnames(predictors))) {
    lead
  } else {
    listLine(paste0(lead, " ("), colnames(predictors), ")")
  }

  forestWeights <- dataHoldsModelFrame(data) &&
    any(startsWith(names(data@model.frame), "(forest.weights."))
  held <- c(
    if (!is.null(dataWeights(data))) "weights",
    if (forestWeights) "forest weights",
    if (!is.null(dataOffset(data)) || !is.null(dataCategoryOffset(data))) {
      "an offset"
    },
    if (dataHasTestRows(data)) {
      paste0("a test set of ", countText(dataNumTestRows(data), "row"))
    }
  )

  bases <- dataBases(data)
  withBasis <- sum(!vapply(bases, is.null, NA))

  omitted <- length(data@na.action)
  masked <- sum(dataActive(data) == 0)
  c(
    header,
    if (isHazard) {
      paste0("  ", countText(summaryRows(data), "person-period row"))
    },
    responseLine(data),
    if (length(held) == 0L) {
      "  no weights, offset or test set"
    } else {
      paste0("  with ", andList(held))
    },
    if (!is.null(bases)) {
      paste0(
        "  ",
        countText(length(bases), "forest"),
        if (withBasis > 0L) paste0(", ", withBasis, " with a basis")
      )
    },
    if (omitted > 0L) {
      paste0("  ", countText(omitted, "row"), " left out for missing values")
    },
    if (masked > 0L) {
      paste0("  ", countText(masked, "row"), " switched off (setActiveRows)")
    },
    "  model.frame() gives the data, str() every slot"
  )
}

controlSummaryLines <- function(control) {
  default <- methods::new("dbartsControl")
  # shown only where they differ from the default: the rest are shown always,
  # or are not the caller's to set
  settings <- setdiff(
    methods::slotNames("dbartsControl"),
    c(
      c("binary", "call", "supplied", "mirror", "seed"),
      c("n.samples", "n.burn", "n.trees", "n.chains", "n.threads", "n.thin")
    )
  )
  changed <- unlist(lapply(settings, function(name) {
    value <- as.vector(methods::slot(control, name))
    if (identical(value, as.vector(methods::slot(default, name)))) {
      return(NULL)
    }
    if (name == "proposal.probs") {
      return(name)
    }
    if (name == "levelGibbs") {
      # the argument that sets it is treeShift
      return(paste0("treeShift = \"", treeShiftWords(value), "\""))
    }
    paste0(name, " = ", valueText(value))
  }))
  c(
    "dbarts control",
    paste0(
      "  n.chains: ",
      control@n.chains,
      if (!is.na(control@n.trees)) paste0(", n.trees: ", control@n.trees),
      ", n.threads: ",
      control@n.threads
    ),
    paste0(
      "  n.burn: ",
      control@n.burn,
      if (!is.na(control@n.samples)) {
        paste0(", kept draws (per chain): ", control@n.samples)
      },
      ", n.thin: ",
      control@n.thin
    ),
    if (!is.na(control@seed)) paste0("  seed: ", control@seed),
    wrapItems(changed, 2L, "not at default: "),
    "  str() gives every slot"
  )
}

## The leaf prior as the call that states it: what the caller named, else the
## k the family runs.
leafPriorCall <- function(model) {
  prior <- model@leaf.prior
  k <- prior@k
  if (is.null(k)) {
    k <- model@leaf.hyperprior
    if (is(k, "dbartsFixedHyperprior")) {
      k <- k@k
    }
  }
  spread <- if (is.null(prior@prior.sd)) {
    paste0("k = ", deparsedPrior(k))
  } else {
    paste0("sd = ", deparsedPrior(prior@prior.sd))
  }
  if (is(prior, "dbartsLinearPrior")) {
    paste0("linear(columns = ", valueText(prior@columns), ", ", spread, ")")
  } else {
    paste0("normal(", spread, ")")
  }
}

splitProbabilitiesLines <- function(prior) {
  if (is(prior, "dbartsDartPrior")) {
    shown <- sub(" = ", ": ", shownSplitProbabilities(prior), fixed = TRUE)
    return(wrapItems(strsplit(shown, ", ", fixed = TRUE)[[1L]], 2L))
  }
  probs <- prior@splitProbabilities
  if (length(probs) == 0L) {
    return("  split.probs: every predictor alike")
  }
  values <- as.character(signif(probs, 4L))
  named <- paste0(names(probs), if (!is.null(names(probs))) " = ", values)
  listLine("  split.probs: c(", named, ")")
}

## A forest's own move settings, a record's `moves`, in forest()'s words.
moveItems <- function(moves) {
  c(
    if (!is.null(moves$proposal.probs)) "proposal.probs",
    if (!is.null(moves$n.perturb.cuts)) {
      paste0("n.perturb.cuts = ", valueText(moves$n.perturb.cuts))
    },
    if (!is.null(moves$levelGibbs)) {
      paste0("treeShift = \"", treeShiftWords(moves$levelGibbs), "\"")
    }
  )
}

## The tree count and depth a forest's record or the variance record holds.
depthItems <- function(record) {
  c(
    if (!is.null(record@n.trees)) paste0("n.trees = ", record@n.trees),
    if (!is.na(record@base)) paste0("base = ", record@base),
    if (!is.na(record@power)) paste0("power = ", record@power)
  )
}

## What a forest's record says of it, `vars` the columns it may split on.
forestItems <- function(record, vars) {
  df <- record@amplitude.df
  # a basis replaced by numbers has no text to name it by
  label <- record@basis.term$label
  c(
    if (!is.null(record@basis.term)) {
      if (is.null(label)) "with a basis" else paste0("basis = ", label)
    },
    if (!is.na(record@sd)) paste0("sd = ", printedNumber(record@sd)),
    depthItems(record),
    if (isTRUE(record@held.amplitude)) {
      "amplitude = fixed()"
    } else if (identical(df, Inf)) {
      "amplitude = normal()"
    } else if (!is.na(df)) {
      paste0("amplitude = student(df = ", df, ")")
    },
    if (!is.null(vars)) countText(length(vars), "predictor"),
    if (!is.null(record@interactions)) "interactions",
    if (!is.null(record@blocks)) "blocks",
    moveItems(record@moves)
  )
}

## The lines for one forest of a model of several.
forestRecordLines <- function(record, index) {
  lead <- paste0(index, " ", record@label, ": ")
  wrapItems(forestItems(record, record@vars), 4L, lead)
}

varianceLines <- function(record) {
  items <- c(
    depthItems(record),
    if (!is.null(record@columns)) {
      countText(length(record@columns), "predictor")
    },
    moveItems(record@moves)
  )
  wrapItems(items, 2L, "variance: ")
}

modelSummaryLines <- function(model) {
  family <- if (is.null(model@family.spec)) {
    model@family
  } else {
    model@family.spec@token
  }
  if (!is.null(model@resid.df)) {
    family <- paste0(
      "student(",
      if (model@resid.df > 0) paste0("df = ", model@resid.df),
      ")"
    )
  } else if (identical(model@family, "nbinom") && isTRUE(model@shape > 0)) {
    family <- paste0("nbinom(shape = ", model@shape, ")")
  }
  # these families have no residual variance to give a prior to
  noSigma <- model@family %in%
    c("probit", "logistic", "multinomial", "ordinal", "nbinom")
  records <- model@forests
  several <- length(records) > 1L
  # a lone forest has a line where it restricts its columns or states its own
  # moves, which no other line shows
  lone <- length(records) == 1L &&
    (!is.null(model@forest.columns) ||
      length(moveItems(records[[1L]]@moves)) > 0L)
  # of several forests, each line names its own interactions and blocks
  constraints <- c(
    if (!is.null(model@monotone)) "monotone",
    if (
      !several &&
        (!is.null(model@interaction.max.order) ||
          !is.null(model@interaction.forbidden))
    ) {
      "interactions"
    },
    if (!several && !is.null(model@block.of.column)) "blocks"
  )
  c(
    "dbarts model",
    paste0("  family: ", family),
    paste0(
      "  tree prior: power = ",
      model@tree.prior@power,
      ", base = ",
      model@tree.prior@base
    ),
    splitProbabilitiesLines(model@tree.prior),
    paste0("  leaf.prior: ", leafPriorCall(model)),
    if (noSigma) {
      "  sigma: none, this family has no residual variance"
    } else {
      paste0("  sigma: ", formatResidPrior(model@resid.prior))
    },
    if (several) {
      c(
        "  forests:",
        unlist(Map(forestRecordLines, records, seq_along(records)))
      )
    },
    if (lone) {
      items <- forestItems(records[[1L]], model@forest.columns)
      wrapItems(items, 2L, "forest: ")
    },
    if (!is.null(model@variance)) varianceLines(model@variance),
    wrapItems(constraints, 2L, "constraints: "),
    "  str() gives every slot"
  )
}
