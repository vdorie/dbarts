## The short summaries that print() gives of a data, control or model object.
## str() still lists every slot.

## `lead`, the items joined by commas and `tail`, on one line of at most
## `width`: items are left off the end, with "...", until it fits. The first
## item always stays.
listLine <- function(lead, items, tail = "", width = getOption("width")) {
  line <- paste0(lead, toString(items), tail)
  keep <- length(items) - 1L
  while (nchar(line, "width") > width && keep > 0L) {
    line <- paste0(lead, toString(c(items[seq_len(keep)], "...")), tail)
    keep <- keep - 1L
  }
  line
}

## A value as a call writes it, a whole number without its "L".
valueText <- function(value) {
  if (is.integer(value)) {
    value <- as.numeric(value)
  }
  deparse1(value)
}

countText <- function(n, noun) paste0(n, " ", noun, if (n != 1) "s")

andList <- function(items) {
  n <- length(items)
  if (n < 2L) {
    return(items)
  }
  paste0(toString(items[-n]), " and ", items[n])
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
    tail <- paste0("), ", countText(sum(counts), "trial"), " in all")
    lead <- paste0(lead, "counts in ", ncol(counts), " columns")
    if (is.null(colnames(counts))) {
      return(paste0(lead, ", ", countText(sum(counts), "trial"), " in all"))
    }
    return(listLine(paste0(lead, " ("), colnames(counts), tail))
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
  if (identical(data@response.type, "logical")) {
    paste0(lead, "logical")
  } else if (is.null(name)) {
    paste0(lead, "numeric")
  } else {
    paste0("  response: ", name)
  }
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
  lead <- paste0(
    "dbarts data: ",
    countText(summaryRows(data), "observation"),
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
  basisLine <- if (!is.null(bases)) {
    has <- !vapply(bases, is.null, NA)
    written <- data@basis.written[has]
    paste0(
      "  ",
      countText(length(bases), "forest"),
      ", ",
      sum(has),
      " with a basis"
    )
  }
  if (!is.null(bases) && length(written) > 0L && !anyNA(written)) {
    basisLine <- listLine(paste0(basisLine, " ("), written, ")")
  }

  omitted <- length(data@na.action)
  masked <- sum(dataActive(data) == 0)
  c(
    header,
    responseLine(data),
    if (length(held) == 0L) {
      "  no weights, offset or test set"
    } else {
      paste0("  with ", andList(held))
    },
    basisLine,
    if (omitted > 0L) {
      paste0("  ", countText(omitted, "row"), " left out for missing values")
    },
    if (masked > 0L) {
      paste0("  ", countText(masked, "row"), " switched off (setActiveRows)")
    },
    "  model.frame() gives the data, str() every slot"
  )
}

## The control's settings that are shown only where they differ from the
## default. The others are shown always, or are not the caller's to set.
controlOtherSettings <- c(
  "verbose",
  "keepTrainingFits",
  "keepFits",
  "keepForestFits",
  "useQuantiles",
  "levelGibbs",
  "rescaleTrees",
  "keepTrees",
  "storage",
  "printEvery",
  "printCutoffs",
  "categoricalExhaustiveCap",
  "testFitParallelCutoff",
  "predictParallelCutoff",
  "sparseDensityThreshold",
  "proposal.probs",
  "n.perturb.cuts",
  "updateState",
  "freshLatentsAfterChange"
)

controlSummaryLines <- function(control) {
  default <- methods::new("dbartsControl")
  changed <- unlist(lapply(controlOtherSettings, function(name) {
    value <- as.vector(methods::slot(control, name))
    if (identical(value, as.vector(methods::slot(default, name)))) {
      return(NULL)
    }
    if (name == "proposal.probs") {
      return(name)
    }
    if (name == "levelGibbs") {
      # the argument that sets it is treeShift
      return(paste0(
        "treeShift = \"",
        if (isTRUE(value)) "always" else "never",
        "\""
      ))
    }
    paste0(name, " = ", valueText(value))
  }))
  if (!is.null(control@n.cuts)) {
    changed <- c(
      changed,
      paste0("n.cuts = ", valueText(unname(control@n.cuts)))
    )
  }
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
    if (length(changed) > 0L) listLine("  not at default: ", changed),
    "  str() gives every slot"
  )
}

## The leaf prior as the call that states it: what the caller named, else the
## k the family runs.
leafPriorCall <- function(model) {
  prior <- model@leaf.prior
  spread <- if (!is.null(prior@prior.sd)) {
    paste0("sd = ", deparsedPrior(prior@prior.sd))
  } else if (!is.null(prior@k)) {
    paste0("k = ", deparsedPrior(prior@k))
  } else if (is(model@leaf.hyperprior, "dbartsFixedHyperprior")) {
    paste0("k = ", deparsedPrior(model@leaf.hyperprior@k))
  } else {
    paste0("k = ", deparsedPrior(model@leaf.hyperprior))
  }
  if (is(prior, "dbartsLinearPrior")) {
    paste0("linear(columns = ", valueText(prior@columns), ", ", spread, ")")
  } else {
    paste0("normal(", spread, ")")
  }
}

splitProbabilitiesLine <- function(prior) {
  if (is(prior, "dbartsDartPrior")) {
    default <- dart()
    # update.delay is not listed: a sampler fills it in from n.burn
    names <- c("a", "b", "rho", "alpha", "update.alpha")
    changed <- names[
      !vapply(
        names,
        function(name) {
          identical(methods::slot(prior, name), methods::slot(default, name))
        },
        NA
      )
    ]
    stated <- vapply(
      changed,
      function(name) {
        paste0(name, " = ", deparse1(methods::slot(prior, name)))
      },
      ""
    )
    return(listLine("  split.probs = dart(", stated, ")"))
  }
  probs <- prior@splitProbabilities
  if (length(probs) == 0L) {
    return("  split.probs: every predictor alike")
  }
  values <- as.character(signif(probs, 4L))
  if (!is.null(names(probs))) {
    values <- paste0(names(probs), " = ", values)
  }
  listLine("  split.probs = c(", values, ")")
}

## One line for each forest of a model of several.
forestRecordLines <- function(records) {
  vapply(
    seq_along(records),
    function(index) {
      record <- records[[index]]
      stated <- c(
        if (!is.null(record@basis.term)) {
          paste0("basis = ", record@basis.term$label)
        },
        if (!is.na(record@sd)) paste0("sd = ", printedNumber(record@sd)),
        if (!is.null(record@n.trees)) paste0("n.trees = ", record@n.trees),
        if (!is.na(record@base)) paste0("base = ", record@base),
        if (!is.na(record@power)) paste0("power = ", record@power),
        if (!is.null(record@vars)) {
          paste0("vars: ", countText(length(record@vars), "column"))
        }
      )
      lead <- paste0("    ", index, " ", record@label, ": ")
      listLine(lead, stated)
    },
    ""
  )
}

modelSummaryLines <- function(model) {
  family <- if (is.null(model@family.spec)) {
    model@family
  } else {
    model@family.spec@token
  }
  if (!is.null(model@resid.df)) {
    family <- paste0(
      "student, df ",
      if (model@resid.df > 0) paste0("= ", model@resid.df) else "drawn"
    )
  } else if (identical(model@family, "nbinom") && isTRUE(model@shape > 0)) {
    family <- paste0("nbinom, shape = ", model@shape)
  }
  # these families have no residual variance to give a prior to
  noSigma <- model@family %in%
    c("probit", "logistic", "multinomial", "ordinal", "nbinom")
  records <- model@forests
  several <- length(records) > 1L
  variance <- model@variance
  constraints <- c(
    if (!is.null(model@monotone)) "monotone",
    if (
      !is.null(model@interaction.max.order) ||
        !is.null(model@interaction.forbidden)
    ) {
      "interactions"
    },
    if (!is.null(model@block.of.column)) "blocks"
  )
  c(
    paste0("dbarts model: family = ", family),
    paste0(
      "  tree prior: power = ",
      model@tree.prior@power,
      ", base = ",
      model@tree.prior@base
    ),
    splitProbabilitiesLine(model@tree.prior),
    paste0("  leaf.prior = ", leafPriorCall(model)),
    if (noSigma) {
      "  sigma: none, this family has no residual variance"
    } else {
      paste0("  sigma = ", formatResidPrior(model@resid.prior))
    },
    if (several) c("  forests:", forestRecordLines(records)),
    if (!is.null(variance)) {
      paste0(
        "  variance = varianceForest(n.trees = ",
        variance@n.trees,
        ", base = ",
        variance@base,
        ", power = ",
        variance@power,
        ")"
      )
    },
    if (length(constraints) > 0L) {
      listLine("  constraints: ", constraints)
    },
    "  str() gives every slot"
  )
}
