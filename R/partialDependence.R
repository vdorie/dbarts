# The arguments pdbart and pd2bart keep for themselves; everything else in the
# call is bart's.
pdbart.ownArgs <- c(
  "xind",
  "levs",
  "levquants",
  "pl",
  "plquants",
  "type",
  "newdata",
  "n.average.rows",
  "average.weights",
  "times"
)

# bart's arguments pdbart sets itself, under either spelling, each mapped to
# the name the refusal gives.
pdbart.setInternally <- c(
  samplerOnly = "samplerOnly",
  sampleronly = "samplerOnly",
  test = "test",
  x.test = "test",
  offset.test = "offset.test"
)

# Families whose prediction is not one value per row per draw, refused by name
# before anything is fit.
pdbart.refuseFamily <- function(token, caller) {
  if (is.null(token) || length(token) != 1L || is.na(token)) {
    return(invisible(NULL))
  }
  if (token %in% c("multinomial", "ordinal")) {
    stop(
      "'",
      caller,
      "' does not serve ",
      if (token == "ordinal") "an " else "a ",
      token,
      " fit, whose prediction is a probability per category; predict on ",
      "new rows with the variable set gives each category's",
      call. = FALSE
    )
  }
  invisible(NULL)
}

pdbart.fitFamily <- function(fit) {
  if (inherits(fit, "bartMultinomial")) {
    "multinomial"
  } else if (inherits(fit, "bartOrdinal")) {
    "ordinal"
  } else if (inherits(fit, "bartNegbin")) {
    "nbinom"
  } else if (inherits(fit, "bartHurdle")) {
    "hurdle.lognormal"
  } else if (is.character(fit$family)) {
    fit$family[1L]
  }
}

# A hazard sampler's model reads as its binary link; the period grid its
# model records is what marks it.
pdbart.samplerFamily <- function(sampler) {
  if (!is.null(sampler$model@hazard.periods)) {
    "hazard"
  } else {
    sampler$model@family
  }
}

# The family a data call would fit, read before fitting: the caller's own,
# or under "auto" the one bart resolves from the response, judged on the rows
# 'subset' keeps. Returns it with the call, which carries the family and a
# 'subset' read for the judgment to the fit.
pdbart.dataFamily <- function(call, object, getData, callingEnv, caller) {
  familySpec <- resolveFamily(
    call$family,
    eval(formals(dbarts::bart)$family),
    caller,
    callingEnv
  )
  token <- familySpec@token
  if (!is.null(call$family)) {
    call <- handOn(
      call,
      list(family = familySpec),
      list(family = call$family)
    )
  }
  if (token != "auto") {
    return(list(family = token, call = call))
  }
  data <- getData()
  dataMissing <- is.null(data)
  data <- if (dataMissing) NULL else data[[1L]]
  response <- autoRawResponse(object, data, dataMissing, callingEnv)
  if (inherits(response, "Surv")) {
    return(list(family = "aft", call = call))
  }
  read <- readAutoSubset(
    call,
    object,
    data,
    dataMissing,
    callingEnv,
    eval(call$subset, callingEnv)
  )
  # the fit refuses a subset that cannot be read, and in its own words
  if (read$unread) {
    return(list(family = token, call = call))
  }
  judged <- function(detect) {
    !is.null(detect(object, data, dataMissing, callingEnv, read$subset))
  }
  family <- if (judged(detectAutoCounts) || judged(detectAutoMultinomial)) {
    "multinomial"
  } else if (judged(detectAutoOrdinal)) {
    "ordinal"
  } else {
    token
  }
  list(family = family, call = read$call)
}

pdbart.flag <- function(value, name) {
  checkFlag(value, name)
}

# A data call: the caller's call rewritten into a bart call, with trees and
# sampler kept, and evaluated where the caller wrote it, so an unevaluated
# argument resolves as bart would resolve it there. The first argument and
# the data are evaluated once, the data here, and bart is handed those values
# (handOn) with what was written, which the fit's call keeps: the rows that
# are averaged over are then the rows the fit was made on, whatever the
# data's expression gives the next time it is read. Returns the data too, as
# 'getData' gives it.
pdbart.fitData <- function(
  object,
  getData,
  matchedCall,
  callingEnv,
  caller,
  type,
  times
) {
  call <- matchedCall[names(matchedCall) %not_in% pdbart.ownArgs]
  argNames <- names(call)[-1L]
  refused <- intersect(argNames, names(pdbart.setInternally))
  if (length(refused) > 0L) {
    stop(
      "'",
      refused[1L],
      "' (bart's '",
      pdbart.setInternally[[refused[1L]]],
      "') is set internally by '",
      caller,
      "' and cannot be given",
      call. = FALSE
    )
  }
  # keepTrees and keepSampler are set below, whatever they were written as
  for (name in intersect(argNames, c("keepTrees", "keeptrees"))) {
    if (!isTRUE(eval(call[[name]], callingEnv))) {
      stop(
        "'",
        caller,
        "' predicts from the saved trees, so '",
        name,
        "' can only be TRUE",
        call. = FALSE
      )
    }
  }
  legacy <- intersect(argNames, names(pdbartBayesTreeNames))
  call <- translatePdbartCall(call, legacy, callingEnv, caller)
  keepSampler <- if ("keepSampler" %in% names(call)) {
    pdbart.flag(eval(call$keepSampler, callingEnv), "keepSampler")
  } else {
    TRUE
  }
  data <- getData()
  judged <- pdbart.dataFamily(
    call,
    object,
    function() data,
    callingEnv,
    caller
  )
  family <- judged$family
  call <- judged$call
  pdbart.refuseFamily(family, caller)
  type <- pdbart.checkFamilyType(type, family, caller)
  if (
    !is.null(times) &&
      (!(identical(family, "aft") || pdbart.isHazardFamily(family)) ||
        type %not_in% c("auto", pdbart.survivalTypes))
  ) {
    pdbart.refuseTimes(type)
  }
  call$keepTrees <- TRUE
  call$keepSampler <- TRUE
  call[[1L]] <- quote(dbarts::bart)
  if (length(legacy) == 0L) {
    notePdbartDefaults(callingEnv)
  }
  call <- handOn(
    call,
    c(list(formula = object), if (!is.null(data)) list(data = data[[1L]])),
    written = as.list(call)
  )
  fit <- holdingBartNotices(eval(call, callingEnv))
  pdbart.refuseFamily(pdbart.fitFamily(fit), caller)
  namedList(fit, keepSampler, data)
}

# A fit kept without its trees or its sampler, refit through the function
# that made it, from its stored call, with both kept.
pdbart.refit <- function(fit, callingEnv, caller) {
  refitCall <- fit$call
  if (
    !is.call(refitCall) ||
      identical(refitCall, call("NA")) ||
      identical(refitCall, call("NULL"))
  ) {
    stop(
      "'",
      caller,
      "' needs a fit kept with keepTrees = TRUE, or one whose call was kept ",
      "so that it can be refit",
      call. = FALSE
    )
  }
  warning(warningCondition(
    paste0(
      "calling ",
      caller,
      " with a fit kept without its trees or sampler refits it from its ",
      "stored call; fit with keepTrees = TRUE to avoid this"
    ),
    class = c("dbartsFallbackWarning", "dbartsWarning")
  ))
  # the stored call is matched, so its names say which door made it, whatever
  # name the function was called by
  if ("x.train" %in% names(refitCall)) {
    refitCall[[1L]] <- quote(dbarts::bartBT)
    refitCall$keeptrees <- TRUE
    refitCall$keepsampler <- TRUE
  } else {
    # the alias's own default is separate chains, which its stored call does
    # not say, so a refit through bart would merge them
    if (
      identical(callName(refitCall), "bart2") &&
        !("combineChains" %in% names(refitCall))
    ) {
      refitCall$combineChains <- FALSE
    }
    refitCall[[1L]] <- quote(dbarts::bart)
    refitCall$keepTrees <- TRUE
    refitCall$keepSampler <- TRUE
  }
  holdingBartNotices(eval(refitCall, callingEnv))
}

# The sampler pdbart predicts from and the fit it reports, from whatever was
# passed first: data, a fit or a sampler. 'object' is list(value) or NULL
# when nothing was passed; 'getData' returns the data argument the same way.
pdbart.prologue <- function(
  object,
  getData,
  matchedCall,
  callingEnv,
  caller,
  type,
  times = NULL
) {
  if (is.null(object)) {
    stop(
      "'formula' is required: a matrix, data frame or formula, a fit, or a ",
      "sampler",
      call. = FALSE
    )
  }
  object <- object[[1L]]
  isFit <- inherits(
    object,
    c("bart", "bartMultinomial", "bartOrdinal", "bartNegbin", "bartHurdle")
  )
  if (!isFit && !inherits(object, "dbartsSampler")) {
    massign[fit, keepSampler, data] <- pdbart.fitData(
      object,
      getData,
      matchedCall,
      callingEnv,
      caller,
      type,
      times
    )
    return(list(
      sampler = pdbart.rowSampler(fit),
      fit = fit,
      keepSampler = keepSampler,
      isSampler = FALSE,
      getData = function() data,
      dataCall = TRUE
    ))
  }

  if ("x.train" %in% names(matchedCall)) {
    warnClassed(
      "dbartsDeprecatedWarning",
      "'x.train' holds a ",
      if (isFit) "fit" else "sampler",
      "; pass it to '",
      caller,
      "' first, unnamed"
    )
  }
  matchedCall <- translatePdbartCall(
    matchedCall,
    intersect(names(matchedCall), "keepsampler"),
    callingEnv,
    caller,
    fits = FALSE
  )
  extra <- setdiff(
    names(matchedCall)[-1L],
    c("formula", "x.train", "keepSampler", pdbart.ownArgs)
  )
  if (length(extra) > 0L) {
    stop(
      "'",
      extra[1L],
      "' has no effect on a ",
      if (isFit) "fit" else "sampler",
      " passed to '",
      caller,
      "', which is not refit",
      call. = FALSE
    )
  }
  keepSampler <- if ("keepSampler" %in% names(matchedCall)) {
    pdbart.flag(eval(matchedCall$keepSampler, callingEnv), "keepSampler")
  } else {
    TRUE
  }

  refuseSavedBy09x(
    if (isFit) pdbart.rowSampler(object) else object,
    if (isFit) "fit" else "sampler"
  )

  if (!isFit) {
    family <- pdbart.samplerFamily(object)
    pdbart.refuseFamily(family, caller)
    if (family == "hazard") {
      stop(
        "'",
        caller,
        "' does not take a hazard sampler, whose rows are person-period ",
        "rows; pass the hazard fit, kept with keepTrees = TRUE",
        call. = FALSE
      )
    }
    if (!object$control@keepTrees) {
      warning(warningCondition(
        paste0(
          "calling ",
          caller,
          " with a sampler that does not have keepTrees set to TRUE will ",
          "cause new samples to be generated and the state to be changed"
        ),
        class = c("dbartsFallbackWarning", "dbartsWarning")
      ))
    }
    return(list(
      sampler = object,
      fit = list(),
      keepSampler = keepSampler,
      isSampler = TRUE
    ))
  }

  fit <- object
  pdbart.refuseFamily(pdbart.fitFamily(fit), caller)
  sampler <- pdbart.rowSampler(fit)
  if (is.null(sampler) || !sampler$control@keepTrees) {
    fit <- pdbart.refit(fit, callingEnv, caller)
  }
  list(
    sampler = pdbart.rowSampler(fit),
    fit = fit,
    keepSampler = keepSampler,
    isSampler = FALSE
  )
}

# The value of an argument given under its own name or its BayesTree
# spelling, as list(value), or NULL when given under neither. 'value' is
# forced only when 'given'.
pdbart.argument <- function(given, value, legacyName, matchedCall, callingEnv) {
  if (given) {
    return(list(value))
  }
  if (legacyName %in% names(matchedCall)) {
    return(list(eval(matchedCall[[legacyName]], callingEnv)))
  }
  NULL
}

# The sampler whose rows a fit was made on: a hurdle fit's zero part, whose
# rows are every observation, or any other fit's own.
pdbart.rowSampler <- function(fit) {
  if (inherits(fit, "bartHurdle")) fit$zero$fit else fit$fit
}

pdbart.isFormulaFit <- function(sampler) {
  !is.null(predictorAttr(sampler$data, "terms"))
}

# The values 'type' can take before the fit is known; each is checked against
# the fit once there is one.
pdbart.types <- c("auto", "bart", "link", "log", "ev", "response", "ppd")
pdbart.types <- c(pdbart.types, "prob", "sigma", "survival", "event", "cumhaz")

# The scales computed per subject at times on aft and hazard fits.
pdbart.survivalTypes <- c("survival", "event", "cumhaz")

pdbart.isHazardFamily <- function(family) {
  is.character(family) && startsWith(family, "hazard")
}

# The types a family's predict takes, less "forest", and a type with its
# aliases folded as that predict folds them.
pdbart.familyTypes <- function(family) {
  if (identical(family, "hurdle.lognormal")) {
    c("ev", "ppd", "prob", "bart")
  } else if (identical(family, "aft")) {
    c(pdbart.survivalTypes, "ev", "ppd", "bart", "sigma")
  } else if (pdbart.isHazardFamily(family)) {
    pdbart.survivalTypes
  } else if (identical(family, "nbinom")) {
    c("ev", "ppd", "bart")
  } else {
    c("ev", "ppd", "bart", "sigma")
  }
}

pdbart.foldType <- function(type, family) {
  type <- foldTypeAliases(type)
  if (type == "log" && identical(family, "hurdle.lognormal")) "bart" else type
}

# A type the family does not take is refused by name, before fitting when
# the family is known then.
pdbart.checkFamilyType <- function(type, family, caller) {
  type <- pdbart.foldType(type, family)
  allowed <- pdbart.familyTypes(family)
  if (type != "auto" && type %not_in% allowed) {
    stop(
      "'",
      caller,
      "' on ",
      if (identical(family, "auto")) "this" else paste("a", family),
      " fit does not take type = \"",
      type,
      "\"; it takes ",
      quotedNameList(allowed),
      call. = FALSE
    )
  }
  type
}

# The type a fit's averages are taken on: "auto" is the link scale, except
# the mean response on a hurdle fit and survival on aft and hazard fits. A
# sampler carries no fit to transform through, so it takes the link scale
# only, and on an aft sampler, where "auto" means survival, only when named.
pdbart.resolveType <- function(type, fit, isSampler, caller, sampler = NULL) {
  if (isSampler) {
    type <- foldTypeAliases(type)
    if (type == "auto" && identical(sampler$model@family, "aft")) {
      stop(
        "on an aft sampler type = \"auto\" means survival, which needs a ",
        "fit; give type = \"bart\" for the log-time scale",
        call. = FALSE
      )
    }
    if (type %not_in% c("auto", "bart")) {
      stop(
        "a sampler passed to '",
        caller,
        "' takes only type = \"bart\": it carries no fit to transform ",
        "through",
        call. = FALSE
      )
    }
    return("bart")
  }
  family <- pdbart.fitFamily(fit)
  type <- pdbart.checkFamilyType(type, family, caller)
  if (type == "auto") {
    return(
      if (identical(family, "hurdle.lognormal")) {
        "ev"
      } else if (identical(family, "aft") || pdbart.isHazardFamily(family)) {
        "survival"
      } else {
        "bart"
      }
    )
  }
  if (type == "sigma" && !fitIsHeteroscedastic(fit)) {
    stop(
      "type = \"sigma\" needs a fit with a variance forest, whose residual ",
      "spread varies by row",
      call. = FALSE
    )
  }
  type
}

pdbart.refuseTimes <- function(type) {
  stop(
    "'times' applies to the survival scales of an aft or hazard fit, not ",
    if (type == "auto") "to this fit" else paste0("to type = \"", type, "\""),
    call. = FALSE
  )
}

# The averaging arguments, checked before anything is fit.
pdbart.checkAveraging <- function(
  type,
  newdata,
  n.average.rows,
  caller,
  times = NULL
) {
  if (!is.null(times)) {
    readSurvivalTimes(times)
  }
  if (!is.character(type) || length(type) != 1L || is.na(type)) {
    stop("'type' must be a single string", call. = FALSE)
  }
  if (type == "forest") {
    stop(
      "'",
      caller,
      "' does not take type = \"forest\", which reports each forest of a ",
      "fit apart; a several-forest fit's partial dependence is on its ",
      "combined prediction",
      call. = FALSE
    )
  }
  if (type %not_in% pdbart.types) {
    stop(
      "'type' must be one of ",
      quotedNameList(pdbart.types),
      call. = FALSE
    )
  }
  if (!is.null(n.average.rows)) {
    if (!is.null(newdata)) {
      stop(
        "'n.average.rows' samples the fit's own rows, so it cannot be given ",
        "with 'newdata'; subsample 'newdata' instead",
        call. = FALSE
      )
    }
    if (
      !is.numeric(n.average.rows) ||
        length(n.average.rows) != 1L ||
        is.na(n.average.rows) ||
        n.average.rows < 1 ||
        n.average.rows != round(n.average.rows)
    ) {
      stop("'n.average.rows' must be a positive whole number", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Refuse an 'xind' that is not a set of varied predictors rather than
# reinterpret it: column numbers (for plot.pdbart, positions in the result)
# are whole numbers in 1:numColumns, every 'xind' is nonempty with no repeat,
# and pd2bart's is a pair. Names are checked against the fit by the caller.
pdbart.checkXind <- function(xind, numColumns, pair, caller) {
  plotting <- caller == "plot.pdbart"
  if (!(is.character(xind) || is.numeric(xind)) || anyNA(xind)) {
    stop(
      if (plotting) {
        "'xind' takes the names or positions of the result's variables"
      } else {
        paste0(
          "'xind' takes names, column numbers, or the bare right-hand side ",
          "of a formula"
        )
      },
      call. = FALSE
    )
  }
  if (pair && length(xind) != 2L) {
    stop(
      caller,
      "'s 'xind' names a pair of variables; got ",
      length(xind),
      call. = FALSE
    )
  }
  if (length(xind) == 0L) {
    stop("'xind' names no variable; give at least one to vary", call. = FALSE)
  }
  if (is.numeric(xind)) {
    bad <- xind != round(xind) | xind < 1 | xind > numColumns
    if (any(bad)) {
      stop(
        "'xind' must be ",
        if (plotting) "positions" else "column numbers",
        " between 1 and ",
        numColumns,
        "; got ",
        paste0(unique(xind[bad]), collapse = ", "),
        call. = FALSE
      )
    }
  }
  repeated <- anyDuplicated(xind)
  if (repeated > 0L) {
    stop(
      "'xind' repeats ",
      if (is.character(xind)) {
        paste0("'", xind[repeated], "'")
      } else {
        paste(if (plotting) "position" else "column", xind[repeated])
      },
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Resolve 'xind' to the varied predictors: in a formula fit the names of
# variables of the data, otherwise column indices into the predictor matrix.
# 'xind' is forwarded as a promise so that a formula-style expression, which
# names them as terms, is read unevaluated. pd2bart's default is the first
# two predictors.
pdbart.resolveXind <- function(
  xind,
  matchedCall,
  sampler,
  formulaFit,
  hazard = FALSE,
  caller = "pdbart"
) {
  pair <- caller == "pd2bart"
  available <- if (formulaFit) {
    # the period is among a hazard fit's columns, and no variable of its data
    setdiff(predictorVariables(sampler$data), if (hazard) "period")
  } else {
    colnames(dataPredictors(sampler$data))
  }
  numColumns <- ncol(dataPredictors(sampler$data))
  tryResult <- tryCatch(xind, error = I)
  # t, c or `if` name a function where no variable of the caller's holds them
  written <- matchedCall[["xind"]]
  if (
    is.name(written) &&
      (is.function(tryResult) || inherits(tryResult, "error")) &&
      as.character(written) %in% available
  ) {
    xind <- tryResult <- as.character(written)
  }

  if (inherits(tryResult, "error")) {
    formula <- ~a
    formula[[2L]] <- matchedCall[["xind"]]
    xind <- termNames(terms(formula))
  } else if (
    is.character(xind) &&
      length(xind) == 1L &&
      !is.na(xind) &&
      nzchar(xind) &&
      xind %not_in% available
  ) {
    formula <- ~a
    formula[[2L]] <- parse(text = xind)[[1L]]
    xind <- termNames(terms(formula))
  } else if (is.null(xind)) {
    # a hazard fit's period, its last column, is its time axis
    xind <- if (formulaFit) {
      available
    } else {
      seq_len(numColumns - as.integer(hazard))
    }
    if (pair) {
      xind <- xind[seq_len(min(2L, length(xind)))]
    }
  }
  if (formulaFit && is.numeric(xind)) {
    stop(
      "in a formula fit 'xind' names variables of the data; a column number ",
      "of the model matrix is not taken",
      call. = FALSE
    )
  }
  pdbart.checkXind(xind, numColumns, pair, caller)
  if (
    hazard &&
      (identical(xind, "period") ||
        "period" %in% xind ||
        (is.numeric(xind) && numColumns %in% xind))
  ) {
    stop(
      "the period is a hazard fit's time axis, not a predictor; give 'times' ",
      "for the times survival is read at",
      call. = FALSE
    )
  }

  if (is.character(xind)) {
    if (is.null(available)) {
      stop(
        "passing 'xind' by name requires the predictors to have column names"
      )
    }
    unknown <- xind %not_in% available
    if (formulaFit) {
      offsetOnly <- xind[unknown] %in%
        expressionDataNames(attr(
          predictorAttr(sampler$data, "terms"),
          "variables"
        ))
      if (any(offsetOnly)) {
        stop(
          "'",
          xind[unknown][offsetOnly][1L],
          "' enters the fit only through its offset and is not a predictor",
          call. = FALSE
        )
      }
    }
    if (any(unknown)) {
      stop(
        "unrecognized ",
        if (formulaFit) "variables" else "columns",
        " '",
        paste0(xind[unknown], collapse = "', '"),
        "'"
      )
    }
    if (!formulaFit) {
      xind <- match(xind, available)
    }
  }

  xind
}

# How the rows name each varied predictor: a formula fit's variable names, or
# a matrix fit's column names when it has them and its column indices
# otherwise.
pdbart.keys <- function(sampler, xind, formulaFit) {
  if (formulaFit) {
    return(xind)
  }
  # a column is named by its place where the names do not tell them apart
  names <- colnames(dataPredictors(sampler$data))
  if (
    is.null(names) ||
      anyNA(names) ||
      !all(nzchar(names)) ||
      anyDuplicated(names) > 0L
  ) {
    xind
  } else {
    names[xind]
  }
}

pdbart.xLabels <- function(sampler, xind, formulaFit = FALSE) {
  if (formulaFit) {
    xind
  } else if (is.null(colnames(dataPredictors(sampler$data)))) {
    paste0("x", xind)
  } else {
    colnames(dataPredictors(sampler$data))[xind]
  }
}

# The level table of each varied predictor that is a factor, NULL for any
# other: the fit's own when the predictor is one of its columns, otherwise
# the levels the grid's source rows carry. A grid of numbers in 'levs' needs no
# variable that cannot be looked up.
pdbart.factorLevels <- function(sampler, xind, formulaFit, source, levs) {
  factorLevels <- predictorAttr(sampler$data, "factor.levels")
  lapply(seq_along(xind), function(k) {
    key <- xind[k]
    j <- if (formulaFit) {
      match(key, colnames(dataPredictors(sampler$data)))
    } else {
      key
    }
    if (!is.na(j) && !is.null(factorLevels) && !is.null(factorLevels[[j]])) {
      return(factorLevels[[j]])
    }
    isUnread <- is.environment(source) &&
      k <= length(levs) &&
      is.numeric(levs[[k]]) &&
      key %not_in% atBaseNames(source) &&
      is.null(lookForAtColumn(source, key))
    if (!formulaFit || isUnread) {
      return(NULL)
    }
    column <- pdbart.column(source, key)
    if (is.factor(column)) {
      levels(column)
    } else if (is.character(column)) {
      sort(unique(column[!is.na(column)]))
    }
  })
}

pdbart.column <- function(rows, key) {
  if (is.environment(rows) || is.data.frame(rows)) {
    if (is.data.frame(rows) && key %not_in% names(rows)) {
      stop("'newdata' has no column '", key, "'", call. = FALSE)
    }
    column <- if (is.data.frame(rows)) rows[[key]] else atBaseColumn(rows, key)
    if (NCOL(column) > 1L) {
      stop(
        "'",
        key,
        "' is a matrix of ",
        ncol(column),
        " columns, which has no one value to vary; name other variables in ",
        "'xind', or fit with its columns as variables of their own",
        call. = FALSE
      )
    }
    column <- denseColumn(column)
    if (is.matrix(column)) column[, 1L] else column
  } else {
    rows[, key]
  }
}

# Default the 'levs' list from the grid's source columns: for a factor, its
# levels, by name; otherwise either the sorted unique values (when there are
# too few to bin) or the unique quantiles at 'levquants', missing values left
# out of both. 'cmp' is the comparison deciding "too few": pdbart uses `<`,
# pd2bart uses `<=` (a long-standing difference in the two entry points,
# preserved here rather than reconciled).
pdbart.defaultLevs <- function(columns, levquants, cmp, levels) {
  if (
    !is.numeric(levquants) ||
      length(levquants) == 0L ||
      anyNA(levquants) ||
      any(levquants < 0 | levquants > 1)
  ) {
    stop("'levquants' must be numbers between 0 and 1", call. = FALSE)
  }
  lapply(seq_along(columns), function(j) {
    if (!is.null(levels[[j]])) {
      return(levels[[j]])
    }
    column <- columns[[j]]
    column <- column[!is.na(column)]
    uniqueValues <- unique(column)
    if (cmp(length(uniqueValues), length(levquants))) {
      sort(uniqueValues)
    } else {
      unique(quantile(column, probs = levquants))
    }
  })
}

# Validates user 'levs' against the factor columns: a factor's values are given
# by level name (a character vector or a factor), as the results report them.
pdbart.checkLevs <- function(levs, levels, xLabels) {
  for (j in seq_along(levs)) {
    if (is.null(levels[[j]])) {
      next
    }
    values <- levs[[j]]
    if (is.factor(values)) {
      values <- as.character(values)
    }
    if (!is.character(values)) {
      stop(
        "'levs' for factor predictor '",
        xLabels[j],
        "' must name its levels"
      )
    }
    unknown <- values[values %not_in% levels[[j]]]
    if (length(unknown) > 0L) {
      stop(
        "'levs' for factor predictor '",
        xLabels[j],
        "' names levels not present in training: ",
        quotedLevelList(unknown)
      )
    }
    levs[[j]] <- values
  }
  levs
}

# The value a predictor column of coded rows takes at one 'levs' entry: a
# factor level's 0-based code, any other column's value itself. Rows in a
# data frame, or a formula fit's own, take the level's name.
pdbart.levelValues <- function(levs, levels, rows) {
  lapply(seq_along(levs), function(j) {
    if (is.null(levels[[j]]) || is.environment(rows) || is.data.frame(rows)) {
      levs[[j]]
    } else {
      match(levs[[j]], levels[[j]]) - 1
    }
  })
}

# 'rows' with each of 'keys' set to the matching entry of 'values', one value
# for every row or one per row. A factor keeps its levels, gaining the value
# when a subgroup's rows lack it, and a one-column matrix its shape, which the
# fit's column is named by.
pdbart.setVariables <- function(rows, keys, values) {
  for (k in seq_along(keys)) {
    value <- values[[k]]
    if (is.data.frame(rows)) {
      column <- rows[[keys[k]]]
      columnNames <- colnames(column)
      isMatrix <- length(dim(column)) == 2L
      column <- denseColumn(column)
      rows[[keys[k]]] <- if (is.factor(column)) {
        factor(
          rep_len(as.character(value), nrow(rows)),
          levels = union(levels(column), as.character(value)),
          ordered = is.ordered(column)
        )
      } else if (isMatrix) {
        matrix(value, nrow(rows), 1L, dimnames = list(NULL, columnNames))
      } else {
        rep_len(value, nrow(rows))
      }
    } else {
      rows[, keys[k]] <- value
    }
  }
  rows
}

# 'average.weights' checked and kept as given, or NULL when absent.
pdbart.averageWeights <- function(weights, n, rows) {
  if (is.null(weights)) {
    return(NULL)
  }
  if (!is.numeric(weights) || length(weights) != n) {
    stop(
      "'average.weights' must have one number per row of ",
      rows,
      ", ",
      n,
      call. = FALSE
    )
  }
  if (anyNA(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    stop("'average.weights' must be finite and non-negative", call. = FALSE)
  }
  if (all(weights == 0)) {
    stop("'average.weights' must not all be zero", call. = FALSE)
  }
  as.double(weights)
}

# The offset predict is to add to a frame's rows at the first setting of a grid,
# NULL where predict evaluates the fit's own on them, as it does at 'newdata'.
# Where the offset argument belongs to the training rows it is 'stored', the fit's
# offset at every row, or, for one that reads a variable set, its value there. Each
# of the frame's rows takes its own. No offset, as $setOffset(NULL) leaves, is one
# of 0: NULL would have predict evaluate the argument.
pdbart.offsetAt <- function(sampler, frame, stored, grid) {
  argument <- dataWritten(sampler$data, "offset")
  if (is.null(argument)) {
    return(NULL)
  }
  reads <- any(grid$keys %in% columnsNamed(argument$needs)[[1L]])
  share <- evaluateOffsetArgument(argument, frame$rows)
  if (!isFALSE(share)) {
    # predict adds to that what a row of the fit's has beside, one that an
    # 'na.action' filled in
    own <- argument$training[["(filled)"]]
    if (reads || is.null(own) || is.null(frame$index)) {
      return(NULL)
    }
    own <- argumentAtRows(argument, frame$kept$rows, frame$kept$total)
    own <- own$training[["(filled)"]][frame$index]
    return(ifelse(is.na(own), 0, own - share))
  }
  if (is.null(stored)) {
    stored <- 0
  }
  if (reads) {
    stored <- pdbart.offsetSet(argument, frame, stored, grid)
  }
  if (length(stored) == 1L) stored else stored[frame$index]
}

# Such an argument at the first setting of a grid, on every row of the fit. It is
# refused where on the fit's rows as they are it does not give the offset 'stored':
# it cannot be evaluated again, or $setOffset gave the sampler another, to which
# at() adds what the settings change.
pdbart.offsetSet <- function(argument, frame, stored, grid) {
  argument <- argumentAtRows(argument, frame$kept$rows, frame$kept$total)
  share <- if (givesOffset(argument, frame$source, stored)) {
    values <- lapply(grid$values, `[`, 1L)
    rows <- pdbart.setVariables(frame$source, grid$keys, values)
    evaluateOffsetArgument(argument, rows, training = TRUE)
  } else {
    FALSE
  }
  if (isFALSE(share)) {
    key <- intersect(grid$keys, columnsNamed(argument$needs)[[1L]])[1L]
    stop(
      "the fit's 'offset' was given as ",
      describeOffsetArgument(argument),
      ", which cannot be evaluated again with another '",
      key,
      "'; set '",
      key,
      "' in rows of your own and give predict() those rows and their 'offset'",
      call. = FALSE
    )
  }
  share
}

# The offset predict is to add to pd2bart's grid rows when every row has one
# offset, the first of 'stored': NULL when predict evaluates the fit's own on them.
pdbart.gridOffset <- function(sampler, rows, stored) {
  argument <- dataWritten(sampler$data, "offset")
  if (is.null(argument) || !isFALSE(evaluateOffsetArgument(argument, rows))) {
    return(NULL)
  }
  if (is.null(stored)) 0 else stored[1L]
}

# A hurdle fit's parts as (name, sampler, offset at the fit's n rows): each
# part's offset is its own. The positive part's sampler holds the positive rows
# alone, so the fit keeps that part's n-row offset itself.
pdbart.hurdleParts <- function(fit) {
  list(
    zero = list(
      sampler = fit$zero$fit,
      offset = fit$zero[["offset"]]
    ),
    positive = list(
      sampler = fit$positive$fit,
      offset = fit[["offset"]]
    )
  )
}

# pdbart.offsetAt of each part, as the list predict takes, or NULL when neither
# part needs one.
pdbart.hurdleOffsetAt <- function(fit, frame, grid) {
  shares <- lapply(pdbart.hurdleParts(fit), function(part) {
    pdbart.offsetAt(part$sampler, frame, part$offset, grid)
  })
  if (all(vapply(shares, is.null, NA))) NULL else shares
}

# The same for pd2bart's grid rows when every row has one offset.
pdbart.hurdleGridOffset <- function(fit, rows) {
  shares <- lapply(pdbart.hurdleParts(fit), function(part) {
    pdbart.gridOffset(part$sampler, rows, part$offset)
  })
  if (all(vapply(shares, is.null, NA))) NULL else shares
}

# Whether a fit's offset argument belongs to its training rows and reads one of
# 'keys' as well: it is then another at each setting of them, and predict cannot
# evaluate it there.
pdbart.offsetReads <- function(setup, keys) {
  rows <- setup$frame$rows
  if (is.environment(rows)) {
    return(FALSE)
  }
  samplers <- if (inherits(setup$fit, "bartHurdle")) {
    lapply(pdbart.hurdleParts(setup$fit), `[[`, "sampler")
  } else {
    list(setup$sampler)
  }
  for (sampler in samplers) {
    argument <- dataWritten(sampler$data, "offset")
    if (
      any(keys %in% columnsNamed(argument$needs)[[1L]]) &&
        isFALSE(evaluateOffsetArgument(argument, rows))
    ) {
      return(TRUE)
    }
  }
  FALSE
}

# Whether both parts of a hurdle fit have one offset for every row.
pdbart.hurdleConstantOffset <- function(fit) {
  all(vapply(
    pdbart.hurdleParts(fit),
    function(part) {
      length(part$offset) == 0L || all(part$offset == part$offset[1L])
    },
    NA
  ))
}

# A part's offset that cannot be evaluated on 'newdata' is refused naming the
# part.
pdbart.hurdleRefuseNewdataOffset <- function(fit, newdata) {
  for (name in names(pdbart.hurdleParts(fit))) {
    argument <- dataWritten(fit[[name]]$fit$data, "offset")
    value <- evaluateOffsetArgument(argument, newdata)
    if (isFALSE(value)) {
      refuseOffsetElsewhere(
        argument,
        "newdata",
        "write the offset as a column of the data",
        subject = paste0("the ", name, " part's 'offset'"),
        value = value
      )
    }
  }
}

# A fit offset that cannot be evaluated on 'newdata', a plain vector given
# for the training rows, is refused naming how to write it instead.
pdbart.refuseNewdataOffset <- function(sampler, newdata) {
  argument <- dataWritten(sampler$data, "offset")
  value <- evaluateOffsetArgument(argument, newdata)
  if (isFALSE(value)) {
    refuseOffsetElsewhere(
      argument,
      "newdata",
      "write the offset as a column of the data",
      subject = "the fit's 'offset'",
      value = value
    )
  }
}

# A formula fit's rows as at() has them (atBaseOfFit).
pdbart.base <- function(fit, subjects, caller) {
  base <- atBaseOfFit(fit, subjects)
  base$by <- paste0("'", caller, "'")
  base$instead <- "; give the rows as 'newdata'"
  base
}

# The rows averaged over and the weight each gets (NULL for equal weights):
# 'newdata' as given, or the fit's own rows less those it weights 0 or masks
# out, subsampled when asked. 'source' is where the default grid is read:
# 'newdata', or every row the fit was made on. Of a matrix fit 'index' has the
# places of the rows averaged over among those, 'offset' the offset of them all and
# 'kept' which 'rows' they are of the 'total' that the fit was given.
pdbart.frame <- function(
  sampler,
  formulaFit,
  newdata,
  n.average.rows,
  average.weights,
  caller,
  fit = NULL
) {
  hurdle <- inherits(fit, "bartHurdle")
  if (!is.null(newdata)) {
    if (formulaFit && !is.data.frame(newdata)) {
      stop("'newdata' for a formula fit must be a data frame", call. = FALSE)
    }
    if (hurdle) {
      pdbart.hurdleRefuseNewdataOffset(fit, newdata)
    } else {
      pdbart.refuseNewdataOffset(sampler, newdata)
    }
    weights <- pdbart.averageWeights(
      average.weights,
      NROW(newdata),
      "'newdata'"
    )
    return(list(
      rows = newdata,
      weights = if (!is.null(weights)) weights / sum(weights),
      source = newdata
    ))
  }

  all <- if (formulaFit) {
    pdbart.base(fit, FALSE, caller)
  } else {
    dataPredictorMatrix(sampler$data)
  }
  data <- sampler$data
  keep <- rep_len(TRUE, if (formulaFit) all$n else NROW(all))
  if (length(dataWeights(data)) > 0L) {
    keep <- keep & dataWeights(data) > 0
  }
  if (!is.null(dataActive(sampler$data))) {
    keep <- keep & dataActive(sampler$data) != 0
  }
  drawn <- pdbart.subsample(
    keep,
    average.weights,
    n.average.rows
  )
  index <- drawn$index
  weights <- drawn$weights
  if (formulaFit) {
    # its offset goes with the rows
    rows <- atBaseCut(all, index)
    return(list(rows = rows, weights = weights, source = all))
  }
  list(
    rows = all[index, , drop = FALSE],
    weights = weights,
    index = index,
    offset = dataOffset(sampler$data),
    kept = list(rows = data@rows, total = data@rows.total),
    source = all
  )
}

# The rows of the fit averaged over and their normalized weights (NULL for
# equal ones): those 'keep' marks and 'average.weights' weights positively,
# a sample of 'n.average.rows' of them when asked, kept in the fit's order so
# that a plain-vector offset stays aligned.
pdbart.subsample <- function(keep, average.weights, n.average.rows) {
  weights <- pdbart.averageWeights(average.weights, length(keep), "the fit")
  if (!is.null(weights)) {
    keep <- keep & weights > 0
    if (!any(keep)) {
      stop(
        "every row 'average.weights' gives a positive weight has a fit ",
        "weight of 0",
        call. = FALSE
      )
    }
  }
  index <- which(keep)
  if (!is.null(n.average.rows) && n.average.rows < length(index)) {
    index <- index[sort(sample.int(length(index), n.average.rows))]
  }
  if (!is.null(weights)) {
    weights <- weights[index] / sum(weights[index])
  }
  list(index = index, weights = weights)
}

# A hazard fit's subjects: in a formula fit its own (pdbart.base) or
# 'newdata', both 'raw', or else its coded period-1 rows, or 'newdata' coded.
# 'n.average.rows' and 'average.weights' count subjects.
pdbart.hazardFrame <- function(
  fit,
  sampler,
  formulaFit,
  newdata,
  n.average.rows,
  average.weights,
  caller
) {
  x <- dataPredictorMatrix(sampler$data)
  periodColumn <- ncol(x)
  if (!is.null(newdata)) {
    if (formulaFit && !is.data.frame(newdata)) {
      stop("'newdata' for a formula fit must be a data frame", call. = FALSE)
    }
    pdbart.refuseNewdataOffset(sampler, newdata)
    newdata <- withoutPeriod(fit, newdata)
    rows <- if (formulaFit) newdata else pdbart.codeSubjects(sampler, newdata)
    weights <- pdbart.averageWeights(average.weights, NROW(rows), "'newdata'")
    return(list(
      rows = rows,
      weights = if (!is.null(weights)) weights / sum(weights),
      raw = formulaFit,
      source = rows
    ))
  }
  first <- x[, periodColumn] == 1
  all <- if (formulaFit) {
    pdbart.base(fit, TRUE, caller)
  } else {
    x[first, -periodColumn, drop = FALSE]
  }
  drawn <- pdbart.subsample(
    rep_len(TRUE, sum(first)),
    average.weights,
    n.average.rows
  )
  index <- drawn$index
  if (formulaFit) {
    rows <- atBaseCut(all, index)
    return(list(
      rows = rows,
      weights = drawn$weights,
      raw = TRUE,
      source = all
    ))
  }
  list(
    rows = all[index, , drop = FALSE],
    weights = drawn$weights,
    index = index,
    offset = dataOffset(sampler$data)[first],
    raw = FALSE,
    source = all
  )
}

# Subject rows coded as the fit's period-1 rows are, without the period.
pdbart.codeSubjects <- function(sampler, rows, computed = NULL) {
  withPeriod <- if (is.data.frame(rows)) {
    rows$period <- 1
    rows
  } else {
    appendHazardPeriodColumn(as.matrix(rows), 1)
  }
  coded <- as.matrix(validateXTest(
    withPeriod,
    dataPredictors(sampler$data),
    refuseMissing = FALSE,
    argument = "newdata",
    computed = computed
  ))
  coded[, -ncol(coded), drop = FALSE]
}

# Settings of the rows averaged over are a grid: a list of 'keys', the variables
# set, and 'values', for each of them its value at every setting.
pdbart.numSettings <- function(grid) length(grid$values[[1L]])

# A frame's rows 'chunk' at the settings of a grid, setting after setting.
pdbart.stackGrid <- function(rows, grid, chunk = seq_len(NROW(rows))) {
  index <- rep(chunk, pdbart.numSettings(grid))
  if (is.data.frame(rows)) {
    rows <- structure(
      lapply(rows, stackColumn, index),
      class = "data.frame",
      row.names = .set_row_names(length(index))
    )
  } else {
    rows <- rows[index, , drop = FALSE]
    rownames(rows) <- NULL
  }
  values <- lapply(grid$values, rep, each = length(chunk))
  pdbart.setVariables(rows, grid$keys, values)
}

# A formula fit's own rows with each variable that names 'slots' set, as predict
# takes them (atRowArguments). Each has a list of its values, one for every
# setting, a value being one for all rows or one for each.
pdbart.ownRowsAt <- function(fit, base, type, slots) {
  n.settings <- length(slots[[1L]])
  settings <- list(
    slots = slots,
    table = matrix(
      seq_len(n.settings),
      n.settings,
      length(slots),
      dimnames = list(NULL, names(slots))
    ),
    labels = character(n.settings)
  )
  at <- atRowArguments(list(object = fit, type = type), base, settings, NULL)
  # noise is drawn as at any other rows, whose weights are not known
  at$newdata[c("weights", "trials")] <- NULL
  at
}

pdbart.ownGridRows <- function(fit, base, type, grid) {
  slots <- setNames(lapply(grid$values, as.list), grid$keys)
  pdbart.ownRowsAt(fit, base, type, slots)
}

# Per-draw predictions of a fit at rows, draws x rows, the chains merged in
# turn. 'at' has the rows as 'newdata', and what is given with them.
pdbart.predictDraws <- function(fit, at, type, n) {
  pred <- withCodedPredictors(pdbart.predict(fit, at, type = type))
  if (is.null(dim(pred))) matrix(pred, ncol = n) else pred
}

pdbart.predict <- function(fit, at, ...) {
  if (is.null(at$bases)) {
    predict(fit, at$newdata, offset = at$offset, ...)
  } else {
    predict(fit, at$newdata, offset = at$offset, bases = at$bases, ...)
  }
}

# The number of a frame's rows.
pdbart.numRows <- function(rows) {
  if (is.environment(rows)) rows$n else NROW(rows)
}

# The settings 'v' of a grid.
pdbart.cutGrid <- function(grid, v) {
  list(keys = grid$keys, values = lapply(grid$values, `[`, v))
}

# 1, ..., 'n' in runs of 'size', the last of what is left.
pdbart.runs <- function(n, size) {
  lapply(seq.int(1, n, by = size), function(start) {
    seq.int(start, min(n, start + size - 1))
  })
}

# The averages over 'n' rows at the settings of a grid, a column each: those of a
# piece of the grid are the sum of 'average', a function of a chunk of the rows
# and of the piece, over the chunks. A chunk at a piece is at most 'size' rows,
# as many of the 'n' as settings where there are enough of both: a tree parts
# the ones and the others once each.
pdbart.averagePieces <- function(grid, n, size, average) {
  n.settings <- pdbart.numSettings(grid)
  numRows <- min(n, max(1, floor(max(sqrt(size), size / n.settings))))
  chunks <- pdbart.runs(n, numRows)
  pieces <- pdbart.runs(n.settings, max(1, floor(size / numRows)))
  averages <- lapply(pieces, function(v) {
    piece <- pdbart.cutGrid(grid, v)
    total <- 0
    for (chunk in chunks) {
      total <- total + average(chunk, piece)
    }
    total
  })
  do.call(cbind, averages)
}

# How many rows are predicted at once, of 'numPeriods' each, for neither their
# predictors nor their predictions at 'numTimes' times to be more than 'bound'
# numbers.
pdbart.pieceSize <- function(sampler, bound, numTimes = 1L, numPeriods = 1L) {
  control <- sampler$control
  numDraws <- control@n.samples * control@n.chains * numTimes
  bound / (max(numDraws, ncol(dataPredictors(sampler$data))) * numPeriods)
}

# What the rows 'chunk' of 'n' add to the averages over all of them, draws x
# settings, of 'pred', draws x rows, which has the chunk at one setting after
# another. 'weights' are those of the 'n' rows, NULL for equal ones.
pdbart.average <- function(pred, chunk, n, weights) {
  size <- length(chunk)
  n.settings <- ncol(pred) %/% size
  averages <- vapply(
    seq_len(n.settings),
    function(v) {
      at <- pred[, (v - 1L) * size + seq_len(size), drop = FALSE]
      if (is.null(weights)) {
        rowMeans(at) * (size / n)
      } else {
        drop(at %*% weights[chunk])
      }
    },
    double(nrow(pred))
  )
  matrix(averages, ncol = n.settings)
}

# A function of a chunk of a frame's rows and a piece of a grid that has the one
# at the settings of the other, as pdbart.predict takes them.
pdbart.rowsAtGrid <- function(fit, frame, type, grid) {
  rows <- frame$rows
  if (is.environment(rows)) {
    return(function(chunk, piece) {
      base <- if (length(chunk) < rows$n) atBaseCut(rows, chunk) else rows
      pdbart.ownGridRows(fit, base, type, piece)
    })
  }
  offset <- if (inherits(fit, "bartHurdle")) {
    pdbart.hurdleOffsetAt(fit, frame, grid)
  } else {
    pdbart.offsetAt(fit$fit, frame, frame$offset, grid)
  }
  function(chunk, piece) {
    n.settings <- pdbart.numSettings(piece)
    list(
      newdata = pdbart.asSettings(
        pdbart.stackGrid(rows, piece, chunk),
        n.settings
      ),
      offset = if (is.list(offset)) {
        lapply(offset, pdbart.repeatOffset, chunk, n.settings)
      } else {
        pdbart.repeatOffset(offset, chunk, n.settings)
      }
    )
  }
}

# The same function of a fit to successes and failures, whose pieces also have the
# trials that predictive draws are of. Those are worked out on all 'n' rows at the
# first setting of 'grid': where no row's are known each is one trial, and where
# some are, the others are missing, which a piece of the rows cannot tell.
pdbart.withTrials <- function(rowsAt, fit, n, grid) {
  rows <- rowsAt(seq_len(n), pdbart.cutGrid(grid, 1L))$newdata$rows
  response <- fit[["trials.response"]]
  trials <- countNewDataTrials(response, rows, 2L, binomialCountsWhat)
  columns <- attr(trials, "columns")
  function(chunk, piece) {
    at <- rowsAt(chunk, piece)
    if (!is.null(trials)) {
      share <- rep(as.vector(trials)[chunk], pdbart.numSettings(piece))
      trials <- structure(share, columns = columns)
    }
    at$newdata$trials <- list(trials)
    at
  }
}

# Whether predictive draws are of trials that another value of 'keys' changes.
pdbart.trialsRead <- function(setup, keys) {
  setup$type == "ppd" &&
    any(keys %in% all.vars(setup$fit[["trials.response"]]))
}

# An offset, none, one value or one for each row, for the rows 'chunk' at so many
# settings.
pdbart.repeatOffset <- function(offset, chunk, n.settings) {
  if (length(offset) > 1L) rep(offset[chunk], n.settings) else offset
}

# Stacked rows, said to be so many settings of the same rows (stackAtRows).
pdbart.asSettings <- function(rows, n.settings) {
  structure(namedList(rows, n.settings), class = "dbartsAtRows")
}

# Per-draw averages over the frame's rows at the settings of each of 'grids',
# draws x settings, and on a survival scale draws x times x settings. Each grid
# is predicted in pieces that hold no more than 'bound' numbers, which set the
# order of the noise of predictive draws: each row's at a setting is its own.
pdbart.fitDrawsAt <- function(setup, grids, bound) {
  fit <- setup$fit
  frame <- setup$frame
  arguments <- list(type = setup$type)
  if (setup$survival) {
    arguments <- list(type = "survival", times = setup$times)
  }
  n <- pdbart.numRows(frame$rows)
  size <- if (setup$hazard) {
    # the trees are read at each period, and survival is returned at each time
    numPeriods <- sum(fit$periods <= max(setup$times))
    numPeriods <- max(1L, numPeriods, length(setup$times))
    pdbart.pieceSize(setup$sampler, bound, numPeriods = numPeriods)
  } else {
    pdbart.pieceSize(setup$sampler, bound, max(1L, length(setup$times)))
  }
  fd <- lapply(grids, function(grid) {
    rowsAt <- pdbart.rowsAtGrid(fit, frame, setup$type, grid)
    if (setup$type == "ppd" && fitIsBinomial(fit)) {
      rowsAt <- pdbart.withTrials(rowsAt, fit, n, grid)
    }
    pdbart.averagePieces(grid, n, size, function(chunk, piece) {
      at <- rowsAt(chunk, piece)
      pred <- withCodedPredictors(
        do.call(pdbart.predict, c(list(fit, at), arguments))
      )
      numRows <- length(chunk) * pdbart.numSettings(piece)
      dim(pred) <- c(length(pred) %/% numRows, numRows)
      if (setup$survival) {
        pred <- pdbart.survivalScale(pred, setup$type)
      }
      pdbart.average(pred, chunk, n, frame$weights)
    })
  })
  pdbart.bindSettings(fd, setup$times)
}

# A grid as one grid for each of its settings.
pdbart.eachSetting <- function(grid) {
  lapply(seq_len(pdbart.numSettings(grid)), pdbart.cutGrid, grid = grid)
}

# The averages of each grid side by side, and the times, where there are any, as
# a margin before that of the settings.
pdbart.bindSettings <- function(fd, times) {
  fd <- do.call(cbind, fd)
  if (!is.null(times)) {
    dim(fd) <- c(nrow(fd) %/% length(times), length(times), ncol(fd))
  }
  fd
}

# Per-draw predictions at each row of a prediction channel, as draws x rows
# with the chains in turn, the layout pdbart.drawMeans gives its means.
pdbart.drawsByRow <- function(pred) {
  t(matrix(pred, nrow = dim(pred)[1L]))
}

# Per-draw means over the observation margin of a prediction channel whose
# observations are 'n' rows at one setting after another, as draws x settings:
# the observations are the channel's FIRST margin and the draw (and chain)
# margins the trailing ones, so each mean is of one contiguous slab, and the
# reduction takes them without permuting the channel, which is n times the
# result. Several chains flatten in the array's own order - each chain's whole
# run in turn - which is the layout fdr's columns already held.
pdbart.drawMeans <- function(pred, n) {
  n.settings <- dim(pred)[1L] %/% n
  dim(pred) <- c(n, length(pred) %/% n)
  t(matrix(channelMeans(pred), n.settings))
}

# A sampler's rows averaged over: its own, less those it gives a 0 weight or
# masks out, each with its stored offset (NULL when it has none) and its place
# among them.
pdbart.averagedRows <- function(sampler, x) {
  data <- sampler$data
  keep <- rep_len(TRUE, nrow(x))
  if (length(dataWeights(data)) > 0L) {
    keep <- keep & dataWeights(data) > 0
  }
  if (!is.null(dataActive(sampler$data))) {
    keep <- keep & dataActive(sampler$data) != 0
  }
  offset <- if (length(dataOffset(data)) > 0L) dataOffset(data)
  if (!all(keep)) {
    x <- x[keep, , drop = FALSE]
    offset <- offset[keep]
  }
  list(x = x, offset = offset, index = which(keep))
}

# The draws of one run of a sampler, which changes its state, in a fit's layout
# (fitLayout) with the chains merged.
pdbart.runSampler <- function(sampler) {
  runStoringState(
    sampler,
    0L,
    sampler$control@n.samples,
    layout = fitLayout(sampler, TRUE)
  )
}

# A sampler's predictions at 'x.test' from its saved trees, one for each row and
# draw it holds; of a sampler with a variance forest, those of the mean. 'x.test'
# are the training rows 'index' with the predictors 'keys' set, 'n.settings' of
# the same rows or, by NULL, none.
pdbart.predictSampler <- function(
  sampler,
  x.test,
  offset,
  index,
  keys,
  n.settings = NULL
) {
  data <- currentData(sampler)
  pred <- predictSampler(
    sampler,
    withCodedPredictors(codeTestRows(data, x.test)),
    offset,
    sampler$control@n.threads,
    FALSE,
    pdbart.basisRows(sampler, x.test, index, keys),
    NULL,
    n.settings
  )
  if (is.list(pred)) pred$mean else pred
}

# The same rows as a run's test rows, which the sampler keeps.
pdbart.setTestRows <- function(sampler, x.test, index, keys) {
  withCodedPredictors(bartcoreSamplerSetTestPredictor(
    sampler,
    x.test,
    column = NULL,
    say = FALSE,
    rows = pdbart.basisRows(sampler, x.test, index, keys)
  ))
}

# And as the values that the forests' bases are worked out from there: the rows'
# own predictors and, of any other variable, the values at the training rows; the
# rows themselves of a sampler of one forest, which has no basis.
pdbart.basisRows <- function(sampler, x.test, index, keys) {
  if (!samplerIsCoupled(sampler)) {
    return(x.test)
  }
  refuseBasisOfValues(samplerForests(sampler), "use $predict(x.new, bases = )")
  data <- currentData(sampler)
  values <- decodedVariables(x.test, data)
  if (is.character(keys)) {
    keys <- match(keys, colnames(dataPredictors(data)))
  }
  # x where log(x) is set
  unknown <- setdiff(computedReads(data, keys), names(values))
  others <- recordedSlot(data, "read.values")
  others <- others[!names(others) %in% c(names(values), unknown)]
  read <- modelBasisReads(samplerFields(sampler)$modelHeld)
  unknown <- intersect(unknown, read)
  if (length(unknown) > 0L) {
    name <- unknown[1L]
    key <- Find(function(key) name %in% computedReads(data, key), keys)
    stop(
      "pdbart sets '",
      colnames(dataPredictors(data))[key],
      "', but the basis of a forest uses '",
      name,
      "' itself; set '",
      name,
      "' with at(",
      name,
      " = <values>), given to $predict() or $setTestPredictor()",
      call. = FALSE
    )
  }
  valuesAsRows(c(values, lapply(others, rowsOf, index)), nrow(x.test))
}

# Per-draw averages of a sampler's predictions over 'rows' at the settings of
# each of 'grids', draws x settings. Each row's offset enters its prediction. A
# sampler with saved trees predicts from them, in pieces of each grid
# as for a fit (pdbart.fitDrawsAt), at the draws it holds, which are fewer than
# its n.samples until it has run that many; one without runs once over every
# setting's rows stacked, changing its state, and its samples come back for the
# result.
pdbart.drawsAt <- function(sampler, rows, grids, bound) {
  n <- nrow(rows$x)
  if (sampler$control@keepTrees) {
    size <- pdbart.pieceSize(sampler, bound)
    fd <- lapply(grids, pdbart.averagePieces, n, size, function(chunk, piece) {
      n.settings <- pdbart.numSettings(piece)
      pred <- pdbart.predictSampler(
        sampler,
        pdbart.stackGrid(rows$x, piece, chunk),
        pdbart.repeatOffset(rows$offset, chunk, n.settings),
        rep(rows$index[chunk], n.settings),
        piece$keys,
        n.settings
      )
      pdbart.drawMeans(pred, length(chunk)) * (length(chunk) / n)
    })
    return(list(fd = do.call(cbind, fd), samples = NULL))
  }
  pdbart.setTestRows(
    sampler,
    do.call(rbind, lapply(grids, pdbart.stackGrid, rows = rows$x)),
    rep(rows$index, sum(vapply(grids, pdbart.numSettings, 0L))),
    unlist(lapply(grids, `[[`, "keys"))
  )
  samples <- pdbart.runSampler(sampler)
  # averaging is linear on this scale, so the rows' offsets enter as their mean
  offsetMean <- if (is.null(rows$offset)) 0 else mean(rows$offset)
  fd <- pdbart.average(samples$test, seq_len(n), n, NULL) + offsetMean
  list(fd = fd, samples = samples)
}

# Whether a fit of several chains reports its draws split by chain.
pdbart.chainsSplit <- function(fit, n.chains) {
  part <- if (inherits(fit, "bartHurdle")) fit$zero else fit
  n.chains > 1L && fitHoldsChainMargin(part)
}

# Draws x settings, the chains in turn, as chains x draws x settings.
pdbart.splitChains <- function(fd, n.chains) {
  aperm(
    array(fd, c(nrow(fd) %/% n.chains, n.chains, ncol(fd))),
    c(2L, 1L, 3L)
  )
}

# A variable's draws as returned: draws x settings, or on a survival scale
# draws x times x settings with the times named, a leading chain margin when
# the fit keeps its chains apart.
pdbart.shapeDraws <- function(fd, split, n.chains, times) {
  if (is.null(times)) {
    return(if (split) pdbart.splitChains(fd, n.chains) else fd)
  }
  dims <- dim(fd)
  if (split) {
    fd <- aperm(
      array(fd, c(dims[1L] %/% n.chains, n.chains, dims[2L], dims[3L])),
      c(2L, 1L, 3L, 4L)
    )
    dimnames(fd) <- list(NULL, NULL, format(times), NULL)
  } else {
    dimnames(fd) <- list(NULL, format(times), NULL)
  }
  fd
}

# The draws of a sampler passed without saved trees, packaged as a fit is.
pdbart.packageRun <- function(sampler, fit, samples) {
  if (is.null(samples) || !is.null(fit[["call"]])) {
    return(fit)
  }
  # the grid's rows, whose draws the result has already
  samples$test <- samples$forestFits.test <- NULL
  packageBartResults(
    sampler,
    samples,
    fit$first.sigma,
    fit[["k"]],
    TRUE
  )
}

# What pdbart and pd2bart share once the fit is known: the scale, the varied
# predictors and the rows averaged over.
pdbart.setup <- function(
  prologue,
  xind,
  matchedCall,
  type,
  newdata,
  n.average.rows,
  average.weights,
  caller,
  times = NULL
) {
  sampler <- prologue$sampler
  isSampler <- prologue$isSampler
  if (
    isSampler &&
      (!is.null(newdata) ||
        !is.null(n.average.rows) ||
        !is.null(average.weights))
  ) {
    stop(
      "a sampler passed to '",
      caller,
      "' averages over its own rows; 'newdata', 'n.average.rows' and ",
      "'average.weights' take a fit",
      call. = FALSE
    )
  }
  refuseAt(
    newdata,
    "'newdata' takes the rows themselves here, not at(); for a curve at ",
    "chosen values of other variables use predict(), as in ",
    "predict(fit, at(z = 1, x = as.list(grid)))"
  )
  newdata <- newRows(newdata)
  if (!is.null(newdata) && NROW(newdata) == 0L) {
    stop("'newdata' has no rows to average over", call. = FALSE)
  }
  if (!isSampler) {
    refuseChangedBasis(sampler, currentTreesCall)
  }
  hazard <- !isSampler && fitIsHazard(prologue$fit)
  formulaFit <- !isSampler && pdbart.isFormulaFit(sampler)
  xind <- pdbart.resolveXind(
    xind,
    matchedCall,
    sampler,
    formulaFit,
    hazard,
    caller
  )
  type <- pdbart.resolveType(type, prologue$fit, isSampler, caller, sampler)
  survival <- type %in% pdbart.survivalTypes
  if (!is.null(times) && !survival) {
    pdbart.refuseTimes(type)
  }
  list(
    sampler = sampler,
    fit = prologue$fit,
    isSampler = isSampler,
    caller = caller,
    dataCall = isTRUE(prologue$dataCall),
    type = type,
    hazard = hazard,
    survival = survival,
    times = if (survival) {
      sort(unique(
        if (is.null(times)) {
          pdbart.defaultTime(prologue$fit)
        } else {
          as.double(times)
        }
      ))
    },
    formulaFit = formulaFit,
    xind = xind,
    keys = pdbart.keys(sampler, xind, formulaFit),
    xLabels = pdbart.xLabels(sampler, xind, formulaFit),
    frame = if (isSampler) {
      list(
        rows = NULL,
        source = dataPredictorMatrix(sampler$data)
      )
    } else if (hazard) {
      pdbart.hazardFrame(
        prologue$fit,
        sampler,
        formulaFit,
        newdata,
        n.average.rows,
        average.weights,
        caller
      )
    } else {
      pdbart.frame(
        sampler,
        formulaFit,
        newdata,
        n.average.rows,
        average.weights,
        caller,
        prologue$fit
      )
    }
  )
}

# The grid of each varied predictor, given or by default, and the levels of
# those that are factors.
pdbart.grid <- function(setup, levs, levquants, numVariables, cmp) {
  source <- setup$frame$source
  levels <- pdbart.factorLevels(
    setup$sampler,
    setup$xind[seq_len(numVariables)],
    setup$formulaFit,
    source,
    levs
  )
  labels <- setup$xLabels[seq_len(numVariables)]
  if (is.null(levs)) {
    columns <- lapply(setup$keys[seq_len(numVariables)], function(key) {
      pdbart.column(source, key)
    })
    levs <- pdbart.defaultLevs(columns, levquants, cmp, levels)
  } else if (length(levs) != numVariables) {
    stop("'levs' must have the same length as 'xind'")
  } else {
    levs <- pdbart.checkLevs(levs, levels, labels)
    # a grid point is a value to evaluate at; a missing one is no value
    for (j in seq_along(levs)) {
      if (anyNA(levs[[j]])) {
        stop(
          "'levs' holds a missing value for '",
          labels[j],
          "'; give the values to evaluate at",
          call. = FALSE
        )
      }
    }
  }
  namedList(levs, levels)
}

# The Kaplan-Meier median survival time of the training data: the first time
# the curve is at or below one half, the midpoint to the next event time where
# it sits at exactly one half, as survival::survfit reports it. Where the
# curve never reaches one half, the median of the observed event times.
pdbart.medianTime <- function(time, event) {
  eventTimes <- sort(unique(time[event == 1]))
  if (length(eventTimes) == 0L) {
    return(stats::median(time))
  }
  survival <- 1
  for (i in seq_along(eventTimes)) {
    t <- eventTimes[i]
    survival <- survival *
      (1 - sum(time == t & event == 1) / sum(time >= t))
    if (survival <= 0.5 + 1e-12) {
      if (abs(survival - 0.5) <= 1e-12 && i < length(eventTimes)) {
        return((t + eventTimes[i + 1L]) / 2)
      }
      return(t)
    }
  }
  stats::median(time[event == 1])
}

# The default time on an aft or hazard fit: on an aft fit from its times and
# status; on a hazard fit from each subject's last period, read on its grid.
pdbart.defaultTime <- function(fit) {
  if (fitIsHazard(fit)) {
    x <- dataPredictorMatrix(fit$fit$data)
    period <- x[, ncol(x)]
    last <- c(period[-1L] == 1, TRUE)
    pdbart.medianTime(
      fit$periods[period[last]],
      dataResponse(fit$fit$data)[last]
    )
  } else {
    pdbart.medianTime(exp(fit$y), fit$status)
  }
}

# A survival probability on the scale 'type' names, per subject.
pdbart.survivalScale <- function(survival, type) {
  switch(
    type,
    survival = survival,
    event = 1 - survival,
    cumhaz = -log(survival)
  )
}

# Per-draw averages of a hazard fit's survival scale at the settings of each of
# 'grids', draws x times x settings. Each subject's rows are replayed for the
# periods up to the largest time only, in pieces as those of pdbart.fitDrawsAt,
# and cumulated into survival per subject before the scale is taken. A subject's
# offset is the fit's offset argument and offset() terms evaluated on its row, as
# predict evaluates them.
pdbart.hazardDrawsAt <- function(setup, grids, bound) {
  fit <- setup$fit
  sampler <- setup$sampler
  times <- setup$times
  numPeriods <- sum(fit$periods <= max(times))
  numBefore <- vapply(times, function(t) sum(fit$periods <= t), 0L)
  numDraws <- sampler$control@n.samples * sampler$control@n.chains
  n <- pdbart.numRows(setup$frame$rows)
  link <- if (identical(fit$family, "hazard.logistic")) stats::plogis else pnorm
  columns <- colnames(dataPredictorMatrix(sampler$data))
  size <- pdbart.pieceSize(sampler, bound, numPeriods = max(1L, numPeriods))
  fd <- lapply(grids, function(grid) {
    rowsAt <- pdbart.rowsAtGrid(fit, setup$frame, setup$type, grid)
    pdbart.averagePieces(grid, n, size, function(chunk, piece) {
      n.settings <- pdbart.numSettings(piece)
      numSubjects <- length(chunk) * n.settings
      if (numPeriods > 0L) {
        at <- rowsAt(chunk, piece)
        subjects <- atOwn(at$newdata)
        offset <- predictTermOffset(
          sampler$data,
          subjects$rows,
          at$offset,
          setup$caller,
          subjects
        )
        x <- if (setup$frame$raw) {
          pdbart.codeSubjects(sampler, subjects$rows, subjects$computed)
        } else {
          subjects$rows
        }
        x <- cbind(
          x[rep(seq_len(numSubjects), numPeriods), , drop = FALSE],
          rep(seq_len(numPeriods), each = numSubjects)
        )
        colnames(x) <- columns
        latent <- withCodedPredictors(sampler$predict(
          pdbart.asSettings(x, n.settings * numPeriods),
          if (length(offset) > 1L) rep(offset, numPeriods) else offset
        ))
        survival <- survivalThroughPeriods(
          link(t(matrix(latent, nrow = nrow(x)))),
          numDraws,
          numSubjects,
          numPeriods
        )
      }
      averages <- lapply(numBefore, function(k) {
        value <- if (k == 0L) 1 else survival[,, k]
        value <- matrix(value, numDraws, numSubjects)
        value <- pdbart.survivalScale(value, setup$type)
        pdbart.average(value, chunk, n, setup$frame$weights)
      })
      do.call(rbind, averages)
    })
  })
  pdbart.bindSettings(fd, times)
}

# Per-draw averages at the settings of each of 'grids', draws x settings, and
# the samples of a sampler run without saved trees. A piece of a grid costs R some
# time whatever its size, and at 1,000 columns or draws five million numbers are
# only 5,000 rows.
pdbart.draws <- function(setup, grids, bound = 5e6) {
  # a column whose values are all missing has a grid of none
  grids <- Filter(pdbart.numSettings, grids)
  if (setup$isSampler) {
    rows <- pdbart.averagedRows(setup$sampler, setup$frame$source)
    return(pdbart.drawsAt(setup$sampler, rows, grids, bound))
  }
  keys <- unlist(lapply(grids, `[[`, "keys"))
  if (pdbart.offsetReads(setup, keys) || pdbart.trialsRead(setup, keys)) {
    grids <- unlist(lapply(grids, pdbart.eachSetting), recursive = FALSE)
  }
  if (setup$hazard) {
    # survival is the same at every time between two periods: one is worked out
    step <- findInterval(setup$times, setup$fit$periods)
    setup$times <- setup$times[!duplicated(step)]
  }
  # several forests are combined, with the bases of each row, by predict alone
  drawsAt <- if (setup$hazard && !fitIsCoupled(setup$fit)) {
    pdbart.hazardDrawsAt
  } else {
    pdbart.fitDrawsAt
  }
  # each piece's prediction says that its rows have no weights
  fd <- withWarningsHeld(drawsAt(setup, grids, bound), "dbartsWeightOneWarning")
  if (setup$hazard) {
    fd <- fd[, match(step, unique(step)), , drop = FALSE]
  }
  list(fd = fd, samples = NULL)
}

# Assemble the returned pdbart/pd2bart result list. Identical between the two
# entry points except for the S3 class stamped on it ('className').
pdbart.buildResult <- function(setup, fit, fdr, levs, keepSampler, className) {
  sampler <- setup$sampler
  bartcall <- if (is.null(fit$call)) sampler$control@call else fit$call
  hurdle <- inherits(fit, "bartHurdle")
  copied <- if (hurdle) {
    character()
  } else if (sampler$control@binary) {
    "yhat.train"
  } else {
    c("yhat.train", "first.sigma", "sigma", "yhat.train.mean", "sigest")
  }
  result <- c(
    list(
      fd = fdr,
      levs = levs,
      xlbs = setup$xLabels[seq_along(levs)],
      bartcall = bartcall
    ),
    fit[intersect(copied, names(fit))],
    list(
      y = if (is.null(fit$y)) dataResponse(sampler$data) else fit$y,
      n.chains = sampler$control@n.chains,
      type = setup$type,
      times = setup$times,
      family = if (setup$isSampler) {
        pdbart.samplerFamily(sampler)
      } else {
        pdbart.fitFamily(fit)
      },
      fit = if (hurdle) {
        list(zero = fit$zero$fit, positive = fit$positive$fit)
      } else {
        sampler
      }
    )
  )
  if (setup$isSampler && "sigest" %in% copied && is.null(result$sigest)) {
    result$sigest <- sampler$data@sigma
  }
  if (!keepSampler) {
    result$fit <- NULL
  }
  class(result) <- className
  result
}

## create the contents to be used in partial dependence plots
pdbart <- function(
  formula,
  data,
  xind = NULL,
  levs = NULL,
  levquants = c(0.05, seq(0.1, 0.9, 0.1), 0.95),
  pl = TRUE,
  plquants = c(0.05, 0.95),
  type = "auto",
  newdata = NULL,
  n.average.rows = NULL,
  average.weights = NULL,
  times = NULL,
  ...
) {
  matchedCall <- match.call()
  callingEnv <- parent.frame()
  if (!missing(formula)) {
    refuseForestTerm(formula, "pdbart")
  }
  # read as a condition, as BayesTree's was: TRUE, FALSE, or a number
  if (length(pl) != 1L || !(is.logical(pl) || is.numeric(pl)) || is.na(pl)) {
    stop("'pl' must be TRUE or FALSE", call. = FALSE)
  }
  pdbart.checkAveraging(
    type,
    newdata,
    n.average.rows,
    "pdbart",
    times
  )

  dataGiven <- !missing(data)
  # the sweep check's stop shows this call, not the inner fit's
  result <- withFitCall(
    {
      prologue <- pdbart.prologue(
        pdbart.argument(
          !missing(formula),
          formula,
          "x.train",
          matchedCall,
          callingEnv
        ),
        function() {
          pdbart.argument(dataGiven, data, "y.train", matchedCall, callingEnv)
        },
        matchedCall,
        callingEnv,
        "pdbart",
        type,
        times
      )
      setup <- pdbart.setup(
        prologue,
        xind,
        matchedCall,
        type,
        newdata,
        n.average.rows,
        average.weights,
        "pdbart",
        times
      )
      numVariables <- length(setup$xind)
      massign[levs, levels] <- pdbart.grid(
        setup,
        levs,
        levquants,
        numVariables,
        `<`
      )
      rows <- if (setup$isSampler) setup$frame$source else setup$frame$rows
      values <- pdbart.levelValues(levs, levels, rows)

      # every variable's settings in one pass, so that a sampler run without
      # saved trees draws them all from one run
      variable <- rep(seq_len(numVariables), lengths(values))
      grids <- lapply(seq_len(numVariables), function(j) {
        list(keys = setup$keys[j], values = values[j])
      })
      draws <- pdbart.draws(setup, grids)
      fit <- pdbart.packageRun(setup$sampler, prologue$fit, draws$samples)
      n.chains <- setup$sampler$control@n.chains
      split <- pdbart.chainsSplit(fit, n.chains)
      fdr <- lapply(seq_len(numVariables), function(j) {
        fd <- if (setup$survival) {
          draws$fd[,, variable == j, drop = FALSE]
        } else {
          draws$fd[, variable == j, drop = FALSE]
        }
        pdbart.shapeDraws(fd, split, n.chains, setup$times)
      })

      pdbart.buildResult(
        setup,
        fit,
        fdr,
        levs,
        prologue$keepSampler,
        "pdbart"
      )
    },
    sys.call()
  )

  if (pl) {
    plot(result, plquants = plquants)
  }

  result
}

pd2bart <- function(
  formula,
  data,
  xind = NULL,
  levs = NULL,
  levquants = c(0.05, seq(0.1, 0.9, 0.1), 0.95),
  pl = TRUE,
  plquants = c(0.05, 0.95),
  type = "auto",
  newdata = NULL,
  n.average.rows = NULL,
  average.weights = NULL,
  times = NULL,
  ...
) {
  matchedCall <- match.call()
  callingEnv <- parent.frame()
  if (!missing(formula)) {
    refuseForestTerm(formula, "pd2bart")
  }
  # read as a condition, as BayesTree's was: TRUE, FALSE, or a number
  if (length(pl) != 1L || !(is.logical(pl) || is.numeric(pl)) || is.na(pl)) {
    stop("'pl' must be TRUE or FALSE", call. = FALSE)
  }
  pdbart.checkAveraging(
    type,
    newdata,
    n.average.rows,
    "pd2bart",
    times
  )

  dataGiven <- !missing(data)
  # the sweep check's stop shows this call, not the inner fit's
  result <- withFitCall(
    {
      prologue <- pdbart.prologue(
        pdbart.argument(
          !missing(formula),
          formula,
          "x.train",
          matchedCall,
          callingEnv
        ),
        function() {
          pdbart.argument(dataGiven, data, "y.train", matchedCall, callingEnv)
        },
        matchedCall,
        callingEnv,
        "pd2bart",
        type,
        times
      )
      sampler <- prologue$sampler

      # with two predictors and one offset for every row, each grid point is a
      # whole row and every averaged row is that row, so its prediction is the
      # average; a posterior predictive draw is the exception, each row drawing
      # its own noise
      offset <- dataOffset(sampler$data)
      numPredictors <- if (
        !prologue$isSampler && pdbart.isFormulaFit(sampler)
      ) {
        length(predictorVariables(sampler$data))
      } else {
        ncol(dataPredictors(sampler$data))
      }
      survivalFit <- !prologue$isSampler &&
        (identical(prologue$fit$family, "aft") || fitIsHazard(prologue$fit))
      hurdleFit <- !prologue$isSampler && inherits(prologue$fit, "bartHurdle")
      # a forest's basis can read what is no predictor, and differ by row
      shortcut <- !survivalFit &&
        numPredictors == 2L &&
        !samplerIsCoupled(sampler) &&
        (if (hurdleFit) {
          pdbart.hurdleConstantOffset(prologue$fit)
        } else {
          length(offset) == 0L || all(offset == offset[1L])
        }) &&
        foldTypeAliases(type) != "ppd"
      if (shortcut) {
        unused <- c(
          if (!is.null(n.average.rows)) "n.average.rows",
          if (!is.null(average.weights)) "average.weights"
        )
        if (length(unused) > 0L) {
          warning(
            quotedNameList(unused),
            " ha",
            if (length(unused) > 1L) "ve" else "s",
            " no effect on pd2bart over a fit's two predictors with one offset ",
            "for every row, where each grid point is a whole row",
            call. = FALSE
          )
        }
        n.average.rows <- average.weights <- NULL
      }
      setup <- pdbart.setup(
        prologue,
        xind,
        matchedCall,
        type,
        newdata,
        n.average.rows,
        average.weights,
        "pd2bart",
        times
      )
      massign[levs, levels] <- pdbart.grid(setup, levs, levquants, 2L, `<=`)
      rows <- if (setup$isSampler) setup$frame$source else setup$frame$rows
      values <- pdbart.levelValues(levs, levels, rows)
      grid <- expand.grid(values[[1L]], values[[2L]], stringsAsFactors = FALSE)
      keys <- setup$keys[1:2]
      n.chains <- sampler$control@n.chains

      samples <- NULL
      if (shortcut) {
        if (setup$isSampler) {
          first <- rep_len(1L, nrow(grid))
          gridRows <- pdbart.setVariables(
            setup$frame$source[first, , drop = FALSE],
            keys,
            grid
          )
          if (sampler$control@keepTrees) {
            fdr <- pdbart.drawsByRow(pdbart.predictSampler(
              sampler,
              gridRows,
              if (length(offset) > 0L) offset[1L],
              first,
              keys
            ))
          } else {
            pdbart.setTestRows(sampler, gridRows, first, keys)
            samples <- pdbart.runSampler(sampler)
            fdr <- unname(samples$test) +
              if (length(offset) == 0L) 0 else offset[1L]
          }
        } else {
          frame <- setup$frame
          first <- rep_len(1L, nrow(grid))
          at <- if (is.environment(frame$rows)) {
            base <- atBaseCut(frame$rows, first)
            slots <- setNames(lapply(grid, list), keys)
            at <- pdbart.ownRowsAt(setup$fit, base, setup$type, slots)
            # which name the draws
            names <- if (is.null(base$names)) base$rows else base$names
            rownames(at$newdata$rows) <- make.unique(as.character(names))
            at
          } else {
            gridRows <- pdbart.setVariables(
              frame$rows[first, , drop = FALSE],
              keys,
              grid
            )
            list(
              newdata = gridRows,
              offset = if (hurdleFit) {
                pdbart.hurdleGridOffset(setup$fit, gridRows)
              } else {
                pdbart.gridOffset(sampler, gridRows, dataOffset(sampler$data))
              }
            )
          }
          fdr <- pdbart.predictDraws(setup$fit, at, setup$type, nrow(grid))
        }
      } else {
        grids <- list(list(keys = keys, values = unname(as.list(grid))))
        draws <- pdbart.draws(setup, grids)
        samples <- draws$samples
        fdr <- draws$fd
      }
      fit <- pdbart.packageRun(sampler, prologue$fit, samples)
      fdr <- pdbart.shapeDraws(
        fdr,
        pdbart.chainsSplit(fit, n.chains),
        n.chains,
        setup$times
      )

      pdbart.buildResult(
        setup,
        fit,
        fdr,
        levs,
        prologue$keepSampler,
        "pd2bart"
      )
    },
    sys.call()
  )

  if (pl) {
    plot(result, plquants = plquants)
  }

  result
}
