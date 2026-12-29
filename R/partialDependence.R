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
      callingEnv = callingEnv,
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
    isSampler = FALSE,
    getData = pdbart.storedData(fit, callingEnv),
    callingEnv = callingEnv
  )
}

# The data a fit's stored call names, re-evaluated where pdbart was called,
# as list(value); NULL when the call names none, and FALSE when there is no
# call or it cannot be evaluated.
pdbart.storedData <- function(fit, callingEnv) {
  function() {
    call <- fit$call
    if (
      !is.call(call) ||
        identical(call, call("NA")) ||
        identical(call, call("NULL"))
    ) {
      return(FALSE)
    }
    name <- if ("x.train" %in% names(call)) "y.train" else "data"
    if (is.null(call[[name]])) {
      return(NULL)
    }
    tryCatch(
      list(eval(call[[name]], callingEnv)),
      error = function(e) FALSE
    )
  }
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
        all.vars(predictorAttr(sampler$data, "terms"))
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
# the levels the grid's source rows carry.
pdbart.factorLevels <- function(sampler, xind, formulaFit, source) {
  factorLevels <- predictorAttr(sampler$data, "factor.levels")
  lapply(xind, function(key) {
    j <- if (formulaFit) {
      match(key, colnames(dataPredictors(sampler$data)))
    } else {
      key
    }
    if (!is.na(j) && !is.null(factorLevels) && !is.null(factorLevels[[j]])) {
      return(factorLevels[[j]])
    }
    if (!formulaFit) {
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
  if (is.data.frame(rows)) {
    if (key %not_in% names(rows)) {
      stop("'newdata' has no column '", key, "'", call. = FALSE)
    }
    column <- rows[[key]]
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
# data frame take the level's name.
pdbart.levelValues <- function(levs, levels, rows) {
  lapply(seq_along(levs), function(j) {
    if (is.null(levels[[j]]) || is.data.frame(rows)) {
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

# A formula fit's rows as the variables of its data, read from the data its call
# names (storedRows). A forest's basis written as code is rebuilt at the averaged
# rows from the variables it reads, so they are among them.
pdbart.trainingRows <- function(fit, getData, callingEnv, caller) {
  stored <- storedRows(fit, getData, callingEnv)
  if (is.null(stored$why)) {
    return(stored$rows)
  }
  stop(
    "'",
    caller,
    "' ",
    switch(
      stored$why,
      dropped = paste0(
        "needs the values of ",
        quotedNameList(stored$names),
        " at the fit's rows, which are not kept once the sampler's predictors ",
        "are changed"
      ),
      gone = paste0(
        "reads a formula fit's rows from ",
        stored$from,
        ", which cannot be evaluated here"
      ),
      changed = paste0(
        "reads a formula fit's rows from ",
        stored$from,
        ", which are no longer those it was made from: ",
        stored$differs
      )
    ),
    "; give the rows as 'newdata'",
    call. = FALSE
  )
}

# The variables a formula fit was made of, at its rows, from the data its call
# names, which may have changed since: what the fit made of them is made again
# and held to what it has. 'getData' gives the data as list(value), NULL where
# the call named none, or FALSE where they cannot be had, and 'env' is where a
# variable is found with no data. 'all' has the offset, the weights, the trials
# and the groups held to the fit's too, whose variables are otherwise read only
# where the predictors or the bases read them. A list with
#  rows    the variables that the predictors, the offset() terms and the bases
#          read, as a data frame
#  column  a function of a name: that variable at the rows, or NULL
# or with 'why' there are none: "gone"; "dropped", with the 'names' of those that
# went when the sampler's predictors were changed; or "changed", with what
# 'differs'. 'from' says what they were read from.
storedRows <- function(fit, getData, env, all = FALSE) {
  source <- getData()
  from <- if (is.null(source)) {
    "the variables of its formula"
  } else {
    "the data its call names"
  }
  if (isFALSE(source)) {
    return(namedList(why = "gone", from))
  }
  source <- source[[1L]]
  isColumns <- is.null(source) ||
    is.environment(source) ||
    is.data.frame(source)
  if (!isColumns) {
    source <- tryCatch(
      as.data.frame(source, optional = TRUE),
      error = function(e) source
    )
  }
  first <- NULL
  for (part in atParts(fit)) {
    stored <- storedPartRows(part, fit, source, env, all)
    if (!is.null(stored$why)) {
      return(c(stored, from = from))
    }
    if (is.null(first)) {
      first <- stored
    }
  }
  first
}

storedPartRows <- function(part, fit, source, env, all) {
  sampler <- atSampler(part)
  data <- sampler$data
  held <- decodeHeldFrame(data, as.given = TRUE)
  names <- dataRowNames(data, "train")
  # a hazard fit's rows are its subjects' first periods
  first <- hazardFirstRows(data, held)
  if (!is.null(first)) {
    held <- held[first, , drop = FALSE]
    names <- names[first]
  }
  n <- nrow(held)
  index <- if (is.data.frame(source)) match(names, rownames(source))
  if (is.data.frame(source) && (length(index) != n || anyNA(index))) {
    return(list(why = "changed", differs = "they lack some of its rows"))
  }
  # a variable at every row of the data, and such a value at the fit's rows
  whole <- function(name) {
    value <- if (is.list(source)) {
      .subset2(source, name)
    } else {
      get0(name, envir = if (is.null(source)) env else source)
    }
    if (!is.function(value)) value
  }
  take <- function(value) {
    if (is.null(value)) {
      NULL
    } else if (!is.null(index) && NROW(value) == nrow(source)) {
      stackColumn(value, index)
    } else {
      atKeptRows(value, data, n)
    }
  }
  column <- function(name, kept = NULL) {
    if (name %in% names(kept)) {
      atKeptRows(kept[[name]], data, n)
    } else {
      take(whole(name))
    }
  }
  rows <- data.frame(row.names = if (length(names) == n) names else seq_len(n))
  # the variables 'read' that the rows lack put in, or what has none
  add <- function(rows, read, kept = NULL) {
    for (name in setdiff(read, names(rows))) {
      value <- column(name, kept)
      if (is.null(value)) {
        return(name)
      }
      rows[[name]] <- value
    }
    rows
  }
  lacks <- function(name) {
    list(why = "changed", differs = paste0("they have no '", name, "'"))
  }
  differs <- function(what) {
    list(why = "changed", differs = paste0("they give ", what, " other values"))
  }
  # The names in 'held' of what 'make', a function of rows, does not give again.
  # A fit makes it of all the data, before 'subset' and na.action leave rows
  # out, and that is tried where the rows alone give something else, as they do
  # for x - mean(x).
  changed <- function(held, make, rows) {
    differ <- function(given) {
      given <- tryCatch(given, error = function(e) NULL)
      same <- vapply(
        names(held),
        function(name) {
          !is.null(given[[name]]) && sameStored(given[[name]], held[[name]])
        },
        NA
      )
      names(held)[!same]
    }
    names <- differ(make(rows))
    if (length(names) > 0L) {
      held <- held[names]
      names <- differ({
        columns <- lapply(setNames(nm = names(rows)), whole)
        lapply(make(as.data.frame(columns, optional = TRUE))[names], take)
      })
    }
    names
  }

  terms <- predictorAttr(data, "terms")
  needs <- attr(terms, "needs")
  kept <- predictorAttr(data, "outside.values")
  # those of an offset() term that a hurdle's zero part has no more, and what a
  # grid value may make the terms read
  read <- unique(c(
    unlist(needs$columns, use.names = FALSE),
    intersect(names(needs$unread), names(kept))
  ))
  # they go when the predictors are replaced (dropOutsideValues)
  dropped <- setdiff(c(needs$outside, needs$held), names(kept))
  forests <- sampler$model@forests
  for (record in forests) {
    own <- record@basis.term$training
    if (identical(own, list())) {
      outside <- attr(basisTerms(record@basis.term), "needs")$outside
      dropped <- c(dropped, setdiff(outside, c(names(kept), read)))
    }
  }
  if (length(dropped) > 0L) {
    return(list(why = "dropped", names = unique(dropped)))
  }
  rows <- add(rows, read, kept)
  if (is.character(rows)) {
    return(if (is.null(source)) list(why = "gone") else lacks(rows))
  }
  offsets <- modelFrameNames(terms)[attr(terms, "offset")]
  names <- setdiff(intersect(modelFrameNames(terms), names(held)), offsets)
  ofTerms <- function(rows) computeTermVariables(rows, terms)
  other <- changed(unclass(held)[names], ofTerms, rows)
  if (length(other) > 0L) {
    return(differs(paste0("'", other[1L], "'")))
  }
  # the terms leave out the sparse columns, which a data frame alone can hold
  sparse <- if (is.data.frame(source)) sparsePredictorNames(data)
  if (!is.null(first)) {
    # which is made of the times
    sparse <- setdiff(sparse, "period")
  }
  for (name in sparse) {
    value <- column(name)
    if (is.null(value)) {
      return(lacks(name))
    }
    if (!sameStored(value, held[[name]])) {
      return(differs(paste0("'", name, "'")))
    }
    rows[[name]] <- value
  }

  stored <- if (length(forests) > 1L) storedForestBases(data)
  for (k in seq_along(forests)) {
    term <- forests[[k]]@basis.term
    terms.k <- basisTerms(term)
    if (is.null(terms.k)) {
      next
    }
    own <- term$training
    # two variables of one name cannot both be a column of the rows
    for (name in intersect(names(own), names(rows))) {
      value <- atKeptRows(own[[name]], data, n)
      if (!identical(unname(value), unname(rows[[name]]))) {
        return(list(why = "gone"))
      }
    }
    kept <- c(kept, own)
    needs <- attr(terms.k, "needs")
    outside <- c(needs$outside, needs$held)
    if (!all(outside %in% names(kept))) {
      next
    }
    withBasis <- add(rows, columnsRead(terms.k), kept)
    if (is.character(withBasis)) {
      next
    }
    rows <- withBasis
    basis <- stored[[k]]
    if (!is.null(first)) {
      basis <- cutBasisRows(basis, first)
    }
    ofBasis <- function(rows) list(basis = basisAsStored(term, rows, k, basis))
    if (length(changed(list(basis = basis), ofBasis, rows)) > 0L) {
      return(differs(paste0("the basis ", term$label)))
    }
  }

  # the rows with what an argument reads, NULL where the data have not all of it
  rowsFor <- function(argument) {
    reads <- c(names(argument$training), argument$needs$columns[[1L]])
    if (all) {
      rows <- add(rows, reads, argument$training)
    }
    if (is.data.frame(rows) && all(reads %in% names(rows))) rows
  }
  # one for each of the rows of what the fit has of all of its own
  atRows <- function(value) {
    if (!is.null(first) && length(value) > n) {
      value <- value[first]
    }
    if (length(value) %in% c(1L, n)) rep_len(as.double(value), n)
  }
  isCategory <- !is.null(dataCategoryOffset(data))
  argument <- if (!isCategory) dataWritten(data, "offset")
  if (!is.null(argument) || length(offsets) > 0L) {
    withReads <- if (is.null(argument)) rows else rowsFor(argument)
    total <- part[["offset"]]
    total <- atRows(if (is.null(total)) dataOffset(data) else total)
    ofOffset <- function(rows) {
      share <- if (!is.null(argument)) {
        evaluateArgument(argument, rows, training = TRUE)
      }
      ofTerms <- formulaTermOffset(dataPredictors(data), rows, "rows")
      total <- addOffsetShares(share, ofTerms, "offset", "rows")
      list(offset = rep_len(as.double(total), nrow(rows)))
    }
    if (
      !is.null(withReads) &&
        !is.null(total) &&
        !isCategory &&
        length(changed(list(offset = total), ofOffset, withReads)) > 0L
    ) {
      return(differs("the offset"))
    }
  }
  if (!all) {
    return(list(rows = rows))
  }
  argument <- dataWritten(data, "weights")
  if (is.null(argument)) {
    argument <- fit[["weights.argument"]]
  }
  withReads <- if (!is.null(argument)) rowsFor(argument)
  total <- atRows(fitRowWeights(fit))
  ofWeights <- function(rows) {
    value <- evaluateArgument(argument, rows, training = TRUE)
    list(weights = rep_len(as.double(value), nrow(rows)))
  }
  if (
    !is.null(withReads) &&
      !is.null(total) &&
      length(changed(list(weights = total), ofWeights, withReads)) > 0L
  ) {
    return(differs("the weights"))
  }
  response <- fit[["trials.response"]]
  if (!is.null(response)) {
    withCounts <- add(rows, all.vars(response))
    counts <- if (is.data.frame(withCounts)) {
      tryCatch(
        rowSums(eval(response[[2L]], withCounts, environment(response))),
        error = function(e) NULL
      )
    }
    if (!is.null(counts) && !sameStored(counts, rowSums(fit[["y"]]))) {
      return(differs("the trials"))
    }
  }
  if (!is.null(fit[["group.by"]]) && is.data.frame(source)) {
    groups <- tryCatch(
      eval(fit$call[["group.by"]], source, env),
      error = function(e) NULL
    )
    if (
      length(groups) == nrow(source) &&
        !sameStored(as.character(groups)[index], as.character(fit$group.by))
    ) {
      return(differs("the groups"))
    }
  }
  list(rows = rows, column = function(name) {
    value <- column(name)
    if (!is.null(value)) ordinaryValues(denseColumn(value))
  })
}

# Whether values made again are those that a fit holds: labels alike, and
# numbers alike but for the last digits of a computation.
sameStored <- function(given, held) {
  if (NROW(given) != NROW(held) || NCOL(given) != NCOL(held)) {
    return(FALSE)
  }
  if (isSparseDataFrameColumn(held) && NCOL(held) > 1L) {
    # one at a time, for they may not fit in memory written out
    return(all(vapply(
      seq_len(ncol(held)),
      function(j) sameStored(as.vector(given[, j]), as.vector(held[, j])),
      NA
    )))
  }
  given <- denseColumn(given)
  held <- denseColumn(held)
  isLabels <- function(x) is.factor(x) || is.character(x)
  if (isLabels(given) != isLabels(held)) {
    return(FALSE)
  }
  if (isLabels(held)) {
    return(identical(as.vector(as.character(given)), as.character(held)))
  }
  numbers <- function(x) as.double(if (is.data.frame(x)) as.matrix(x) else x)
  given <- numbers(given)
  held <- numbers(held)
  size <- max(0, abs(held[is.finite(held)]))
  identical(is.na(given), is.na(held)) &&
    all(given == held | abs(given - held) <= 1e-10 * size, na.rm = TRUE)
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

# The offset predict is to add to a subset of the fit's rows, or NULL when the
# fit's own is evaluated on them (pdbart.offsetAt). An offset argument that
# belongs to the training rows, as a plain vector does, has each of a
# subset's rows take its own stored share; the offset() terms of a formula are
# evaluated by predict on the rows in either case. 'offset' is the part's
# offset at all the rows.
pdbart.storedOffset <- function(
  sampler,
  all,
  rows,
  index,
  offset = dataOffset(sampler$data)
) {
  argument <- dataWritten(sampler$data, "offset")
  whole <- length(index) == NROW(all)
  if (
    is.null(argument) ||
      !isFALSE(evaluateOffsetArgument(argument, rows, training = whole))
  ) {
    return(NULL)
  }
  share <- evaluateOffsetArgument(argument, all, training = TRUE)
  if (isFALSE(share)) {
    termOffset <- if (pdbart.isFormulaFit(sampler)) {
      formulaTermOffset(dataPredictors(sampler$data), all, "rows")
    }
    share <- offset - if (is.null(termOffset)) 0 else termOffset
  }
  if (length(share) == 1L) share else share[index]
}

# The offset predict is to add to a frame's rows with a grid value set in
# them: the frame's where it holds one, and NULL where predict evaluates the
# fit's own. A frame that holds none has every row of the fit, or rows of
# 'newdata' the fit's offset can be evaluated on, so an argument belonging to
# the training rows is evaluated here, which predict does not do.
pdbart.offsetAt <- function(sampler, held, rows) {
  argument <- dataWritten(sampler$data, "offset")
  if (!is.null(held) || !isFALSE(evaluateOffsetArgument(argument, rows))) {
    return(held)
  }
  evaluateOffsetArgument(argument, rows, training = TRUE)
}

# The offset predict is to add to pd2bart's grid rows when every row has one
# offset: NULL when predict evaluates the fit's own on them, otherwise the
# argument's share of that offset, the rows' offset() terms evaluated by
# predict.
pdbart.gridOffset <- function(sampler, rows) {
  argument <- dataWritten(sampler$data, "offset")
  if (is.null(argument) || !isFALSE(evaluateOffsetArgument(argument, rows))) {
    return(NULL)
  }
  termOffset <- if (pdbart.isFormulaFit(sampler)) {
    formulaTermOffset(
      dataPredictors(sampler$data),
      rows[1L, , drop = FALSE],
      "rows"
    )
  }
  dataOffset(sampler$data)[1L] - if (is.null(termOffset)) 0 else termOffset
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

# What predict is to add to each part on a subset of the fit's rows, as the list
# predict takes: a part whose offset argument cannot be evaluated on the rows
# (a plain vector given for the training rows) has each row's own stored share;
# any other part's is evaluated by predict. NULL when neither part needs one.
pdbart.hurdleStoredOffset <- function(fit, all, rows, index) {
  shares <- lapply(pdbart.hurdleParts(fit), function(part) {
    pdbart.storedOffset(part$sampler, all, rows, index, part$offset)
  })
  if (all(vapply(shares, is.null, NA))) NULL else shares
}

# Each part's offset with a grid value set in the rows, as pdbart.offsetAt.
pdbart.hurdleOffsetAt <- function(fit, held, rows) {
  parts <- pdbart.hurdleParts(fit)
  shares <- lapply(names(parts), function(name) {
    pdbart.offsetAt(parts[[name]]$sampler, held[[name]], rows)
  })
  names(shares) <- names(parts)
  if (all(vapply(shares, is.null, NA))) NULL else shares
}

# The same for pd2bart's grid rows when every row has one offset.
pdbart.hurdleGridOffset <- function(fit, rows) {
  shares <- lapply(pdbart.hurdleParts(fit), function(part) {
    argument <- dataWritten(part$sampler$data, "offset")
    if (is.null(argument) || !isFALSE(evaluateOffsetArgument(argument, rows))) {
      return(NULL)
    }
    termOffset <- if (pdbart.isFormulaFit(part$sampler)) {
      formulaTermOffset(
        dataPredictors(part$sampler$data),
        rows[1L, , drop = FALSE],
        "rows"
      )
    }
    part$offset[1L] - if (is.null(termOffset)) 0 else termOffset
  })
  if (all(vapply(shares, is.null, NA))) NULL else shares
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

# The rows averaged over and the weight each gets (NULL for equal weights):
# 'newdata' as given, or the fit's own rows less those it weights 0 or masks
# out, subsampled when asked. 'source' is where the default grid is read:
# 'newdata', or every row the fit was made on.
pdbart.frame <- function(
  sampler,
  formulaFit,
  getData,
  callingEnv,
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
      offset = NULL,
      source = newdata
    ))
  }

  all <- if (formulaFit) {
    pdbart.trainingRows(fit, getData, callingEnv, caller)
  } else {
    dataPredictorMatrix(sampler$data)
  }
  data <- sampler$data
  keep <- rep_len(TRUE, NROW(all))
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
  rows <- all[index, , drop = FALSE]
  list(
    rows = rows,
    weights = weights,
    offset = if (hurdle) {
      pdbart.hurdleStoredOffset(fit, all, rows, index)
    } else {
      pdbart.storedOffset(sampler, all, rows, index)
    },
    source = all,
    index = index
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

# A hazard fit's subjects: in a formula fit the variables of its data, read
# from the data its call names for the subjects its period-1 rows carry, or
# 'newdata'; otherwise its coded period-1 rows, or 'newdata' coded. Each grid
# value is set in these rows before they are coded and their offset is
# evaluated (pdbart.hazardSubjects). 'share' is each subject's share of the
# fit's offset argument where that argument cannot be evaluated on the rows,
# as a plain vector cannot on a subsample. 'n.average.rows' and
# 'average.weights' count subjects.
pdbart.hazardFrame <- function(
  fit,
  sampler,
  formulaFit,
  getData,
  callingEnv,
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
    rows <- if (formulaFit) newdata else pdbart.codeSubjects(sampler, newdata)
    weights <- pdbart.averageWeights(average.weights, NROW(rows), "'newdata'")
    return(list(
      rows = rows,
      weights = if (!is.null(weights)) weights / sum(weights),
      raw = formulaFit,
      share = NULL,
      whole = FALSE,
      source = rows
    ))
  }
  first <- x[, periodColumn] == 1
  all <- if (formulaFit) {
    pdbart.trainingRows(fit, getData, callingEnv, caller)
  } else {
    x[first, -periodColumn, drop = FALSE]
  }
  drawn <- pdbart.subsample(
    rep_len(TRUE, NROW(all)),
    average.weights,
    n.average.rows
  )
  index <- drawn$index
  share <- NULL
  argument <- dataWritten(sampler$data, "offset")
  if (!is.null(argument)) {
    share <- evaluateOffsetArgument(argument, all, training = TRUE)
    if (isFALSE(share)) {
      termOffset <- if (formulaFit) {
        formulaTermOffset(dataPredictors(sampler$data), all, "rows")
      }
      share <- dataOffset(sampler$data)[first] -
        if (is.null(termOffset)) 0 else termOffset
    }
    if (length(share) > 1L) {
      share <- share[index]
    }
  }
  list(
    rows = all[index, , drop = FALSE],
    weights = drawn$weights,
    raw = formulaFit,
    share = share,
    whole = length(index) == NROW(all),
    source = all
  )
}

# Subject rows coded as the fit's period-1 rows are, without the period.
pdbart.codeSubjects <- function(sampler, rows) {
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
    argument = "newdata"
  ))
  coded[, -ncol(coded), drop = FALSE]
}

# A hazard frame's rows, a grid value set in them, coded, with each subject's
# offset: the fit's offset argument and offset() terms evaluated on them, as
# predict evaluates them, and a subject's stored share where the argument
# cannot be evaluated there.
pdbart.hazardSubjects <- function(sampler, frame, rows, caller) {
  argument <- dataWritten(sampler$data, "offset")
  terms <- predictorAttr(sampler$data, "terms")
  offset <- if (!is.null(argument) || !is.null(attr(terms, "offset"))) {
    share <- if (
      !is.null(argument) && isFALSE(evaluateOffsetArgument(argument, rows))
    ) {
      here <- evaluateOffsetArgument(argument, rows, training = frame$whole)
      if (isFALSE(here)) frame$share else here
    }
    predictTermOffset(sampler$data, rows, share, caller)
  }
  list(
    x = if (frame$raw) pdbart.codeSubjects(sampler, rows) else rows,
    offset = offset
  )
}

# Per-draw predictions of a fit at rows, draws x rows, the chains merged in
# turn.
pdbart.predictDraws <- function(fit, rows, type, offset) {
  pred <- withCodedPredictors(predict(fit, rows, type = type, offset = offset))
  if (is.null(dim(pred))) matrix(pred, ncol = NROW(rows)) else pred
}

pdbart.average <- function(pred, weights) {
  if (is.null(weights)) rowMeans(pred) else drop(pred %*% weights)
}

# Per-draw averages over the frame's rows at each of 'settings', draws x
# settings, a setting being list(keys, values).
pdbart.fitDrawsAt <- function(fit, frame, type, settings) {
  hurdle <- inherits(fit, "bartHurdle")
  fd <- NULL
  for (i in seq_along(settings)) {
    rows <- pdbart.setVariables(
      frame$rows,
      settings[[i]]$keys,
      settings[[i]]$values
    )
    draws <- pdbart.average(
      pdbart.predictDraws(
        fit,
        rows,
        type,
        if (hurdle) {
          pdbart.hurdleOffsetAt(fit, frame$offset, rows)
        } else {
          pdbart.offsetAt(fit$fit, frame$offset, rows)
        }
      ),
      frame$weights
    )
    if (is.null(fd)) {
      fd <- matrix(NA_real_, length(draws), length(settings))
    }
    fd[, i] <- draws
  }
  fd
}

# Per-draw predictions at each row of a prediction channel, as draws x rows
# with the chains in turn, the layout pdbart.drawMeans gives its means.
pdbart.drawsByRow <- function(pred) {
  t(matrix(pred, nrow = dim(pred)[1L]))
}

# The per-draw mean over the observation margin of a prediction channel: the
# observations are the channel's FIRST margin and the draw (and chain) margins
# the trailing ones, so each draw's observations are one contiguous slab and
# the reduction takes them without permuting the channel, which is n times the
# result. Several chains flatten in the array's own order - each chain's whole
# run in turn - which is the layout fdr's columns already held.
pdbart.drawMeans <- function(pred, n.chains) {
  if (n.chains > 1L) {
    as.vector(channelMeans(pred, 2L))
  } else {
    channelMeans(pred)
  }
}

# A sampler's rows averaged over: its own, less those it gives a 0 weight or
# masks out, each with its stored offset (NULL when it has none).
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
  list(x = x, offset = offset)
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
# draw it holds; of a sampler with a variance forest, those of the mean.
pdbart.predictSampler <- function(sampler, x.test, offset) {
  pred <- withCodedPredictors(sampler$predict(x.test, offset))
  if (is.list(pred)) pred$mean else pred
}

# Per-draw averages of a sampler's predictions over 'rows' at each of
# 'settings', draws x settings. Each row's offset enters its prediction. A
# sampler with saved trees predicts from them, at the draws it holds, which are
# fewer than its n.samples until it has run that many; one without runs once
# over every setting's rows stacked, changing its state, and its samples come
# back for the result.
pdbart.drawsAt <- function(sampler, rows, settings) {
  n.chains <- sampler$control@n.chains
  setRow <- function(setting) {
    pdbart.setVariables(rows$x, setting$keys, setting$values)
  }
  if (sampler$control@keepTrees) {
    draws <- lapply(settings, function(setting) {
      pdbart.drawMeans(
        pdbart.predictSampler(sampler, setRow(setting), rows$offset),
        n.chains
      )
    })
    return(list(fd = do.call(cbind, draws), samples = NULL))
  }
  numRows <- nrow(rows$x)
  withCodedPredictors(bartcoreSamplerSetTestPredictor(
    sampler,
    do.call(rbind, lapply(settings, setRow)),
    column = NULL,
    say = FALSE
  ))
  samples <- pdbart.runSampler(sampler)
  # averaging is linear on this scale, so the rows' offsets enter as their mean
  offsetMean <- if (is.null(rows$offset)) 0 else mean(rows$offset)
  fd <- matrix(NA_real_, nrow(samples$test), length(settings))
  for (i in seq_along(settings)) {
    indices <- seq.int((i - 1L) * numRows + 1L, i * numRows)
    pred <- samples$test[, indices, drop = FALSE]
    .Call(
      C_dbarts_assignInPlace,
      fd,
      i,
      pdbart.average(pred, NULL) + offsetMean
    )
  }
  list(fd = fd, samples = samples)
}

# Whether a fit reports its draws split by chain, as its varcount does.
pdbart.chainsSplit <- function(fit, n.chains) {
  varcount <- if (inherits(fit, "bartHurdle")) {
    fit$zero$varcount
  } else {
    fit$varcount
  }
  n.chains > 1L && length(dim(varcount)) == 3L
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
  samples$test <- NULL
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
    refuseReplacedBasis(
      sampler,
      "the rows of the grid",
      paste0("'", caller, "' cannot take them; use predict() with 'bases ='")
    )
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
        prologue$getData,
        prologue$callingEnv,
        newdata,
        n.average.rows,
        average.weights,
        caller
      )
    } else {
      pdbart.frame(
        sampler,
        formulaFit,
        prologue$getData,
        prologue$callingEnv,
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
    source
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

# Per-draw weighted sums over subjects of a hazard fit's survival scale at
# 'times', draws x times. Each subject's rows are replayed for the periods up
# to the largest time only, in chunks of whole subjects whose rows x draws stay
# under 'bound', and cumulated into survival per subject before the scale is
# taken.
pdbart.hazardAverage <- function(
  fit,
  sampler,
  subjects,
  offset,
  times,
  type,
  weights,
  bound
) {
  periods <- fit$periods
  numPeriods <- sum(periods <= max(times))
  at <- vapply(times, function(t) sum(periods <= t), 0L)
  numDraws <- sampler$control@n.samples * sampler$control@n.chains
  n <- nrow(subjects)
  if (is.null(weights)) {
    weights <- rep_len(1 / n, n)
  }
  result <- matrix(0, numDraws, length(times))
  if (numPeriods == 0L) {
    result[] <- pdbart.survivalScale(1, type)
    return(result)
  }
  link <- if (identical(fit$family, "hazard.logistic")) stats::plogis else pnorm
  columns <- colnames(dataPredictorMatrix(sampler$data))
  chunkSize <- max(1L, floor(bound / (numPeriods * numDraws)))
  for (start in seq.int(1L, n, by = chunkSize)) {
    chunk <- seq.int(start, min(n, start + chunkSize - 1L))
    size <- length(chunk)
    x <- cbind(
      subjects[rep(chunk, times = numPeriods), , drop = FALSE],
      rep(seq_len(numPeriods), each = size)
    )
    colnames(x) <- columns
    latent <- withCodedPredictors(
      sampler$predict(
        x,
        if (length(offset) > 1L) rep(offset[chunk], numPeriods) else offset
      )
    )
    survival <- 1 - link(t(matrix(latent, nrow = size * numPeriods)))
    dim(survival) <- c(numDraws, size, numPeriods)
    if (numPeriods > 1L) {
      for (k in 2:numPeriods) {
        survival[,, k] <- survival[,, k - 1L] * survival[,, k]
      }
    }
    for (j in seq_along(times)) {
      value <- if (at[j] == 0L) {
        matrix(1, numDraws, size)
      } else {
        matrix(survival[,, at[j]], numDraws, size)
      }
      result[, j] <- result[, j] +
        pdbart.survivalScale(value, type) %*% weights[chunk]
    }
  }
  result
}

# Per-draw weighted sums over rows of an aft fit's survival scale at 'times',
# draws x times, from predict in chunks of rows whose draws x
# times stay under 'bound'. 'offsetFor' gives the offset to pass for a chunk.
pdbart.aftAverage <- function(
  fit,
  rows,
  offsetFor,
  times,
  type,
  weights,
  bound
) {
  n <- NROW(rows)
  if (is.null(weights)) {
    weights <- rep_len(1 / n, n)
  }
  result <- NULL
  numDraws <- fit$fit$control@n.samples * fit$fit$control@n.chains
  chunkSize <- max(1L, floor(bound / (length(times) * numDraws)))
  for (start in seq.int(1L, n, by = chunkSize)) {
    chunk <- seq.int(start, min(n, start + chunkSize - 1L))
    survival <- predict(
      fit,
      rows[chunk, , drop = FALSE],
      type = "survival",
      times = times,
      offset = offsetFor(chunk)
    )
    value <- pdbart.survivalScale(survival, type)
    if (is.null(result)) {
      result <- matrix(0, dim(value)[1L], length(times))
    }
    for (j in seq_along(times)) {
      result[, j] <- result[, j] +
        matrix(value[, j, ], dim(value)[1L]) %*% weights[chunk]
    }
  }
  result
}

# The offset predict is to add to a chunk of an aft frame's rows: the frame's
# own where it carries one, otherwise none while the fit's offset argument can
# be evaluated on the chunk, and the chunk's share of its value on all the
# rows where it cannot.
pdbart.chunkOffset <- function(sampler, frame, rows) {
  argument <- dataWritten(sampler$data, "offset")
  function(chunk) {
    if (!is.null(frame$offset)) {
      return(
        if (length(frame$offset) == 1L) {
          frame$offset
        } else {
          frame$offset[chunk]
        }
      )
    }
    if (
      is.null(argument) ||
        !isFALSE(evaluateOffsetArgument(argument, rows[chunk, , drop = FALSE]))
    ) {
      return(NULL)
    }
    # a frame that carries none has every row of the fit
    evaluateOffsetArgument(argument, rows, training = TRUE)[chunk]
  }
}

# Per-draw averages of the survival scale at each setting and time, draws x
# times x settings.
pdbart.survivalDrawsAt <- function(setup, settings, bound) {
  fit <- setup$fit
  sampler <- setup$sampler
  frame <- setup$frame
  times <- setup$times
  fd <- NULL
  for (i in seq_along(settings)) {
    rows <- pdbart.setVariables(
      frame$rows,
      settings[[i]]$keys,
      settings[[i]]$values
    )
    draws <- if (setup$hazard) {
      subjects <- pdbart.hazardSubjects(sampler, frame, rows, setup$caller)
      pdbart.hazardAverage(
        fit,
        sampler,
        subjects$x,
        subjects$offset,
        times,
        setup$type,
        frame$weights,
        bound
      )
    } else {
      pdbart.aftAverage(
        fit,
        rows,
        pdbart.chunkOffset(sampler, frame, rows),
        times,
        setup$type,
        frame$weights,
        bound
      )
    }
    if (is.null(fd)) {
      fd <- array(NA_real_, c(nrow(draws), length(times), length(settings)))
    }
    fd[,, i] <- draws
  }
  fd
}

# Per-draw averages at each setting, draws x settings, and the samples of a
# sampler run without saved trees.
pdbart.draws <- function(setup, settings, bound = 5e6) {
  if (setup$survival) {
    return(list(
      fd = pdbart.survivalDrawsAt(setup, settings, bound),
      samples = NULL
    ))
  }
  if (setup$isSampler) {
    rows <- pdbart.averagedRows(setup$sampler, setup$frame$source)
    return(pdbart.drawsAt(setup$sampler, rows, settings))
  }
  list(
    fd = pdbart.fitDrawsAt(setup$fit, setup$frame, setup$type, settings),
    samples = NULL
  )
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
      settings <- unlist(
        lapply(seq_len(numVariables), function(j) {
          lapply(values[[j]], function(value) {
            list(keys = setup$keys[j], values = list(value))
          })
        }),
        recursive = FALSE
      )
      draws <- pdbart.draws(setup, settings)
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
      shortcut <- !survivalFit &&
        numPredictors == 2L &&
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
          gridRows <- pdbart.setVariables(
            setup$frame$source[rep_len(1L, nrow(grid)), , drop = FALSE],
            keys,
            grid
          )
          if (sampler$control@keepTrees) {
            fdr <- pdbart.drawsByRow(pdbart.predictSampler(
              sampler,
              gridRows,
              if (length(offset) > 0L) offset[1L]
            ))
          } else {
            withCodedPredictors(bartcoreSamplerSetTestPredictor(
              sampler,
              gridRows,
              column = NULL,
              say = FALSE
            ))
            samples <- pdbart.runSampler(sampler)
            fdr <- unname(samples$test) +
              if (length(offset) == 0L) 0 else offset[1L]
          }
        } else {
          frame <- setup$frame
          first <- rep_len(1L, nrow(grid))
          gridRows <- pdbart.setVariables(
            frame$rows[first, , drop = FALSE],
            keys,
            grid
          )
          fdr <- pdbart.predictDraws(
            setup$fit,
            gridRows,
            setup$type,
            if (hurdleFit) {
              pdbart.hurdleGridOffset(setup$fit, gridRows)
            } else {
              pdbart.gridOffset(sampler, gridRows)
            }
          )
        }
      } else {
        settings <- lapply(seq_len(nrow(grid)), function(i) {
          list(keys = keys, values = list(grid[[1L]][i], grid[[2L]][i]))
        })
        draws <- pdbart.draws(setup, settings)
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
