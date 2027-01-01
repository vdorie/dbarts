## validObject()'s default failure message is prefixed with S4 boilerplate
## ("invalid class \"...\" object: ") that leaks the internal class name;
## strip it so the sampler's user-facing validation errors read as plain
## sentences. Any other error is re-signaled unchanged.
rethrowValidityError <- function(e) {
  msg <- conditionMessage(e)
  cleaned <- sub("^invalid class [^ ]+ object: ", "", msg)
  if (identical(cleaned, msg)) {
    stop(e)
  }
  stop(cleaned, call. = FALSE)
}

newValidated <- function(Class, ...) {
  tryCatch(new(Class, ...), error = rethrowValidityError)
}

# One-line verdict whenever family = "auto" resolves the family: names what
# the response was read as and the family that will be fit, once per call.
# Set family explicitly to override. verbose = FALSE suppresses it, since a
# package calling bart()/dbarts() inside its own functions usually passes it
# already. An explicitly named family never announces.
announceAutoFamily <- function(verbose, family, description) {
  if (!isTRUE(verbose)) {
    return(invisible(NULL))
  }
  # classed, so a door that resolves its family itself (bartBT) can mute it
  message(structure(
    class = c(
      "dbartsAutoFamilyMessage",
      "dbartsMessage",
      "message",
      "condition"
    ),
    list(
      message = paste0(
        "family = \"auto\": ",
        description,
        " detected, fitting family = \"",
        family,
        "\"; set 'family' to override\n"
      ),
      call = NULL
    )
  ))
}

# The response description announceAutoFamily names for a categorical
# (factor/logical/character) response: "3-level factor response".
describeCategoricalResponse <- function(responseType, nLevels) {
  paste0(nLevels, "-level ", responseType, " response")
}

# The response description for the family a dbartsData resolves "auto" to:
# a count matrix, a survival response, a categorical response, or a numeric
# one that is 0/1 or continuous.
describeAutoResponse <- function(data, survivalStatus = NULL) {
  counts <- dataCounts(data)
  if (!is.null(counts)) {
    paste0(ncol(counts), "-column count matrix response")
  } else if (!is.null(survivalStatus)) {
    "survival (Surv) response"
  } else if (data@response.type == "numeric") {
    uniqueResponses <- unique(dataResponse(data))
    if (
      length(uniqueResponses) == 2L && all(sort(uniqueResponses) == c(0, 1))
    ) {
      "0/1 response"
    } else {
      "continuous response"
    }
  } else {
    describeCategoricalResponse(data@response.type, data@response.n.levels)
  }
}

# Family gating: an argument supplied by name whose only effect is on a
# response family this fit did not resolve to is diagnosed rather than
# silently dropped. Each row names the arguments it covers, the families
# under which they DO act ("liveIn"; every other family gates them), and why
# not; resolved once as data so each gated argument - resid.prior included -
# is a row here rather than a branch in warnFamilyGatedArgs.
familyGatingInventory <- list(
  list(
    names = c("sigest", "sigdf", "sigquant"),
    liveIn = c("gaussian", "aft", "hurdle.lognormal"),
    reason = "the residual scale is fixed, not estimated"
  ),
  list(
    # A fixed-unit-scale family overwrites a supplied resid.prior with
    # fixed(1) regardless (R/spec.R's fixedUnitScale branch)
    names = "resid.prior",
    liveIn = c("gaussian", "aft", "hurdle.lognormal"),
    reason = "the residual scale is fixed, not estimated"
  )
)

# Warns once, naming every argument this call's resolved 'family' cannot act
# on, why, and the family itself (one warning per call).
# suppliedNames is the caller's own argNames snapshot - the
# matchedCall names taken before any family branch, so an unsupplied
# (defaulted) argument never appears here. A no-op when nothing is gated.
warnFamilyGatedArgs <- function(suppliedNames, family) {
  hits <- Filter(
    function(row) {
      family %not_in% row$liveIn && any(row$names %in% suppliedNames)
    },
    familyGatingInventory
  )
  if (length(hits) == 0L) {
    return(invisible(NULL))
  }
  clauses <- vapply(
    hits,
    function(row) {
      gatedNames <- row$names[row$names %in% suppliedNames]
      paste0(
        paste0("'", gatedNames, "'", collapse = ", "),
        " (",
        row$reason,
        ")"
      )
    },
    character(1L)
  )
  warning(
    paste0(
      "family = \"",
      family,
      "\" has no use for ",
      paste0(clauses, collapse = "; "),
      "; ignored"
    ),
    call. = FALSE
  )
  invisible(NULL)
}

# A TRUE/FALSE argument, as as.logical reads one: a single logical or number,
# 0 being FALSE; NA, a string and any other length refused by name. Returns
# the logical.
checkFlag <- function(value, name, orNull = FALSE) {
  if (
    !(is.logical(value) || is.numeric(value)) ||
      length(value) != 1L ||
      is.na(value)
  ) {
    stop(
      "'",
      name,
      if (orNull) {
        "' must be TRUE, FALSE or NULL"
      } else {
        "' must be TRUE or FALSE"
      },
      call. = FALSE
    )
  }
  as.logical(value)
}

# Diagnoses the names left in a method's '...' after its own by-name
# refusals have run: everything still there is a name the method neither
# takes nor recognizes, and would otherwise be discarded without a word
# rather than pointing the caller at a typo. Warns exactly once per call,
# naming every such argument and the method it reached, and never errors -
# a subclass method forwarding its own extra formals through NextMethod()'s
# '...' must not be refused for an argument its caller legitimately
# supplied. Takes the dots already materialized as a list rather than
# reading them itself, so the diagnosis names the method it was given and is
# unaffected by how the dots were forwarded. Package-local, not base's
# chkDots: it quotes with the locale's fancy quotes before R 4.6, and this
# diagnosis must be matchable by message on every R the package supports.
warnUnusedDots <- function(dots, generic, class) {
  supplied <- names(dots)
  unused <- if (is.null(supplied)) {
    character(0L)
  } else {
    supplied[nzchar(supplied)]
  }
  if (length(unused) == 0L) {
    return(invisible(NULL))
  }
  warning(
    paste0(
      "extra argument",
      if (length(unused) > 1L) "s" else "",
      " ",
      paste0("'", unused, "'", collapse = ", "),
      " passed to ",
      generic,
      " on a ",
      class,
      " fit will be disregarded"
    ),
    call. = FALSE
  )
  invisible(NULL)
}

# dbarts()/dbartsControl() accept n.samples %/% n.thin == 0 - a sampler
# the code that runs it inside a larger sampler drives with its own run()
# calls, never this entry point's. bart2/xbart both return posterior
# draws, so the same zero would fault deeper (an empty-array reshape);
# refused here instead, by one message naming the entry point that was
# called.
refuseZeroSamples <- function(caller) {
  stop(
    "'n.samples' must leave at least one draw after thinning (n.samples ",
    "%/% n.thin = 0); dbarts() and dbartsControl() accept a zero-draw run, ",
    "for the code that runs the BART sampler inside a larger sampler, but ",
    caller,
    "() returns posterior draws"
  )
}

# The subject of coerceOrError's refusals is 'name' when the caller supplied
# one (a resolver forwarding its own formal spelling on the caller's behalf,
# where the bare-symbol trick below cannot reach it), else the caller's own
# spelling when the argument arrived as a bare name - an expression has no
# name to quote, and pasting one into the message splits it into its own
# parts.
coercionSubject <- function(arg, name = NULL) {
  if (!is.null(name)) {
    return(paste0("'", name, "'"))
  }
  if (is.symbol(arg)) paste0("'", arg, "'") else "value"
}

# 'name' overrides the auto-detected caller spelling in the refusal message;
# a resolver that fans one selector out over several formal names (a column
# vector shared by forbid/groups, say) cannot make the argument it hands
# coerceOrError a bare symbol spelled like the caller's own, so it passes the
# spelling through explicitly instead.
#
# The success path (every call already holding an integer, e.g. $run's
# per-iteration numBurnIn/numSamples) returns before match.call() or any
# other name-bearing machinery runs; that cost is paid only in the refusal
# branches below, where it is free relative to the stop() it is building.
coerceOrError <- function(x, type, name = NULL) {
  if (type == "integer" && is.integer(x)) {
    return(x)
  }

  if (is.null(x)) {
    stop(coercionSubject(match.call()[[2L]], name), " cannot be NULL")
  }

  func <- switch(
    type,
    logical = as.logical,
    integer = as.integer,
    numeric = as.numeric
  )
  # as.integer TRUNCATES a fractional double silently, so a mistyped count
  # would take a different value than the caller wrote; the per-call thread
  # argument already refuses one, and the two must not disagree.
  if (type == "integer" && is.double(x) && any(is.finite(x) & x != trunc(x))) {
    stop(
      coercionSubject(match.call()[[2L]], name),
      " must be a whole number; got '",
      deparse(x)[1L],
      "'"
    )
  }
  result <- tryCatch(func(x), warning = function(e) e)
  if (inherits(result, "warning")) {
    stop(
      coercionSubject(match.call()[[2L]], name),
      " must be coercible to type: ",
      type
    )
  }

  result
}

## A seed argument is NULL when it was not given at this level - deferring,
## at a call, to whatever seed is already in force - and resolves here to
## dbartsControl()'s own "unseeded" value, NA_integer_. NA is a missing
## value, as set.seed(NA) treats it: 0.9-x's entry points spelled "no seed"
## that way and get a once-per-session warning, and 'refuse' names the
## entry points that never took it. Anything else is validated and coerced
## exactly as coerceOrError() always has (a fractional double refused,
## naming 'seed').
resolveSeedArg <- function(seed, caller, refuse = FALSE) {
  if (is.null(seed)) {
    return(NA_integer_)
  }
  if (length(seed) != 1L) {
    stop("'seed' must be a single whole number", call. = FALSE)
  }
  refuseNaN(seed, "seed")
  if (length(seed) == 1L && is.na(seed)) {
    if (refuse) {
      stop(
        "'seed' must not be NA on '",
        caller,
        "': NA is a missing value; use NULL instead",
        call. = FALSE
      )
    }
    warnNAForNull("seed", caller)
    return(NA_integer_)
  }
  coerceOrError(seed, "integer")
}

# Session-scoped flags for a warning that would otherwise repeat on every
# call inside a Gibbs/MH loop; one flag per key, so unrelated call sites
# cannot silence each other. Not reset between tinytest files in one
# session, so a test pinning the warned-once behavior resets its own key
# first - extract the environment, then assign into the extracted
# reference (env <- dbarts:::onceWarnState; env[[key]] <- NULL);
# dbarts:::onceWarnState[[key]] <- value is not valid R, since ::: has no
# replacement form to write the mutated environment back through.
onceWarnState <- new.env(parent = emptyenv())

warnOnce <- function(key, ..., class = NULL) {
  if (isTRUE(onceWarnState[[key]])) {
    return(invisible(NULL))
  }
  onceWarnState[[key]] <- TRUE
  if (is.null(class)) {
    args <- list(...)
    if (length(args) == 1L && inherits(args[[1L]], "condition")) {
      warning(args[[1L]])
    } else {
      warning(..., call. = FALSE)
    }
  } else {
    warnClassed(class, ...)
  }
  invisible(NULL)
}

## The once-per-session key of dbarts()'s thread-budget warning.
excessThreadsKey <- "excessThreads"

## That warning, for a caller who gave the control's two counts under the names
## `threads` and `chains`.
excessThreadsMessage <- function(control, threads, chains) {
  sprintf(
    paste0(
      "%1$s (%3$d) exceeds %2$s (%4$d); tree sampling uses at most one thread ",
      "per chain, so the extra threads serve only the fits at test rows and ",
      "predict(). Set %1$s to at most %2$s to avoid this warning, which is ",
      "shown once per session."
    ),
    threads,
    chains,
    control@n.threads,
    control@n.chains
  )
}

## Whether a warning is dbarts()'s thread-budget one, which two doors repeat
## under their own argument names and which a second component of one fit
## mutes.
isExcessThreadsWarning <- function(w) {
  grepl("^n\\.threads \\([0-9]+\\) exceeds n\\.chains", conditionMessage(w))
}

## A warning of the given class, which also inherits dbartsWarning; the
## message is the pasted arguments. A deprecation also carries base R's
## "deprecatedWarning", so suppressWarnings(classes = ) can name either.
warnClassed <- function(class, ...) {
  if ("dbartsDeprecatedWarning" %in% class) {
    class <- c(class, "deprecatedWarning")
  }
  warning(warningCondition(
    paste0(...),
    class = c(class, "dbartsWarning")
  ))
}

## The library this session's dbarts was loaded from, or NULL where no library
## holds it: a namespace loaded from a source tree (pkgload::load_all) has
## that tree for its path, and a source tree has no Meta directory.
sessionDbartsLibrary <- function() {
  path <- getNamespaceInfo("dbarts", "path")
  if (!file.exists(file.path(path, "Meta", "package.rds"))) {
    return(NULL)
  }
  dirname(path)
}

## Puts the library the session's dbarts was loaded from first on the library
## paths of a cluster's workers, ahead of the session's own paths, so a worker
## loads that build and not one its default paths find first. The call is
## sent as an expression: base's .libPaths is a closure over its own state,
## and a copy of it sent to a worker would set that copy's paths, not the
## worker's.
useSessionLibrary <- function(cluster, library) {
  parallel::clusterCall(
    cluster,
    eval,
    call(".libPaths", c(library, .libPaths())),
    envir = .GlobalEnv
  )
  invisible(NULL)
}

## The keys this session has warned under; a reset key may hold NULL.
warnedOnceKeys <- function() {
  keys <- ls(onceWarnState, all.names = TRUE)
  keys[vapply(keys, function(key) isTRUE(onceWarnState[[key]]), FALSE)]
}

"%not_in%" <- function(x, table) match(x, table, nomatch = 0L) <= 0L

## Bare name of the function a stored call invoked. A namespace-qualified call
## (dbarts::bart2) carries a `::` call in slot 1, which as.character() splits
## into c("::", "dbarts", "bart2") - comparing that to a name is a
## length-3 condition, an error since R 4.2.
callName <- function(call) {
  # a fit kept without its call stores none
  if (!is.call(call)) {
    return("")
  }
  sub("^.*::", "", deparse(call[[1L]])[1L])
}

## The call a fit stores: NULL for one made with keepCall = FALSE, as base R
## fits without a call have none. The control's call slot takes a call, so it
## holds the placeholder NULL() instead, as fits saved by earlier versions do.
storedFitCall <- function(x) {
  if (is.call(x) && identical(x[[1L]], as.name("NULL"))) NULL else x
}

## getCall for the fit classes: a saved fit's NULL() placeholder reads as no
## call, so update() refuses it as base R refuses a fit without one.
getCallOfFit <- function(x, ...) {
  storedFitCall(x[["call"]])
}

## update() for the fit classes, as stats::update.default does it, except that
## an updated formula is read where it was written: the fit's own formula
## carries no environment of the caller's (it is rebuilt from the stored call),
## and update.formula would hand the new one that environment, where a name
## the caller defined, a function in a local() say, is not found. Extra
## arguments are evaluated in the caller's frame, as there.
# nolint next: object_name_linter. update()'s own argument name.
updateFit <- function(object, formula., ..., evaluate = TRUE) {
  call <- stats::getCall(object)
  if (is.null(call)) {
    stop("need an object with call component")
  }
  extras <- match.call(expand.dots = FALSE)$...
  env <- parent.frame()
  if (!missing(formula.)) {
    updated <- stats::update.formula(formulaToUpdate(object, env), formula.)
    if (inherits(formula., "formula")) {
      environment(updated) <- environment(formula.)
    }
    call[[fitFormulaArgument(call)]] <- updated
  }
  if (length(extras) > 0L) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) {
      call[[a]] <- extras[[a]]
    }
    if (any(!existing)) {
      call <- as.call(c(as.list(call), extras[!existing]))
    }
  }
  if (evaluate) eval(call, env) else call
}

## Removes a packaged fit's 'call' element when it holds none, so that a fit
## kept with keepCall = FALSE has no 'call', whatever its class.
dropAbsentCall <- function(result) {
  if (is.null(result[["call"]])) {
    result[["call"]] <- NULL
  }
  result
}

evalx.recurse <- function(x, e) {
  if (length(e) == 0L || typeof(e) == "symbol") {
    return(e)
  }

  for (i in seq_along(e)) {
    if (!is.language(e[[i]])) {
      next
    }

    e[[i]] <- if (e[[i]] == "x") x else evalx.recurse(x, e[[i]])
  }

  e
}

ifelse_3 <- function(cond1, cond2, then1, then2, else_) {
  mc <- match.call()
  env <- parent.frame()
  if (eval(mc[["cond1"]], env)) {
    then1
  } else if (eval(mc[["cond2"]], env)) {
    then2
  } else {
    else_
  }
}

## A named vector's values per column of the model matrix `x`: a name is a
## column's or a term's, for each of that term's columns, and ".default" gives
## the rest. An unknown name, or a column left with no value, is refused; `what`
## says of what.
valuesByColumnName <- function(values, x, what) {
  refuse <- function(...) {
    stop("cannot assign ", what, ": ", ..., call. = FALSE)
  }
  default <- NA
  valueNames <- names(values)
  defaultMatch <- valueNames %in% ".default"
  if (sum(defaultMatch) > 1L) {
    refuse("default specified multiple times")
  }
  if (sum(defaultMatch) == 1L) {
    default <- values[[which(defaultMatch)]]
    values <- values[!defaultMatch]
    valueNames <- names(values)
  }

  result <- rep(default, ncol(x))
  names(result) <- colnames(x)

  if (is.null(names(result)) && length(valueNames) > 0L) {
    refuse("model matrix has no column names")
  }

  namesMatch <- match(valueNames, names(result))
  result[namesMatch[!is.na(namesMatch)]] <- values[!is.na(namesMatch)]

  values <- values[is.na(namesMatch)]
  valueNames <- names(values)

  for (i in seq_along(values)) {
    if (valueNames[i] %not_in% attr(x, "term.labels")) {
      refuse("unrecognized variable name '", valueNames[i], "'")
    }
    factorMatch <- which(startsWith(
      names(result),
      paste0(valueNames[i], ".")
    ))
    result[factorMatch] <- values[i]
  }

  if (anyNA(result)) {
    refuse(
      "missing values for columns ",
      if (is.null(names(result))) {
        paste0(which(is.na(result)), collapse = ", ")
      } else {
        paste0(
          paste0("'", names(result)[is.na(result)], "'"),
          collapse = ", "
        )
      },
      "; name each column, or give a .default"
    )
  }
  result
}

## One cut count per column of the model matrix `x` from what a caller wrote: as
## split.probs reads, by column or term name with ".default" for the rest, a
## single named value counting as named; unnamed, one value or one per column.
## On a hazard fit, `x` ends in the period column the package appended, which a
## count reaches only by its own name or as the last of one value per column
## and one more; otherwise it is 100.
readCutCounts <- function(n.cuts, x, hazard = FALSE) {
  numColumns <- ncol(x) - hazard
  if (!is.null(names(n.cuts))) {
    if (any(is.na(names(n.cuts)) | !nzchar(names(n.cuts)))) {
      stop(
        "'n.cuts' names some values and not others; name every value, or none",
        call. = FALSE
      )
    }
    if (hazard && "period" %not_in% names(n.cuts)) {
      n.cuts <- c(n.cuts, period = 100L)
    }
    return(unname(valuesByColumnName(n.cuts, x, "'n.cuts'")))
  }
  if (hazard && numColumns > 0L && length(n.cuts) == numColumns + 1L) {
    return(n.cuts)
  }
  if (length(n.cuts) != 1L && length(n.cuts) != numColumns) {
    stop(
      "'n.cuts' has ",
      length(n.cuts),
      " values but the model has ",
      numColumns,
      " predictor column",
      if (numColumns != 1L) "s",
      "; give one value, one per column, or values by name",
      call. = FALSE
    )
  }
  n.cuts <- rep_len(n.cuts, numColumns)
  if (hazard) c(n.cuts, 100L) else n.cuts
}

## evaluates the expression 'e' after first replacing all instances of 'x' with
## the expression passed as x
evalx <- function(x, e) {
  mc <- match.call()
  callingEnv <- parent.frame()

  e <- evalx.recurse(mc$x, mc$e)
  eval(e, callingEnv)
}

## Hands evaluated arguments on in a call. Each of `values` is kept in a new
## environment, and the argument of its name becomes the code that reads it
## from there, `<environment>$name`. Wherever that code is evaluated, by a
## function's own argument or by one that looks its argument up in data, as
## model.frame() looks up 'subset', it gives the value, so the expression the
## caller wrote is not evaluated a second time; and the call deparses as
## short as it was written, where a value put in it would print every row it
## holds in a traceback. `written`, where given, is the arguments as their
## caller wrote them, for the call a fit keeps (writtenCall).
handOn <- function(matched, values, written = NULL) {
  if (length(values) == 0L) {
    return(matched)
  }
  held <- list2env(values, parent = emptyenv())
  attr(held, "dbarts.written") <- written[names(written) %in% names(values)]
  for (name in names(values)) {
    matched[[name]] <- handedReference(held, name)
  }
  matched
}

handedReference <- function(held, name) call("$", held, as.name(name))

## Whether an argument of a call is one handed on (handOn, bindArguments,
## handOnReading), which reads a value and evaluates nothing the caller wrote.
isHandedOn <- function(expr) {
  is.call(expr) &&
    identical(expr[[1L]], as.name("$")) &&
    is.environment(expr[[2L]])
}

## A fitting function reads an argument by its own formal and by the calls it
## builds from its matched one, and R evaluates what the caller wrote for the
## first and again for each of the others. The two functions below hand an
## argument on before anything has read it: it is held as a promise, forced by
## the first reader, wherever that is, and every other reader is given that
## value. An argument nothing reads is never evaluated, and one that fails
## does so where it is first read.
##
## bindArguments: the calling function's arguments that are evaluated as any
## function's are, where its caller wrote them (`env`); `except` names more
## that are not. The function's own formals are made to read the same promise.
## Only code is bound. A name is left as it is, so that missing() still tells
## of a wrapper's own argument that was left out; reading one again gives the
## same value, unless it is an active binding, whose function each reader then
## calls.
bindArguments <- function(matched, env, except = character()) {
  frame <- parent.frame()
  names <- setdiff(
    names(formals(sys.function(sys.parent()))),
    c(ARGUMENTS_READ_BY_RULE, except)
  )
  held <- new.env(parent = emptyenv())
  written <- list()
  for (name in intersect(names, names(matched))) {
    expr <- matched[[name]]
    if (!is.call(expr) || isHandedOn(expr)) {
      next
    }
    reference <- handedReference(held, name)
    do.call(delayedAssign, list(name, expr, env, held))
    do.call(delayedAssign, list(name, reference, baseenv(), frame))
    written[[name]] <- expr
    matched[[name]] <- reference
  }
  attr(held, "dbarts.written") <- written
  matched
}

## handOnReading: an argument read by a rule of its own, `read()`, which is
## called at the first reading; a reading that fails gives every reader the one
## error. `written` is what the caller wrote, NULL to keep no record of it.
handOnReading <- function(matched, name, read, written = matched[[name]]) {
  held <- new.env(parent = emptyenv())
  outcome <- NULL
  makeActiveBinding(
    name,
    function() {
      if (is.null(outcome)) {
        outcome <<- tryCatch(list(value = read()), error = function(e) e)
      }
      if (inherits(outcome, "error")) {
        stop(outcome)
      }
      outcome$value
    },
    held
  )
  if (!is.null(written)) {
    attr(held, "dbarts.written") <- structure(list(written), names = name)
  }
  matched[[name]] <- handedReference(held, name)
  matched
}

## The arguments of a fitting function that bindArguments leaves alone: those
## written in one of this package's vocabularies or over the columns of the
## data, which are not evaluated as other functions' arguments are and which
## their own readers read once.
ARGUMENTS_READ_BY_RULE <- c(
  "formula",
  "data",
  "test",
  "subset",
  "weights",
  "offset",
  "offset.test",
  "group.by",
  "group.by.test",
  "prior",
  "family",
  "k",
  "sd",
  "split.probs",
  "leaf.prior",
  "node.prior",
  "tree.prior",
  "monotone",
  "interactions",
  "blocks",
  "variance",
  "forests",
  "..."
)

## A call with every argument that was handed on with a record of what its
## caller wrote (handOn) put back as written, for storing on a fit.
writtenCall <- function(call) {
  for (i in seq_along(call)[-1L]) {
    argument <- call[[i]]
    if (isHandedOn(argument)) {
      written <- attr(argument[[2L]], "dbarts.written", exact = TRUE)
      name <- as.character(argument[[3L]])
      if (name %in% names(written)) {
        call[i] <- written[name]
      }
    }
  }
  call
}

## Evaluates 'expr', the engine's call of a setter and R's record of what it
## took, with interrupts held, so that none leaves one of them with the old
## value. Where 'store', the sampler's state is stored before they are let go: a
## state stored later is one an interrupt can leave behind. 'store' is evaluated
## after 'expr', and only here, so a setter hands its own on unread. An error raised in it is shown with no
## call, which would name this function's frame and not what the user wrote. A
## calling handler, as withFitCall's is, so traceback() and recover() still
## reach the frames.
holdInterrupts <- function(expr, sampler, store = FALSE) {
  withCallingHandlers(
    suspendInterrupts({
      value <- expr
      if (store) {
        sampler$storeState()
      }
      value
    }),
    error = function(e) {
      e$call <- NULL
      stop(e)
    }
  )
}

## A call that hands arguments on evaluated in 'env'. A condition raised in one
## of the arguments names the call that forced it, which is shown with what the
## caller wrote.
evalHandedOn <- function(call, env) {
  asWritten <- function(condition) {
    shown <- conditionCall(condition)
    if (!is.call(shown)) {
      return(NULL)
    }
    condition$call <- writtenCall(shown)
    if (!identical(condition$call, shown)) condition
  }
  withCallingHandlers(
    eval(call, env),
    error = function(e) {
      restated <- asWritten(e)
      if (!is.null(restated)) stop(restated)
    },
    warning = function(w) {
      restated <- asWritten(w)
      if (!is.null(restated)) {
        warning(restated)
        invokeRestart("muffleWarning")
      }
    }
  )
}

## Re-targets a matched call at 'fn', keeping the arguments 'fn' takes, plus
## those its caller would forward through '...' when both have dots; '...'
## names a fixed set of arguments to keep instead. 'callFormals' are the
## formals of the function the call matched, by default the caller's own: the
## call's head is never evaluated, since an alias (fn <- bart; fn(...)) names
## nothing here, or names the wrong thing.
redirectCall <- function(call, fn, ..., callFormals = NULL) {
  extraArgs <- as.character(match.call(expand.dots = FALSE)$...)
  if (is.null(callFormals)) {
    callFormals <- formals(sys.function(sys.parent()))
  }

  call[[1L]] <- if (is.function(fn)) match.call()$fn else fn
  if (length(extraArgs) == 0L) {
    fn <- if (is.function(fn)) fn else eval(fn)

    argsToKeep <- names(call)[-1L] %in% names(formals(fn))
    if (
      any(names(callFormals) == "...") &&
        any(names(formals(fn)) == "...")
    ) {
      argsToKeep <- argsToKeep |
        names(call)[-1L] %not_in% names(callFormals)
    }

    call <- call[c(TRUE, argsToKeep)]
  } else {
    matchIndices <- match(extraArgs, names(call), nomatch = 0L)

    call <- call[c(1L, matchIndices)]
  }

  call
}

addCallArgument <- function(call, position, argument) {
  if (is.character(position)) {
    name <- position
    position <- length(call) + 1L
  } else {
    position <- as.integer(position) + 1L
    if (position <= length(call)) {
      for (i in seq.int(length(call), position)) {
        call[i + 1L] <- call[i]
        names(call)[[i + 1L]] <- names(call)[[i]]
      }
    }
    name <- ""
  }
  call[[position]] <- argument
  names(call)[[position]] <- name
  call
}

subTermInLanguage <- function(lang, oldTerm, newTerm) {
  if (length(lang) == 1L && is.symbol(lang)) {
    return(if (lang == oldTerm) newTerm else lang)
  }

  # the name after $ or @ is a member's, not a variable's
  isMember <- is.call(lang) &&
    is.symbol(lang[[1L]]) &&
    as.character(lang[[1L]]) %in% c("$", "@")

  for (i in seq_along(lang)) {
    if (isMember && i == 3L) {
      next
    }
    if (is.symbol(lang[[i]])) {
      if (lang[[i]] == oldTerm) lang[[i]] <- newTerm
    } else if (is.language(lang[[i]])) {
      lang[[i]] <- subTermInLanguage(lang[[i]], oldTerm, newTerm)
    }
  }
  lang
}

## Sets one named argument on a call, replacing the name where it already
## stands and appending it where it does not.
setCallArgument <- function(call, name, value) {
  index <- which(names(call) == name)
  if (length(index) > 0L) {
    call[[index[1L]]] <- value
  } else {
    call[[length(call) + 1L]] <- value
    names(call)[length(call)] <- name
  }
  call
}

setDefaultsFromFormals <- function(call, formals, ...) {
  argsToReplace <- list(...)
  matchIndices <- match(argsToReplace, names(call), nomatch = 0L)
  missingFormals <- match(argsToReplace[matchIndices == 0L], names(formals))

  if (length(missingFormals) == 0L) {
    return(call)
  }

  newFormalIndices <- seq.int(length(missingFormals)) + length(call)
  call[newFormalIndices] <- formals[missingFormals]
  names(call)[newFormalIndices] <- names(formals)[missingFormals]
  call
}

is.formula <- function(x) is.language(x) && x[[1L]] == "~"

## from lme4
namedList <- function(...) {
  result <- list(...)
  substituteNames <- sapply(substitute(list(...)), deparse)[-1L]
  if (is.null(resultNames <- names(result))) {
    resultNames <- substituteNames
  }
  if (any(noNames <- resultNames == "")) {
    resultNames[noNames] <- substituteNames[noNames]
  }
  setNames(result, resultNames)
}

## An "indicators" factor's dummy expansion is built sparse (a dgCMatrix column
## per emitted level) or dense (the C builder) one indicator column at a time,
## by the density of the column against sparseIndicatorDensity, the default of
## the engine's own sparseDensityThreshold: the engine stores a column of a
## sparse design sparse only at or below it, so a column denser than that
## gains nothing from being built sparse. The choice is an internal storage
## decision and changes no value, no starting sigma and no return type
## (dec-B100, dec-B370). Dense storage is 8 bytes per observation per
## level; a dgCMatrix column store is about 8 + 4 bytes per stored entry.
sparseIndicatorDensity <- 0.2

## Whether Matrix, a Suggests, is installed. Without it every indicator column
## builds dense, as an ordinary "indicators" fit always worked; one place, so
## a test can stand in for either case.
matrixAvailable <- function() {
  requireNamespace("Matrix", quietly = TRUE)
}

## dec-B100's internal override for a test that must force the SAME factor
## through both paths: an unexported, undocumented option, read fresh per
## call so a test can toggle it around two otherwise-identical fits. "auto"
## (the default) decides each indicator column by its density; "sparse" and
## "dense" force one path for every column. Without Matrix every column builds
## dense, whatever the option says.
sparseIndicatorMode <- function() {
  if (!matrixAvailable()) {
    return("dense")
  }
  mode <- getOption("dbarts.sparseIndicators", "auto")
  if (mode %in% c("sparse", "dense")) mode else "auto"
}

## Whether any indicator column of a factor can be sparse under "auto": some
## level's density, counting the rows coded missing that every column stores,
## is at or below the threshold. Conservative (every level counts, the
## emitted ones decide exactly); a factor failing it builds dense without the
## sparse slices being formed.
factorMaySparse <- function(column, mode) {
  if (mode == "dense") {
    return(FALSE)
  }
  if (mode == "sparse") {
    return(TRUE)
  }
  codes <- as.integer(column)
  stored <- tabulate(codes, nlevels(column)) + sum(is.na(codes))
  any(stored <= sparseIndicatorDensity * length(codes))
}

## One factor column's indicator expansion, built the way the C builder's own
## FACTOR case decides it (src/makeModelMatrixFromDataFrame.c) but assembled
## as sparseColumnSlices-shaped blocks instead of dense columns: a stored
## entry is 1 at a row coded to the emitted level, NA at a row whose code is
## missing, and every other row is the implicit (unstored) 0 - the same
## values fillFactorIndicator writes, just not materialized. 'dropSpec' plays
## the C builder's dropPatternExpr role: TRUE builds a fresh per-level
## instance-count table from 'column' itself (the training/create-mode
## call, tableFactor's own rule); an integer vector replays an
## already-built one positionally (test-time, from the training column's
## stored "drop" attribute - which is exactly this same per-level count
## table regardless of whether the training column happened to build dense
## or sparse); FALSE applies no filtering at all, matching every level. A
## 2-level factor always collapses to its higher level's single indicator,
## drop or no drop, the C builder's own rule.
sparseFactorIndicatorSlices <- function(column, name, dropSpec) {
  codes <- as.integer(column)
  levs <- levels(column)
  numLevels <- length(levs)
  instanceCounts <- NULL
  presentLevels <- seq_len(numLevels)
  if (isTRUE(dropSpec) || is.numeric(dropSpec)) {
    instanceCounts <- if (isTRUE(dropSpec)) {
      tabulate(codes, numLevels)
    } else {
      if (length(dropSpec) < numLevels) {
        stop(
          "factor column '",
          name,
          "' has ",
          numLevels,
          " levels but its drop pattern was built for ",
          length(dropSpec)
        )
      }
      as.integer(dropSpec)
    }
    presentLevels <- which(instanceCounts > 0L)
  }
  selectedLevels <- if (length(presentLevels) == 2L) {
    presentLevels[2L]
  } else {
    presentLevels
  }
  numOut <- length(selectedLevels)
  i <- vector("list", numOut)
  x <- vector("list", numOut)
  outNames <- character(numOut)
  for (k in seq_len(numOut)) {
    level <- selectedLevels[k]
    # ascending by construction (which() over a logical vector), the order a
    # dgCMatrix column's stored entries require
    storedRows <- which(codes == level | is.na(codes))
    i[[k]] <- as.integer(storedRows - 1L)
    x[[k]] <- ifelse(is.na(codes[storedRows]), NA_real_, 1)
    outNames[k] <- paste0(name, ".", levs[level])
  }
  list(
    i = i,
    x = x,
    names = outNames,
    reference = rep(NA_integer_, numOut),
    K = rep(0L, numOut),
    instanceCounts = instanceCounts
  )
}

## Turns data.frame w/factors into matrices of indicator variables. Differs from
## model.matrix as it doesn't drop columns for co-linearity even with multiple
## factors. The exported entry leaves out the training level table, which only
## the package's own test-set coding reads.
makeModelMatrixFromDataFrame <- function(x, drop = TRUE) {
  # storage is invisible to a caller: a plain matrix unless the caller
  # supplied a sparse column (dec-B370)
  result <- makeIndicatorModelMatrix(x, drop, storage = "dense")
  attr(result, "indicator.levels") <- NULL
  result
}

## A character matrix column has no reading as levels: as.factor would drop
## its dimensions, and the frame would keep its first column alone. A vector
## is levels and a matrix is numbers, as at the basis doors, so a logical or
## numeric matrix column splices in one predictor per column and a
## character one is refused by name.
refuseCharacterMatrixColumns <- function(x) {
  for (name in names(x)) {
    column <- .subset2(x, name)
    if (is.character(column) && !is.null(dim(column))) {
      stop(
        "column '",
        name,
        "' is a matrix of characters; give each of its columns as a ",
        "column of its own, or as a factor"
      )
    }
  }
}

## storage = "auto" lets the fit's own training design build indicator columns
## sparse where they are sparse enough (sparseIndicatorMode); "dense" builds
## every one dense, as the exported builder and a test set's coding do.
makeIndicatorModelMatrix <- function(x, drop = TRUE, storage = "auto") {
  if (!is.data.frame(x)) {
    stop("x is not a dataframe")
  }
  refusePOSIXltColumns(x)
  if (ncol(x) > 0L && nrow(x) == 0L) {
    stop("x has no rows; a model matrix needs at least one row")
  }
  if (is.list(drop)) {
    if (length(drop) != length(x)) {
      stop("when list, drop must have length equal to x")
    }
  } else {
    drop <- checkFlag(drop, "drop")
  }

  refuseCharacterMatrixColumns(x)
  characterCols <- sapply(x, typeof) == "character"
  if (any(characterCols)) {
    x[characterCols] <- lapply(x[characterCols], as.factor)
  }

  # the training level table, built when the drop pattern is: each factor
  # column's levels, against which a test factor is recoded by label
  # (codeByLevels)
  levelTable <- if (isTRUE(drop)) {
    lapply(x, function(column) if (is.factor(column)) levels(column))
  }

  columnIsSparse <- vapply(x, isSparseDataFrameColumn, FALSE)
  mode <- if (identical(storage, "dense")) "dense" else sparseIndicatorMode()
  # a plain factor's indicator columns are built sparse one at a time, by
  # density (dec-B370), never because of a sparse S4 input, which
  # columnIsSparse already flags
  factorSlices <- vector("list", length(x))
  indicatorSparse <- vector("list", length(x))
  for (j in which(!columnIsSparse)) {
    column <- x[[j]]
    if (!is.factor(column) || !factorMaySparse(column, mode)) {
      next
    }
    dropSpec <- if (is.list(drop)) drop[[j]] else drop
    slices <- sparseFactorIndicatorSlices(column, names(x)[j], dropSpec)
    factorSlices[[j]] <- slices
    indicatorSparse[[j]] <- if (mode == "sparse") {
      rep.int(TRUE, length(slices$i))
    } else {
      lengths(slices$i) <= sparseIndicatorDensity * nrow(x)
    }
  }
  anySparseIndicator <- any(vapply(indicatorSparse, any, FALSE))
  if (!any(columnIsSparse) && !anySparseIndicator) {
    result <- .Call(C_dbarts_makeModelMatrixFromDataFrame, x, drop)
    attr(result, "term.labels") <- names(x)
    attr(result, "indicator.levels") <- levelTable
    return(result)
  }

  # expand dense input columns one at a time - the C builder treats columns
  # independently, so the blocks and drop entries match a whole-frame call -
  # and splice sparse ones in place, a factor's indicator columns each a block
  # of its own, sparse or dense by density; their drop entries are all-FALSE
  # so the pattern replays over a fully dense test frame
  columns <- list()
  blockIsSparse <- logical()
  blockNames <- list()
  addBlock <- function(block, sparse, names) {
    columns[[length(columns) + 1L]] <<- block
    blockIsSparse[length(columns)] <<- sparse
    blockNames[[length(columns)]] <<- names
  }
  dropPattern <- if (is.list(drop) || isTRUE(drop)) {
    vector("list", length(x))
  } else {
    NULL
  }
  for (j in seq_along(x)) {
    if (columnIsSparse[j]) {
      # a sparse factor cannot be dummy-expanded without densifying it; the
      # categorical builder rides it to the engine unexpanded instead
      if (methods::is(x[[j]], "sparseFactor")) {
        stop(
          "sparse categorical predictors require factors = \"categorical\"; ",
          "column '",
          names(x)[j],
          "' is a sparseFactor"
        )
      }
      slices <- sparseColumnSlices(x[[j]], names(x)[j], nrow(x))
      addBlock(slices, TRUE, slices$names)
      if (!is.null(dropPattern)) {
        dropPattern[[j]] <- rep.int(FALSE, length(slices$i))
      }
    } else if (!is.null(factorSlices[[j]])) {
      slices <- factorSlices[[j]]
      for (k in seq_along(slices$i)) {
        if (indicatorSparse[[j]][k]) {
          addBlock(
            lapply(slices[c("i", "x", "reference", "K")], `[`, k),
            TRUE,
            slices$names[k]
          )
        } else {
          indicator <- numeric(nrow(x))
          indicator[slices$i[[k]] + 1L] <- slices$x[[k]]
          addBlock(indicator, FALSE, slices$names[k])
        }
      }
      if (!is.null(dropPattern)) {
        dropPattern[[j]] <- if (is.list(drop)) {
          drop[[j]]
        } else {
          slices$instanceCounts
        }
      }
    } else {
      block <- .Call(
        C_dbarts_makeModelMatrixFromDataFrame,
        x[j],
        if (is.list(drop)) drop[j] else drop
      )
      addBlock(block, FALSE, colnames(block))
      if (!is.null(dropPattern)) {
        dropPattern[j] <- if (is.list(drop)) drop[j] else attr(block, "drop")
      }
    }
  }
  result <- assembleMixedMatrix(columns, blockIsSparse, blockNames, nrow(x))
  attr(result, "term.labels") <- names(x)
  attr(result, "indicator.levels") <- levelTable
  # every sparse column was built here, not supplied: the starting sigma's
  # "auto" rule reads the design as the caller's dense one (startingSigmaRoute).
  # dbartsData() moves the mark to the data object
  if (!any(columnIsSparse)) {
    attr(result, "sparse.from.indicators") <- TRUE
  }
  if (!is.null(dropPattern)) {
    names(dropPattern) <- names(x)
    attr(result, "drop") <- dropPattern
  }
  result
}

## Turns a data.frame into a numeric matrix without expanding factors:
## unordered factors become categorical columns holding codes 0..K-1,
## ordered factors become ordered-factor columns holding the same codes -
## split by threshold, since their order is meaningful - and matrix columns
## (e.g. from poly()) splice in as ordinal. Attaches "varTypes" (integer
## per column) and "factor.levels" (list per column, NULL for non-factors)
## for the sampler and for test-data mapping; only the bartcore engine
## accepts categorical columns.
makeCategoricalModelMatrix <- function(x) {
  if (!is.data.frame(x)) {
    stop("x is not a dataframe")
  }

  refuseCharacterMatrixColumns(x)
  characterCols <- vapply(x, typeof, "") == "character"
  if (any(characterCols)) {
    x[characterCols] <- lapply(x[characterCols], as.factor)
  }

  columns <- vector("list", length(x))
  columnIsSparse <- logical(length(x))
  columnTypes <- vector("list", length(x))
  columnLevels <- vector("list", length(x))
  columnNames <- vector("list", length(x))
  for (j in seq_along(x)) {
    column <- .subset2(x, j)
    name <- names(x)[j]
    if (isSparseDataFrameColumn(column)) {
      # sparse columns ride to the engine unexpanded: a sparseFactor as one
      # categorical column over its level table, every other kind ordinal
      slices <- sparseColumnSlices(column, name, nrow(x))
      columns[[j]] <- slices
      columnIsSparse[j] <- TRUE
      if (methods::is(column, "sparseFactor")) {
        columnTypes[[j]] <- CATEGORICAL_VARIABLE
        columnLevels[[j]] <- list(column@levels)
      } else {
        columnTypes[[j]] <- rep.int(ORDINAL_VARIABLE, length(slices$i))
        columnLevels[[j]] <- rep.int(list(NULL), length(slices$i))
      }
      columnNames[[j]] <- slices$names
    } else if (is.factor(column)) {
      # the two ceilings differ by one because an ordered factor spends a code
      # on the upper bin of its K - 1 cut grid and an unordered one does not
      if (is.ordered(column)) {
        if (nlevels(column) > 65534L) {
          stop(
            "ordered factor '",
            name,
            "' has more than 65534 levels, the most an ",
            "ordered factor predictor supports"
          )
        }
      } else if (nlevels(column) > 65535L) {
        stop(
          "factor '",
          name,
          "' has more than 65535 levels, the most a ",
          "categorical predictor supports"
        )
      }
      # the factor itself; its codes materialize as doubles only at use
      columns[[j]] <- column
      columnTypes[[j]] <- if (is.ordered(column)) {
        ORDERED_FACTOR_VARIABLE
      } else {
        CATEGORICAL_VARIABLE
      }
      columnLevels[[j]] <- list(levels(column))
      columnNames[[j]] <- name
    } else if (is.matrix(column)) {
      columns[[j]] <- matrix(as.double(column), nrow(column))
      columnTypes[[j]] <- rep.int(ORDINAL_VARIABLE, ncol(column))
      columnLevels[[j]] <- rep.int(list(NULL), ncol(column))
      columnNames[[j]] <- paste(
        name,
        if (!is.null(colnames(column))) {
          colnames(column)
        } else {
          seq_len(ncol(column))
        },
        sep = "."
      )
    } else if (
      is.numeric(column) ||
        is.logical(column) ||
        (is.atomic(column) && (is.double(column) || is.integer(column)))
    ) {
      # a classed number (Date, POSIXct, difftime) splits on its value, as
      # the indicators route and lm() read it
      columns[[j]] <- as.double(unclass(column))
      columnTypes[[j]] <- ORDINAL_VARIABLE
      columnLevels[[j]] <- list(NULL)
      columnNames[[j]] <- name
    } else if (inherits(column, "POSIXlt")) {
      stop(
        "column '",
        name,
        "' is a POSIXlt date-time; convert it with as.POSIXct()"
      )
    } else {
      stop("column '", name, "' cannot be converted to a predictor")
    }
  }
  if (any(columnIsSparse)) {
    # the mixed flavor keeps its dense columns as a per-column list too, so
    # factors ride unexpanded and the bridge codes them at assembly time
    result <- assembleMixedMatrix(columns, columnIsSparse, columnNames, nrow(x))
  } else {
    result <- assembleDenseColumnMatrix(columns, columnNames, nrow(x))
  }
  attr(result, "term.labels") <- names(x)
  attr(result, "varTypes") <- unlist(columnTypes)
  # c() keeps NULL elements where unlist would drop them, so the list stays
  # aligned with the columns
  attr(result, "factor.levels") <- do.call(c, columnLevels)
  result
}

## Whether the predictor source carries CSC-backed columns (a dgCMatrix, or
## a mixed container with sparse-mapped columns) - the designs whose raw
## values the engine retains as slices.
predictorSourceIsSparse <- function(x) {
  inherits(x, "dgCMatrix") ||
    (inherits(x, "dbartsMixedMatrix") && any(x$map < 0L))
}

## Any sparse Matrix class other than a dgCMatrix - triplet or row-compressed
## storage, symmetric or triangular, logical or pattern values - as the
## dgCMatrix the bridge ingests, at O(nnz); anything else, a sparseVector
## included, is returned as is.
## The coercions exist from Matrix 1.4-1, R 4.2's recommended version, and
## are the non-deprecated spellings on current Matrix.
asDgCMatrix <- function(x) {
  if (!isS4(x) || inherits(x, "dgCMatrix") || !methods::is(x, "sparseMatrix")) {
    return(x)
  }
  x <- methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix")
  methods::as(x, "dMatrix")
}

## Whether predictor column 'column' (1-based) of a predictor source is
## CSC-backed - the columns whose values live in the sparse block rather than a
## dense vector, and so the ones whose mutation is whole-column only. Every
## column of a dgCMatrix is; a container reads the sign of its map; a plain
## matrix has none. An out-of-range column reports FALSE, leaving the range
## error to the caller that knows the bound.
predictorColumnIsSparseBacked <- function(x, column) {
  if (inherits(x, "dgCMatrix")) {
    return(TRUE)
  }
  if (!inherits(x, "dbartsMixedMatrix")) {
    return(FALSE)
  }
  isTRUE(x$map[column] < 0L)
}

## The dense predictor matrix the re-quantize/replay bridges consume from the
## R side (setCutPoints, setState, saved-tree getTrees, and the low-level
## handle's tracked source). A plain matrix passes through; a dense-backed
## container materializes to its numeric codes; a genuinely sparse source (a
## CSC-bearing container or a dgCMatrix) yields NULL, which the bridge reads
## as "re-quantize from the retained slices".
rawPredictorMatrix <- function(x) {
  if (is.matrix(x)) {
    x
  } else if (inherits(x, "dbartsMixedMatrix") && !predictorSourceIsSparse(x)) {
    as.matrix(x)
  } else {
    NULL
  }
}

## The residual standard error of a least-squares fit of y on an intercept
## plus the columns of x - `summary(lm(y ~ x))$sigma` to rounding, for every
## input this is given, and to the last bit without weights where the rows are
## few enough to be taken at once. More are reduced, by a QR decomposition a
## block at a time, to as many as the design and the response have columns,
## with the same crossproduct. The regression is by the routine lm itself calls
## and at its tolerance; the intercept comes first, as in model.matrix, so a
## design of less than full rank drops the columns lm drops. What it does NOT
## do is go through lm(), which builds a model frame and a model matrix on top
## of the matrix already in hand; at the sizes this is called on those are the
## largest transient allocation of the whole fit.
##
## lm()'s default na.action drops any row whose response, weight or offset is
## missing before fitting, so the same rows are dropped here; x itself
## carries no NA at this point (the caller imputes them). Under 'frequency'
## the weights count identical rows, and the residual degrees of freedom are
## the expanded rows', the weights' sum less the rank: the expansion's
## coefficients and residual sum of squares are the weighted fit's. The
## regression is defined by the distinct rows of positive weight less the
## rank, as under precision weights, so a fit saturated on its distinct rows
## has none however its rows are counted, and its degrees of freedom are
## read past the rounding of the counts' sum (exceedsCountRounding), so a fit
## saturated up to that rounding has none either.
residualStandardError <- function(y, x, weights, offset, frequency = FALSE) {
  keep <- !is.na(y)
  if (!is.null(weights)) {
    keep <- keep & !is.na(weights)
  }
  if (!is.null(offset)) {
    keep <- keep & !is.na(offset)
  }
  if (!any(keep)) {
    stop("0 (non-NA) cases")
  }
  # a row of weight 0 has no part in the fit, as in lm.wfit
  if (!is.null(weights)) {
    keep <- keep & weights > 0
    weights <- as.double(weights)
  }
  if (!is.null(offset)) {
    y <- y - offset
  }
  if (!is.double(x)) {
    storage.mode(x) <- "double"
  }
  fit <- .Call(
    C_dbarts_linearModelSumOfSquares,
    as.double(y),
    x,
    weights,
    keep
  )
  numRows <- sum(keep)
  df <- numRows - fit$rank
  if (frequency && !is.null(weights)) {
    total <- sum(weights[keep])
    defined <- df > 0L &&
      exceedsCountRounding(total - fit$rank, total, numRows)
    return(
      if (defined) sqrt(fit$sumOfSquares / (total - fit$rank)) else NaN
    )
  }
  sqrt(fit$sumOfSquares / df)
}

## The rules 'sigest' names for estimating the starting sigma.
sigestRules <- c("auto", "dense", "sparse")

## 'sigest' is a number or the name of the rule that estimates it. Splits
## what resolveSigestArg returned into the estimate, NA_real_ where one is to
## be made, and the rule that makes it, "auto" for a number. A string is
## exactly one of the rule names; one that reads as a number is that number,
## as it always was. A function is xbart's alone, which reads its own before
## this is reached.
resolveSigestRule <- function(sigest, caller) {
  if (isSigestFunction(sigest)) {
    stop(
      "'sigest' argument to ",
      caller,
      " must be a number, \"auto\", \"dense\" or \"sparse\"; only xbart ",
      "takes a function",
      call. = FALSE
    )
  }
  if (is.character(sigest) && length(sigest) == 1L && !is.na(sigest)) {
    if (sigest %in% sigestRules) {
      if (sigest == "sparse" && !matrixAvailable()) {
        stop("sigest = \"sparse\" requires the Matrix package", call. = FALSE)
      }
      return(list(value = NA_real_, rule = sigest))
    }
    if (is.na(suppressWarnings(as.double(sigest)))) {
      stop(
        "unknown 'sigest' rule \"",
        sigest,
        "\"; use \"auto\", \"dense\" or \"sparse\"",
        call. = FALSE
      )
    }
  }
  list(value = sigest, rule = "auto")
}

## TRUE for the name of a rule 'sigest' takes in place of a number.
isSigestRule <- function(sigest) {
  is.character(sigest) && length(sigest) == 1L && sigest %in% sigestRules
}

## TRUE for a function or the list form that begins with one, which xbart
## takes for 'sigest'. Any other list is read as a number is.
isSigestFunction <- function(sigest) {
  is.function(sigest) ||
    (is.list(sigest) && length(sigest) > 0L && is.function(sigest[[1L]]))
}

## What dbarts() takes for the 'sigest' of a door that spells "none" NA, as
## 0.9-34 did: the rule's name, NULL, or the number.
forwardedSigest <- function(sigest, caller) {
  resolveSigestRule(sigest, caller)
  if (isSigestRule(sigest)) {
    sigest
  } else if (is.null(sigest) || is.na(sigest)) {
    NULL
  } else {
    as.numeric(sigest)
  }
}

## The routine a 'sigest' rule stands for on a predictor source. "auto" is the
## sparse one where the caller supplied a sparse-stored column and lm.fit
## otherwise, whatever storage R gave a factor's indicator columns and whether
## or not Matrix is installed: without it no caller can pass a sparse column.
## `indicators` is the data object's sparse.from.indicators.
startingSigmaRoute <- function(x, rule = "auto", indicators = FALSE) {
  if (rule != "auto") {
    return(rule)
  }
  if (predictorSourceIsSparse(x) && !indicators) "sparse" else "dense"
}

## The design the starting sigma's regression reads, factors as indicators,
## for the routine the rule names. Built from the predictor source, never
## stored on it. 'bases' is NULL or the columns the forests' bases add
## (sigmaBasisColumns), a matrix with a row per row of 'x', put after the
## predictors' columns: on the sparse route each as a column the caller gave
## dense and no factor's, so it is centered and paired as any such column is.
## A column in the span of the intercept and the others is left to lm.fit's
## pivot and, on the sparse route, to the front end's duplicate-column step and
## the pivoted Cholesky; the rank either returns counts the columns only where
## they add to that span.
startingSigmaDesign <- function(
  x,
  rule = "auto",
  bases = NULL,
  indicators = FALSE
) {
  if (startingSigmaRoute(x, rule, indicators) == "sparse") {
    design <- sparseSigmaDesign(x)
    if (!is.null(bases)) {
      design$X <- Matrix::cbind2(
        design$X,
        methods::as(unname(bases), "CsparseMatrix")
      )
      design$term <- c(design$term, rep.int(NA_integer_, ncol(bases)))
      design$dense <- c(design$dense, rep.int(TRUE, ncol(bases)))
    }
    design
  } else {
    design <- denseSigmaDesign(x)
    if (is.null(bases)) design else cbind(design, unname(bases))
  }
}

## The columns the forests' bases add to the starting sigma's regression, as
## a double matrix with a row per observation; NULL where no forest has a
## basis. 'bases' is a data object's per-forest blocks and 'levels' its
## per-forest levels (dataBasisLevels). A forest of numbers adds its column. A
## forest of levels adds the indicators of every level but its first: for the
## two levels a block holds, the second's, the one column a two-level factor
## predictor adds (emittedLevels).
sigmaBasisColumns <- function(bases, levels = NULL) {
  columns <- lapply(seq_along(bases), function(index) {
    block <- bases[[index]]
    if (is.null(block)) {
      return(NULL)
    }
    block <- as.matrix(block)
    storage.mode(block) <- "double"
    if (index <= length(levels) && !is.null(levels[[index]])) {
      block[, -1L, drop = FALSE]
    } else {
      block
    }
  })
  columns <- columns[!vapply(columns, is.null, logical(1L))]
  if (length(columns) == 0L) {
    return(NULL)
  }
  result <- unname(do.call(cbind, columns))
  if (ncol(result) == 0L) NULL else result
}

## The levels of a factor that get an indicator column, from the count of rows
## at each: those with any, the reference level too, or the higher alone where
## two are present (sparseFactorIndicatorSlices' rule).
emittedLevels <- function(counts) {
  present <- which(counts > 0L)
  if (length(present) == 2L) present[2L] else present
}

## The number of columns that each term of a design of indicators has, from its
## "drop" attribute: a factor's count of rows at each level, or for each column
## of another term whether it was left out.
indicatorWidths <- function(drop) {
  vapply(drop, FUN.VALUE = 0L, USE.NAMES = FALSE, function(entry) {
    if (is.integer(entry)) length(emittedLevels(entry)) else sum(!entry)
  })
}

## The dense design, with no use of Matrix: sparse columns made dense, a
## column 'varTypes' marks a factor expanded from its codes as the indicators
## route expands one, and NAs mean-imputed, an indicator's at its level's
## frequency.
denseSigmaDesign <- function(x) {
  if (inherits(x, "dgCMatrix")) {
    x <- wrapSparseTestMatrix(x)
  }
  factors <- which(attr(x, "varTypes") != ORDINAL_VARIABLE)
  levelTable <- attr(x, "factor.levels")
  x <- as.matrix(x)
  if (length(factors) > 0L) {
    frame <- as.data.frame(x)
    for (j in factors) {
      # a code beyond the integer range is NA here, as the cast makes it, and
      # the engine's refusal of it is the only report
      codes <- suppressWarnings(as.integer(x[, j])) + 1L
      levels <- if (j <= length(levelTable)) levelTable[[j]]
      if (length(levels) < max(codes, 0L, na.rm = TRUE)) {
        levels <- seq_len(max(codes, na.rm = TRUE))
      }
      levels <- as.character(levels)
      frame[[j]] <- structure(codes, levels = levels, class = "factor")
    }
    x <- makeIndicatorModelMatrix(frame, storage = "dense")
  }
  sigmaDesignMatrix(x)
}

## The sparse design, as a list of X (a dgCMatrix with no NA, columns in the
## source's order), term (per column, the factor it is an indicator of, else
## NA), dense (per column, whether a numeric column the caller gave dense) and
## imputed (per factor with a missing value, named by its number in 'term':
## the rows it is missing on and, per column, the level's frequency among the
## observed rows). A factor's indicators hold 1 on their level's rows and
## store nothing where the factor is missing: each such row would otherwise be
## stored in every one of its columns. A factor is a column 'varTypes' marks
## or, in an indicators-route source, the columns of an integer entry of its
## "drop" attribute, the per-level row counts. Any other column stores its
## nonzero entries, a missing value at the mean of the observed ones.
sparseSigmaDesign <- function(x) {
  n <- nrow(x)
  p <- ncol(x)
  design <- function(X, term, dense, imputed) {
    result <- list(X = X, term = term, dense = dense, imputed = imputed)
    structure(result, class = "dbartsSparseSigmaDesign")
  }
  if (inherits(x, "dgCMatrix") && !anyNA(sparseValues(x))) {
    return(design(x, rep.int(NA_integer_, p), logical(p), list()))
  }
  marked <- attr(x, "varTypes")
  # an indicators-route source: the entry of its drop pattern each column
  # came from, a factor's being its per-level row counts
  drop <- attr(x, "drop")
  emitted <- lapply(drop, function(e) if (is.integer(e)) emittedLevels(e))
  widths <- indicatorWidths(drop)
  factorOf <- if (sum(widths) == p) {
    rep.int(seq_along(drop), widths)
  } else {
    integer(p)
  }

  # per source column: the rows each of its design columns stores
  rows <- vector("list", p)
  values <- vector("list", p)
  term <- rep.int(NA_integer_, p)
  dense <- logical(p)
  imputed <- list()
  for (j in seq_len(p)) {
    column <- predictorSourceColumn(x, j, p, n)
    id <- factorOf[j]
    if (isTRUE(marked[j] != ORDINAL_VARIABLE)) {
      codes <- as.integer(materializeSourceColumn(column, n)) + 1L
      counts <- tabulate(codes)
      levels <- emittedLevels(counts)
      rows[[j]] <- unname(split(seq_len(n), factor(codes, levels)))
      missing <- which(is.na(codes))
      term[j] <- j
    } else {
      sparse <- is.list(column)
      stored <- if (sparse) {
        column$i + 1L
      } else {
        which(is.na(column) | column != 0)
      }
      value <- if (sparse) column$x else column[stored]
      missing <- stored[is.na(value)]
      if (id == 0L || !is.integer(drop[[id]])) {
        value[is.na(value)] <- sum(value, na.rm = TRUE) / (n - length(missing))
        if (anyNA(value)) {
          stop("a predictor column has no observed value")
        }
        rows[[j]] <- list(stored)
        values[[j]] <- value
        dense[j] <- !sparse
        next
      }
      rows[[j]] <- list(stored[!is.na(value) & value != 0])
      counts <- drop[[id]]
      levels <- emitted[[id]]
      term[j] <- id
    }
    values[[j]] <- rep.int(1, sum(lengths(rows[[j]])))
    key <- as.character(term[j])
    if (
      length(missing) > 0L && length(levels) > 0L && is.null(imputed[[key]])
    ) {
      imputed[[key]] <-
        list(rows = missing, freq = counts[levels] / sum(counts))
    }
  }
  width <- lengths(rows)
  rows <- unlist(rows, recursive = FALSE)
  X <- Matrix::sparseMatrix(
    i = unlist(rows),
    j = rep.int(seq_along(rows), lengths(rows)),
    x = unlist(values),
    dims = c(n, length(rows))
  )
  design(X, rep.int(term, width), rep.int(dense, width), imputed)
}

## X with the rows each listed factor is missing on written into its columns
## at the levels' frequencies. Those rows store nothing in those columns.
writeImputedRows <- function(X, term, imputed) {
  for (id in names(imputed)) {
    columns <- which(term == as.integer(id))
    rows <- imputed[[id]]$rows
    X <- X +
      Matrix::sparseMatrix(
        i = rep.int(rows, length(columns)),
        j = rep(columns, each = length(rows)),
        x = rep(imputed[[id]]$freq, each = length(rows)),
        dims = dim(X)
      )
  }
  X
}

## The column of each stored entry of a dgCMatrix.
sparseEntryColumns <- function(X) {
  rep.int(seq_len(ncol(X)), diff(X@p))
}

## The rows (0-based) a dgCMatrix column stores.
sparseStoredRows <- function(X, k) {
  X@i[seq.int(X@p[k] + 1L, length.out = X@p[k + 1L] - X@p[k])]
}

## Per column of a dgCMatrix, the smallest and largest stored entry; 0 for a
## column that stores none.
sparseStoredRange <- function(X) {
  p <- ncol(X)
  lo <- hi <- numeric(p)
  has <- diff(X@p) > 0L
  sorted <- sparseValues(X)[order(sparseEntryColumns(X), sparseValues(X))]
  lo[has] <- sorted[X@p[-(p + 1L)][has] + 1L]
  hi[has] <- sorted[X@p[-1L][has]]
  list(lo = lo, hi = hi)
}

## Per column of a dgCMatrix, the sum of 'values' over its stored entries.
sparseColumnSums <- function(X, values) {
  result <- numeric(ncol(X))
  if (length(values) > 0L) {
    sums <- rowsum(values, sparseEntryColumns(X))
    result[as.integer(rownames(sums))] <- sums[, 1L]
  }
  result
}

## The sparse routine's front end: the rows the regression is on, and its
## columns made fit for a Cholesky of their crossproduct. 'rows' restricts a
## design built on all rows to some of them, a fold's. The columns of a
## factor that still has missing rows to impute are "held": the steps after
## 3 (b) leave them alone and pair no other column with one.
sparseSigmaFrontEnd <- function(design, y, weights, offset, rows = NULL) {
  X <- design$X
  term <- design$term
  dense <- design$dense
  imputed <- design$imputed

  # 1. the rows with a response, a positive weight and an offset; each
  # factor's missing rows are cut to them, its frequencies unchanged
  keep <- !is.na(y)
  if (!is.null(weights)) {
    keep <- keep & !is.na(weights) & weights > 0
  }
  if (!is.null(offset)) {
    keep <- keep & !is.na(offset)
  }
  if (!is.null(rows)) {
    keep <- keep & seq_along(keep) %in% rows
  }
  z <- (if (is.null(offset)) y else y - offset)[keep]
  w <- if (is.null(weights)) rep.int(1, length(z)) else weights[keep]
  n <- length(z)
  if (n == 0L) {
    return(list(n = 0L))
  }
  if (!all(keep)) {
    X <- X[keep, , drop = FALSE]
    imputed <- lapply(imputed, function(missing) {
      missing$rows <- cumsum(keep)[missing$rows[keep[missing$rows]]]
      missing
    })
    imputed <- imputed[lengths(lapply(imputed, `[[`, "rows")) > 0L]
  }
  # 2. stored means nonzero from here
  X <- Matrix::drop0(X)

  # 3 (a). a factor with missing rows and a column left with no stored entry,
  # a level whose rows were all dropped: the first such column becomes the
  # indicator of the missing rows and leaves the factor, the others go.
  # (b) one with a single column has its frequency written into it. Either
  # way the factor has no missing rows from here
  stored <- diff(X@p)
  gone <- logical(ncol(X))
  for (id in names(imputed)) {
    columns <- which(term == as.integer(id))
    empty <- columns[stored[columns] == 0L]
    if (length(empty) > 0L) {
      imputed[[id]]$freq <- 1
      term[empty[1L]] <- NA_integer_
      gone[empty[-1L]] <- TRUE
      columns <- empty[1L]
    }
    if (length(columns) == 1L) {
      only <- replace(rep.int(NA_integer_, ncol(X)), columns, as.integer(id))
      X <- writeImputedRows(X, only, imputed[id])
      imputed[[id]] <- NULL
    }
  }
  held <- term %in% as.integer(names(imputed))

  # 3 (c). a column equal on every kept row, the unstored ones reading zero,
  # is dropped
  range <- sparseStoredRange(X)
  full <- diff(X@p) == n
  live <- !gone &
    (held |
      ifelse(full, range$hi, pmax(range$hi, 0)) !=
        ifelse(full, range$lo, pmin(range$lo, 0)))
  X <- X[, live, drop = FALSE]
  term <- term[live]
  dense <- dense[live]
  held <- held[live]

  # 4 and 5 pair columns by their stored rows, found by the count and the sum
  # of the row numbers and confirmed row for row
  stored <- diff(X@p)
  values <- sparseValues(X)
  rowSum <- sparseColumnSums(X, as.numeric(X@i) + 1)
  range <- sparseStoredRange(X)
  partial <- stored > 0L & stored < n & !held
  pattern <- paste(stored, rowSum)
  flat <- which(partial & range$hi == range$lo)
  byPattern <- list2env(split(flat, pattern[flat]))
  entriesOf <- function(k) seq.int(X@p[k] + 1L, X@p[k + 1L])

  # 4. a column with unstored rows and unequal stored entries has their mean
  # taken off them when another column is constant on exactly its unstored
  # rows, or on exactly its stored rows: beside the indicator of where it is
  # recorded, a large common value is the indicator's to explain
  means <- sparseColumnSums(X, values) / pmax(stored, 1L)
  opposite <- paste(n - stored, n * (n + 1) / 2 - rowSum)
  for (k in which(partial & range$hi != range$lo)) {
    mine <- sparseStoredRows(X, k)
    paired <- FALSE
    for (other in byPattern[[opposite[k]]]) {
      paired <- paired || !anyDuplicated(c(mine, sparseStoredRows(X, other)))
    }
    for (other in byPattern[[pattern[k]]]) {
      paired <- paired || identical(mine, sparseStoredRows(X, other))
    }
    if (paired) {
      values[entriesOf(k)] <- values[entriesOf(k)] - means[k]
    }
  }

  # 5. a column whose stored rows are exactly an earlier column's has its
  # projection on the earliest such column taken off, and is dropped where
  # what is left is at most lm's tolerance of its norm. Each is first divided
  # by its largest absolute entry, so that no sum of squares overflows
  dropped <- integer()
  shared <- which(
    partial & (duplicated(pattern) | duplicated(pattern, fromLast = TRUE))
  )
  for (group in split(shared, pattern[shared])) {
    while (length(group) > 1L) {
      first <- entriesOf(group[1L])
      a <- values[first] / max(abs(values[first]))
      unmatched <- integer()
      for (k in group[-1L]) {
        entries <- entriesOf(k)
        if (!identical(X@i[first], X@i[entries])) {
          unmatched <- c(unmatched, k)
          next
        }
        size <- max(abs(values[entries]))
        b <- values[entries] / size
        left <- b - a * (sum(a * b) / sum(a^2))
        values[entries] <- left * size
        if (sum(left^2) <= 1e-14 * sum(b^2)) {
          dropped <- c(dropped, k)
        }
      }
      group <- unmatched
    }
  }
  sparseValues(X) <- values
  live <- !(seq_len(ncol(X)) %in% dropped)
  X <- X[, live, drop = FALSE]
  term <- term[live]
  dense <- dense[live]
  held <- held[live]

  # 6. each numeric column the caller gave dense, and each column stored in
  # every row, is centered at its weighted mean; then every column is divided
  # by its largest absolute entry
  centered <- which((dense | diff(X@p) == n) & !held)
  if (length(centered) > 0L) {
    block <- as.matrix(X[, centered, drop = FALSE])
    block <- sweep(block, 2L, colSums(w * block) / sum(w))
    nonzero <- which(block != 0, arr.ind = TRUE)
    block <- Matrix::sparseMatrix(
      i = nonzero[, 1L],
      j = nonzero[, 2L],
      x = block[nonzero],
      dims = dim(block)
    )
    back <- order(c(seq_len(ncol(X))[-centered], centered))
    X <- Matrix::cbind2(X[, -centered, drop = FALSE], block)
    X <- X[, back, drop = FALSE]
  }
  range <- sparseStoredRange(X)
  largest <- pmax(abs(range$lo), abs(range$hi))
  largest[largest == 0 | held] <- 1
  sparseValues(X) <- sparseValues(X) / largest[sparseEntryColumns(X)]

  list(X = X, term = term, imputed = imputed, z = z, w = w, n = n)
}

## LAPACK's pivoted Cholesky of a crossproduct: its rank at the tolerance, its
## pivot order and the factor, of which the leading rows are meaningful. LAPACK stops at the first pivot
## at or below the tolerance but never tests its first, so a matrix with no
## diagonal entry above the tolerance is given rank 0 here. The one warning
## it raises is the rank deficiency.
sigmaPivotedCholesky <- function(S, tolerance = 1e-10) {
  rank <- 0L
  if (ncol(S) > 0L && max(diag(S)) > tolerance) {
    S <- suppressWarnings(chol(S, pivot = TRUE, tol = tolerance))
    rank <- attr(S, "rank")
  }
  pivot <- if (rank > 0L) attr(S, "pivot") else seq_len(ncol(S))
  list(rank = rank, pivot = pivot, chol = S, tolerance = tolerance)
}

## The residual standard error of the weighted regression of the front end's
## response on an intercept and its columns, NA where the design's rank leaves
## no residual degrees of freedom, and that rank. With h the square root of
## the weights:
## 1. The factor with the most columns, at least two, is eliminated: its
##    crossproduct is diagonal but for the rank-one term its missing rows add
##    (Z = Z0 + u v', u being h on those rows and v the frequencies), so the
##    Cholesky is of the Schur complement S of the other columns alone. Those
##    are Ct W: the intercept and the other columns as stored, one more column
##    per other factor with missing rows (h on them), and W the identity over
##    one row per such factor holding its frequencies. Where no factor has two
##    columns, or S would have as many columns as there are rows, none is
##    eliminated and every missing row is written in.
## 2. The rank is the eliminated columns plus that of S; the coefficients and
##    the residual follow from the leading block of its factor. With nothing
##    eliminated the factorization is of the columns without the intercept,
##    which is ordered last.
## 3. With nothing eliminated and at least as many columns as rows, the same
##    factorization is of the rows' crossproduct, and the residual is what is
##    left of the response outside the span of its leading columns.
sparseSigmaRoutine <- function(front) {
  n <- front$n
  if (n == 0L) {
    return(list(sigma = NA_real_, rank = 0L))
  }
  X <- front$X
  term <- front$term
  imputed <- front$imputed
  h <- sqrt(front$w)
  zs <- front$z * h
  sparseColumn <- function(rows, values, length) {
    j <- rep.int(1L, length(rows))
    Matrix::sparseMatrix(i = rows, j = j, x = values, dims = c(length, 1L))
  }
  weighted <- function(columns) {
    ones <- sparseColumn(seq_len(n), 1, n)
    Matrix::Diagonal(x = h) %*% Matrix::cbind2(ones, columns)
  }
  unitNorm <- function(squaredNorms) {
    Matrix::Diagonal(x = 1 / sqrt(replace(squaredNorms, squaredNorms == 0, 1)))
  }
  # the rows the degrees of freedom count: under frequency the weights' sum,
  # read past its rounding; the regression is defined by the distinct rows
  # however they are counted
  count <- if (is.null(front$count)) n else front$count
  defined <- function(rank) {
    rank < n &&
      (is.null(front$count) || exceedsCountRounding(count - rank, count, n))
  }
  result <- function(residual, rank) {
    sigma <- if (defined(rank)) {
      sqrt(sum(residual^2) / (count - rank))
    } else {
      NA_real_
    }
    list(sigma = sigma, rank = rank)
  }

  widths <- tabulate(term)
  blockId <- which.max(widths)
  block <- which(term == blockId)
  numOther <- 1L + ncol(X) - length(block)
  if (length(block) < 2L || numOther >= n) {
    B <- weighted(writeImputedRows(X, term, imputed))
    if (ncol(B) < n) {
      # The intercept is exactly the sum of a complete set of indicators, and
      # a difference of two sums over the rows cannot show that at this
      # tolerance once the rows are many. So the crossproduct is of the other
      # columns alone and taken before they are brought to unit norm, which
      # keeps sums of products of 0 and 1 exact, and the intercept is ordered
      # last: what the kept columns leave of it is measured on the column
      # itself, as what they leave of the response is.
      others <- B[, -1L, drop = FALSE]
      S <- Matrix::crossprod(others)
      scale <- Matrix::diag(S)
      scale <- 1 / sqrt(replace(scale, scale == 0, 1))
      sparseValues(S) <- sparseValues(S) *
        scale[S@i + 1L] *
        scale[sparseEntryColumns(S)]
      S <- as.matrix(S)
      factor <- sigmaPivotedCholesky(S)
      kept <- factor$pivot[seq_len(factor$rank)]
      left <- cbind(zs, h)
      if (factor$rank > 0L) {
        R <- factor$chol[seq_along(kept), seq_along(kept), drop = FALSE]
        BK <- others[, kept, drop = FALSE] %*% Matrix::Diagonal(x = scale[kept])
        b <- as.matrix(Matrix::crossprod(BK, left))
        b <- backsolve(R, backsolve(R, b, transpose = TRUE))
        left <- left - as.matrix(BK %*% b)
      }
      residual <- left[, 1L]
      ones <- left[, 2L]
      rank <- factor$rank
      if (sum(ones^2) > factor$tolerance * sum(h^2)) {
        residual <- residual - ones * (sum(ones * residual) / sum(ones^2))
        rank <- rank + 1L
      }
      return(result(residual, rank))
    }
    B <- B %*% unitNorm(Matrix::colSums(B^2))
    factor <- sigmaPivotedCholesky(as.matrix(Matrix::tcrossprod(B)))
    L <- matrix(0, n, factor$rank)
    L[factor$pivot, ] <- t(factor$chol[seq_len(factor$rank), , drop = FALSE])
    Q <- qr.Q(qr(L, LAPACK = TRUE))
    return(result(zs - as.numeric(Q %*% crossprod(Q, zs)), factor$rank))
  }

  Z0 <- Matrix::Diagonal(x = h) %*% X[, block, drop = FALSE]
  d <- Matrix::colSums(Z0^2)
  u <- numeric(n)
  v <- numeric(length(block))
  own <- imputed[[as.character(blockId)]]
  if (!is.null(own)) {
    u[own$rows] <- h[own$rows]
    v <- own$freq
  }
  others <- imputed[setdiff(names(imputed), as.character(blockId))]
  rest <- seq_len(ncol(X))[-block]
  Ct <- weighted(X[, rest, drop = FALSE])
  squaredNorms <- Matrix::colSums(Ct^2)
  W <- Matrix::Diagonal(numOther)
  for (id in names(others)) {
    missing <- others[[id]]
    at <- match(which(term == as.integer(id)), rest) + 1L
    Ct <- Matrix::cbind2(Ct, sparseColumn(missing$rows, h[missing$rows], n))
    W <- Matrix::rbind2(W, Matrix::t(sparseColumn(at, missing$freq, numOther)))
    squaredNorms[at] <- squaredNorms[at] +
      missing$freq^2 * sum(h[missing$rows]^2)
  }
  Fold <- methods::as(W %*% unitNorm(squaredNorms), "CsparseMatrix")

  uu <- sum(u^2)
  a <- v / d
  s <- sum(v * a)
  den <- 1 + uu * s
  M0 <- Matrix::crossprod(Z0, Ct)
  tu <- as.numeric(Matrix::crossprod(Ct, u))
  g <- as.numeric(Matrix::crossprod(M0, a))
  St <- as.matrix(Matrix::crossprod(Ct)) -
    as.matrix(Matrix::crossprod(Matrix::Diagonal(x = 1 / sqrt(d)) %*% M0))
  if (uu > 0) {
    # (uu g g' - g tu' - tu g' - s tu tu') / den, as one product
    both <- cbind(g, tu)
    St <- St + both %*% (matrix(c(uu, -1, -1, -s), 2L) / den) %*% t(both)
  }
  factor <- sigmaPivotedCholesky(
    as.matrix(Matrix::crossprod(Fold, St %*% Fold))
  )
  kept <- seq_len(factor$rank)
  R <- factor$chol[kept, kept, drop = FALSE]
  FK <- Fold[, factor$pivot[kept], drop = FALSE]
  # (diag(d) + uu v v')^-1 x
  solveBlock <- function(x) x / d - uu * a * sum(a * x) / den
  hz <- as.numeric(Matrix::crossprod(Z0, zs)) + v * sum(u * zs)
  k <- solveBlock(hz)
  rhs <- as.numeric(Matrix::crossprod(Ct, zs)) -
    as.numeric(Matrix::crossprod(M0, k)) -
    tu * sum(v * k)
  beta <- numeric(ncol(Ct))
  if (factor$rank > 0L) {
    rhs <- as.numeric(Matrix::crossprod(FK, rhs))
    beta <- as.numeric(FK %*% backsolve(R, backsolve(R, rhs, transpose = TRUE)))
  }
  bZ <- solveBlock(hz - as.numeric(M0 %*% beta) - v * sum(tu * beta))
  residual <- zs -
    as.numeric(Z0 %*% bZ) -
    u * sum(v * bZ) -
    as.numeric(Ct %*% beta)
  result(residual, length(block) + factor$rank)
}

## residualStandardError by the sparse routine, which stores no zero and
## factors a crossproduct in place of the design: equal to lm.fit's on the
## dense indicator form except on nearly dependent columns, where it may drop
## a column lm keeps. 'x' is a predictor source or the sparse design built
## from one; 'rows' restricts the regression to some of its rows. NA where the
## design leaves no residual degrees of freedom.
sparseResidualStandardError <- function(
  y,
  x,
  weights,
  offset,
  rows = NULL,
  frequency = FALSE
) {
  if (!inherits(x, "dbartsSparseSigmaDesign")) {
    x <- sparseSigmaDesign(x)
  }
  front <- sparseSigmaFrontEnd(x, y, weights, offset, rows)
  if (frequency && !is.null(weights)) {
    front$count <- sum(front$w)
  }
  sparseSigmaRoutine(front)$sigma
}

## Starting sigma estimate: the residual standard error of the linear
## regression of the response on the predictors, factors as indicators, and on
## each forest's basis (sigmaBasisColumns), by the routine the rule names.
## NAs in the predictors are mean-imputed for this estimate only: complete
## cases can be scarce when missingness is scattered, and the estimate just
## anchors the residual variance prior. Where the design leaves no residual
## degrees of freedom there is no regression and the sd of the response less
## its offset stands in, weighted as the regression is except under counts
## that total at most one observation (floorSigmaEstimate); a condition of
## class dbartsSigmaFallback is signaled first, for a caller that records it.
## Not a message class: a handler that muffles messages would find no restart.
estimateSigmaFromLinearModel <- function(
  data,
  rule = "auto",
  design = startingSigmaDesign(
    dataPredictors(data),
    rule,
    sigmaBasisColumns(dataBases(data), dataBasisLevels(data)),
    data@sparse.from.indicators
  ),
  frequency = FALSE
) {
  residual <- residualOfRowsIn(
    if (!is.null(dataOffset(data))) {
      dataResponse(data) - dataOffset(data)
    } else {
      dataResponse(data)
    },
    dataWeights(data)
  )
  sigma <- if (inherits(design, "dbartsSparseSigmaDesign")) {
    sparseResidualStandardError(
      dataResponse(data),
      design,
      dataWeights(data),
      dataOffset(data),
      frequency = frequency
    )
  } else {
    residualStandardError(
      dataResponse(data),
      design,
      dataWeights(data),
      dataOffset(data),
      frequency
    )
  }
  weights <- residualOfRowsIn(dataWeights(data), dataWeights(data))
  if (!is.finite(sigma)) {
    signalCondition(
      sigmaFallbackCondition(isWeightedStandIn(weights, frequency), frequency)
    )
  }
  floorSigmaEstimate(sigma, residual, weights, frequency)
}

## The condition signaled where the sd of the response stands in for the
## starting sigma; 'weighted' says whether that sd read weights other than 1,
## and 'frequency' whether they were read as counts.
sigmaFallbackCondition <- function(weighted, frequency = FALSE) {
  structure(
    class = c("dbartsSigmaFallback", "condition"),
    list(
      message = paste0(
        "the starting sigma is ",
        standInWords(weighted, frequency)
      ),
      call = NULL,
      weighted = weighted
    )
  )
}

## What the stand-in for the starting sigma is called: the sd of the response,
## under 'frequency' each row counted once; and where weights other than 1 are
## read the sigma of the intercept-only weighted regression, the sd of a row of
## weight 1, or under 'frequency' the sd of the rows written out.
standInWords <- function(weighted, frequency = FALSE) {
  if (!weighted) {
    if (frequency) {
      "the sd of the response, each row counted once"
    } else {
      "the sd of the response"
    }
  } else if (frequency) {
    "the sd of the response with each row written out as often as its weight"
  } else {
    paste0(
      "the sd of a row of weight 1 (the intercept-only weighted regression's ",
      "sigma)"
    )
  }
}

## Whether the stand-in for the starting sigma reads its weights: some weight
## of a row in is other than 1 and, under 'frequency', the counts total more
## than one observation past the rounding of their sum; at most one leaves the
## rows written out no sd. 'weights' are those of the rows in.
isWeightedStandIn <- function(weights, frequency = FALSE) {
  !is.null(weights) &&
    !all(weights == 1) &&
    (!frequency ||
      exceedsCountRounding(sum(weights) - 1, sum(weights), length(weights)))
}

## The size, relative to the quantity it is read against, below which the
## starting sigma takes a value for rounding noise: 2^16 eps, thousands of
## times what an exact fit's residuals carry.
sigmaRoundingScale <- 2^16 * .Machine$double.eps

## Whether 'difference', a quantity less a count of observations, is positive
## past the rounding of the sum 'total' of 'n' counts it was taken from. A sum
## of counts that ought to be a whole number, as 20 counts of 0.05 to 1, is
## off by its terms' rounding, which would otherwise decide a side. Where R
## adds in plain double that rounding grows with the terms, up to about n eps
## times the total, so the tolerance is the larger of that and
## sigmaRoundingScale times the total.
exceedsCountRounding <- function(difference, total, n) {
  difference > max(sigmaRoundingScale, n * .Machine$double.eps) * total
}

## What a fit records where the sd of the response stood in for its starting
## sigma: TRUE, with the attribute "weighted" TRUE where that sd was weighted.
## 'condition' is the dbartsSigmaFallback condition signaled.
sigmaFallbackRecord <- function(condition) {
  if (isTRUE(condition$weighted)) structure(TRUE, weighted = TRUE) else TRUE
}

## The response less its offset over the rows of positive weight, which the
## regression behind the starting sigma reads; what stands in for it and its
## floor read the same rows. No weight, or none out: the vector itself.
residualOfRowsIn <- function(residual, weights) {
  if (is.null(weights) || all(!is.na(weights) & weights > 0)) {
    residual
  } else {
    residual[!is.na(weights) & weights > 0]
  }
}

## The dense design the starting sigma's linear fit reads: NAs mean-imputed.
sigmaDesignMatrix <- function(x) {
  x <- as.matrix(x)
  if (anyNA(x)) {
    for (j in seq_len(ncol(x))) {
      column <- x[, j]
      if (anyNA(column)) {
        column[is.na(column)] <- mean(column, na.rm = TRUE)
        x[, j] <- column
      }
    }
  }
  x
}

## A linear fit's residual standard error made a usable starting sigma. A
## design with no residual degrees of freedom leaves it non-finite, which is
## not an estimate at all: the residual sd of the intercept alone stands in,
## the sd of the response less its offset, weighted where 'weights' (those of
## the rows of 'residual', all positive) are given; sd() itself where every
## one is 1, so unit weights give the unweighted fit's starting sigma to the
## bit, and where counts total at most one observation, whose rows written
## out leave no sd (isWeightedStandIn). sd() of one row is NA, which the
## floor replaces. The floor reads the residual on the estimate's own scale:
## under precision weights each row's times the square root of its weight,
## the noise of a row of weight 1; counts leave that scale as it is.
floorSigmaEstimate <- function(
  sigma,
  residual,
  weights = NULL,
  frequency = FALSE
) {
  if (!is.finite(sigma)) {
    sigma <- if (!isWeightedStandIn(weights, frequency)) {
      sd(residual)
    } else {
      weightedSd(residual, weights, frequency)
    }
  }
  floorMarginalSigma(
    sigma,
    if (is.null(weights) || frequency) residual else sqrt(weights) * residual
  )
}

## The residual sd of the weighted regression of 'x' on an intercept: its
## weighted sum of squares about its weighted mean over the rows less one, the
## sigma of lm(x ~ 1, weights = weights), or under 'frequency' over the
## weights' sum less one, the sd of each value written out as many times as
## its weight counts. NA where that count is at most 1, as sd() of one value
## is; the stand-in passes counts that total more than 1 past rounding.
weightedSd <- function(x, weights, frequency = FALSE) {
  total <- sum(weights)
  rows <- if (frequency) total else length(x)
  if (!(rows > 1)) {
    return(NA_real_)
  }
  center <- sum(weights * x) / total
  sqrt(sum(weights * (x - center)^2) / (rows - 1))
}

## A response the fit reproduces exactly returns rounding noise instead of
## a meaningful sigma - down to landing at precisely 0 - and which exact
## value it lands on is a property of the host's BLAS kernel; the sampler
## refuses a non-positive sigma outright, so a host-dependent noise floor
## would make dbarts() itself succeed or fail by hardware. Floor the final
## estimate (raw fit or the marginal fallback) at sigmaRoundingScale times the
## largest 'residual', on the estimate's scale, so it is host-independent and
## does not depend on the units the response is written in, and binds only
## where the estimate is at the level of rounding noise: an exact fit's is a
## few tens of eps times the largest residual. An all-zero residual has no
## scale and takes sigmaRoundingScale itself. sd() of a length-1 residual is
## itself NA (undefined, not merely small); re-check finiteness rather than
## let that NA reach the comparison.
floorMarginalSigma <- function(sigma, residual) {
  scale <- max(abs(residual))
  sigmaFloor <- sigmaRoundingScale * if (scale > 0) scale else 1
  if (!is.finite(sigma) || sigma < sigmaFloor) sigmaFloor else sigma
}

## The refusal for test values at levels the training factor does not have:
## one wording for every route that codes a factor against the training
## levels, the first few levels named and the rest counted. 'declare' says
## whether a training factor that declares the level fits and then predicts at
## it, which holds where the factor is kept whole and not under indicators,
## where a level no training row takes has no column to carry it; 'unused'
## says so when one of the levels is declared by the training factor and no
## training row takes it. 'argument' is the user's name for the values, and
## 'training' whether they are a sampler's training rows, which cannot be
## dropped and have advice of their own.
unseenLevelsMessage <- function(
  name,
  unseen,
  argument,
  declare = TRUE,
  unused = FALSE,
  training = FALSE
) {
  unseen <- unique(unseen)
  several <- length(unseen) > 1L
  them <- if (several) "them" else "it"
  if (training && unused) {
    return(paste0(
      "column '",
      name,
      if (several) "' has labels " else "' has label ",
      quotedLevelList(unseen),
      ", which no training row has. Recode ",
      them,
      " to a level that one has, or create the sampler with ",
      "factors = \"categorical\", which takes every level the factor declares"
    ))
  }
  if (training) {
    return(samplerLabelsMessage(paste0("column '", name, "'"), unseen))
  }
  paste0(
    "factor '",
    name,
    "' in '",
    argument,
    "' has ",
    if (several) "levels" else "a level",
    " not present in the training data: ",
    quotedLevelList(unseen),
    ". Recode ",
    them,
    " to ",
    if (several) "training levels" else "a training level",
    if (declare) {
      paste0(
        ", drop the rows that take ",
        them,
        ", or refit with a training factor that declares ",
        them,
        ", factor(x, levels = c(levels(as.factor(x)), extra))"
      )
    } else {
      paste0(
        " or drop the rows that take ",
        them,
        if (unused) {
          paste0(
            " (a declared level that no training row takes has no indicator ",
            "column)"
          )
        }
      )
    }
  )
}

## Recode a sparseFactor test column over the training level table, keeping
## it sparse: the stored entries' labels and the implicit reference level
## are re-coded in training level order, so its codes agree with a dense
## factor of the same values. A level unseen in training has no code and
## errors, exactly as the dense factor path does; a missing value has none to
## look up, and a reference no row takes is not a level of the data.
remapSparseFactorToTrainingLevels <- function(
  column,
  trainingLevels,
  name,
  argument,
  training = FALSE
) {
  storedCodes <- match(column@levels[column@values], trainingLevels)
  referenceCode <- match(column@reference, trainingLevels)
  referenceTaken <- length(column@i) < column@length
  unseenStored <- is.na(storedCodes) & !is.na(column@values)
  unseenReference <- referenceTaken && is.na(referenceCode)
  if (any(unseenStored) || unseenReference) {
    stop(unseenLevelsMessage(
      name,
      c(
        column@levels[column@values][unseenStored],
        if (unseenReference) column@reference
      ),
      argument,
      training = training
    ))
  }
  reference <- column@reference
  keep <- rep.int(TRUE, length(column@i))
  if (is.na(referenceCode)) {
    # every row is stored, so the implicit level is free to be any; the
    # entries at the new one become implicit
    referenceCode <- 1L
    reference <- trainingLevels[1L]
    keep <- is.na(storedCodes) | storedCodes != referenceCode
  }
  # the stored entries stay non-reference (their labels differ from the
  # reference label), so the canonical structure carries over untouched
  newValidated(
    "sparseFactor",
    i = column@i[keep],
    values = as.integer(storedCodes[keep]),
    levels = trainingLevels,
    reference = reference,
    length = column@length
  )
}

## A POSIXlt column is a list of date-time fields, which neither route can
## read as one predictor; refused by name before model.frame or a model matrix
## builder sees it. 'names' limits the check to the columns a model uses.
refusePOSIXltColumns <- function(frame, names = NULL) {
  if (!is.list(frame)) {
    return(invisible(NULL))
  }
  columns <- if (is.null(names)) {
    names(frame)
  } else {
    names[names %in% names(frame)]
  }
  for (name in columns) {
    if (inherits(.subset2(frame, name), "POSIXlt")) {
      stop(
        "column '",
        name,
        "' is a POSIXlt date-time; convert it with as.POSIXct()"
      )
    }
  }
  invisible(NULL)
}

## The 1-based code of each element of a factor, a character vector or a
## sparseFactor on the level table 'table', matched by label. A factor's
## levels are matched, so its NA level meets the table's and a missing value
## stays missing; a character vector's missing value is a missing value,
## never the NA level, and a sparseFactor, which has no NA level, is read as
## its labels. A label the table lacks codes NA, which is.na(value) tells
## from a missing value.
codeLabelsOnTable <- function(value, table) {
  if (is.factor(value)) {
    return(match(levels(value), table)[as.integer(value)])
  }
  match(as.character(value), table, incomparables = NA)
}

## A frame's factor, character and sparseFactor columns on the training level
## tables of 'x.train', by label, so that codes agree across the two; a
## sparseFactor stays sparse. Refused by name, with 'argument' the frame's name:
## numbers for a factor, which would read as its codes, labels for a number,
## which would be coded by their own order, and a level that training lacks.
## Under indicators the tables are by term, and a declared level that no
## training row takes is refused too: it has no column, and would read as the
## all-zero pattern of another.
codeByLevels <- function(x, x.train, argument, training = FALSE) {
  tables <- attr(x.train, "factor.levels")
  tableNames <- colnames(x.train)
  indicators <- is.null(tables) && !is.null(attr(x.train, "term.labels"))
  drop <- NULL
  if (indicators) {
    tables <- attr(x.train, "indicator.levels")
    if (is.null(tables)) {
      return(x)
    }
    tableNames <- names(tables)
    drop <- attr(x.train, "drop")
  }
  # by place where the names are the fit's in the fit's places, or it has none:
  # an empty or missing name finds no column by itself
  inPlace <- is.null(tableNames) || identical(names(x), tableNames)
  given <- names(x)
  if (is.null(given)) {
    given <- as.character(seq_along(x))
  }
  for (i in seq_along(x)) {
    name <- given[i]
    j <- if (inPlace) i else match(name, tableNames)
    if (is.na(j)) {
      next
    }
    column <- .subset2(x, i)
    sparse <- inherits(column, "sparseFactor")
    isLabels <- is.factor(column) || is.character(column) || sparse
    table <- if (j <= length(tables)) tables[[j]]
    if (is.null(table)) {
      if (isLabels) {
        stop(labelsForNumberMessage(name, argument), call. = FALSE)
      }
      next
    }
    if (!isLabels) {
      stop(numbersForFactorMessage(name, argument), call. = FALSE)
    }
    if (sparse) {
      x[[i]] <- remapSparseFactorToTrainingLevels(
        column,
        table,
        name,
        argument,
        training
      )
      next
    }
    codes <- codeLabelsOnTable(column, table)
    # a value already missing is not unseen, and a missing value elsewhere in
    # the column must not let an unseen level through
    unseen <- is.na(codes) & !is.na(column)
    counts <- if (is.list(drop)) drop[[j]]
    if (is.numeric(counts) && length(counts) == length(table)) {
      unseen <- unseen | codes %in% which(counts == 0)
    }
    if (any(unseen)) {
      stop(
        unseenLevelsMessage(
          name,
          as.character(column)[unseen],
          argument,
          declare = !indicators,
          unused = any(!is.na(codes[unseen])),
          training = training
        ),
        call. = FALSE
      )
    }
    # built as it is, since factor() would drop a level that is NA
    x[[i]] <- structure(codes, levels = table, class = "factor")
  }
  x
}

## The refusals of a column of the wrong kind; 'argument' is the user's name for
## the data frame that holds it, NULL for values given by themselves.
numbersForFactorMessage <- function(name, argument = NULL) {
  paste0(
    "column '",
    name,
    "' is categorical; give its values ",
    if (!is.null(argument)) paste0("in '", argument, "' "),
    "as a factor or character vector of its labels, not numbers"
  )
}

labelsForNumberMessage <- function(name, argument = NULL) {
  paste0(
    "column '",
    name,
    "' is numeric and cannot take labels; give its values ",
    if (!is.null(argument)) paste0("in '", argument, "' "),
    "as numbers, not labels"
  )
}

## A design without a level table (a matrix built by hand) replays the
## training drop pattern positionally, and that pattern is sized by the table
## each training column carried - a factor's per-level instance counts, a
## matrix's per-column flags. A test column whose table is longer indexes off
## the end of it, so the disagreement is named here rather than left to the
## column count the replay happens to produce. The shorter direction indexes
## in bounds and is left to the column-count and name checks downstream.
refuseWiderTestColumns <- function(x.test, drop, argument) {
  for (j in seq_along(x.test)) {
    column <- x.test[[j]]
    trained <- length(drop[[j]])
    if (is.character(column)) {
      column <- as.factor(column)
    }
    if (is.factor(column)) {
      if (nlevels(column) > trained) {
        stop(
          "'",
          argument,
          "' factor '",
          names(x.test)[j],
          "' declares ",
          nlevels(column),
          " levels but the training design declared ",
          trained,
          "; give the test factor the training levels, factor(x, levels = ",
          "...), or fit with factors = \"categorical\""
        )
      }
    } else if (!is.null(dim(column)) && ncol(column) > trained) {
      stop(
        "'",
        argument,
        "' column '",
        names(x.test)[j],
        "' has ",
        ncol(column),
        " columns but the training design expanded ",
        trained
      )
    }
  }
  invisible(NULL)
}

## Re-code an assembled predictor container's factor columns against the
## training level tables, so a container built elsewhere - carrying whatever
## level order its own data implied - means by each code what the training
## design means. remapSparseFactorToTrainingLevels' treatment generalized from
## a loose sparseFactor to a container: a CSC-backed column re-codes in its own
## storage (recodeSparseColumn); a dense-backed column is a real
## factor in $dense and re-levels directly. Columns are matched to the training
## design the way validateXTest's reorder matches them: by name when both sides
## carry unique names, by position otherwise. A level the training data never
## saw has no code and errors, exactly as the dense factor path does.
alignContainerFactorLevels <- function(
  x.test,
  predictorNames,
  factorLevels,
  argument
) {
  containerLevels <- attr(x.test, "factor.levels")
  if (is.null(containerLevels)) {
    return(x.test)
  }
  containerNames <- x.test$columnNames
  positions <- if (
    !is.null(predictorNames) &&
      !is.null(containerNames) &&
      anyDuplicated(predictorNames) == 0L
  ) {
    match(predictorNames, containerNames)
  } else {
    seq_along(factorLevels)
  }

  for (j in seq_along(factorLevels)) {
    trainingLevels <- factorLevels[[j]]
    position <- positions[j]
    if (
      is.null(trainingLevels) ||
        is.na(position) ||
        position > length(x.test$map)
    ) {
      next
    }
    oldLevels <- containerLevels[[position]]
    if (is.null(oldLevels) || identical(oldLevels, trainingLevels)) {
      next
    }
    name <- if (!is.null(predictorNames)) predictorNames[j] else as.character(j)
    source <- x.test$map[position]
    if (source > 0L) {
      column <- x.test$dense[[source]]
      if (!is.factor(column)) {
        next
      }
      codes <- codeLabelsOnTable(column, trainingLevels)
      # as in codeByLevels
      unseen <- is.na(codes) & !is.na(column)
      if (any(unseen)) {
        stop(unseenLevelsMessage(name, as.character(column)[unseen], argument))
      }
      x.test$dense[[source]] <- structure(
        codes,
        levels = trainingLevels,
        class = "factor"
      )
    } else {
      recoded <- recodeSparseColumn(x.test, -source, oldLevels, trainingLevels)
      if (length(recoded$unknown) > 0L) {
        stop(unseenLevelsMessage(name, recoded$unknown, argument))
      }
      x.test <- recoded$x
    }
    containerLevels[[position]] <- trainingLevels
  }
  attr(x.test, "factor.levels") <- containerLevels
  x.test
}

## Refuse a sparse test column's declared reference level when the training
## column it maps to is not categorical (attr(x.train, "varTypes")): a
## container's as.matrix (mixedMatrix.R) takes that column's implicit rows to
## be the reference whenever it is non-NA, but the engine takes them to be the
## reference only for a store-CATEGORICAL column and 0 otherwise - two
## different densifications of the same container. Positions match the way
## validateXTest's later reorder does: by name when both sides carry unique names, by position
## otherwise. The reverse mismatch (no reference against a store-categorical
## column) is refused downstream, inside resolveCscCategoricalReferences.
refuseSparseTestReferenceAgainstTrainTypes <- function(
  x.test,
  predictorNames,
  varTypes
) {
  if (is.null(x.test$sparse) || ncol(x.test$sparse) == 0L) {
    return(invisible(NULL))
  }
  containerNames <- x.test$columnNames
  positions <- if (
    !is.null(predictorNames) &&
      !is.null(containerNames) &&
      anyDuplicated(predictorNames) == 0L
  ) {
    match(predictorNames, containerNames)
  } else {
    seq_along(varTypes)
  }

  for (j in seq_along(varTypes)) {
    if (isTRUE(varTypes[j] == CATEGORICAL_VARIABLE)) {
      next
    }
    position <- positions[j]
    if (is.na(position) || position > length(x.test$map)) {
      next
    }
    source <- x.test$map[position]
    if (source > 0L || is.na(x.test$sparseReference[-source])) {
      next
    }
    name <- if (!is.null(predictorNames)) predictorNames[j]
    stop(
      if (is.null(name)) paste("column", j) else paste0("'", name, "'"),
      " of the test rows is a sparseFactor, but the fit read it as ",
      if (isTRUE(varTypes[j] == ORDERED_FACTOR_VARIABLE)) {
        "an ordered factor"
      } else {
        "numbers"
      },
      "; give the test rows' as that too",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## use this to produce calls of the form
##  dbarts:::functionName
## so that we can evaluate non-exported functions in
## the user's environment
quoteInNamespace <- function(name, character.only = FALSE) {
  result <- quote(a + b)
  result[[1L]] <- as.symbol(":::")
  result[[2L]] <- as.symbol("dbarts")

  result[[3L]] <- if (character.only) name else match.call()[[2]]
  result
}

## Whether column j of a data object's x holds one value on the rows where
## 'rows' is TRUE, a missing value counting as a value.
isConstantPredictor <- function(x, j, rows) {
  if (is.matrix(x)) {
    return(length(unique(x[rows, j])) <= 1L)
  }
  # a sparse column holds an implicit value (a categorical column's reference
  # code, else zero) wherever it stores fewer entries than rows
  implicit <- 0
  sparseMatrix <- x
  if (inherits(x, "dbartsMixedMatrix")) {
    if (x$map[[j]] > 0L) {
      return(length(unique(x$dense[[x$map[[j]]]][rows])) <= 1L)
    }
    j <- -x$map[[j]]
    if (!is.na(x$sparseReference[[j]])) {
      implicit <- x$sparseReference[[j]]
    }
    sparseMatrix <- x$sparse
  }
  start <- sparseMatrix@p[[j]]
  entries <- seq_len(sparseMatrix@p[[j + 1L]] - start) + start
  entries <- entries[rows[sparseMatrix@i[entries] + 1L]]
  stored <- sparseValues(sparseMatrix)[entries]
  length(unique(c(stored, if (length(stored) < sum(rows)) implicit))) <= 1L
}

## The one-shot fitting functions refuse a fit in which every predictor holds
## one value on the rows in the likelihood, or on every row where fewer than two
## are in, and no forest has a basis: no split tells two of those rows apart, so
## the fit would be an intercept-only model. dbarts() and new() take such a
## sampler, for code that gives the column its values later.
refuseUnsplittableFit <- function(data) {
  if (!is.null(dataBases(data)) && !all(vapply(dataBases(data), is.null, NA))) {
    return(invisible())
  }
  x <- dataPredictors(data)
  p <- ncol(x)
  if (p < 1L) {
    return(invisible())
  }
  rows <- rowsInLikelihood(dataWeights(data), dataActive(data), nrow(x))
  if (sum(rows) < 2L) {
    rows[] <- TRUE
  }
  # one column that varies settles it, and a column's values are copied to look
  for (j in seq_len(p)) {
    if (!isConstantPredictor(x, j, rows)) return(invisible())
  }
  names <- colnames(x)
  if (is.null(names)) {
    names <- paste0("column ", seq_len(p))
  }
  stop(
    "every predictor holds one value on the rows ",
    if (all(rows)) "in the fit (" else "of positive weight (",
    paste0("'", names, "'", collapse = ", "),
    "), so no tree can split; add a predictor with more than one value, ",
    "drop the term, or use dbarts() to build a sampler whose predictor ",
    "gets its values later"
  )
}
