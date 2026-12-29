## A forest's basis written as code: the right-hand side of a model formula
## with no tilde, read as lm() reads one. '+' separates columns, I() holds
## arithmetic, a factor gives a column for each level, and scale() and poly()
## are rebuilt at new rows from the fitted rows. Both doors, a forest() term
## of a formula and a forest() in a 'forests' list, reduce a basis to the same
## code with an environment and build it with the same functions, so that one
## text is one model at either.

## A call at the top of a basis term that would later state a prior on the
## term is refused now, so that such a statement can be added without changing
## what any accepted call means.
BASIS_RESERVED_CALLS <- c(
  "normal",
  "fixed",
  "student",
  "cauchy",
  "linear",
  "cgm",
  "dart",
  "chisq",
  "chi",
  "invchi",
  "forest",
  "varianceForest"
)

## How many formulas deep a basis is read: a name may hold a formula whose
## code is a name that holds a formula.
BASIS_HELD_DEPTH <- 8L

## The operators whose operands are arithmetic and not terms of a model
## formula: a member of cbind() that is one of these calls is written inside
## I() when the refusal of cbind() says what to write.
BASIS_ARITHMETIC_CALLS <- c(
  "+",
  "-",
  "*",
  "/",
  "^",
  "%%",
  "%/%",
  "%*%",
  "%o%",
  "%in%",
  "<",
  ">",
  "<=",
  ">=",
  "==",
  "!=",
  "!",
  "&",
  "|",
  "&&",
  "||",
  ":",
  "("
)

## Checks the top of a basis against its grammar before anything is
## evaluated: '+' separates terms, parentheses group, ':' between terms is
## their product as in a model formula, 1 asks for a constant column and 0 or
## '- 1' for none. Every other operator a model formula gives a meaning of its
## own, or that a size per column could later be written with, is refused by
## name with the form to write; anything else at the top is a term, evaluated
## as written.
parseBasisGrammar <- function(expr) {
  isNumber <- function(e) is.numeric(e) && length(e) == 1L
  refuseOperator <- function(e, operator, means) {
    stop(
      "'basis' does not take '",
      operator,
      "' between its terms ('",
      shownCode(e),
      "'): in a model formula it ",
      means,
      "; write the arithmetic inside I(), as I(",
      shownCode(e),
      ")",
      call. = FALSE
    )
  }
  walk <- function(e, inProduct = FALSE) {
    if (isNumber(e)) {
      if (inProduct || (e != 0 && e != 1)) {
        stop(
          "'basis' has the number ",
          shownCode(e),
          " as a term; only 1, a constant column, and 0, none, are terms. ",
          "Write arithmetic on a column inside I()",
          call. = FALSE
        )
      }
      return(invisible(NULL))
    }
    if (is.name(e)) {
      if (identical(e, as.name("."))) {
        stop(
          "'basis' does not take '.': name the columns the forest is ",
          "multiplied by",
          call. = FALSE
        )
      }
      return(invisible(NULL))
    }
    if (!is.call(e)) {
      # a logical, a string, NULL or any other constant written as a term
      stop(
        "'basis' has the constant ",
        shownCode(e),
        " as a term; a term is a column, and only 1, a constant column, and ",
        "0, none, are written as numbers",
        call. = FALSE
      )
    }
    if (!is.name(e[[1L]])) {
      return(invisible(NULL))
    }
    operator <- as.character(e[[1L]])
    arity <- length(e) - 1L
    if (operator == "~") {
      stop("a 'basis' formula must be one-sided, as ~ dose", call. = FALSE)
    }
    if (operator %in% c("(", "+") && arity == 1L) {
      return(walk(e[[2L]], inProduct))
    }
    if (operator == "+" && arity == 2L) {
      walk(e[[2L]], inProduct)
      return(walk(e[[3L]], inProduct))
    }
    if (operator %in% c("/", "*") && arity == 2L) {
      scaled <- (operator == "*" && isNumber(e[[2L]])) || isNumber(e[[3L]])
      if (scaled) {
        stop(
          "'basis' term '",
          shownCode(e),
          "' ",
          if (operator == "/") "divides" else "multiplies",
          " a column by a number, which a model formula does not take; ",
          "write I(",
          shownCode(e),
          ") for the rescaled column",
          call. = FALSE
        )
      }
    }
    if (operator == "*" && arity == 2L) {
      stop(
        "'basis' does not take '*' between its terms ('",
        shownCode(e),
        "'): in a model formula it is both columns and their product. Write ",
        "I(",
        shownCode(e),
        ") for the product alone; a basis being one numeric column, give ",
        shownCode(e[[2L]]),
        ", ",
        shownCode(e[[3L]]),
        " and I(",
        shownCode(e),
        ") a forest each for all three",
        call. = FALSE
      )
    }
    if (operator == ":" && arity == 2L) {
      walk(e[[2L]], TRUE)
      return(walk(e[[3L]], TRUE))
    }
    if (operator == "-") {
      removed <- e[[arity + 1L]]
      if (isNumber(removed) && removed == 1 && !inProduct) {
        if (arity == 2L) {
          walk(e[[2L]], inProduct)
        }
        return(invisible(NULL))
      }
      refuseOperator(e, "-", "removes a term and subtracts nothing")
    }
    if (operator == "/") {
      refuseOperator(e, "/", "nests one term in another and divides nothing")
    }
    if (operator == "^") {
      refuseOperator(e, "^", "crosses terms and raises nothing to a power")
    }
    if (operator == "%in%") {
      stop(
        "'basis' does not take '%in%' ('",
        shownCode(e),
        "'): in a model formula it nests one term in another",
        call. = FALSE
      )
    }
    if (operator %in% c("|", "||")) {
      stop(
        "'basis' does not take '",
        operator,
        "' ('",
        shownCode(e),
        "')",
        call. = FALSE
      )
    }
    if (operator == "offset") {
      stop("'basis' does not take an offset() term", call. = FALSE)
    }
    if (operator == "cbind") {
      refuseBoundColumns(e)
    }
    if (operator %in% BASIS_RESERVED_CALLS) {
      stop(
        "'basis' term '",
        shownCode(e),
        "' calls ",
        operator,
        "(), which is not a column: a prior is not stated on a basis term. ",
        "Give the forest's size as 'sd' and its coefficient's prior as ",
        "'amplitude'",
        call. = FALSE
      )
    }
    invisible(NULL)
  }
  walk(expr)
}

## The refusal of cbind() at the top of a basis, with a form to write where
## its members are terms that name the same columns: each member as a term,
## arithmetic inside I(). A basis being one numeric column, several members
## are advised a forest each and a constant column beside one is left out.
## The form is given only when the grammar takes it.
refuseBoundColumns <- function(expr) {
  members <- as.list(expr)[-1L]
  asTerm <- function(member) {
    if (
      is.name(member) ||
        (is.numeric(member) && length(member) == 1L && member == 1)
    ) {
      return(shownCode(member))
    }
    if (!is.call(member)) {
      return(NA_character_)
    }
    arithmetic <- is.name(member[[1L]]) &&
      as.character(member[[1L]]) %in% BASIS_ARITHMETIC_CALLS
    if (arithmetic) paste0("I(", shownCode(member), ")") else shownCode(member)
  }
  written <- vapply(members, asTerm, "")
  # a model formula keeps one of two terms alike and puts its constant column
  # first, so neither has a '+' form with cbind()'s columns in cbind()'s order
  sameColumns <- length(written) > 0L &&
    !anyNA(written) &&
    anyDuplicated(written) == 0L &&
    all(which(written == "1") == 1L)
  rewrite <- if (sameColumns) {
    text <- paste(written, collapse = " + ")
    taken <- tryCatch(
      {
        parseBasisGrammar(str2lang(text))
        TRUE
      },
      error = function(e) FALSE
    )
    if (taken) written[written != "1"]
  }
  advice <- if (length(rewrite) == 1L && length(written) == 1L) {
    paste0("; write ", rewrite)
  } else if (length(rewrite) == 1L) {
    paste0(
      ", and in this version a basis is one numeric column; write the column ",
      "alone, as basis = ",
      rewrite
    )
  } else if (length(rewrite) > 1L) {
    # in words: the forest's predictors are not at hand where the grammar is
    # read, and a forest() written without them splits on every predictor
    columns <- paste(
      paste(rewrite[-length(rewrite)], collapse = ", "),
      "and",
      rewrite[length(rewrite)]
    )
    paste0(
      ", and in this version a basis is one numeric column; give each column, ",
      columns,
      ", a forest of its own, or give a factor whose indicator columns they ",
      "are"
    )
  }
  stop(
    "'basis' term '",
    shownCode(expr),
    "': the columns of a basis are separated by '+'",
    advice,
    call. = FALSE
  )
}

## A basis as code: the right-hand side `expr`, any tilde taken off, with the
## environment its names are looked up in after the data's columns, and its
## text, which is the forest's label when no other is given. A formula made
## elsewhere, an object with an environment of its own, brings that
## environment: its names are looked up where it was made. Nothing of the
## formula is changed, and nothing is assigned in its environment. The
## grammar is checked here, and a basis that could have no column or the
## constant column alone is refused here, nothing being evaluated for
## either. As it leaves here the code is read when the model is built;
## `atCall` marks code that captureForestBasis() bound to a call of forest()
## instead.
basisCode <- function(expr, env) {
  isFormula <- is.call(expr) && identical(expr[[1L]], as.name("~"))
  if (isFormula) {
    if (length(expr) != 2L) {
      stop("a 'basis' formula must be one-sided, as ~ dose", call. = FALSE)
    }
    # a tilde written in place is code like any other and has no environment
    if (!is.null(environment(expr))) {
      env <- environment(expr)
    }
    expr <- expr[[2L]]
  }
  label <- shownCode(expr)
  parseBasisGrammar(expr)
  read <- tryCatch(
    stats::terms(basisFormula(expr, env)),
    error = function(e) {
      stop("'basis' (", label, "): ", conditionMessage(e), call. = FALSE)
    }
  )
  if (length(attr(read, "term.labels")) == 0L) {
    if (attr(read, "intercept") != 0L) {
      stop(
        "'basis' (",
        label,
        ") is a constant column and nothing else, which multiplies the ",
        "forest by a constant: leave 'basis' out for the forest with no ",
        "multiplier",
        call. = FALSE
      )
    }
    stop(
      "'basis' (",
      label,
      ") names no column; leave 'basis' out for the forest with no ",
      "multiplier",
      call. = FALSE
    )
  }
  structure(
    list(expr = expr, env = env, label = label),
    class = "dbartsForestBasis"
  )
}

## The model formula a basis is: no intercept unless it writes one, and the
## basis as one operand, so that it is grouped as parentheses would group it.
basisFormula <- function(expr, env) {
  formula <- call("~", call("+", 0, expr))
  class(formula) <- "formula"
  environment(formula) <- env
  formula
}

## Whether `name` is a column of the data a fit was given, a data frame, a
## list or an environment; with no such data nothing is a column.
isDataColumn <- function(name, data) {
  if (is.environment(data)) {
    return(vapply(name, exists, NA, envir = data, inherits = FALSE))
  }
  if (is.list(data)) {
    return(name %in% names(data))
  }
  rep(FALSE, length(name))
}

## What a basis's code gives against `data` and then `env`: its model frame
## over every row, with R's own record of how each term is rebuilt at new
## rows, as list(frame = ); or, where the code holds a one-sided formula or
## NULL and not columns, list(held = ) of that. A name that is no column and
## holds a formula stands for the formula, and code that gives NULL states no
## basis; code that is one call is evaluated a second time, plainly and
## quietly, only when no frame could be built from it, to see whether it gives
## one of the two.
evaluateBasisCode <- function(expr, env, data = NULL) {
  heldBy <- function(value) {
    if (is.null(value) || inherits(value, "formula")) list(held = value)
  }
  if (is.name(expr) && !isDataColumn(as.character(expr), data)) {
    found <- tryCatch(eval(expr, env), error = function(e) e)
    if (!inherits(found, "error") && !is.null(held <- heldBy(found))) {
      return(held)
    }
  }
  frameCall <- quote(stats::model.frame(
    formula = NULL,
    na.action = stats::na.pass,
    drop.unused.levels = FALSE
  ))
  frameCall$formula <- basisFormula(expr, env)
  if (!is.null(data)) {
    frameCall$data <- data
  }
  frame <- tryCatch(eval(frameCall), error = function(e) e)
  if (!inherits(frame, "error")) {
    return(list(frame = frame))
  }
  isOneCall <- is.call(expr) &&
    !(is.name(expr[[1L]]) &&
      as.character(expr[[1L]]) %in% c("+", "-", ":", "("))
  if (isOneCall) {
    again <- tryCatch(
      suppressWarnings(
        if (is.null(data)) eval(expr, env) else eval(expr, data, env)
      ),
      error = function(e) e
    )
    if (!inherits(again, "error") && !is.null(held <- heldBy(again))) {
      return(held)
    }
  }
  stop(frame)
}

## The names a basis's code reads as variables. What stands to the right of
## '$' or '@' is a component's name and no variable, and a function written
## in place has variables of its own.
basisVariables <- function(expr) {
  if (is.name(expr)) {
    name <- as.character(expr)
    return(if (nzchar(name)) name else character())
  }
  if (!is.call(expr)) {
    return(character())
  }
  head <- expr[[1L]]
  parts <- as.list(expr)[-1L]
  if (is.name(head)) {
    operator <- as.character(head)
    if (operator %in% c("$", "@")) {
      parts <- parts[1L]
    } else if (operator %in% c("::", ":::", "function")) {
      parts <- list()
    }
  } else {
    parts <- c(list(head), parts)
  }
  unique(unlist(lapply(parts, basisVariables), use.names = FALSE))
}

## What a caller binds where a basis is written in a call of forest(): every
## name the code uses that is bound in the frames from the call's own up to
## the workspace or the package the call was made in, copied into `env`,
## which then stands for the place of the call, so that what the caller's
## variables hold later changes nothing, a number written beside a column, a
## function of the caller's and a loop's own variable included. Names found
## further out, a package's functions and attached data, are left to be
## looked up. `unbound` is the variables nothing binds at the call and
## `unboundFunctions` the functions, none of which is looked up later; a name
## whose value cannot be had there keeps the reason in `broken`. Nothing is
## signaled from here: what taking a value warns of is returned in
## `warnings`.
bindBasisAtCall <- function(expr, place) {
  top <- topenv(place)
  bound <- new.env(parent = top)
  broken <- list()
  frameOf <- function(name) {
    frame <- place
    repeat {
      if (exists(name, envir = frame, inherits = FALSE)) {
        return(frame)
      }
      if (identical(frame, top) || identical(frame, emptyenv())) {
        return(NULL)
      }
      frame <- parent.env(frame)
    }
  }
  used <- all.names(expr, unique = TRUE)
  warned <- list()
  for (name in used) {
    frame <- frameOf(name)
    if (
      is.null(frame) ||
        (identical(frame, top) && !identical(top, globalenv()))
    ) {
      next
    }
    # a name may be an argument not yet evaluated, which this evaluates
    value <- tryCatch(
      withCallingHandlers(
        list(get(name, envir = frame, inherits = FALSE)),
        warning = function(w) {
          warned[[length(warned) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(value, "error")) {
      broken[[name]] <- conditionMessage(value)
    } else {
      assign(name, value[[1L]], envir = bound)
    }
  }
  variables <- basisVariables(expr)
  functions <- setdiff(used, all.vars(expr))
  list(
    env = bound,
    unbound = variables[!vapply(variables, exists, NA, envir = place)],
    unboundFunctions = functions[
      !vapply(functions, exists, NA, envir = place, mode = "function")
    ],
    broken = broken,
    warnings = warned
  )
}

## forest()'s 'basis' as written, by the caller in a call of forest(). A
## value (a column, a factor, a matrix, NULL) is kept as it is, as is a basis
## that came through dots from a call that has returned (forwardedBasis).
## Code is kept unevaluated and is bound to the call (bindBasisAtCall) with
## the value it has there taken once (takeAtCall), what it warns of while it
## is bound kept with that value. Every form is bound so: code written in
## place, with a tilde or without, and a formula made elsewhere, handed over
## or held in a variable, whose names are those of the environment it was
## made in. A formula the code holds is itself bound now, `heldCode`, to as
## many levels as a fit reads (readForestBasis); the formula stays as the
## caller made it. A single string names its column, the string written in
## place and the string the code holds, which is bound now, `heldName`.
captureForestBasis <- function(expr, env, depth = 1L) {
  named <- singleBasisString(expr)
  if (!is.null(named)) {
    expr <- as.name(named)
  }
  if (!is.language(expr) || inherits(expr, "dbartsForwardedBasis")) {
    return(expr)
  }
  code <- basisCode(expr, env)
  place <- code$env
  binding <- bindBasisAtCall(code$expr, place)
  code <- takeAtCall(
    code,
    function() evaluateBasisCode(code$expr, binding$env),
    place
  )
  if (isTRUE(code$evaluated)) {
    code$warnings <- c(binding$warnings, code$warnings)
    held <- code$value$held
    if (inherits(held, "formula") && depth < BASIS_HELD_DEPTH) {
      heldEnv <- environment(held)
      code$heldCode <- captureForestBasis(
        held,
        if (is.null(heldEnv)) binding$env else heldEnv,
        depth + 1L
      )
    }
    named <- singleBasisString(code$value$frame)
    if (!is.null(named) && depth < BASIS_HELD_DEPTH) {
      code$heldName <- captureForestBasis(as.name(named), place, depth + 1L)
    }
  }
  code$atCall <- TRUE
  code$env <- binding$env
  code$unbound <- binding$unbound
  code$unboundFunctions <- binding$unboundFunctions
  code$broken <- binding$broken
  code
}

## The string a basis is where it is one string, which names a column, or
## the one-row model frame of one; NULL otherwise. A string vector of one
## value for each row is a basis of its levels.
singleBasisString <- function(value) {
  if (is.data.frame(value)) {
    if (length(value) != 1L || nrow(value) != 1L) {
      return(NULL)
    }
    value <- value[[1L]]
  }
  if (
    is.character(value) &&
      length(value) == 1L &&
      is.null(dim(value)) &&
      !is.na(value) &&
      nzchar(value)
  ) {
    value
  }
}

## A single string or number is no basis: a basis has a value for every
## observation. The string is the commonest slip of a caller who builds
## forests by program, so its text gives the form to write. `holder` is the
## code that holds the value, where it was not written in place.
refuseSingleBasisValue <- function(value, holder = NULL) {
  if (!is.atomic(value) || length(value) != 1L || !is.null(dim(value))) {
    return(invisible(NULL))
  }
  what <- if (is.null(holder)) {
    "is"
  } else {
    paste0("is '", holder, "', which holds")
  }
  if (is.character(value)) {
    stop(
      "'basis' ",
      what,
      " the string \"",
      value,
      "\": a basis is a column, not its name. Write basis = ",
      value,
      ", or from a program do.call(forest, list(basis = as.name(\"",
      value,
      "\"))), or hand over the column itself",
      call. = FALSE
    )
  }
  stop(
    "'basis' ",
    what,
    " the single value ",
    format(value),
    ": a basis has a value for every observation",
    call. = FALSE
  )
}

## A declared basis read for a fit of `numRows` observations, every row of
## the data the fit was given. NULL when the forest has none; list(value = )
## for a value handed over; and for code list(frame = , label = , data = ),
## its model frame over those rows, its text and the data it names columns of,
## or may read them from by a string, NULL where it does neither.
##
## The code of a term of the fit's formula, and of the formula given to
## $setForestBasis, is read against the data and then the formula's
## environment, when the model is built. Code given to a call of forest(), in
## place or as a formula made elsewhere, is read against the data when it
## names a column of it, a column hiding a variable of the caller's with its
## name, and then against what the call bound, nothing being looked up again;
## code that names no column is the value taken at the call, whose warnings
## are raised here, the value being used. `data` is NULL where the fit was
## given no data frame, list or environment. `held` names the columns of a
## data object's own rows that `data` holds, beside which the caller's
## variables are read over those rows too. `place` names, in a refusal, where
## a name that is no column was looked for.
readForestBasis <- function(
  basis,
  data,
  numRows,
  followString = TRUE,
  held = NULL,
  place = "where forest() was called"
) {
  if (is.null(basis)) {
    return(NULL)
  }
  if (inherits(basis, "dbartsForwardedBasis")) {
    named <- basisVariables(basis$expr)
    named <- named[isDataColumn(named, data)]
    if (length(named) > 0L) {
      stop(
        "'basis' (",
        basis$label,
        ") names the column '",
        named[1L],
        "' of 'data' and was passed on through '...' from a call that is no ",
        "longer running, so it cannot be read against the data; ",
        basis$handOver,
        call. = FALSE
      )
    }
    if (!isTRUE(basis$evaluated)) {
      stop("'basis' (", basis$label, "): ", basis$error, call. = FALSE)
    }
    for (kept in basis$warnings) {
      warning(kept)
    }
    basis <- basis$value
    if (is.null(basis)) {
      return(NULL)
    }
  }
  if (!inherits(basis, "dbartsForestBasis")) {
    refuseSingleBasisValue(basis)
    return(list(value = basis))
  }
  code <- basis
  refuse <- function(...) {
    stop("'basis' (", code$label, "): ", ..., call. = FALSE)
  }
  where <- paste0(if (is.null(data)) " " else " in 'data' or ", place)
  # code that had a value where forest() was called and fails against the
  # data's columns fails because a column hides a variable of the call
  hiding <- function(columns) {
    if (!isTRUE(code$atCall) || !isTRUE(code$evaluated)) {
      return(NULL)
    }
    hidden <- columns[vapply(
      columns,
      exists,
      NA,
      envir = code$env,
      inherits = FALSE
    )]
    if (length(hidden) == 0L) {
      return(NULL)
    }
    paste0(
      "; the column '",
      hidden[1L],
      "' of 'data' hides the variable '",
      hidden[1L],
      "' that forest() was called beside. To use the variable, hand its ",
      "value over, as do.call(forest, list(basis = <value>))"
    )
  }
  # R's own message for a name found nowhere says where it was looked for
  refuseEvaluation <- function(message, columns = character()) {
    for (name in basisVariables(code$expr)) {
      notFound <- gettextf("object '%s' not found", name, domain = "R")
      if (identical(message, notFound)) {
        refuse("object '", name, "' not found", where)
      }
    }
    refuse(sub("[[:space:]]+$", "", message), hiding(columns))
  }
  # a formula may be held by a name a formula holds
  read <- NULL
  for (depth in seq_len(BASIS_HELD_DEPTH)) {
    boundAtCall <- NULL
    variables <- basisVariables(code$expr)
    atColumns <- variables[isDataColumn(variables, data)]
    if (!isTRUE(code$atCall) || length(atColumns) > 0L) {
      # what nothing bound at the call is not looked up later than the call
      late <- setdiff(code$unbound, atColumns)
      late <- late[vapply(late, exists, NA, envir = code$env)]
      if (length(late) > 0L) {
        refuse("object '", late[1L], "' not found", where)
      }
      late <- code$unboundFunctions
      late <- late[vapply(
        late,
        exists,
        NA,
        envir = code$env,
        mode = "function"
      )]
      if (length(late) > 0L) {
        refuse("could not find function \"", late[1L], "\" ", place)
      }
      for (name in setdiff(names(code$broken), atColumns)) {
        refuse(code$broken[[name]])
      }
      read <- tryCatch(
        evaluateBasisCode(code$expr, code$env, data),
        error = function(e) refuseEvaluation(conditionMessage(e), atColumns)
      )
    } else if (isTRUE(code$evaluated)) {
      for (kept in code$warnings) {
        warning(kept)
      }
      read <- code$value
      # a formula the code held at the call was bound there
      boundAtCall <- code$heldCode
    } else {
      # an argument that could not be evaluated says why before the code that
      # used it does
      for (name in names(code$broken)) {
        refuse(code$broken[[name]])
      }
      refuseEvaluation(code$error)
    }
    if (!is.null(read$frame)) {
      break
    }
    if (is.null(read$held)) {
      return(NULL)
    }
    # one found only now, by code read against the data, is read as R reads
    # a formula
    code <- if (is.null(boundAtCall)) {
      basisCode(read$held, environment(read$held))
    } else {
      boundAtCall
    }
    read <- NULL
  }
  if (is.null(read)) {
    refuse("a formula holds a formula more deeply than is read")
  }
  frame <- read$frame
  named <- singleBasisString(frame)
  if (!is.null(named) && numRows != 1L && followString) {
    # a single string the code holds names its column, read as one written
    # in its place
    nameCode <- if (is.null(code$heldName)) {
      basisCode(as.name(named), code$env)
    } else {
      code$heldName
    }
    return(readForestBasis(
      nameCode,
      data,
      numRows,
      followString = FALSE,
      held = held,
      place = place
    ))
  }
  if (nrow(frame) != numRows) {
    if (
      length(frame) == 1L && nrow(frame) == 1L && is.null(hiding(atColumns))
    ) {
      refuseSingleBasisValue(frame[[1L]], code$label)
    }
    if (length(held) > 0L) {
      stop(
        "'basis' (",
        code$label,
        ") has ",
        nrow(frame),
        " rows where these data hold ",
        numRows,
        ": '",
        held[[1L]],
        "' is read from the ",
        numRows,
        " rows they hold, and a variable of the caller's beside it is read ",
        "over those rows too",
        call. = FALSE
      )
    }
    stop(
      "'basis' (",
      code$label,
      ") must have the same length as the data: it has ",
      nrow(frame),
      " rows and the data ",
      numRows,
      "; a basis covers every row of the data and is cut by 'subset' and ",
      "the na.action with it",
      hiding(atColumns),
      call. = FALSE
    )
  }
  # code read against the data can have a column by a string, get("x")
  byWays <- !isTRUE(code$atCall) && readsByWays(code$expr, code$env)
  list(
    frame = frame,
    label = code$label,
    data = if (length(atColumns) > 0L || byWays) data
  )
}

## The column names of a basis handed over as a value: kept when every column
## has one and they differ; none when any column lacks one, the columns then
## being known by position; two alike refused.
valueBasisNames <- function(names) {
  if (is.null(names) || anyNA(names) || !all(nzchar(names))) {
    return(NULL)
  }
  refuseSharedBasisNames(names)
  names
}

## The columns of a basis are told apart by name, so no two share one.
refuseSharedBasisNames <- function(names, label = NULL) {
  if (anyDuplicated(names) > 0L) {
    stop(
      "'basis' ",
      if (!is.null(label)) paste0("(", label, ") "),
      "has two columns named \"",
      names[duplicated(names)][[1L]],
      "\"; the columns of a basis are told apart by name",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## A block's columns named by the rule for a value handed to a forest().
nameValueBasis <- function(block) {
  given <- valueBasisNames(colnames(block))
  dimnames(block) <- if (is.null(given)) NULL else list(NULL, given)
  block
}

## What a basis is, by the class of what was handed over and by nothing of
## its content: the one place the class of a basis is looked at, for every
## door. `kind` is "levels" for a factor, ordered or not, a character vector
## or a logical vector, with `factor` the value as a factor, its levels the
## factor's own in their order, a character vector's sorted values, or FALSE
## then TRUE; "numeric" for numbers, a vector or a matrix, whatever their
## values; and NA for anything else, a factor with dimensions among it: a
## vector is levels, a matrix is numbers or nothing. `what` names the class in
## words. Nothing is refused here: each caller words its own refusal from the
## answer.
basisClass <- function(value) {
  answer <- function(kind, what, factor = NULL) {
    list(kind = kind, what = what, factor = factor)
  }
  # a one-dimensional array is its vector, as in a model frame
  shape <- if (length(dim(value)) < 2L) "vector" else "matrix"
  kind <- if (shape == "vector") "levels" else NA_character_
  if (is.factor(value)) {
    if (is.na(kind)) {
      answer(kind, "a factor matrix")
    } else {
      answer(kind, "a factor", value)
    }
  } else if (is.character(value)) {
    answer(kind, paste("a character", shape), if (!is.na(kind)) factor(value))
  } else if (is.logical(value)) {
    asFactor <- if (!is.na(kind)) factor(value, levels = c(FALSE, TRUE))
    answer(kind, paste("a logical", shape), asFactor)
  } else if (is.list(value)) {
    answer(
      NA_character_,
      if (is.data.frame(value)) "a data frame" else "a list"
    )
  } else if (is.numeric(value)) {
    answer("numeric", "numbers")
  } else {
    named <- class(value)[1L]
    article <- if (grepl("^[aeiouAEIOU]", named)) "an " else "a "
    answer(NA_character_, paste0(article, named))
  }
}

## How a refusal of forest `index`'s basis names the forest: by its list name,
## else by the basis text it is labeled with, else by position.
basisForestLabel <- function(labels, index, text) {
  name <- if (length(labels) >= index) labels[[index]] else ""
  if (is.na(name) || !nzchar(name)) {
    name <- if (is.null(text) || is.na(text)) "" else text
  }
  forestKnobLabel(replace(rep("", index), index, name), index)
}

## A forest as a message names it: by its label, and by position where the
## label is not its own.
forestName <- function(index, labels = NULL) {
  forestKnobLabel(labels, index)
}

## The refusal of a value of a class a basis does not take (basisClass), at
## the doors that take a value, in `argument`, the caller's word for it.
## `columns` is how many columns the value has, a matrix's advice naming its
## column where it has one and one of them otherwise.
refuseBasisClass <- function(read, argument, forest, columns = 1L) {
  column <- if (columns == 1L) "its column" else "one of its columns"
  advice <- switch(
    read$what,
    "a logical matrix" = paste0(
      ". Give ",
      column,
      " as a logical vector for two levels, or as numbers for one coefficient"
    ),
    "a character matrix" = paste0(". Give ", column, " as a character vector"),
    "a factor matrix" = paste0(". Give ", column, " as a factor"),
    "a data frame" = ,
    "a list" = ". Give one of its columns"
  )
  stop(
    sprintf("'%s' gives %s %s", argument, forest, read$what),
    "; a basis is a factor, a character vector, a logical vector, or numbers",
    advice,
    call. = FALSE
  )
}

## The levels of a factor handed over as a basis that have a row, in the
## factor's order; a row at an NA level is refused, a level of a basis being
## matched by its name. `subject` opens the refusal.
keptBasisLevels <- function(asFactor, subject) {
  kept <- tabulate(as.integer(asFactor), nlevels(asFactor)) > 0L
  if (anyNA(levels(asFactor)[kept])) {
    stop(
      subject,
      " a factor with NA as a level, and a level of a basis has a name: ",
      "give that level one",
      call. = FALSE
    )
  }
  levels(asFactor)[kept]
}

## A logical basis with one value on the rows a fit keeps is refused in
## these words; `subject` opens them and `levels` is the levels kept.
refuseConstantLogical <- function(read, levels, subject) {
  if (length(levels) < 2L && read$what == "a logical vector") {
    stop(
      subject,
      " is ",
      levels,
      " on every row the fit keeps, so its other level has no ",
      "observations and the forest would be multiplied by a constant",
      call. = FALSE
    )
  }
}

## A forest() call as a message writes it: the forest's predictors as the
## caller wrote them, NULL for none, and its basis as code.
forestCallText <- function(predictors, basis) {
  paste0(
    "forest(",
    if (!is.null(predictors)) paste0(predictors, ", "),
    "basis = ",
    basis,
    ")"
  )
}

## The refusal of a numeric column constant over the rows in the likelihood, at
## creation, sd stated or not: a forest multiplied by a constant is the forest
## with no basis, and that is how it is written. A basis of levels with one of
## them in the likelihood is refused in its own words. The rows, the fallback to every
## row and what counts as constant are basisColumnScale's. Not at a later swap,
## which is taken, nor at a re-creation, which reads the column a swap left.
refuseConstantBasis <- function(data, allRows, specs, labels) {
  rowsIn <- rowsInLikelihood(
    dataWeights(data),
    dataActive(data),
    length(dataResponse(data))
  )
  fellBack <- allRows || sum(rowsIn) < 2L
  if (fellBack) {
    rowsIn[] <- TRUE
  }
  levels <- dataBasisLevels(data)
  bases <- dataBases(data)
  for (index in seq_along(bases)) {
    basis <- bases[[index]]
    if (is.null(basis)) {
      next
    }
    if (!is.null(levels[[index]])) {
      # a level with no row in the likelihood leaves its coefficient at its
      # prior, which is not the forest with no basis, so no spelling is offered
      present <- colSums(basis[rowsIn, , drop = FALSE] != 0) > 0
      if (sum(present) == 1L) {
        stop(
          forestName(index, labels),
          "'s basis is ",
          encodeString(levels[[index]][present], quote = "\""),
          " on every row in the likelihood, so its other level has no ",
          "observations there and the forest would be multiplied by a constant",
          call. = FALSE
        )
      }
      next
    }
    if (NCOL(basis) != 1L) {
      next
    }
    values <- as.vector(basis)[rowsIn]
    # a column 0 on those rows leaves the forest out of the likelihood, which
    # no basis-free spelling restates
    if (length(values) > 0L && all(values == 0)) {
      stop(
        forestName(index, labels),
        "'s basis is 0 on every row",
        if (!fellBack) " in the likelihood",
        ", so it contributes nothing to a forest; drop the forest",
        call. = FALSE
      )
    }
    spread <- max(abs(values))
    detail <- if (length(values) < 2L || all(values == values[1L])) {
      paste0(
        "constant (",
        format(values[1L], digits = 15L),
        if (fellBack) {
          " on every row, read because too few are in the likelihood)"
        } else {
          " on every row in the likelihood)"
        }
      )
    } else if (!(stats::sd(values) > 2^-26 * spread)) {
      paste0(
        "constant to rounding (its standard deviation is ",
        format(stats::sd(values) / spread, digits = 2L),
        " of its largest value)"
      )
    }
    if (is.null(detail)) {
      next
    }
    # a stated sd is per unit of the column, so with no column it is the
    # column's size times it; amplitude is written as it was
    stated <- specs[[index]]$sd
    amplitude <- specs[[index]]$amplitude
    # a formula's forest() has its predictors as design columns by now, whose
    # names it takes as written
    vars <- specs[[index]]$vars
    written <- if (
      is.numeric(vars) && !is.null(colnames(dataPredictors(data)))
    ) {
      paste(designColumnNames(data)[vars], collapse = " + ")
    } else {
      writtenPredictors(vars)
    }
    stop(
      forestName(index, labels),
      "'s basis is ",
      detail,
      ": a forest multiplied by a constant is a forest with no basis. Write ",
      "it with none, as forest(",
      paste(
        c(
          written,
          if (!is.null(stated)) {
            paste0("sd = ", format(abs(values[1L]) * stated, digits = 15L))
          },
          if (identical(amplitude, "fixed")) {
            "amplitude = fixed()"
          } else if (is(amplitude, "dbartsNormalPrior")) {
            "amplitude = normal()"
          } else if (is(amplitude, "dbartsStudentPrior")) {
            paste0(
              "amplitude = student(",
              if (amplitude@df != 1) format(amplitude@df, digits = 15L),
              ")"
            )
          }
        ),
        collapse = ", "
      ),
      ")",
      if (!is.null(stated) && is.null(amplitude)) {
        paste0(
          "; for a drawn coefficient, forest(",
          paste(
            c(
              written,
              paste0("sd = ", format(abs(values[1L]) * stated, digits = 15L)),
              "amplitude = normal()"
            ),
            collapse = ", "
          ),
          ")"
        )
      },
      call. = FALSE
    )
  }
  invisible(NULL)
}

## A forest's predictors as its caller wrote them, for a message, or NULL
## where it names none.
writtenPredictors <- function(vars) {
  if (inherits(vars, "dbartsForestTerms")) {
    return(shownCode(vars$expr))
  }
  if (!is.null(vars)) shownCode(vars)
}

## The refusal of a basis of a size this version does not take, as text, or
## NULL for one it takes: one numeric column, or a factor, a character or a
## logical vector of two levels. `block` is the forest's block as built on
## the rows the fit keeps, so that a level the rows empty is gone first, and
## `levels` its levels, NULL for numbers; `forest` names the forest
## (forestName). `code` is, for a basis written as code, its text, R's terms
## of it and the forest's predictors as written, and the advice is then that
## code; for a value it is NULL and the advice is in words, the caller having
## written no code to show. The form '1 +' is told by the terms and never by
## a column of ones.
basisSizeFault <- function(block, levels, forest, code = NULL) {
  if (!is.null(levels)) {
    if (length(levels) <= 2L) {
      return(NULL)
    }
    advice <- if (is.null(code)) {
      "its basis a logical vector that is TRUE on that level's rows"
    } else {
      # the factor as its one term reads, '0 +' or '- 1' beside it dropped
      termLabels <- attr(code$terms, "term.labels")
      factorText <- if (length(termLabels) == 1L) termLabels else code$text
      each <- vapply(
        levels[-1L],
        function(level) {
          forestCallText(
            code$predictors,
            paste(factorText, "==", deparse(level))
          )
        },
        ""
      )
      paste("as", paste(each, collapse = " + "))
    }
    return(paste0(
      forest,
      " has a basis of ",
      length(levels),
      " levels (",
      quotedLevelList(levels, comma = TRUE),
      "); in this version a factor, a character or a logical basis has two ",
      "levels. Give each level but the first a forest of its own, ",
      advice
    ))
  }
  width <- NCOL(block)
  if (width <= 1L) {
    return(NULL)
  }
  names <- colnames(block)
  if (anyNA(names) || !all(nzchar(names))) {
    names <- NULL
  }
  has <- paste0(
    forest,
    " has a basis of ",
    width,
    " numeric columns",
    if (!is.null(names)) paste0(" (", toString(sQuote(names, FALSE)), ")")
  )
  terms <- if (!is.null(code)) code$terms
  termLabels <- attr(terms, "term.labels")
  intercept <- !is.null(terms) && attr(terms, "intercept") == 1L
  # each term is one column where the columns are as many as the terms
  oneColumnTerms <- !is.null(terms) &&
    width == length(termLabels) + intercept
  if (intercept) {
    return(paste0(
      has,
      ": '1 +' in a basis adds a constant column, and in this version a ",
      "basis is one numeric column. ",
      if (oneColumnTerms && length(termLabels) == 1L) {
        paste0("Write the column alone, as basis = ", termLabels)
      } else {
        "Write each other column alone, in a forest of its own"
      }
    ))
  }
  paste0(
    has,
    "; in this version a basis is one numeric column, or a factor, a ",
    "character or a logical vector of two levels. ",
    if (oneColumnTerms) {
      paste0(
        "Give each column a forest of its own, as ",
        paste(
          vapply(termLabels, forestCallText, "", predictors = code$predictors),
          collapse = " + "
        )
      )
    } else {
      paste0(
        "If the columns are a factor's indicators, give the factor itself; ",
        "otherwise give each column a forest of its own"
      )
    }
  )
}

## basisSizeFault's refusal, raised.
refuseBasisSize <- function(block, levels, forest, code = NULL) {
  fault <- basisSizeFault(block, levels, forest, code)
  if (!is.null(fault)) {
    stop(fault, call. = FALSE)
  }
  invisible(NULL)
}

## Every forest's basis finished on the rows the fit keeps: `bases` holds
## each as it was handed over, cut to those rows, and NULL where a forest has
## none. This is the one place those rows are judged, at a creation only, so
## that what 'subset' or the na.action dropped decides nothing: a missing
## value on a kept row is refused, and a kept row at a factor's NA level; a
## level no kept row has gives no column, and fewer than two left are
## refused; a numeric column that is zero on every kept row is refused; and
## then a value of a size this version does not take (refuseBasisSize).
## Returns the blocks the engine takes, `bases`, and the levels of their
## columns, `levels`, NULL for numbers. Never called where a sampler is made
## again from its own data: a swap may leave a level or a column with no row.
finishBasisRows <- function(bases, argument, labels = NULL) {
  levels <- if (!is.null(bases)) vector("list", length(bases))
  for (index in seq_along(bases)) {
    value <- bases[[index]]
    read <- basisClass(value)
    if (!is.null(read$factor)) {
      if (anyNA(value)) {
        stop("a '", argument, "' cannot be NA")
      }
      gives <- sprintf("'%s' gives %s", argument, forestName(index, labels))
      kept <- keptBasisLevels(read$factor, gives)
      refuseConstantLogical(read, kept, paste0("'", argument, "'"))
      value <- factor(as.character(read$factor), levels = kept)
      levels[index] <- list(kept)
    }
    bases[index] <- list(expandForestBasis(value, argument = argument))
    refuseBasisSize(
      bases[[index]],
      levels[[index]],
      forestName(index, labels)
    )
  }
  list(bases = bases, levels = levels)
}

## What a forest multiplies: "none", "levels" or "numeric". The one reader of
## a forest's kind after creation: for a forest of a data object from its
## block and the levels recorded for it (dataBasisLevels), and for an entry
## of a fit's 'bases', which is the factor itself for a forest of levels.
forestBasisKind <- function(basis, levels = NULL) {
  if (is.null(basis)) {
    "none"
  } else if (!is.null(levels) || is.factor(basis)) {
    "levels"
  } else {
    "numeric"
  }
}

## What a fit stores as each forest's basis, from its data object: for a
## forest of levels the factor, one value for each row the fit kept and its
## levels those recorded at creation, which is what predict(bases = ) takes
## for that forest; the block for a forest of numbers; NULL for one with none.
## 'bases' are the blocks, those at the training rows or at others.
storedForestBases <- function(data, bases = dataBases(data)) {
  levels <- dataBasisLevels(data)
  lapply(seq_along(bases), function(index) {
    block <- bases[[index]]
    recorded <- if (index <= length(levels)) levels[[index]]
    if (forestBasisKind(block, recorded) != "levels") {
      return(block)
    }
    factor(recorded[drop(block %*% seq_len(ncol(block)))], levels = recorded)
  })
}

## The block of an entry of a fit's 'bases': a forest of levels' factor
## expanded on its own levels, anything else as it is stored.
storedBasisBlock <- function(entry) {
  if (forestBasisKind(entry) == "levels") {
    entry <- expandForestBasis(entry, atPrediction = TRUE)
  }
  entry
}

## A basis given to a forest after its creation, at $setForestBasis and at
## predict(bases = ), as the block the engine takes: `kind` is what the
## forest was created multiplying (forestBasisKind) and `levels` its recorded
## levels. A forest takes the kind it was created with and no other. A forest
## of levels is matched to its levels by name, by the values the rows carry:
## a level the value declares and no row has is passed by, a level of the
## forest that no row has is a column of zeros, and a row at a level the
## forest lacks, or at an NA level, is refused, so the columns are creation's
## in creation's order whatever the value's own. A forest of numbers takes
## one numeric column, a column of zeros among it, and refuses several.
conformBasis <- function(value, kind, levels, argument, forest) {
  refuse <- function(...) stop(..., call. = FALSE)
  # a text is worded where its refusal is raised and not before: a swap that
  # is taken, made every sweep by the code that runs the BART sampler inside
  # a larger sampler, words none
  delayedAssign("gives", sprintf("'%s' gives %s", argument, forest))
  read <- basisClass(value)
  if (kind == "none") {
    refuse(
      gives,
      " a basis, and ",
      forest,
      " was created without one: what a forest multiplies is fixed at ",
      "creation. Create the model again, with the basis, to give it one"
    )
  }
  if (is.na(read$kind)) {
    refuseBasisClass(read, argument, forest, NCOL(value))
  }
  if (kind != read$kind) {
    multiplies <- sprintf(
      "%s multiplies %s, and '%s' gives it %s. ",
      forest,
      if (kind == "numeric") {
        "numbers"
      } else {
        paste0(
          "a factor with the levels ",
          quotedLevelList(levels, comma = TRUE)
        )
      },
      argument,
      read$what
    )
    refuse(
      multiplies,
      if (kind == "levels") {
        "Give a factor, a character vector or a logical vector with those levels; if the numbers are a factor's indicator columns, give the factor itself. To multiply numbers, create the model again with them"
      } else if (read$what == "a logical vector") {
        "Give numbers: as.numeric() of a logical vector is its 0/1 column. To multiply two levels, create the model again with the vector"
      } else {
        "Give the column the forest was created with, at these rows; to multiply a factor's levels, create the model again with the factor"
      }
    )
  }
  if (kind == "levels" && !anyNA(value)) {
    given <- keptBasisLevels(read$factor, gives)
    if (any(given %not_in% levels)) {
      refuse(
        gives,
        " the level '",
        given[given %not_in% levels][1L],
        "', which it does not have: its levels are ",
        quotedLevelList(levels, comma = TRUE),
        ", fixed at creation. Give every row one of them"
      )
    }
    # each row's code carried to the forest's level of the same name; every
    # level with a row is one of the forest's, so no code is lost
    codes <- match(levels(read$factor), levels)[as.integer(read$factor)]
    block <- matrix(0, length(codes), length(levels))
    block[cbind(seq_along(codes), codes)] <- 1
    return(block)
  }
  if (kind == "numeric" && NCOL(value) > 1L) {
    refuse(
      forest,
      " multiplies one numeric column, and '",
      argument,
      "' gives it ",
      NCOL(value),
      "; in this version a basis is one numeric column. Give the one column"
    )
  }
  expandForestBasis(value, atPrediction = TRUE, argument = argument)
}

## The columns of a basis from the model frame of its code, on the rows the
## frame holds. A basis is one factor, a character vector or a logical
## vector, by class (basisClass), with a column for each level that has a
## row, built by expandForestBasis and by no contrast; or numeric terms, with
## the columns model.matrix() gives them. The columns are named as model.matrix() names
## them. With `atPrediction` the rows are new rows of a fit whose basis had
## the levels `levels`, NULL for a numeric one: the same columns are built, a
## level the new rows lack included, and a level the fit did not have and a
## basis of the other kind are refused. Returns list(basis = , levels = ).
basisColumns <- function(
  terms,
  frame,
  label,
  levels = NULL,
  atPrediction = FALSE,
  allowEmptyColumns = FALSE
) {
  if (any(vapply(frame, anyNA, NA))) {
    stop("a 'basis' cannot be NA")
  }
  termLabels <- attr(terms, "term.labels")
  reads <- lapply(frame, basisClass)
  isLevels <- !vapply(reads, function(read) is.null(read$factor), NA)
  if (any(isLevels)) {
    if (
      length(frame) != 1L ||
        length(termLabels) != 1L ||
        attr(terms, "intercept") != 0L
    ) {
      stop(
        "'basis' (",
        label,
        ") mixes a factor with other terms: a basis is one factor, a ",
        "character or a logical vector of two levels, with one coefficient ",
        "per level, or one numeric column. Give each other term a forest() ",
        "of its own, and the factor one too, or one for each level but the ",
        "first where it has more than two",
        call. = FALSE
      )
    }
    value <- reads[[1L]]$factor
    if (atPrediction && is.null(levels)) {
      stop(
        "'basis' (",
        label,
        ") is a factor, a character or a logical vector at the new rows and ",
        "was numeric at the fit",
        call. = FALSE
      )
    }
    if (!atPrediction) {
      # a level the kept rows leave empty is no column, whatever emptied it
      written <- paste0("'basis' (", label, ")")
      levels <- keptBasisLevels(value, paste(written, "is"))
      refuseConstantLogical(reads[[1L]], levels, written)
    }
    leveled <- factor(as.character(value), levels = levels)
    if (anyNA(leveled)) {
      stop(
        "'basis' (",
        label,
        ") has the level '",
        as.character(value)[is.na(leveled)][1L],
        "' at a new row, which no row of the fit had",
        call. = FALSE
      )
    }
    basis <- expandForestBasis(leveled, atPrediction = atPrediction)
    colnames(basis) <- paste0(termLabels, levels)
    return(list(basis = basis, levels = levels))
  }
  if (atPrediction && !is.null(levels)) {
    stop(
      "'basis' (",
      label,
      ") is numeric at the new rows and had levels at the fit",
      call. = FALSE
    )
  }
  for (index in seq_along(frame)) {
    read <- reads[[index]]
    if (is.na(read$kind)) {
      # a matrix of one column has a vector to write in its place
      oneColumn <- grepl("matrix$", read$what) && NCOL(frame[[index]]) == 1L
      stop(
        "'basis' (",
        label,
        ") has a term that is ",
        read$what,
        ": a basis is a factor, a character or logical vector, or numeric",
        if (oneColumn) "; write its column as a vector, as ",
        if (oneColumn) paste0(names(frame)[index], "[, 1]"),
        call. = FALSE
      )
    }
  }
  # a term of no columns makes model.matrix warn; the basis's own refusal of
  # a basis with no column is the message
  design <- withCallingHandlers(
    stats::model.matrix(terms, frame),
    warning = function(w) {
      if (grepl("^problem with term .* in model.matrix", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  given <- colnames(design)
  refuseSharedBasisNames(given, label)
  basis <- matrix(as.double(design), nrow(design), ncol(design))
  basis <- expandForestBasis(
    basis,
    atPrediction = atPrediction,
    allowEmptyLevels = atPrediction || allowEmptyColumns
  )
  colnames(basis) <- given
  list(basis = basis, levels = NULL)
}

## A model frame's rows `rows`, with the terms it was built from.
cutBasisFrame <- function(frame, rows) {
  cut <- frame[rows, , drop = FALSE]
  attr(cut, "terms") <- attr(frame, "terms")
  cut
}

## A basis written as code, built on the rows a fit keeps: `read` is its
## reading over every row of the data (readForestBasis) and `rows` the rows
## 'subset' and the na.action leave, NULL for all. Whether a column is a
## factor's, which levels have a row and whether a value is missing are all
## decided on the rows kept, at either door, while what scale() and poly()
## compute comes from every row, as in lm(). Returns list(basis = ,
## record = ) (basisRecord).
buildCodeBasis <- function(read, rows = NULL, allowEmptyColumns = FALSE) {
  frame <- read$frame
  built <- basisColumns(
    attr(frame, "terms"),
    if (is.null(rows)) frame else cutBasisFrame(frame, rows),
    read$label,
    allowEmptyColumns = allowEmptyColumns
  )
  list(basis = built$basis, record = basisRecord(read, built$levels))
}

## What builds the columns of a basis written as code at new rows, `read` its
## reading (readForestBasis): R's terms with their environment, the `levels` it
## has columns for, NULL for a numeric one, the basis's text, the `values` the
## fit read of what else it names, constants, tables and functions of the
## user's, and, where it reads variables outside the data, their values at the
## training rows.
basisRecord <- function(read, levels) {
  terms <- attr(read$frame, "terms")
  # code that names no column was evaluated once, where it was written, and is
  # not again before its record is asked what other rows need (basisTerms). That
  # is told by the variables as they were, a table as long as the data among them
  if (is.null(read$data)) {
    terms <- withScaleByName(terms)
    place <- environment(terms)
    code <- attr(terms, "variables")
    # none where the code names no variable
    named <- as.character(columnsRead(terms))
    if (readsByString(code)) {
      named <- union(named, namesByString(code, list(), place))
    }
    named <- named[vapply(named, exists, NA, envir = place)]
    values <- mget(named, envir = place, inherits = TRUE)
    perRow <- vapply(values, function(x) NROW(x) == nrow(read$frame), NA)
    exprs <- as.list(attr(terms, "predvars"))[-1L]
    names(exprs) <- names(read$frame)
    byRow <- lapply(exprs, function(expr) {
      storeExpression(expr, NULL, place, keepsFunctions = TRUE)$byRow
    })
    refuseRowsTogether(exprs, byRow, place, read$frame)
    environment(terms) <- list2env(values[perRow], parent = place)
    stored <- structure(terms, training = values[perRow])
    own <- functionsOfUser(code, place)
    values <- c(values[!perRow], own[!names(own) %in% named])
  } else {
    stored <- storeTerms(
      terms,
      read$data,
      keepsEnvironment = TRUE,
      frame = read$frame,
      total = nrow(read$frame)
    )
    values <- attr(stored, "needs")$values
    attr(stored, "needs")$values <- list()
  }
  training <- attr(stored, "training")
  c(
    list(
      terms = structure(stored, training = NULL),
      levels = levels,
      label = read$label,
      # as a list, so that the records of equal fits are identical()
      values = values
    ),
    if (!is.null(training)) list(training = training)
  )
}

## The label of every forest of a model of several, fixed when the sampler is
## created. A list name is the label; without one it is the text of the
## forest's basis; without that, a forest with no basis or with one handed
## over as a value or carried by the data object, it is forest<i>, i the
## forest's position. Labels are unique: two list names alike are refused, as
## is a list name of the form forest<digits> that is not its own position's,
## and a basis text that repeats an earlier label takes make.unique()'s
## suffix, as the names of a data frame do.
forestLabels <- function(listNames, basisTexts, numForests) {
  given <- rep("", numForests)
  if (!is.null(listNames)) {
    count <- min(length(listNames), numForests)
    given[seq_len(count)] <- listNames[seq_len(count)]
    given[is.na(given)] <- ""
  }
  defaults <- paste0("forest", seq_len(numForests))
  named <- nzchar(given)
  if (anyDuplicated(given[named]) > 0L) {
    stop(
      "'forests' names two forests \"",
      given[named][duplicated(given[named])][[1L]],
      "\"; a label names one forest",
      call. = FALSE
    )
  }
  reserved <- named & grepl("^forest[0-9]+$", given) & given != defaults
  if (any(reserved)) {
    index <- which(reserved)[[1L]]
    stop(
      "'forests' names forest ",
      index,
      " \"",
      given[[index]],
      "\", which is the label an unnamed forest ",
      sub("^forest", "", given[[index]]),
      " has; choose another name",
      call. = FALSE
    )
  }
  texts <- rep("", numForests)
  for (index in seq_len(min(length(basisTexts), numForests))) {
    if (!is.null(basisTexts[[index]])) {
      texts[index] <- basisTexts[[index]]
    }
  }
  derived <- !named & nzchar(texts)
  plain <- !named & !derived
  labels <- given
  labels[plain] <- defaults[plain]
  taken <- labels[named | plain]
  for (index in which(derived)) {
    labels[index] <- utils::tail(make.unique(c(taken, texts[index])), 1L)
    taken <- c(taken, labels[index])
  }
  labels
}

## A basis that reached forest() through dots whose writer is no frame on the
## stack, so that its code cannot be read where it was written. Its value
## there, `evaluate()`, is taken once and quietly (takeAtCall) and kept with
## the code. A fit uses the value when the code names no column of its data,
## and otherwise refuses by name (readForestBasis): read by its value, a
## caller's variable would be used where a column of the data is named. Code
## whose top is a model formula's own, which evaluated plainly would be
## arithmetic, is refused here.
forwardedBasis <- function(code, evaluate, env) {
  handOver <- paste0(
    "hand the code over, as do.call(forest, list(basis = quote(",
    shownCode(code),
    ")))"
  )
  if (
    is.call(code) &&
      is.name(code[[1L]]) &&
      as.character(code[[1L]]) %in% c("+", "-", ":", "(")
  ) {
    stop(
      "forest()'s 'basis' (",
      shownCode(code),
      ") was passed on through '...' from a call that is no longer running, ",
      "so it cannot be read where it was written; ",
      handOver,
      call. = FALSE
    )
  }
  forwarded <- structure(
    list(expr = code, label = shownCode(code), handOver = handOver),
    class = "dbartsForwardedBasis"
  )
  forwarded <- takeAtCall(forwarded, evaluate, env)
  # code handed on as the value, a formula with its environment or a name or
  # a call, which has none of its own, is bound now like any other, as is a
  # single string, which names its column
  if (
    isTRUE(forwarded$evaluated) &&
      (is.language(forwarded$value) ||
        !is.null(singleBasisString(forwarded$value)))
  ) {
    valueEnv <- environment(forwarded$value)
    forwarded$value <- captureForestBasis(
      forwarded$value,
      if (is.null(valueEnv)) globalenv() else valueEnv
    )
  }
  forwarded
}

## Where a fit's declared bases are read (readFitBasis). `data` is what a
## basis's names are read against before where forest() was called: the data
## frame, list or environment a formula was given, the named columns of the
## predictors the matrix interface was given, or the frame a data object
## keeps; NULL for none. `total` is the number of rows handed over, which a
## value has one entry for and code is read over; the positions of the rows
## kept among them are the data object's, known once it is built. Beside a
## data object that holds its block and no frame, `held` is the columns it
## holds that the bases name, read over its own `heldRows`, `heldBases` the
## bases it holds with the text each was written as, `columns` the names of
## the data it was built from and `environment` whether those were an
## environment's. `held` are also the columns a caller's own na.action returned,
## which are read there by a basis that names one of the `changed` and nothing
## else. `onlyHeld` says that nothing puts them beside the other variables, so
## that a basis which names both is refused (returnedBasisSource).
formulaBasisSource <- function(formula, data) {
  if (!is.list(data) && !is.environment(data)) {
    data <- NULL
  }
  list(data = data, total = formulaRowsTotal(formula, data))
}

matrixBasisSource <- function(x, forests, settled = NULL) {
  names <- declaredBasisNames(forests)
  columns <- namedBlockColumns(x, names)
  if (is.null(settled$rows)) {
    return(list(data = columns, total = NROW(x)))
  }
  returnedBasisSource(
    columns,
    settled$rows,
    settled$total,
    NROW(x),
    namedBlockColumns(settled$x, names)
  )
}

## Where the bases of a fit are read whose predictors, `columns`, a caller's own
## na.action returned, `numRows` of them: the `rows` of the `total` handed over,
## of which `data` holds the columns as they were. One returned as it was is
## still read there, on every row. The `changed` ones go there in the places of
## their rows, for a basis that also reads another variable, unless nothing tells
## the rows or copies of one differ.
returnedBasisSource <- function(columns, rows, total, numRows, data) {
  columns <- as.list(columns)
  source <- list(total = total, held = columns, heldRows = numRows)
  values <- function(column) {
    if (is.numeric(column)) as.double(column) else as.vector(column)
  }
  isChanged <- vapply(
    names(columns),
    function(name) {
      was <- cutBasisRows(data[[name]], rows)
      is <- columns[[name]]
      !identical(values(was), values(is)) ||
        is.factor(was) && !identical(levels(was), levels(is))
    },
    NA
  )
  placed <- lapply(columns, cutBasisRows, match(seq_len(total), rows))
  if (!identical(lapply(placed, cutBasisRows, rows), columns)) {
    source$onlyHeld <- TRUE
    source$changed <- names(columns)
  } else {
    source$changed <- names(columns)[isChanged]
    data[source$changed] <- placed[source$changed]
    source["data"] <- list(data)
  }
  source
}

## The bases a formula's fit read from the data it was given, `reads`, with
## those that name a column of the data object made of it, `object`, read again
## from what a caller's own na.action returned for that column. One written as a
## predictor is, log(x), is what was returned for that. `source` is where they
## were read and `forests` declares them.
readReturnedBases <- function(reads, forests, source, object) {
  isRead <- !vapply(reads, is.null, NA)
  bases <- lapply(forests, `[[`, "basis")
  named <- unique(unlist(lapply(bases[isRead], basisNames)))
  numRows <- NROW(dataResponse(object))
  rows <- if (is.null(object@rows)) seq_len(numRows) else object@rows
  total <- if (is.null(object@rows)) numRows else dataRowsTotal(object)
  data <- source$data
  if (is.environment(data)) {
    data <- mget(intersect(named, ls(data, all.names = TRUE)), envir = data)
  }
  terms <- predictorAttr(object, "terms")
  predictors <- vapply(
    attr(terms, "term.labels"),
    function(label) {
      term <- str2lang(label)
      if (is.name(term)) as.character(term) else label
    },
    ""
  )
  written <- vapply(
    reads,
    function(read) if (length(read$frame) == 1L) names(read$frame) else "",
    ""
  )
  written[!written %in% setdiff(predictors, named)] <- NA
  for (index in which(!is.na(written))) {
    data[[written[index]]] <- reads[[index]]$frame[[1L]]
  }
  named <- c(named, written[!is.na(written)])
  columns <- heldDataColumns(object, named)
  # the block has one that is a matrix by its columns
  for (name in setdiff(intersect(named, predictors), names(columns))) {
    was <- as.matrix(cutBasisRows(data[[name]], knownRows(rows)))
    is <- as.matrix(dataPredictors(object))
    is <- is[, startsWith(colnames(is), paste0(name, ".")), drop = FALSE]
    if (!identical(as.vector(was), as.vector(is))) {
      stop(
        "'basis' cannot read '",
        name,
        "' as 'na.action' returned it, a matrix; name a column that is a vector",
        call. = FALSE
      )
    }
  }
  if (is.null(columns)) {
    return(reads)
  }
  # a block has no logical columns
  classes <- attr(terms, "dataClasses")[names(columns)]
  isLogical <- classes %in% "logical"
  columns[isLogical] <- lapply(columns[isLogical], as.logical)
  source <- returnedBasisSource(columns, rows, total, numRows, data)
  for (index in which(isRead)) {
    from <- written[index]
    if (is.na(from)) {
      if (any(basisNames(bases[[index]]) %in% source$changed)) {
        reads[[index]] <- readFitBasis(bases[[index]], source)
      }
    } else if (from %in% source$changed) {
      frame <- cutBasisFrame(reads[[index]]$frame, rep_len(1L, numRows))
      frame[[1L]] <- columns[[from]]
      reads[[index]]$frame <- frame
      reads[[index]]$onHeldRows <- TRUE
    }
  }
  reads
}

objectBasisSource <- function(object, forests) {
  if (dataKeepsFrame(object)) {
    total <- frameRowsTotal(object)
    return(list(
      data = object@frame,
      total = total,
      subset = rowsBySubset(object, total)
    ))
  }
  heldRows <- NROW(dataResponse(object))
  total <- if (is.null(object@rows)) heldRows else dataRowsTotal(object)
  source <- list(
    data = NULL,
    onlyHeld = !is.null(object@rows) && all(is.na(object@rows)),
    total = total,
    heldRows = heldRows,
    heldBases = heldForestBases(object),
    columns = object@frame.columns,
    environment = methods::.hasSlot(object, "frame.source") &&
      identical(object@frame.source, "environment"),
    subset = rowsBySubset(object, total)
  )
  if (isBuiltFromData(object)) {
    source$held <- heldDataColumns(object, declaredBasisNames(forests))
  }
  source
}

## Whether a data object was built from data that the user gave, a frame or a
## matrix. One built from a formula alone took its variables from where that was
## written, and a name in a basis beside it is read there too.
isBuiltFromData <- function(object) {
  !is.null(object@frame.columns) || is.null(predictorAttr(object, "terms"))
}

## Whether 'subset', rather than the na.action alone, dropped rows of the
## `total` a data object was handed.
rowsBySubset <- function(object, total) {
  !is.null(object@rows) &&
    !identical(
      length(object@rows) + length(object@na.action),
      as.integer(total)
    )
}

## The number of rows a data object was handed, which its 'rows' are
## positions within.
dataRowsTotal <- function(object) {
  total <- if (methods::.hasSlot(object, "rows.total")) object@rows.total
  if (is.null(total)) NA_integer_ else total
}

## The bases a data object holds, each with the text it was written as.
heldForestBases <- function(object) {
  if (is.null(dataBases(object))) {
    return(NULL)
  }
  texts <- if (methods::.hasSlot(object, "basis.written")) {
    object@basis.written
  }
  numForests <- length(dataBases(object))
  list(
    texts = if (is.null(texts)) rep(NA_character_, numForests) else texts,
    bases = dataBases(object),
    levels = dataBasisLevels(object),
    scale = dataBasisScale(object),
    test = object@bases.test
  )
}

## The names a forests list's bases read as variables (basisNames).
declaredBasisNames <- function(forests) {
  unique(unlist(
    lapply(forestBasisDeclarations(forests), basisNames),
    use.names = FALSE
  ))
}

## The names a basis's code reads as variables, through the formula and the
## string the code held where forest() was called.
basisNames <- function(basis) {
  if (inherits(basis, "dbartsForwardedBasis")) {
    return(c(basisVariables(basis$expr), basisNames(basis$value)))
  }
  if (!inherits(basis, "dbartsForestBasis")) {
    return(character())
  }
  unique(c(
    basisVariables(basis$expr),
    basisNames(basis$heldCode),
    basisNames(basis$heldName)
  ))
}

## The columns of a predictor block named `names`, as a list, a factor's
## column as a factor; NULL where none is.
namedBlockColumns <- function(x, names) {
  given <- colnames(x)
  wanted <- intersect(names, given[!is.na(given) & nzchar(given)])
  if (length(wanted) == 0L) {
    return(NULL)
  }
  if (is.data.frame(x) || inherits(x, "dbartsMixedMatrix")) {
    columns <- as.list(as.data.frame(x))
    return(columns[wanted])
  }
  columns <- lapply(wanted, function(name) {
    as.vector(x[, match(name, given)])
  })
  names(columns) <- wanted
  columns
}

## The columns a block-holding data object holds that `names` name: its
## predictors as its block names them, and its response as model.frame(o)
## decodes it.
heldDataColumns <- function(object, names) {
  label <- dataResponseLabel(object)
  given <- c(colnames(dataPredictors(object)), label)
  wanted <- intersect(names, given[!is.na(given) & nzchar(given)])
  if (length(wanted) == 0L) {
    return(NULL)
  }
  columns <- as.list(as.data.frame(dataPredictors(object)))
  if (!is.null(label) && !label %in% names(columns)) {
    columns[[label]] <- decodedResponse(object)
  }
  columns[wanted]
}

## A declared basis read for a fit from `source` (formulaBasisSource and its
## kin), as readForestBasis reads it, NULL where the forest has none. Beside a
## data object that holds no frame, code written as the text a held basis was
## written as is that basis, list(held = ); code naming a column the object
## holds is read from it, over its rows, `onHeldRows`; a name of the data it
## was built from that it does not hold is refused; and any other name is the
## caller's.
readFitBasis <- function(basis, source) {
  if (is.null(basis)) {
    return(NULL)
  }
  isCode <- inherits(basis, "dbartsForestBasis") ||
    inherits(basis, "dbartsForwardedBasis")
  if (isCode) {
    # a single string the code held where forest() was called names its
    # column, unless the code names a column itself
    if (!is.null(basis$heldName)) {
      own <- basisVariables(basis$expr)
      if (!any(isDataColumn(own, source$data) | own %in% names(source$held))) {
        basis <- basis$heldName
      }
    }
    label <- basis$label
    held <- match(label, source$heldBases$texts)
    if (!is.na(held)) {
      return(list(held = held, label = label))
    }
    names <- basisNames(basis)
    # but for a name that only holds the code
    read <- if (is.null(basis$heldCode)) names else basisNames(basis$heldCode)
    others <- setdiff(read, names(source$held))
    if (
      isTRUE(source$onlyHeld) &&
        length(others) > 0L &&
        (length(others) < length(read) || any(others %in% source$columns))
    ) {
      knownRows(NA)
    }
    if (!is.null(source$columns)) {
      absent <- setdiff(intersect(names, source$columns), names(source$held))
      if (length(absent) > 0L) {
        refuseUnheldColumn(label, absent[[1L]], source)
      }
    }
    onHeldRows <- if (is.null(source$changed)) {
      any(names %in% names(source$held))
    } else {
      any(names %in% source$changed) && length(others) == 0L
    }
    if (onHeldRows) {
      # a caller's variable of another length recycles against the held
      # columns; the refusal says why, so R's warning waits on the read
      deferred <- list()
      read <- withCallingHandlers(
        readForestBasis(
          basis,
          source$held,
          source$heldRows,
          held = intersect(names, names(source$held))
        ),
        warning = function(w) {
          deferred[[length(deferred) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      )
      for (w in deferred) {
        warning(w)
      }
      if (!is.null(read)) {
        read$onHeldRows <- TRUE
      }
      return(read)
    }
  }
  readForestBasis(basis, source$data, source$total)
}

## The refusal of a basis naming a column of the data a data object was built
## from that the object does not hold.
refuseUnheldColumn <- function(label, name, source) {
  texts <- source$heldBases$texts
  sourceOf <- vapply(
    texts,
    function(text) {
      !is.na(text) &&
        name %in%
          tryCatch(basisVariables(str2lang(text)), error = function(e) NULL)
    },
    NA
  )
  if (any(sourceOf)) {
    stop(
      "'basis' (",
      label,
      ") names '",
      name,
      "', which these data hold only in the basis written as ",
      "forest(basis = ",
      texts[sourceOf][[1L]],
      "); write forest(basis = ",
      texts[sourceOf][[1L]],
      ") to keep it",
      call. = FALSE
    )
  }
  if (isTRUE(source$environment)) {
    stop(
      "'basis' (",
      label,
      ") names '",
      name,
      "', a variable of the environment these data were built from, which ",
      "they do not hold; build the data from a data frame or list, which ",
      "they keep, to read it there",
      call. = FALSE
    )
  }
  stop(
    "'basis' (",
    label,
    ") names '",
    name,
    "', a column of the data frame these data were built from, which they ",
    "do not hold; build the data object with its frame, dbartsData(formula, ",
    "data), to read it there",
    call. = FALSE
  )
}

## The bases a 'forests' list declares, read for a fit (readFitBasis), one
## element per forest and NULL where a forest has none. A forest whose code
## gives NULL has no basis and is returned saying so, for the checks made of
## the list.
readDeclaredBases <- function(forests, source) {
  reads <- vector("list", length(forests))
  for (index in seq_along(forests)) {
    read <- readFitBasis(forests[[index]]$basis, source)
    if (is.null(read)) {
      forests[[index]]["basis"] <- list(NULL)
    } else {
      reads[[index]] <- read
    }
  }
  list(forests = forests, reads = reads)
}

## The bases of a fit's forests, from their readings (readFitBasis), on the
## `numObservations` rows it keeps: `rows` the positions of those rows among
## the `total` handed over, NULL for every row in order, and `expand`, where a
## hazard fit repeats a subject over its periods, the subject of each row. A
## value has one entry per row handed over and is cut to `rows`, then finished
## on them (finishBasisRows) and named by the rule for a value handed to a
## forest(). Code is built on those rows (buildCodeBasis), or, where it read
## a data object's own columns, on the object's rows. A held basis is taken as
## it is held, with its levels and its recorded scale. A code basis of a size
## this version does not take is refused here (refuseBasisSize), in its own
## code: `forests` is the declarations, for each forest's name in the list and
## its predictors as written. Returns `bases`, `levels`, `scale`, `records`
## (each code basis's), `written` (each code basis's text, NA elsewhere),
## `codeLabels` (the text a forest's label is derived from) and `test`, a held
## basis's block at the test rows the object holds.
buildFitBases <- function(
  reads,
  source,
  rows,
  numObservations,
  forests,
  expand = NULL
) {
  numForests <- length(reads)
  needsRows <- function(read) {
    !is.null(read) && is.null(read$held) && !isTRUE(read$onHeldRows)
  }
  if (any(vapply(reads, needsRows, NA))) {
    knownRows(rows)
  }
  combine <- function(first, then) {
    if (is.null(then)) {
      first
    } else if (is.null(first)) {
      then
    } else {
      first[then]
    }
  }
  kept <- combine(rows, expand)
  labels <- names(forests)
  values <- vector("list", numForests)
  isValue <- vapply(
    reads,
    function(read) !is.null(read) && "value" %in% names(read),
    NA
  )
  for (index in which(isValue)) {
    value <- readBasisValue(
      reads[[index]]$value,
      "basis",
      forestName(index, labels)
    )
    refuseBasisLength(NROW(value), source, numObservations, index, labels)
    # cut on every route, so that the block keeps its values and its names
    # and not the attributes of what made it, scale()'s among them
    values[index] <- list(
      cutBasisRows(value, if (is.null(kept)) seq_len(NROW(value)) else kept)
    )
  }
  finished <- finishBasisRows(values, "basis", labels)
  bases <- finished$bases
  levels <- finished$levels
  scale <- vector("list", numForests)
  records <- vector("list", numForests)
  written <- rep(NA_character_, numForests)
  codeLabels <- vector("list", numForests)
  test <- vector("list", numForests)
  for (index in seq_len(numForests)) {
    read <- reads[[index]]
    if (isValue[index]) {
      bases[index] <- list(nameValueBasis(bases[[index]]))
      next
    }
    if (is.null(read)) {
      next
    }
    if (!is.null(read$held)) {
      held <- source$heldBases
      block <- held$bases[[read$held]]
      if (NROW(block) != numObservations) {
        stop(
          basisForestLabel(labels, index, read$label),
          "'s 'basis' (",
          read$label,
          ") is held over ",
          NROW(block),
          " rows where the fit has ",
          numObservations,
          " observations",
          call. = FALSE
        )
      }
      bases[index] <- list(block)
      levels[index] <- list(held$levels[[read$held]])
      scale[index] <- list(held$scale[[read$held]])
      written[index] <- read$label
      codeLabels[index] <- list(read$label)
      test[index] <- list(held$test[[read$held]])
      next
    }
    built <- buildCodeBasis(
      read,
      if (isTRUE(read$onHeldRows)) expand else kept
    )
    if (nrow(built$basis) != numObservations) {
      stop(
        basisForestLabel(labels, index, read$label),
        "'s 'basis' (",
        read$label,
        ") has ",
        nrow(built$basis),
        " rows where the fit has ",
        numObservations,
        " observations; a basis has one row for each",
        call. = FALSE
      )
    }
    listName <- labels[index]
    label <- if (is.null(listName) || is.na(listName) || !nzchar(listName)) {
      read$label
    } else {
      listName
    }
    refuseBasisSize(
      built$basis,
      built$record$levels,
      forestName(index, replace(character(index), index, label)),
      list(
        text = read$label,
        terms = built$record$terms,
        predictors = writtenPredictors(forests[[index]]$vars)
      )
    )
    bases[index] <- list(built$basis)
    levels[index] <- list(built$record$levels)
    records[index] <- list(built$record)
    written[index] <- read$label
    codeLabels[index] <- list(read$label)
  }
  list(
    bases = bases,
    levels = levels,
    scale = scale,
    records = records,
    written = written,
    codeLabels = codeLabels,
    test = test
  )
}

## A value has one entry per row the data were handed, before 'subset' and the
## na.action, and is cut with them; a hazard fit's, one per subject. One of the
## kept length on data that dropped rows is refused naming both counts.
refuseBasisLength <- function(numRows, source, numObservations, index, labels) {
  total <- source$total
  if (!is.na(total) && numRows == total) {
    return(invisible(NULL))
  }
  if (is.na(total) && numRows == numObservations) {
    return(invisible(NULL))
  }
  hazard <- isTRUE(source$hazard)
  if (!hazard && !is.na(total) && numRows == numObservations) {
    stop(
      forestName(index, labels),
      "'s 'basis' has ",
      numRows,
      " rows, matching ",
      if (isFALSE(source$subset)) "the rows the na.action kept" else "'subset'",
      " (",
      numObservations,
      ") but not the full data (",
      total,
      " rows); a 'basis' must cover the full data and is subset with it",
      call. = FALSE
    )
  }
  stop(
    forestName(index, labels),
    "'s 'basis' has ",
    numRows,
    if (numRows == 1L) " row" else " rows",
    " where the data were handed ",
    total,
    if (hazard) " subjects" else " rows",
    if (hazard) {
      paste0(
        ": a hazard fit's basis has one value for each subject, before ",
        "'subset' and the na.action, and is repeated over its periods"
      )
    } else {
      paste0(
        ": a basis has one entry for each row of the data, before 'subset' ",
        "and the na.action, and is cut with them"
      )
    },
    call. = FALSE
  )
}

## What the model records of each forest's basis (buildFitBases): the record
## of a basis written as code, which builds it again at new rows, the text of
## a held basis kept by it, from which the forest's label is derived; NULL
## where no forest has either. A training value the data or an earlier record
## keep is left out.
fitBasisRecords <- function(built, data) {
  if (is.null(built) || all(vapply(built$codeLabels, is.null, NA))) {
    return(NULL)
  }
  records <- built$records
  kept <- predictorAttr(data, "outside.values")
  for (index in seq_along(records)) {
    values <- records[[index]]$training
    if (!is.null(values)) {
      values <- valuesNotKept(values, kept)
      records[[index]]$training <- values
      kept <- c(kept, values)
    }
    if (is.null(records[[index]]) && !is.null(built$codeLabels[[index]])) {
      records[index] <- list(list(label = built$codeLabels[[index]]))
    }
  }
  records
}

## The bases a fit read (buildFitBases) put on its data object: a forests list
## states the forests in full, so they replace whatever the object held, the
## levels, the recorded scales and the texts with them. `reads` NULL is a fit
## of one forest, which holds none.
installFitBases <- function(data, built) {
  data@bases.test <- built$test
  if (is.null(built)) {
    data <- withoutTestBases(data)
    dataBases(data) <- NULL
    data@basis.levels <- NULL
    data@basis.scale <- NULL
    data@basis.written <- NULL
    return(data)
  }
  dataBases(data) <- built$bases
  data@basis.levels <- built$levels
  data@basis.scale <- if (all(vapply(built$scale, is.null, NA))) {
    NULL
  } else {
    built$scale
  }
  data@basis.written <- if (all(is.na(built$written))) NULL else built$written
  data
}

## The forests (modelForests) whose basis is one of values, with no code to say
## what it was made of.
forestsOfValues <- function(forests) {
  isWritten <- vapply(forests$terms, function(term) !is.null(term$terms), NA)
  which(!vapply(forests$stored, is.null, NA) & !isWritten)
}

## A forest's record of its basis once $setForestBasis has given it another:
## 'term' that of the code now in force (basisRecord), NULL where values were
## given, with the text of the basis the forest was created with as 'created'.
basisTermInForce <- function(term, before) {
  created <- basisAsCreated(before)
  if (is.null(term) && is.null(created)) {
    return(NULL)
  }
  c(term, list(created = created))
}

## The text of the basis a forest was created with, of its record 'term'; NULL
## for one with none or given as values.
basisAsCreated <- function(term) {
  if ("created" %in% names(term)) term$created else term$label
}

## Stops where new rows are asked of the saved draws of a sampler that had the
## basis of a forest changed while it kept draws, and has any: which draw had
## which basis is not kept. 'instead' is the call that asks the current trees.
refuseChangedBasis <- function(sampler, instead) {
  fields <- samplerFields(sampler)
  changed <- fields$basisChanged
  if (length(changed) == 0L || is.null(keptDraws(sampler))) {
    return(invisible(NULL))
  }
  labels <- vapply(fields$modelHeld@forests, methods::slot, "", "label")
  isOne <- length(changed) == 1L
  stop(
    if (isOne) "the basis of " else "the bases of ",
    paste(vapply(sort(changed), forestName, "", labels), collapse = " and "),
    if (isOne) " was" else " were",
    " changed with $setForestBasis while the sampler kept draws, so its saved ",
    "draws cannot predict at new rows; for the current trees use ",
    instead,
    call. = FALSE
  )
}

## The columns of a sampler's data that code given to it reads, 'names' the
## variables that it may name: the predictors and the variables kept beside them.
## NULL for none of them, and where the data were made from a formula with no
## 'data': its variables are all read where the code was written.
samplerBasisColumns <- function(sampler, names) {
  data <- heldData(sampler)
  if (!isBuiltFromData(data)) {
    return(NULL)
  }
  columns <- recordedSlot(data, "read.values")
  columns <- columns[names(columns) %in% names]
  names <- setdiff(names, names(columns))
  # a hazard fit's are its subjects'
  subjects <- hazardRowSubjects(samplerFields(sampler)$modelHeld, data)
  if (!is.null(subjects)) {
    columns <- lapply(columns, rowsOf, subjects)
  }
  if (any(names %in% rowVariables(data))) {
    data <- currentData(sampler)
    values <- decodedVariables(dataPredictors(data), data)
    columns <- c(columns, values[intersect(names, names(values))])
  }
  if (length(columns) > 0L) lapply(columns, denseColumn)
}

## The variables that a basis's code may name, through the formula or the string
## that a name of it stands for in 'env'.
namesInBasis <- function(expr, env, depth = BASIS_HELD_DEPTH) {
  names <- basisVariables(expr)
  if (depth == 0L) {
    return(names)
  }
  held <- lapply(names, function(name) {
    value <- get0(name, envir = env)
    if (inherits(value, "formula")) {
      place <- environment(value)
      namesInBasis(value, if (is.null(place)) env else place, depth - 1L)
    } else {
      singleBasisString(value)
    }
  })
  unique(c(names, unlist(held)))
}

## The basis $setForestBasis is given: 'value', which conformBasis holds to the
## kind its forest was created with, over the sampler's `numRows` observations,
## and 'term', the record of its code (basisRecord), with `levels` those the
## forest was created with. A one-sided formula is read as the basis of a
## forest() is, in the sampler's data and then where it was written, and gives
## what a value would: the factor, character vector or logical vector of its
## model frame, or its numeric columns, named as code's are, a column of all
## zeros among them (dec-B346). Anything else is a value and has no term.
replacementForestBasis <- function(basis, numRows, sampler, levels) {
  named <- singleBasisString(basis)
  if (!is.null(named)) {
    stop(
      "'basis' is the string \"",
      named,
      "\": a basis is a column's values here, not its name; hand over the ",
      "values, or a formula read where it is made, as ~",
      shownCode(as.name(named)),
      call. = FALSE
    )
  }
  if (!inherits(basis, "formula")) {
    refuseSingleBasisValue(basis)
    return(list(value = basis, term = NULL))
  }
  code <- basisCode(basis, environment(basis))
  read <- readForestBasis(
    code,
    samplerBasisColumns(sampler, namesInBasis(code$expr, code$env)),
    numRows,
    place = "where the formula was made"
  )
  if (is.null(read)) {
    stop("'basis' cannot be NULL")
  }
  frame <- read$frame
  if (length(frame) == 1L && !is.null(basisClass(frame[[1L]])$factor)) {
    return(list(value = frame[[1L]], term = basisRecord(read, levels)))
  }
  built <- buildCodeBasis(read, allowEmptyColumns = TRUE)
  list(value = built$basis, term = built$record)
}

## --- the forests' bases at the test rows -------------------------------------

## The variables that a data object's predictors are read from.
rowVariables <- function(data) {
  names <- predictorDataNames(predictorShape(data))
  if (is.null(predictorAttr(data, "terms"))) {
    names
  } else {
    union(names, sparsePredictorNames(data))
  }
}

## The variables that rows 'x', coded as the predictors of 'data', have as a
## column of their own, or a matrix as its columns, as the user gave them.
decodedVariables <- function(x, data) {
  shape <- predictorShape(data)
  levels <- attr(shape, "factor.levels")
  isContainer <- inherits(x, "dbartsMixedMatrix")
  if (isContainer) {
    attr(x, "factor.levels") <- levels
  }
  columns <- decodedPredictors(x)
  names(columns) <- colnames(shape)
  if (!isContainer) {
    for (j in which(lengths(levels) > 0L)) {
      columns[[j]] <- factor(levels[[j]][columns[[j]] + 1L], levels[[j]])
    }
  }
  columns <- columnsAsGiven(
    withFactorsWhole(columns, shape),
    data@term.templates
  )
  names <- rowVariables(data)
  # those that are terms as they stand; one with no column of its name is a matrix
  whole <- intersect(names, attr(shape, "term.labels"))
  classes <- attr(attr(shape, "terms"), "dataClasses")
  for (term in setdiff(whole, names(columns))) {
    joined <- joinedTerm(x, columns, term, whole, classes, data@term.templates)
    columns[[term]] <- joined$column
  }
  columns[names(columns) %in% names]
}

## The values of variables at 'n' rows, a list by their names, as the data frame
## that code is evaluated in.
valuesAsRows <- function(values, n) {
  structure(
    lapply(values, denseColumn),
    class = "data.frame",
    row.names = .set_row_names(n)
  )
}

## The variables beside the predictors that a forest's code reads, or can be given
## to read, at the test rows: what the formula of 'data' read, and 'reads', those
## of the bases.
testVariables <- function(data, reads) {
  c(names(recordedSlot(data, "read.values")), reads)
}

## The data with the values, at the test rows they hold, of the variables 'names'
## that no predictor column there gives. 'rows' are the test rows as they were
## given.
withTestValues <- function(data, rows, names) {
  # no row tells the same names
  held <- names(decodedVariables(dataTestRows(data)[0L, , drop = FALSE], data))
  names <- setdiff(names, held)
  values <- unclass(readColumns(newRows(rows), names))
  values <- values[names(values) %in% names]
  values <- lapply(values, function(value) ordinaryValues(denseColumn(value)))
  putReadValues(data, values, "read.values.test")
}

withoutTestBases <- function(data) {
  putSlot(putSlot(data, "bases.test", NULL), "read.values.test", NULL)
}

## The data with every basis of 'bases.test' that is missing there made at the
## test rows they hold, of 'given', the user's 'bases', or from the code in force
## in 'model': a caller takes out those that a change has made another. 'rows' is
## what an error calls the rows, and 'instead' what it says to do for a basis that
## has no values there.
withTestBases <- function(
  data,
  model,
  rows = "the test set",
  given = NULL,
  instead = "give that basis at the new rows with 'bases ='"
) {
  if (!dataHasBases(data)) {
    refuseUnreadBases(given)
  }
  if (!dataHasBases(data) || dataNumTestRows(data) == 0L) {
    return(withoutTestBases(data))
  }
  stored <- storedForestBases(data)
  bases <- data@bases.test
  if (is.null(bases)) {
    bases <- vector("list", length(stored))
  }
  isMade <- vapply(bases, is.null, NA) & !vapply(stored, is.null, NA)
  if (any(isMade)) {
    forests <- modelForests(model, stored)
    forests$stored[!isMade] <- forests$terms[!isMade] <- list(NULL)
    if (is.null(given)) {
      refuseBasisOfValues(forests, instead)
    }
    made <- basesOfTestRows(data, model, forests, rows, given, instead)
    bases[isMade] <- made[isMade]
  }
  putSlot(data, "bases.test", bases)
}

## The data with new test rows 'x.test', coded as its predictors are, NULL for
## none, and what the forests' bases are there, for a model that has any. 'rows'
## are the same rows as they were given and 'names' theirs, 'record' what they are
## of an at() object (dataAt), 'bases' theirs where they are known, and 'given'
## those the user gives and '...' withTestBases()'s.
withNewTestRows <- function(
  data,
  model,
  x.test,
  rows,
  names = observationRowNames(rows),
  record = NULL,
  bases = NULL,
  given = NULL,
  ...
) {
  if (is.null(x.test)) {
    return(withoutTestRows(data))
  }
  data <- putSlot(putAtRows(data, x.test, record), "bases.test", bases)
  data <- setDataRowNames(data, "test", names)
  if (dataHasBases(data)) {
    # a string in 'bases' names a column of the rows
    named <- lapply(
      if (is.list(given)) given else list(given),
      singleBasisString
    )
    reads <- testVariables(data, c(modelBasisReads(model), unlist(named)))
    data <- withTestValues(data, rows, reads)
  }
  withTestBases(data, model, "'x.test'", given, ...)
}

## The data with test rows 'x.test' that are those they hold with other values in
## the predictors' columns 'columns'. What was kept of a variable that one of them
## is computed of, x where it is log(x), is no longer its value. 'given' are the
## bases the user gives.
withTestColumns <- function(data, model, x.test, columns, given = NULL) {
  values <- recordedSlot(data, "read.values.test")
  values <- values[!names(values) %in% computedReads(data, columns)]
  data <- putReadValues(data, values, "read.values.test")
  data <- putSlot(putSlot(data, "x.test", x.test), "bases.test", NULL)
  withTestBases(data, model, given = given)
}

## The values that a user gives of one forest's basis at the test rows of 'data',
## as its block, 'kind' and 'levels' being the forest's (conformBasis). At at()
## rows one value for each base row stands in every setting.
givenTestBasis <- function(value, data, kind, levels, forest) {
  record <- dataAt(data)
  if (!is.null(record)) {
    value <- atPerRow(value, record$n, length(record$labels))
  }
  block <- conformBasis(value, kind, levels, "basis.test", forest)
  if (nrow(block) != dataNumTestRows(data)) {
    stop("'basis.test' must have one value for each test row", call. = FALSE)
  }
  block
}

## The bases of 'forests' (modelForests) at the test rows of 'data', as blocks,
## of 'given' for a forest that has one there (withTestBases).
## Rows that are at() settings of the training rows have the training rows' own
## where no setting changes them.
basesOfTestRows <- function(data, model, forests, rows, given, instead) {
  record <- dataAt(data)
  values <- c(
    decodedVariables(dataTestRows(data), data),
    recordedSlot(data, "read.values.test")
  )
  n <- dataNumTestRows(data)
  values <- valuesAsRows(values, n)
  if (!isTRUE(record$follows)) {
    return(basesAtRows(forests, given, values, n, rows, instead = instead))
  }
  # a hazard fit's are its subjects, and the same at every period
  K <- max(1L, record$periods)
  n <- n %/% K
  values <- values[seq_len(n), , drop = FALSE]
  subjects <- hazardRowSubjects(model, data)
  base <- list(
    n = record$n,
    rows = if (!is.null(subjects)) which(!duplicated(subjects))
  )
  settings <- record$settings
  own <- atForestBases(forests, base, settings, values, given, FALSE)
  bases <- basesAtRows(forests, own, values, n, rows, instead = instead)
  lapply(bases, cutBasisRows, rep(seq_len(n), K))
}

## Stops where test rows are asked of forests of which one has its basis as
## values, which say nothing of other rows; 'instead' is as in
## withTestBases().
refuseBasisOfValues <- function(forests, instead) {
  ofValues <- forestsOfValues(forests)
  if (length(ofValues) > 0L) {
    stop(
      "the basis of ",
      forestName(ofValues[1L], forests$labels),
      " is given as values, one for each training row, so it has none for ",
      "test rows; give the basis as a formula, or ",
      instead,
      call. = FALSE
    )
  }
  invisible(NULL)
}
