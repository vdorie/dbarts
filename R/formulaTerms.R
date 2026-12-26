## A forest() call written at the top of a formula's '+' chain declares one
## forest of the model, the same declaration a forests = list(forest(...))
## entry makes, and shares its ingestion between dbarts() and bart() (which
## reaches it only by forwarding its own formula, unchanged, into dbarts()).
## A forest's first argument is the right-hand side of a model formula of its
## own, the predictors it splits on; the fit's predictors are every forest's.
## Everything decidable from the unevaluated formula refuses without touching
## data; a basis's degenerate columns need real values and are checked once
## the model frame exists.

## The families a multiplier model's calibration map has no per-forest
## amplitude block for (the engine's aft/ordinal/nbinom refusal), plus the
## families whose OWN ingestion the amplitude coupling is incompatible with
## (multinomial's K-forest softmax, hurdle.lognormal's two-sampler
## composition) - closed here so a forest() term is refused by name instead
## of surfacing downstream as a type mismatch that names none of family,
## term, or reason. A hazard fit's basis has one value per subject, repeated
## over its periods, so its term fits as its forests list does.
TERM_UNSUPPORTED_FAMILIES <- c(
  "multinomial",
  "hurdle.lognormal",
  "aft",
  "ordinal",
  "nbinom"
)

## The term grammar names forest: by bare name, or as the constructor is
## written outside the arguments that resolve it, dbartsForests$forest and
## dbarts:::forest, with or without the package named. forest() is not
## exported, so dbarts::forest is no spelling of it.
isForestCall <- function(expr) {
  if (!is.call(expr)) {
    return(FALSE)
  }
  head <- expr[[1L]]
  if (identical(head, as.name("forest"))) {
    return(TRUE)
  }
  if (!is.call(head) || length(head) != 3L) {
    return(FALSE)
  }
  inPackage <- function(owner, name) {
    identical(owner, as.name(name)) ||
      (is.call(owner) &&
        length(owner) == 3L &&
        (identical(owner[[1L]], as.name("::")) ||
          identical(owner[[1L]], as.name(":::"))) &&
        identical(owner[[2L]], as.name("dbarts")) &&
        identical(owner[[3L]], as.name(name)))
  }
  if (identical(head[[1L]], as.name("$"))) {
    return(
      identical(head[[3L]], as.name("forest")) &&
        inPackage(head[[2L]], "dbartsForests")
    )
  }
  identical(head[[1L]], as.name(":::")) && inPackage(head, "forest")
}

## The arguments of a call that are written; x[, 1] has one that is not, and
## reading that one as a value is an error.
writtenArguments <- function(expr) {
  args <- as.list(expr)[-1L]
  written <- vapply(
    seq_along(args),
    function(i) !identical(args[[i]], quote(expr = )),
    NA
  )
  args[written]
}

containsForestCall <- function(expr) {
  if (isForestCall(expr)) {
    return(TRUE)
  }
  if (is.call(expr)) {
    for (a in writtenArguments(expr)) {
      if (containsForestCall(a)) return(TRUE)
    }
  }
  FALSE
}

## The cheap guard bart2's multinomial and hurdle.lognormal branches use
## before their own dispatch: neither reaches the shared dbarts() ingestion
## below, so each must refuse a term itself rather than silently walking past
## one into a formula it never expected to contain a forest() call.
formulaHasForestTerm <- function(formula) {
  is.formula(formula) && containsForestCall(formula)
}


## A piece of the caller's code as one line, for a message.
shownCode <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}

## The first forest() call of an expression, reading left to right.
firstForestCall <- function(expr) {
  if (isForestCall(expr)) {
    return(expr)
  }
  if (is.call(expr)) {
    for (a in writtenArguments(expr)) {
      found <- firstForestCall(a)
      if (!is.null(found)) return(found)
    }
  }
  NULL
}

## A door that fits no model of several forests refuses a forest() term by
## name, ahead of its own reading of the formula, which would stop on the
## term with a message naming neither.
refuseForestTerm <- function(formula, caller) {
  if (!formulaHasForestTerm(formula)) {
    return(invisible(NULL))
  }
  stop(
    caller,
    "() does not take a forest() term ('",
    shownCode(firstForestCall(formula)),
    "'): the forests of a model are written in the formula of bart() or ",
    "dbarts(), or in a 'forests' list",
    call. = FALSE
  )
}

## A forest() call's arguments under forest()'s own names, unevaluated. An
## argument forest() does not have is R's own error.
forestCallArguments <- function(call) {
  as.list(match.call(forest, call))[-1L]
}

## The terms a '+' chain joins, in the order written.
plusTerms <- function(expr) {
  if (isBinaryCall(expr, "+")) {
    return(c(plusTerms(expr[[2L]]), plusTerms(expr[[3L]])))
  }
  list(expr)
}

## The basis a crossed operand stands for, as it is written in 'basis =': a
## name, factor() of a name, any other call on columns, or a parenthesized
## sum, which is its members side by side, one column each. NULL where no one
## forest() can be written for it: the operand is itself crossed or holds a
## forest(), a basis's grammar does not take it, or the sum has a member that
## cannot stand beside numeric columns, a factor() call or a column that
## `columnOf`, where the data are at hand, finds to be neither numeric nor
## logical.
crossedOperandBasis <- function(expr, columnOf = NULL) {
  if (containsForestCall(expr)) {
    return(NULL)
  }
  takenAsBasis <- function(basis) {
    tryCatch(
      {
        parseBasisGrammar(basis)
        basis
      },
      error = function(e) NULL
    )
  }
  if (
    is.call(expr) && identical(expr[[1L]], as.name("(")) && length(expr) == 2L
  ) {
    members <- plusTerms(expr[[2L]])
    if (length(members) < 2L) {
      return(crossedOperandBasis(expr[[2L]], columnOf))
    }
    isColumn <- function(member) {
      if (is.name(member)) {
        if (identical(member, as.name("."))) {
          return(FALSE)
        }
        column <- if (!is.null(columnOf)) columnOf(as.character(member))
        return(is.null(column) || is.numeric(column) || is.logical(column))
      }
      is.call(member) &&
        is.name(member[[1L]]) &&
        as.character(member[[1L]]) %not_in%
          c("factor", "as.factor", "ordered", "as.character", "-", ":", "*")
    }
    # a model formula keeps one of two terms alike, so a member written
    # twice has no sum that is a column for each
    if (
      !all(vapply(members, isColumn, NA)) ||
        anyDuplicated(vapply(members, shownCode, "")) > 0L
    ) {
      return(NULL)
    }
    return(takenAsBasis(expr[[2L]]))
  }
  if (
    is.call(expr) &&
      is.name(expr[[1L]]) &&
      as.character(expr[[1L]]) %in% c(":", "*")
  ) {
    return(NULL)
  }
  if (identical(expr, as.name("."))) {
    return(NULL)
  }
  takenAsBasis(expr)
}

## The refusal of a forest() crossed with another term by ':' or '*'.
## `forestSide` is the forest() operand and `otherSide` what it is crossed
## with, both NULL where the forest() lies deeper in the crossing.
refuseCrossedForest <- function(
  expr,
  forestSide = NULL,
  otherSide = NULL,
  columnOf = NULL
) {
  lead <- paste0(
    "'",
    shownCode(expr),
    "': a forest() is not crossed with another term; "
  )
  basis <- if (!is.null(forestSide)) crossedOperandBasis(otherSide, columnOf)
  if (is.null(basis)) {
    stop(
      lead,
      "a forest's multiplier is its 'basis' argument, as ",
      "forest(x1 + x2, basis = z)",
      call. = FALSE
    )
  }
  written <- as.list(forestSide)[-1L]
  given <- tryCatch(
    names(forestCallArguments(forestSide)),
    error = function(e) {
      names(written)
    }
  )
  if ("basis" %in% given) {
    stop(
      lead,
      "its multiplier is its 'basis' argument, which this one already states",
      call. = FALSE
    )
  }
  argumentNames <- names(written)
  if (is.null(argumentNames)) {
    argumentNames <- rep("", length(written))
  }
  arguments <- paste0(
    ifelse(nzchar(argumentNames), paste0(argumentNames, " = "), ""),
    vapply(written, shownCode, "")
  )
  stop(
    lead,
    "a forest's multiplier is its 'basis' argument: write forest(",
    paste(
      c(arguments, paste0("basis = ", shownCode(basis))),
      collapse = ", "
    ),
    ")",
    call. = FALSE
  )
}

## A call of one of `operators` on two operands.
isBinaryCall <- function(expr, operators) {
  is.call(expr) &&
    length(expr) == 3L &&
    is.name(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% operators
}

## The top of a right-hand side with each forest() term replaced by what
## `replace` gives for it, in the order written, or dropped where that is
## NULL. Everything else stays as written, a removal after the forests among
## it, and is shown to `other` first, piece by piece: a piece is whatever the
## walk does not enter, which is where a forest() that is no term of the top
## '+' chain lies. NULL when nothing is left.
replaceForestTerms <- function(expr, replace, other = identity) {
  if (isForestCall(expr)) {
    return(replace(expr))
  }
  if (isBinaryCall(expr, "+")) {
    left <- replaceForestTerms(expr[[2L]], replace, other)
    right <- replaceForestTerms(expr[[3L]], replace, other)
    if (is.null(left)) {
      return(right)
    }
    if (is.null(right)) {
      return(left)
    }
    return(call("+", left, right))
  }
  if (isBinaryCall(expr, "-") && !containsForestCall(expr[[3L]])) {
    left <- replaceForestTerms(expr[[2L]], replace, other)
    if (is.null(left)) {
      return(call("-", expr[[3L]]))
    }
    return(call("-", left, expr[[3L]]))
  }
  other(expr)
}

## Walks 'formula' for forest() terms. A forest() is a term of the right-hand
## side's top-level '+' chain and nothing else: crossed by ':' or '*', at any
## depth, it is refused with the form to write; on the left-hand side, in a
## removal, or anywhere it could only be reached by evaluating an expression,
## it is refused by name. Returns NULL when no forest() is present anywhere,
## leaving the caller's formula untouched; otherwise the forest() calls in
## the order written, `rhs`, the right-hand side as written, and `plain`, the
## right-hand side without them, NULL when nothing is left. What is written
## at the top beside the forests, a removal among it, stays in `plain`.
## `columnOf` gives a column by its name where the data are at hand, for the
## refusal of a crossed forest.
walkFormulaTerms <- function(formula, columnOf = NULL) {
  if (!containsForestCall(formula)) {
    return(NULL)
  }
  hits <- list()

  refuseInside <- function(expr) {
    stop(
      "a forest() term must appear as a top-level additive term, not inside '",
      shownCode(expr),
      "'",
      call. = FALSE
    )
  }
  refuseCrossed <- function(expr) {
    if (!is.call(expr)) {
      return(invisible(NULL))
    }
    if (isBinaryCall(expr, c(":", "*")) && containsForestCall(expr)) {
      left <- expr[[2L]]
      right <- expr[[3L]]
      if (isForestCall(right)) {
        refuseCrossedForest(expr, right, left, columnOf)
      }
      if (isForestCall(left)) {
        refuseCrossedForest(expr, left, right, columnOf)
      }
      refuseCrossedForest(expr)
    }
    for (a in writtenArguments(expr)) {
      refuseCrossed(a)
    }
    invisible(NULL)
  }
  hasResponse <- length(formula) == 3L
  lhs <- if (hasResponse) formula[[2L]] else NULL
  rhs <- if (hasResponse) formula[[3L]] else formula[[2L]]
  if (!is.null(lhs) && containsForestCall(lhs)) {
    stop(
      "a forest() term cannot appear on the left-hand side of a formula: '",
      shownCode(lhs),
      "'",
      call. = FALSE
    )
  }
  refuseCrossed(rhs)
  # every forest() that is not a term of the top '+' chain is refused, before
  # any is taken
  replaceForestTerms(rhs, identity, function(piece) {
    if (containsForestCall(piece)) {
      refuseInside(piece)
    }
    piece
  })
  plain <- replaceForestTerms(rhs, function(hit) {
    hits[[length(hits) + 1L]] <<- hit
    NULL
  })
  list(hits = hits, rhs = rhs, plain = plain)
}

## The pieces the top of a right-hand side adds and takes away, in the order
## written, each list(piece = , removed = ): '+' joins pieces, and what a
## binary or a unary '-' takes away is one removed piece, whatever it holds.
topPieces <- function(expr) {
  if (isBinaryCall(expr, "+")) {
    return(c(topPieces(expr[[2L]]), topPieces(expr[[3L]])))
  }
  if (isBinaryCall(expr, "-")) {
    return(c(
      topPieces(expr[[2L]]),
      list(list(piece = expr[[3L]], removed = TRUE))
    ))
  }
  if (
    is.call(expr) && identical(expr[[1L]], as.name("-")) && length(expr) == 2L
  ) {
    return(list(list(piece = expr[[2L]], removed = TRUE)))
  }
  list(list(piece = expr, removed = FALSE))
}

## A right-hand side with what its top removes left out: the terms it
## writes. NULL when it writes none.
withoutRemovals <- function(expr) {
  if (is.null(expr)) {
    return(NULL)
  }
  kept <- Filter(function(entry) !entry$removed, topPieces(expr))
  if (length(kept) == 0L) {
    return(NULL)
  }
  Reduce(
    function(left, right) call("+", left, right),
    lapply(kept, function(entry) entry$piece)
  )
}

## Whether the top of a right-hand side removes a term: a '-' on anything but
## the intercept's 1 or 0.
removesTerms <- function(expr) {
  if (is.null(expr) || !is.call(expr)) {
    return(FALSE)
  }
  isTerm <- function(removed) {
    !(is.numeric(removed) && length(removed) == 1L && removed %in% c(0, 1))
  }
  any(vapply(
    topPieces(expr),
    function(entry) entry$removed && isTerm(entry$piece),
    NA
  ))
}

## The terms of a right-hand side as R's own terms() reads them, '.' expanded
## over `data` and '-' applied: the predictor terms' labels, the offset()
## calls, and whether the intercept was removed. `response` is the fit's
## left-hand side, which '.' leaves out. `data` is read for '.' alone.
readRhsTerms <- function(expr, response, data, env) {
  rhs <- if (is.null(response)) call("~", expr) else call("~", response, expr)
  class(rhs) <- "formula"
  environment(rhs) <- env
  read <- if ("." %in% all.names(expr) && !is.null(data)) {
    stats::terms(rhs, data = data)
  } else {
    stats::terms(rhs)
  }
  offsets <- attr(read, "offset")
  list(
    labels = attr(read, "term.labels"),
    offsets = if (length(offsets) > 0L) {
      as.list(attr(read, "variables"))[-1L][offsets]
    },
    noIntercept = attr(read, "intercept") == 0L
  )
}

## Whether a right-hand side writes an intercept term, 1 or 0, at the top of
## its '+' and '-' chain; terms() records 0 and - 1 and not a written 1.
writesInterceptTerm <- function(expr) {
  if (is.numeric(expr)) {
    return(length(expr) == 1L && expr %in% c(0, 1))
  }
  if (
    is.call(expr) &&
      is.name(expr[[1L]]) &&
      as.character(expr[[1L]]) %in% c("+", "-", "(")
  ) {
    return(any(vapply(writtenArguments(expr), writesInterceptTerm, NA)))
  }
  FALSE
}

## One forest() term of a formula as a forest() specification: its
## predictors and its basis kept as code, the basis with the formula's
## environment, where its names are looked up after the data's columns, and
## every other argument evaluated there, with the constraint constructors and
## fixed resolved by bare name. A term is no call the caller makes, so
## nothing of it is evaluated before the model is built. `call` is the term
## as written, for messages.
processHit <- function(hit, env) {
  if (numUnnamed(as.list(hit)[-1L]) > 1L) {
    refuseSecondUnnamed()
  }
  arguments <- forestCallArguments(hit)
  basis <- arguments[["basis"]]
  # a single string names its column
  if (!is.null(singleBasisString(basis))) {
    basis <- as.name(basis)
  }
  if (is.language(basis)) {
    basis <- basisCode(basis, env)
  }
  given <- arguments[names(arguments) %not_in% c("vars", "basis")]
  spec <- do.call(
    forest,
    Map(
      function(expr, name) {
        evalInForestVocabulary(
          expr,
          forestConstructors[c(
            "interactions",
            "blocks",
            "fixed",
            "student",
            "invchi",
            "normal"
          )],
          env,
          numbers = name %in% FOREST_NUMBER_ARGUMENTS
        )
      },
      given,
      names(given)
    )
  )
  spec["vars"] <- list(captureForestVars(arguments[["vars"]]))
  spec["basis"] <- list(basis)
  list(call = hit, spec = spec)
}

## A forest() term's predictors read as the right-hand side of a model
## formula of its own, the labels kept on the specification for the fit's
## formula and for the forest's columns. A value written in the term is
## names: each that is a column of the data, or with no data a variable where
## the formula was written, is a term as the name written out is, and brings
## its column to the fit; any other is left in `columns` for the built design
## to resolve, a column a term of several gives among them. A position is
## refused, the columns having no order a formula states.
readForestTerms <- function(entry, response, data, env) {
  vars <- entry$spec$vars
  if (is.null(vars)) {
    return(entry)
  }
  shown <- shownCode(entry$call)
  namedTerms <- function(value, expr) {
    # an empty, missing or repeated name is the built design's to refuse
    if (length(value) == 0L || anyNA(value) || anyDuplicated(value) > 0L) {
      return(value)
    }
    isTerm <- if (is.null(data)) {
      vapply(
        value,
        function(name) {
          found <- get0(name, envir = env)
          !is.null(found) && !is.function(found)
        },
        NA
      )
    } else {
      value %in% names(data)
    }
    forestFormulaTerms(
      expr,
      labels = asTermCode(value[isTerm]),
      columns = value[!isTerm],
      named = TRUE
    )
  }
  refusePosition <- function() {
    stop(
      "'",
      shown,
      "': in a formula a forest's predictors are written as terms, as ",
      "forest(x1 + x2), or named, as forest(c(\"x1\", \"x2\")); a position ",
      "is for a 'forests' list",
      call. = FALSE
    )
  }
  if (!inherits(vars, "dbartsForestTerms")) {
    if (!is.character(vars)) {
      refusePosition()
    }
    entry$spec$vars <- namedTerms(vars, vars)
    return(entry)
  }
  expr <- vars$expr
  if (length(all.vars(expr)) == 0L) {
    # no name in it: a selection written as a value, c("x1", "x2")
    value <- tryCatch(eval(expr, env), error = function(e) NULL)
    if (!is.character(value)) {
      refusePosition()
    }
    entry$spec$vars <- namedTerms(value, expr)
    return(entry)
  }
  if (is.name(expr) && !identical(expr, as.name("."))) {
    name <- as.character(expr)
    inData <- !is.null(data) && name %in% names(data)
    held <- if (!inData) get0(name, envir = env)
    if (inherits(held, "formula")) {
      # a formula held in a variable: its right-hand side, as written
      if (length(held) != 2L) {
        refuseHeldFormula(expr)
      }
      expr <- held[[2L]]
    } else if (is.character(held) && !is.null(data)) {
      # names held in a variable that no column of the data shadows
      entry$spec$vars <- namedTerms(held, held)
      return(entry)
    }
  }
  if (writesInterceptTerm(expr)) {
    stop(
      "'",
      shown,
      "': an intercept term (1, 0 or - 1) is the fit's and no forest's; ",
      "write it beside the forests",
      call. = FALSE
    )
  }
  read <- tryCatch(
    readRhsTerms(expr, response, data, env),
    error = function(e) {
      stop("'", shown, "': ", conditionMessage(e), call. = FALSE)
    }
  )
  if (!is.null(read$offsets)) {
    stop(
      "'",
      shown,
      "': an offset() is the fit's and no forest's; write it beside the ",
      "forests, as ",
      if (is.null(response)) "" else paste0(shownCode(response), " "),
      "~ ",
      shownCode(read$offsets[[1L]]),
      " + forest(...)",
      call. = FALSE
    )
  }
  if (read$noIntercept) {
    stop(
      "'",
      shown,
      "': an intercept term (1, 0 or - 1) is the fit's and no forest's; ",
      "write it beside the forests",
      call. = FALSE
    )
  }
  if (length(read$labels) == 0L) {
    stop(
      "'",
      shown,
      "': its terms leave the forest no predictor to split on",
      call. = FALSE
    )
  }
  entry$spec$vars <- forestFormulaTerms(expr, read$labels)
  entry
}

## Phase 1, from the formula and its environment: walk, refuse, read every
## forest's terms and its basis, and rebuild the fit's own formula from the
## terms. NULL when 'formula' has no
## forest() term, leaving the caller's formula handling untouched. 'family'
## is checked against the multiplier-incompatible set here, for a formula
## with a multiplied forest, at the point each entry point has just resolved
## its own requested token, before any family-specific dispatch (a hazard/aft
## remap, a diversion to bart's own multinomial/ordinal/nbinom/hurdle arcs)
## can make that token unrecoverable or unreachable.
##
## The forest with no basis is the forest with no multiplier: the plain
## terms, or the one forest() written without a basis, and forest 1 wherever
## it is written. Where every forest has a basis they keep the order written.
## `forests` and `basisReads`, each basis as read over every row of the data
## (readFitBasis), are positional against that order; `basisSource` is where
## they were read (formulaBasisSource).
ingestFormulaTerms <- function(formula, family, data) {
  if (!is.formula(formula)) {
    return(NULL)
  }
  walked <- walkFormulaTerms(formula, function(name) {
    if ((is.data.frame(data) || is.list(data)) && name %in% names(data)) {
      data[[name]]
    } else {
      get0(name, envir = environment(formula))
    }
  })
  if (is.null(walked)) {
    return(NULL)
  }

  # a term's own arguments evaluate in the formula's environment, as a
  # hand-written basis = formula already would ("in its own environment");
  # 'subset' below instead resolves in the caller's frame, matching every
  # other model-frame special
  formulaEnv <- environment(formula)
  response <- if (length(formula) == 3L) formula[[2L]] else NULL
  # what '.' expands over, as the fit's own model frame expands it
  termData <- if (is.data.frame(data) || is.list(data)) data else NULL
  written <- lapply(walked$hits, processHit, env = formulaEnv)
  # every basis is read here, against the data the fit was given, the code of
  # one that turns out to state none among them: which forest has a basis
  # decides which is the forest with no multiplier
  basisSource <- NULL
  if (!all(vapply(written, function(entry) is.null(entry$spec$basis), NA))) {
    basisSource <- formulaBasisSource(formula, data)
  }
  written <- lapply(written, function(entry) {
    read <- readFitBasis(entry$spec$basis, basisSource)
    if (is.null(read)) {
      entry$spec["basis"] <- list(NULL)
    } else {
      entry$read <- read
    }
    entry
  })
  multiplied <- !vapply(written, function(entry) is.null(entry$read), NA)
  # a formula whose one forest() has no basis is a single-forest fit, in every
  # family; a multiplier is what these families have no fit for
  if (any(multiplied) && family %in% TERM_UNSUPPORTED_FAMILIES) {
    stop(
      "family \"",
      family,
      "\" does not support a forest() formula term ('",
      deparse(walked$hits[[which(multiplied)[1L]]]),
      "'): an amplitude-coupled fit is ",
      "not defined for it"
    )
  }

  termLabels <- function(vars) {
    if (inherits(vars, "dbartsFormulaTerms")) vars$labels
  }
  joined <- function(terms) {
    Reduce(function(left, right) call("+", left, right), terms)
  }

  # the plain terms the formula writes, whatever it then removes: predictor
  # terms beside a forest() with no basis are two forests with no multiplier
  written <- lapply(
    written,
    readForestTerms,
    response = response,
    data = termData,
    env = formulaEnv
  )
  plainWritten <- withoutRemovals(walked$plain)
  plainWritten <- if (!is.null(plainWritten)) {
    readRhsTerms(plainWritten, response, termData, formulaEnv)$labels
  }
  if (length(plainWritten) > 0L && !all(multiplied)) {
    stop(
      "the formula has plain terms (",
      paste(plainWritten, collapse = " + "),
      ") and a forest() with no basis ('",
      shownCode(written[[which(!multiplied)[1L]]]$call),
      "'), which has two readings: one forest with no multiplier, or a ",
      "forest of its own beside it. Write each forest as a forest(), as ",
      "forest(",
      paste(plainWritten, collapse = " + "),
      ") + ",
      shownCode(written[[which(!multiplied)[1L]]]$call),
      ", or the plain terms inside that forest()",
      call. = FALSE
    )
  }

  # The forest with no basis. Its terms are those of ONE formula, read by
  # terms(): the right-hand side with that forest() replaced, where it
  # stands, by its contents as a group of their own (the call tree keeps
  # them one operand, as parentheses would) and every forest with a basis
  # deleted. With the forest left as plain terms that formula is the plain
  # terms themselves, so the two spellings of a model are one reading and
  # agree whatever is written beside them: a removal before, between or after
  # the forests takes its term from this forest and from no forest with a
  # basis, whose terms are its own. The fit's offset() terms and intercept
  # term are read here too.
  #
  # Written with no first argument that forest is every predictor of the
  # fit, which are the terms of the forests with a basis: those are its
  # contents, so that a removal beside it takes its term from it as from a
  # forest that names them. Its predictors given by value may name columns
  # the fit builds, an indicator of a factor among them, which no formula can
  # be read against before the design exists: beside a removal that is
  # refused, not left with a column the removal was meant to take.
  #
  # Several forests with no basis are read alike, each keeping the terms it
  # names: the formula's removals take a term from whichever names it, and a
  # forest left with none is refused. They stand first, in the order written.
  bare <- which(!multiplied)
  for (index in bare) {
    bareVars <- written[[index]]$spec$vars
    if (is.null(bareVars)) {
      others <- unique(unlist(lapply(written[-index], function(entry) {
        termLabels(entry$spec$vars)
      })))
      if (length(others) > 0L) {
        written[[index]]$spec$vars <- forestFormulaTerms(
          quote(.),
          labels = others,
          named = TRUE
        )
      }
    } else if (
      inherits(bareVars, "dbartsFormulaTerms") &&
        length(bareVars$columns) > 0L &&
        removesTerms(walked$plain)
    ) {
      stop(
        "'",
        shownCode(written[[index]]$call),
        "': '",
        bareVars$columns[1L],
        "' is a column the fit builds, not a column of the data, and what ",
        "the formula removes beside the forest cannot be read against it; ",
        "write the forest's predictors as terms, or leave the removal out",
        call. = FALSE
      )
    }
  }
  position <- 0L
  reduced <- replaceForestTerms(walked$rhs, function(hit) {
    position <<- position + 1L
    vars <- written[[position]]$spec$vars
    if (multiplied[position] || length(termLabels(vars)) == 0L) {
      NULL
    } else if (isTRUE(vars$named)) {
      joined(lapply(vars$labels, str2lang))
    } else {
      vars$expr
    }
  })
  first <- if (!is.null(reduced)) {
    readRhsTerms(reduced, response, termData, formulaEnv)
  }
  leftNone <- function(index) {
    stop(
      "'",
      shownCode(written[[index]]$call),
      "': what the formula removes beside it leaves the forest no ",
      "predictor to split on",
      call. = FALSE
    )
  }
  bareTerms <- if (length(bare) == 1L) termLabels(written[[bare]]$spec$vars)
  if (length(first$labels) == 0L) {
    if (length(bareTerms) > 0L) {
      leftNone(bare)
    }
    if (length(plainWritten) > 0L) {
      stop(
        "the formula removes every plain term it writes (",
        paste(plainWritten, collapse = " + "),
        "), which leaves the forest with no multiplier no predictor to ",
        "split on",
        call. = FALSE
      )
    }
  }

  for (index in bare[length(bare) > 1L]) {
    own <- termLabels(written[[index]]$spec$vars)
    if (length(own) > 0L) {
      kept <- own[own %in% first$labels]
      if (length(kept) == 0L) {
        leftNone(index)
      }
      written[[index]]$spec$vars$labels <- kept
    }
  }
  entries <- if (length(bare) == 1L) {
    if (length(bareTerms) > 0L) {
      written[[bare]]$spec$vars$labels <- first$labels
    }
    c(written[bare], written[-bare])
  } else if (length(bare) > 1L) {
    c(written[bare], written[-bare])
  } else if (length(first$labels) > 0L) {
    plainForest <- forest()
    plainForest$vars <- forestFormulaTerms(reduced, first$labels)
    c(list(list(call = NULL, spec = plainForest)), written)
  } else {
    # every forest has a basis: the order written
    written
  }
  forests <- lapply(entries, function(entry) entry$spec)

  # the fit's predictors in the order of the design: the first forest's terms
  # and then the others' in the order written, each once
  labels <- unique(unlist(lapply(forests, function(spec) {
    termLabels(spec$vars)
  })))
  if (length(labels) == 0L) {
    stop(
      "the formula names no predictors: write them as plain terms or inside ",
      "a forest(), as forest(x1 + x2), or forest(.) for every column of the ",
      "data",
      call. = FALSE
    )
  }
  # the fit's formula: the formula the first forest was read from, as it is
  # written, and after it the terms the forests with a basis add. A fit all
  # of whose forests' terms are among its plain terms so stores the terms of
  # the same formula with no forest() written, and predict asks of new rows
  # what it asks then
  rhs <- joined(c(
    if (!is.null(reduced)) list(reduced),
    lapply(setdiff(labels, first$labels), str2lang)
  ))
  rewritten <- formula
  rewritten[[length(rewritten)]] <- rhs

  list(
    formula = rewritten,
    forests = forests,
    basisReads = lapply(entries, function(entry) entry$read),
    basisSource = basisSource
  )
}

## Phase 2: each forest's predictors become design columns, which exist only
## once dbartsData() has returned. A forest naming every column is the
## unrestricted forest. A formula whose one forest() has no basis and states
## nothing else is the single-forest fit its terms written plainly are, and
## declares no forests.
finalizeTermForests <- function(forests, data) {
  for (index in seq_along(forests)) {
    forests[[index]]["vars"] <- list(resolveForestVars(
      forests[[index]]$vars,
      data,
      allIsNull = TRUE
    ))
  }
  if (length(forests) == 1L && all(vapply(forests[[1L]], is.null, NA))) {
    return(NULL)
  }
  forests
}

## A formula whose one forest() term states its predictors, as terms or as
## names, and nothing else, with those predictors written in its place: the
## single-forest formula it is, for a family that reads its formula before
## any forest could be declared. NULL for every other formula, one with a
## second forest() or with any other argument on the one among them.
loneForestFormula <- function(formula) {
  walked <- tryCatch(walkFormulaTerms(formula), error = function(e) NULL)
  if (length(walked$hits) != 1L) {
    return(NULL)
  }
  hit <- walked$hits[[1L]]
  arguments <- tryCatch(forestCallArguments(hit), error = function(e) NULL)
  if (
    numUnnamed(as.list(hit)[-1L]) > 1L ||
      !identical(names(arguments), "vars")
  ) {
    return(NULL)
  }
  contents <- arguments[["vars"]]
  if (length(all.vars(contents)) == 0L) {
    # names by value, each the term the name written out is
    named <- tryCatch(
      eval(contents, environment(formula)),
      error = function(e) NULL
    )
    if (
      !is.character(named) ||
        length(named) == 0L ||
        anyNA(named) ||
        !all(nzchar(named))
    ) {
      return(NULL)
    }
    contents <- Reduce(
      function(left, right) call("+", left, right),
      lapply(named, as.name)
    )
  } else if (writesInterceptTerm(contents)) {
    return(NULL)
  }
  formula[[length(formula)]] <- replaceForestTerms(walked$rhs, function(hit) {
    contents
  })
  formula
}

## The arguments of a forest() other than its predictors and basis, or NULL
## where it has none.
loneForestOptions <- function(forest) {
  options <- unclass(forest)
  options <- options[!names(options) %in% c("vars", "basis")]
  options <- options[!vapply(options, is.null, NA)]
  if (length(options) > 0L) options
}

## The fitting function's 'n.trees', 'power' and 'base' are the forest with no
## basis's own, so a formula that writes that forest with one of its own
## states one setting twice. `names` are those the fitting function was given.
## Read from the formula as written, nothing evaluated.
refuseGivenTwiceInFormula <- function(formula, names) {
  # what the formula itself refuses is the fitting function's to say, with
  # the data at hand
  walked <- tryCatch(walkFormulaTerms(formula), error = function(e) NULL)
  bare <- list()
  for (hit in walked$hits) {
    args <- tryCatch(forestCallArguments(hit), error = function(e) NULL)
    if (!("basis" %in% names(args))) {
      # a NULL written in the forest, or held by the name it gives, is the
      # name left out
      given <- setdiff(
        intersect(names, names(args)),
        nullWritten(args, names, environment(formula))
      )
      bare[[length(bare) + 1L]] <- list(hit = hit, given = given)
    }
  }
  # beside several, the fitting function's reaches each forest that states
  # none, and is refused only where every one states it
  for (name in names) {
    stating <- vapply(bare, function(entry) name %in% entry$given, NA)
    if (length(bare) > 0L && all(stating)) {
      refuseGivenTwice(
        name,
        paste0("'", shownCode(bare[[1L]]$hit), "'"),
        length(bare)
      )
    }
  }
  invisible(NULL)
}
