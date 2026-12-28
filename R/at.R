## Test rows stated as other rows with some variables changed, at(z = 1 - z).
##
## An at() object holds expressions and no rows. A door that takes rows, predict
## or a fit's 'test', finds the rows the changes are to (atBase), evaluates the
## expressions in them (evaluateAt), which gives the settings, and makes the
## stacked rows, every base row at the first setting, then at the second
## (stackAtRows). Those go to the door's ordinary code, and its result is given
## a margin for the settings, the last (atSettingsMargin).

at <- function(..., data = NULL) {
  force(data)
  frame <- parent.frame()
  matched <- match.call(expand.dots = FALSE)$...
  if (length(matched) == 0L) {
    stop(
      "at() sets no variable; name one and its new value, as in at(z = 1)",
      call. = FALSE
    )
  }
  names <- names(matched)
  if (is.null(names) || !all(nzchar(names))) {
    stop(
      "each change in at() needs the name of the variable it sets, as in ",
      "at(z = 1 - z)",
      call. = FALSE
    )
  }
  repeated <- names[duplicated(names)]
  if (length(repeated) > 0L) {
    stop("at() sets '", repeated[1L], "' twice", call. = FALSE)
  }
  if (inherits(data, "dbartsAt")) {
    stop("'data' in at() must be rows, not another at()", call. = FALSE)
  }
  exprs <- list()
  kept <- list()
  for (i in seq_along(matched)) {
    if (isEmpty(matched[[i]])) {
      stop("at() has no value for '", names[i], "'", call. = FALSE)
    }
    # a wrapper's dots are read where they were written
    written <- recoverForwardedArgument(matched[[i]], frame)
    if (isDotsReference(written$expr)) {
      written$expr <- eval(written$expr, written$env)
    }
    exprs[i] <- list(written$expr)
    kept[[i]] <- keepOutsideNames(written$expr, written$env)
  }
  names(exprs) <- names(kept) <- names
  structure(
    list(exprs = exprs, kept = kept, data = data),
    class = "dbartsAt"
  )
}

isAt <- function(x) inherits(x, "dbartsAt")

## What the names in an expression of at() stand for where it was written, for
## a name that turns out to be no column of the rows: 'values', each variable's
## value then, a function of the user's included; 'functions', each package
## function by its qualified name; and 'absent', the names that were nothing.
keepOutsideNames <- function(expr, env) {
  result <- list(values = list(), functions = list(), absent = character())
  read <- atNamesRead(expr)
  for (name in unique(c(read$variables, read$env))) {
    if (!exists(name, envir = env)) {
      result$absent <- c(result$absent, name)
      next
    }
    value <- get(name, envir = env)
    if (is.function(value) && isPackageCode(value)) {
      result$functions[[name]] <- qualifyFunctionName(as.name(name), env)
    } else {
      result$values[name] <- list(value)
    }
  }
  for (name in read$functions) {
    value <- get0(name, envir = env, mode = "function")
    if (is.null(value)) {
      # the expression may make it itself
      next
    }
    if (isPackageCode(value)) {
      result$functions[[name]] <- qualifyFunctionName(as.name(name), env)
    } else {
      result$values[name] <- list(value)
    }
  }
  result
}

## The names an expression of at() reads: 'variables', 'functions' that it
## calls, 'data' and 'env', those written as .data$x and .env$x, and 'any',
## whether it may read a variable that it does not name.
atNamesRead <- function(expr) {
  data <- env <- character()
  any <- FALSE
  # the code without .data$x and .env$x, which are noted
  strip <- function(x) {
    if (!is.call(x)) {
      if (is.symbol(x) && identical(as.character(x), ".data")) {
        any <<- TRUE
      }
      return(x)
    }
    head <- if (is.symbol(x[[1L]])) as.character(x[[1L]]) else ""
    if (head %in% c("$", "[[") && length(x) == 3L && is.symbol(x[[2L]])) {
      from <- as.character(x[[2L]])
      name <- x[[3L]]
      if (is.character(name) || (head == "$" && is.symbol(name))) {
        if (from == ".data") {
          data <<- c(data, as.character(name))
          return(NULL)
        }
        if (from == ".env") {
          env <<- c(env, as.character(name))
          return(NULL)
        }
      }
    }
    for (i in seq_along(x)) {
      if (!isEmpty(x[[i]])) {
        part <- strip(x[[i]])
        if (is.call(x[[i]])) x[i] <- list(part)
      }
    }
    x
  }
  code <- strip(expr)
  functions <- functionsNamed(code)
  list(
    variables = setdiff(
      expressionDataNames(code),
      c(".data", ".env", namesAssigned(code))
    ),
    functions = functions,
    data = unique(data),
    env = unique(env),
    any = any || any(c(waysByString, waysUnseen, "parse") %in% functions)
  )
}

print.dbartsAt <- function(x, ...) {
  arguments <- paste(names(x$exprs), "=", vapply(x$exprs, atText, ""))
  if (!is.null(x$data)) {
    arguments <- c(
      arguments,
      paste0("data = <", numNewRows(newRows(x$data, "data")), " rows>")
    )
  }
  cat("at(", paste(arguments, collapse = ", "), ")\n", sep = "")
  # what a name stood for is part of what is asked, and is not in the call
  values <- do.call(c, unname(lapply(x$kept, `[[`, "values")))
  values <- values[!duplicated(names(values))]
  plain <- vapply(values, function(v) is.atomic(v) && length(v) == 1L, NA)
  if (any(plain)) {
    cat(
      "with ",
      paste(
        names(values)[plain],
        "=",
        vapply(values[plain], atText, ""),
        collapse = ", "
      ),
      " where the rows have no such column\n",
      sep = ""
    )
  }
  invisible(x)
}

## An expression of at(), or a value given in the place of one, as a person
## would write it.
atText <- function(expr) {
  text <- paste(trimws(deparse(expr, width.cutoff = 500L)), collapse = " ")
  if (nchar(text) > 200L) paste0(substr(text, 1L, 197L), "...") else text
}

## Refuses, for a door that keeps the object, a function of the user's in it,
## which would be kept with whatever its environment holds.
refuseAtFunctions <- function(x) {
  for (kept in x$kept) {
    own <- names(Filter(isOwnFunction, kept$values))
    if (length(own) > 0L) {
      stop(
        "at() calls '",
        own[1L],
        "', a function from no package; a fit or sampler that keeps its test ",
        "rows does not keep the environment that function lives in, so ",
        "compute the values first and give them, or give the at() to predict()",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## Stops with the message in '...' where rows are an at() object, at a door that
## takes none.
refuseAt <- function(x, ...) {
  if (isAt(x)) stop(..., call. = FALSE)
}

## Stops where at() is given as the rows to fit, 'formula' or 'data'.
refuseAtAsData <- function(formula, data) {
  if ((!missing(formula) && isAt(formula)) || (!missing(data) && isAt(data))) {
    stop(
      "at() states test rows, not the rows to fit; give it as 'test', or to ",
      "predict() as 'newdata'",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## The rows at() changes. An environment with
##  n         how many there are, and 'names', their names
##  columns   the variables as the user gave them, by name, dense or sparse; or
##            'matrix', the one matrix of a fit made from a matrix
##  computed  the columns the fit holds of variables its formula computes,
##            log(x), by the names model.frame() gives them
##  pieces    what reads variables besides at() itself (atPieces)
##  tables    the levels of each factor
##  uses      the variables that may be set
##  refused   the variables that may not, by name, with why
##  recover   a function of names that gives the values of variables the fit
##            does not hold, or NULL where there is no way to them
##  others    names that the data had beside those held
##  own       whether these are the fit's own rows
newAtBase <- function(...) {
  base <- list2env(list(...), parent = emptyenv())
  base$found <- list()
  base
}

atBaseNames <- function(base) {
  if (is.null(base$matrix)) names(base$columns) else colnames(base$matrix)
}

## A variable's value for each base row, written out.
atBaseColumn <- function(base, name) {
  if (!is.null(base$matrix)) {
    if (name %in% colnames(base$matrix)) {
      return(as.vector(base$matrix[, name]))
    }
  } else if (name %in% names(base$columns)) {
    return(denseColumn(base$columns[[name]]))
  }
  recoverAtColumns(base, name)
  base$found[[name]]
}

## Finds the values of variables the fit does not hold in the rows its data
## came from, and stops where they are not to be had.
recoverAtColumns <- function(base, names) {
  held <- names(base$found)[!vapply(base$found, is.null, NA)]
  names <- setdiff(names, c(atBaseNames(base), held))
  if (length(names) == 0L) {
    return(invisible(NULL))
  }
  found <- if (!is.null(base$recover)) base$recover(names)
  lacking <- setdiff(names, names(found))
  if (length(lacking) > 0L) {
    computed <- unlist(lapply(base$pieces, function(piece) {
      if (lacking[1L] %in% piece$reads) piece$text
    }))
    stop(
      "at() needs the values of '",
      lacking[1L],
      "', which ",
      base$what,
      if (length(computed) > 0L) {
        paste0(" holds only in '", computed[1L], "'")
      } else {
        " does not hold"
      },
      base$lost,
      if (base$what == "this sampler") {
        c("; add '", lacking[1L], "' to the formula as a term of its own, or")
      } else {
        ";"
      },
      " give the rows as at(..., data = )",
      call. = FALSE
    )
  }
  base$found[names] <- found[names]
  invisible(NULL)
}

## The variables one expression of at() can read, for the values set before it
## in 'set': the base rows' own unless one was set, over what the names stood
## for where it was written.
atMask <- function(base, set, kept) {
  outside <- new.env(parent = baseenv())
  for (name in names(kept$functions)) {
    assign(name, eval(kept$functions[[name]], baseenv()), envir = outside)
  }
  list2env(kept$values, envir = outside)
  for (name in kept$absent) {
    makeActiveBinding(name, atAbsent(name), outside)
  }
  mask <- new.env(parent = outside)
  held <- atBaseNames(base)
  for (name in unique(c(held, base$others))) {
    if (name %not_in% names(set) && nzchar(name)) {
      # found only when read, for it may have to be looked for
      eval(substitute(
        delayedAssign(name, atBaseColumn(base, name), assign.env = mask),
        list(name = name)
      ))
    }
  }
  list2env(set, envir = mask)
  columns <- mask
  assign(
    ".env",
    atPronoun(".env", outside, c(names(kept$values), names(kept$functions))),
    envir = outside
  )
  mask <- new.env(parent = columns)
  assign(
    ".data",
    atPronoun(".data", columns, ls(columns, all.names = TRUE)),
    envir = mask
  )
  mask
}

## What an absent name is bound to: an error when read.
atAbsent <- function(name) {
  force(name)
  function(value) {
    stop(
      "'",
      name,
      "' did not exist when at() was written, and the rows have no column '",
      name,
      "'",
      call. = FALSE
    )
  }
}

## .data and .env in an expression of at(): a name they do not have is an
## error, not the NULL that an environment gives.
atPronoun <- function(label, place, names) {
  structure(
    list(label = label, place = place, names = names),
    class = "dbartsPronoun"
  )
}

pronounValue <- function(x, name) {
  x <- unclass(x)
  if (!is.character(name) || length(name) != 1L || name %not_in% x$names) {
    stop(
      if (x$label == ".data") {
        "the rows at() changes have no column '"
      } else {
        "at() found no value outside its rows for '"
      },
      name,
      "'",
      call. = FALSE
    )
  }
  get(name, envir = x$place, inherits = FALSE)
}

`$.dbartsPronoun` <- function(x, name) pronounValue(x, name)

`[[.dbartsPronoun` <- function(x, i, ...) pronounValue(x, i)

## The settings an at() object gives on its base rows:
##  slots   for each variable set, in order, the values it takes: each one value
##          or one for each base row
##  table   which slot each setting takes, one row a setting and one column a
##          variable
##  labels  the settings' labels
##  reads   the variables each expression reads of the rows
## An expression that reads no variable set before it is evaluated once,
## whatever the settings are; one that does, once for each of their values that
## it reads. Expressions whose variables are not in 'changed' keep the slots of
## 'last', a value of this function's for the same object.
evaluateAt <- function(x, base, last = NULL, changed = NULL) {
  refuseAtNames(x, base)
  names <- names(x$exprs)
  slots <- labels <- reads <- vector("list", length(names))
  names(slots) <- names(labels) <- names(reads) <- names
  isList <- logical(length(names))
  table <- matrix(0L, 1L, 0L)
  for (j in seq_along(names)) {
    expr <- x$exprs[[j]]
    kept <- x$kept[[j]]
    read <- atNamesRead(expr)
    known <- c(atBaseNames(base), base$others, names[seq_len(j - 1L)])
    reads[j] <- list(
      if (read$any) known else intersect(c(read$variables, read$data), known)
    )
    earlier <- which(names[seq_len(j - 1L)] %in% reads[[j]])
    # the settings before it that it tells apart, and which each setting is
    keys <- table[, earlier, drop = FALSE]
    of <- rowKeys(keys)
    keys <- keys[!duplicated(of), , drop = FALSE]
    of <- match(of, unique(of))
    reused <- !is.null(last) &&
      !any(reads[[j]] %in% changed) &&
      !any(names[earlier] %in% changed)
    values <- if (reused) {
      last$values[[j]]
    } else {
      changed <- c(changed, names[j])
      lapply(seq_len(nrow(keys)), function(k) {
        set <- lapply(seq_along(earlier), function(i) {
          a <- earlier[i]
          atWhole(slots[[a]][[keys[k, i]]], base$n)
        })
        names(set) <- names[earlier]
        value <- eval(expr, atMask(base, set, kept))
        refuseAt(
          value,
          "at() cannot hold another at(); it is in '",
          names[j],
          "'"
        )
        value
      })
    }
    lists <- vapply(values, function(v) is.list(v) && !is.data.frame(v), NA)
    where <- function(k) atSettingText(names, slots, labels, earlier, keys[k, ])
    if (any(lists) && !all(lists)) {
      stop(
        "'",
        names[j],
        "' gives settings where ",
        where(which(lists)[1L]),
        " and one value where ",
        where(which(!lists)[1L]),
        call. = FALSE
      )
    }
    isList[j] <- lists[1L]
    counts <- if (isList[j]) lengths(values) else rep(1L, length(values))
    if (any(counts != counts[1L])) {
      other <- which(counts != counts[1L])[1L]
      stop(
        "'",
        names[j],
        "' gives ",
        settingCount(counts[1L]),
        " where ",
        where(1L),
        " and ",
        counts[other],
        " where ",
        where(other),
        "; it must give as many in each",
        call. = FALSE
      )
    }
    count <- counts[1L]
    if (count == 0L) {
      stop("'", names[j], "' in at() is an empty list", call. = FALSE)
    }
    slots[[j]] <- list()
    for (k in seq_along(values)) {
      given <- if (isList[j]) values[[k]] else values[k]
      if (isList[j]) {
        own <- atLabels(given, expr, names[j], base$n)
        labels[[j]] <- c(labels[[j]], own)
      }
      given <- lapply(unname(given), conformAtValue, names[j], base)
      slots[[j]] <- c(slots[[j]], given)
    }
    # the earlier settings run fastest
    V <- nrow(table)
    table <- cbind(
      table[rep(seq_len(V), count), , drop = FALSE],
      rep(count * (of - 1L), count) + rep(seq_len(count), each = V)
    )
    reads[j] <- list(setdiff(reads[[j]], names[seq_len(j - 1L)]))
    attr(slots[[j]], "values") <- values
  }
  values <- lapply(slots, attr, "values")
  slots <- lapply(slots, function(slot) {
    attr(slot, "values") <- NULL
    slot
  })
  dimnames(table) <- list(NULL, names)
  list(
    slots = slots,
    table = table,
    labels = atSettingLabels(x, table, labels, isList),
    reads = reads,
    values = values
  )
}

rowKeys <- function(table) {
  if (ncol(table) == 0L) {
    return(rep("", nrow(table)))
  }
  do.call(paste, lapply(seq_len(ncol(table)), function(j) table[, j]))
}

settingCount <- function(n) paste(n, if (n == 1L) "setting" else "settings")

## One value for each row.
atWhole <- function(value, n) {
  if (NROW(value) == n) value else rowsOf(value, rep_len(1L, n))
}

## The earlier settings a message speaks of, "z = 0, w = 3".
atSettingText <- function(names, slots, labels, which, slot) {
  paste(
    vapply(
      seq_along(which),
      function(i) {
        j <- which[i]
        label <- labels[[j]][slot[i]]
        paste(names[j], "=", if (is.null(label)) "(its new value)" else label)
      },
      ""
    ),
    collapse = ", "
  )
}

## Stops for a variable that at() cannot set.
refuseAtNames <- function(x, base) {
  for (name in names(x$exprs)) {
    why <- base$refused[[name]]
    if (!is.null(why)) {
      stop("at() cannot set '", name, "', ", why, call. = FALSE)
    }
    if (name %not_in% base$uses) {
      stop(
        "at() sets '",
        name,
        "', which ",
        base$what,
        " does not use",
        if (length(base$uses) == 0L) {
          ": its predictors have no names"
        },
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## The labels of one list of settings: the names of its elements, and for one
## with none its value, or its expression where it has a value for each row.
atLabels <- function(values, expr, name, n) {
  labels <- names(values)
  if (is.null(labels)) {
    labels <- rep("", length(values))
  }
  labels[is.na(labels)] <- ""
  written <- if (is.call(expr) && identical(expr[[1L]], quote(list))) {
    as.list(expr)[-1L]
  }
  if (length(written) != length(values)) {
    written <- NULL
  }
  for (i in which(labels == "")) {
    value <- values[[i]]
    labels[i] <- if (is.atomic(value) && length(value) == 1L) {
      as.character(if (is.factor(value)) as.character(value) else value)
    } else if (!is.null(written)) {
      atText(written[[i]])
    } else {
      as.character(i)
    }
  }
  labels[is.na(labels)] <- "NA"
  repeated <- labels[duplicated(labels)]
  if (length(repeated) > 0L) {
    stop(
      "the settings of '",
      name,
      "' repeat the label \"",
      repeated[1L],
      "\"; give them different names, as in ",
      name,
      " = list(a = , b = )",
      call. = FALSE
    )
  }
  labels
}

atSettingLabels <- function(x, table, labels, isList) {
  if (!any(isList)) {
    texts <- paste(names(x$exprs), "=", vapply(x$exprs, atText, ""))
    return(paste(texts, collapse = ", "))
  }
  listed <- which(isList)
  if (length(listed) == 1L) {
    return(labels[[listed]][table[, listed]])
  }
  do.call(
    paste,
    c(
      lapply(listed, function(j) {
        paste(names(x$exprs)[j], "=", labels[[j]][table[, j]])
      }),
      sep = ", "
    )
  )
}

## A value of at() in the kind the rows' own column is of, one value or one for
## each base row: a factor's by label, and a number for a number.
conformAtValue <- function(value, name, base) {
  value <- if (is.function(value) || is.null(value) || is.language(value)) {
    stop(
      "'",
      name,
      "' in at() is ",
      if (is.null(value)) "NULL" else paste("a", class(value)[1L]),
      ", not a value for the rows",
      call. = FALSE
    )
  } else {
    rowValues(value, base$n)
  }
  size <- NROW(value)
  if (is.list(value) || size %not_in% c(1L, base$n)) {
    stop(
      "'",
      name,
      "' in at() has ",
      size,
      " values; give one, or one for each of the ",
      base$n,
      " rows",
      if (is.null(dim(value)) && size > 1L) {
        paste0(
          ", or a list to try each on every row, ",
          name,
          " = as.list(...)"
        )
      },
      call. = FALSE
    )
  }
  isLabels <- is.factor(value) || is.character(value)
  table <- base$tables[[name]]
  if (is.null(table) && isLabels) {
    if (name %in% base$numeric) {
      stop(labelsForNumberMessage(name, "at()"), call. = FALSE)
    }
    # one that the rows hold only by what is computed of it
    table <- levels(atColumnLike(base, name))
  }
  if (is.null(table)) {
    if (is.factor(value)) {
      value <- as.character(value)
    } else if (is.null(dim(value))) {
      names(value) <- NULL
    }
    return(value)
  }
  if (is.logical(value) && !all(is.na(value)) && "TRUE" %in% table) {
    value <- as.character(value)
    isLabels <- TRUE
  }
  if (!isLabels && !all(is.na(value))) {
    stop(numbersForFactorMessage(name, "at()"), call. = FALSE)
  }
  value <- as.character(value)
  unseen <- unique(value[!is.na(value) & value %not_in% table])
  if (length(unseen) > 0L) {
    stop(
      "at() sets '",
      name,
      "' to ",
      quotedLevelList(unseen),
      ", not a level it had in the training data: ",
      quotedLevelList(table),
      call. = FALSE
    )
  }
  value
}

## A variable's column in the base rows, for its kind; NULL where there is none
## or it is not to be had.
atColumnLike <- function(base, name) {
  if (!is.null(base$matrix)) {
    return(NULL)
  }
  if (name %in% names(base$columns)) {
    like <- base$columns[[name]]
    # one level of a sparse factor has them all
    return(
      if (methods::is(like, "sparseFactor")) {
        sparseFactorToFactor(like[0L])
      } else {
        like
      }
    )
  }
  if (name %not_in% names(base$found) && !is.null(base$recover)) {
    base$found[name] <- list(base$recover(name)[[name]])
  }
  base$found[[name]]
}

## A variable at every setting, stacked, in the kind of the rows' own column.
stackAtColumn <- function(base, settings, name) {
  slots <- settings$slots[[name]][settings$table[, name]]
  whole <- lapply(slots, atWhole, base$n)
  like <- if (name %in% names(base$columns) || is.character(whole[[1L]])) {
    atColumnLike(base, name)
  }
  if (length(dim(whole[[1L]])) == 2L) {
    value <- do.call(rbind, whole)
    dimnames(value) <- if (is.matrix(like)) list(NULL, colnames(like))
    return(value)
  }
  value <- do.call(c, whole)
  if (is.factor(like)) {
    # rows given apart may declare fewer levels than the fit had
    value <- factor(
      value,
      levels = union(levels(like), value[!is.na(value)]),
      ordered = is.ordered(like)
    )
  } else if (is.logical(like) && is.character(value)) {
    value <- as.logical(value)
  } else if (is.matrix(like)) {
    value <- matrix(value, ncol = 1L, dimnames = list(NULL, colnames(like)))
  }
  value
}

## The stacked rows, those a user would write by hand, with the attribute
## "atRows":
##  n, settings, names  the base rows' number and names, and the settings
##  computed  the columns that stand as the fit has them, read by the names
##            model.frame() gives them (readTermColumns)
##  own       what the base rows bring that no setting changes, or is made of
##            the settings' own values: atOwnValues
## 'read' names variables to put in whether or not the fit reads them.
stackAtRows <- function(base, settings, read = character()) {
  set <- names(settings$slots)
  index <- rep(seq_len(base$n), nrow(settings$table))
  computed <- character()
  if (is.null(base$matrix)) {
    # what is computed of a variable set is computed again, of its variables
    again <- touchedPieces(base, set)
    needed <- unlist(lapply(base$pieces[again], `[[`, "reads"))
    needed <- setdiff(unique(c(needed, read)), c(set, names(base$columns)))
    if (base$own) {
      recoverAtColumns(base, needed)
    }
    needed <- intersect(needed, names(base$found))
    columns <- c(base$columns, base$found[needed])
    rows <- lapply(columns[setdiff(names(columns), set)], stackColumn, index)
    # in the fit's order, which the rows of a data frame are read by
    rows[set] <- lapply(set, stackAtColumn, base = base, settings = settings)
    rows <- rows[c(
      intersect(names(columns), names(rows)),
      setdiff(names(rows), names(columns))
    )]
    kept <- setdiff(names(base$computed), names(base$pieces)[again])
    computed <- setdiff(kept, names(rows))
    rows[computed] <- lapply(base$computed[computed], stackColumn, index)
    rows <- structure(
      rows,
      class = "data.frame",
      row.names = .set_row_names(length(index))
    )
  } else {
    rows <- base$matrix[index, , drop = FALSE]
    for (name in intersect(set, colnames(rows))) {
      rows[, name] <- stackAtColumn(base, settings, name)
    }
    rownames(rows) <- NULL
  }
  attr(rows, "atRows") <- list(
    n = base$n,
    names = base$names,
    labels = settings$labels,
    computed = computed
  )
  rows
}

stackColumn <- function(column, index) {
  if (isSparseDataFrameColumn(column)) {
    subsetSparseColumn(column, index)
  } else {
    rowsOf(column, index)
  }
}

## Which of the things that read variables read one that is set.
touchedPieces <- function(base, set) {
  vapply(base$pieces, function(piece) any(piece$reads %in% set), NA)
}

## Each thing that reads variables of a data object, by the name its column has
## in the rows: 'text', it as a person would write it; 'reads', the variables;
## 'kind', which of the fit's parts it is.
atPieces <- function(data, forests, trials.response) {
  pieces <- list()
  terms <- predictorAttr(data, "terms")
  if (!is.null(terms)) {
    names <- modelFrameNames(terms)
    kinds <- rep("predictor", length(names))
    kinds[attr(terms, "offset")] <- "offset"
    pieces <- lapply(seq_along(names), function(i) {
      list(
        text = names[i],
        reads = setdiff(columnsRead(terms, i), attr(terms, "needs")$held),
        kind = kinds[i]
      )
    })
    names(pieces) <- names
  }
  argument <- function(name) {
    record <- dataWritten(data, name)
    if (is.null(record) || isTRUE(record$matrix)) {
      return(NULL)
    }
    list(list(
      text = record$text,
      reads = setdiff(record$needs$columns[[1L]], record$needs$held),
      kind = paste0("(", name, ")")
    ))
  }
  pieces <- c(
    pieces,
    "(offset)" = argument("offset"),
    "(weights)" = argument("weights")
  )
  for (index in seq_along(forests)) {
    terms <- basisTerms(forests[[index]]@basis.term)
    if (!is.null(terms)) {
      pieces[[paste0("(basis ", index, ")")]] <- list(
        text = forests[[index]]@basis.term$label,
        reads = setdiff(columnsRead(terms), attr(terms, "needs")$held),
        kind = "basis"
      )
    }
  }
  if (!is.null(trials.response)) {
    pieces[["(trials)"]] <- list(
      text = deparse1(trials.response[[2L]]),
      reads = all.vars(trials.response),
      kind = "trials"
    )
  }
  pieces
}

## The rows a data object holds, as the base of at(). 'forests' are the model's,
## for their bases; 'trials.response' the response of a fit to counts; 'subjects'
## whether a hazard fit's rows are to be its subjects', and not each subject's
## periods; 'getData' gives the data the object was made from (atStoredData), or
## is NULL; 'what' names whose rows these are.
atBaseOfData <- function(
  data,
  forests = list(),
  trials.response = NULL,
  subjects = FALSE,
  getData = NULL,
  what = "this fit"
) {
  layout <- data@layout
  held <- decodeHeldFrame(data, as.given = TRUE)
  names <- dataRowNames(data, "train")
  rows <- unit <- NULL
  unitNames <- names
  if (isTRUE(layout$hazard)) {
    # a subject's rows are together, its first period's first
    period <- if (identical(layout$kind, "matrix")) {
      held[["x"]][, ncol(held[["x"]])]
    } else {
      held[["period"]]
    }
    first <- which(period == 1)
    unitNames <- names[first]
    if (subjects) {
      rows <- first
      names <- unitNames
      held <- held[rows, names(held) != "period", drop = FALSE]
    } else {
      unit <- cumsum(period == 1)
    }
  }
  n <- nrow(held)
  matrix <- NULL
  if (identical(layout$kind, "matrix")) {
    matrix <- held[["x"]]
    if (isTRUE(layout$hazard) && subjects) {
      matrix <- matrix[, -ncol(matrix), drop = FALSE]
    }
    held <- held["x"]
  } else {
    held <- unclass(held)
    attributes(held) <- list(names = names(held))
  }
  pieces <- atPieces(data, forests, trials.response)
  terms <- predictorAttr(data, "terms")
  response <- character()
  if (is.null(terms)) {
    predictors <- if (is.null(matrix)) {
      predictorDataNames(predictorShape(data))
    } else {
      colnames(matrix)
    }
    predictors <- as.character(predictors)
    columns <- held[names(held) %in% predictors]
    computed <- list()
  } else {
    isPredictor <- vapply(pieces, `[[`, "", "kind") == "predictor"
    variables <- as.list(attr(terms, "variables"))[-1L]
    plain <- vapply(variables, is.name, NA)
    predictors <- as.character(variables[plain])
    # the sparse columns are none of the terms' variables
    predictors <- unique(c(predictors, sparsePredictorNames(data)))
    if (isTRUE(layout$hazard) && !subjects) {
      predictors <- c(predictors, "period")
    }
    columns <- held[names(held) %in% predictors]
    computed <- held[names(held) %in% names(pieces)[isPredictor]]
    computed <- computed[!names(computed) %in% predictors]
    response <- all.vars(attr(terms, "response.variable"))
  }
  uses <- unique(c(
    setdiff(predictors, if (isTRUE(layout$hazard)) "period"),
    unlist(lapply(pieces[names(pieces) != "(trials)"], `[[`, "reads"))
  ))
  refused <- list()
  for (name in setdiff(response, uses)) {
    refused[[name]] <- if (length(response) > 1L) {
      "a variable of the response"
    } else {
      "the response"
    }
  }
  if (isTRUE(layout$hazard)) {
    refused[["period"]] <- "which a hazard fit makes of the times"
  }
  # by predictor, and none where a factor is in indicator columns
  levels <- predictorAttr(data, "factor.levels")
  if (!is.null(levels)) {
    names(levels) <- colnames(dataPredictors(data))
  }
  tables <- lapply(names(columns), function(name) {
    column <- columns[[name]]
    if (is.factor(column)) {
      levels(column)
    } else if (is.character(column)) {
      levels[[name]]
    } else if (methods::is(column, "sparseFactor")) {
      levels(sparseFactorToFactor(column))
    }
  })
  names(tables) <- names(columns)
  base <- newAtBase(
    n = n,
    names = names,
    columns = columns,
    matrix = matrix,
    computed = computed,
    pieces = pieces,
    tables = tables[!vapply(tables, is.null, NA)],
    numeric = names(columns)[vapply(columns, is.numeric, NA)],
    uses = uses,
    refused = refused,
    others = setdiff(data@frame.columns, names(columns)),
    what = what,
    lost = "",
    own = TRUE,
    rows = rows,
    unit = unit,
    unitNames = unitNames
  )
  base$recover <- atRecover(data, forests, base, getData)
  base
}

## How the variables that a data object does not hold are found for its rows:
## the values it kept of those outside its data, then the data its call names,
## where they are still the data it was made from.
atRecover <- function(data, forests, base, getData) {
  force(base)
  kept <- c(
    predictorAttr(data, "outside.values"),
    dataWritten(data, "offset")$training,
    do.call(c, lapply(forests, function(f) f@basis.term$training))
  )
  kept <- kept[!duplicated(names(kept))]
  total <- if (is.null(data@rows)) NULL else data@rows.total
  numUnits <- if (is.null(base$unit)) base$n else max(base$unit)
  # the values at the base rows, given those that all the data's rows had
  cut <- function(value, rowNames = NULL) {
    if (!is.null(total)) {
      value <- if (NROW(value) == total) rowsOf(value, data@rows)
    } else if (NROW(value) != numUnits) {
      index <- match(base$unitNames, rowNames)
      isWhole <- length(index) == numUnits && !anyNA(index)
      value <- if (isWhole) rowsOf(value, index)
    }
    if (!is.null(value) && !is.null(base$unit)) {
      value <- rowsOf(value, base$unit)
    }
    value
  }
  base$cut <- cut
  source <- NULL
  read <- function() {
    if (is.null(source)) {
      source <<- list(columns = NULL)
      given <- if (is.null(getData)) FALSE else getData()
      if (isFALSE(given)) {
        base$lost <- if (!is.null(getData)) {
          ", and the data its call names cannot be read here"
        }
        return(NULL)
      }
      rows <- given[[1L]]
      if (is.null(rows)) {
        return(NULL)
      }
      rowNames <- if (is.data.frame(rows)) rownames(rows)
      get <- function(name) {
        value <- if (is.environment(rows)) {
          get0(name, envir = rows)
        } else if (is.list(rows)) {
          .subset2(rows, name)
        }
        if (!is.null(value)) cut(ordinaryValues(denseColumn(value)), rowNames)
      }
      same <- vapply(
        names(base$columns),
        function(name) {
          here <- get(name)
          !(name %in% data@frame.columns) ||
            sameAtValues(here, denseColumn(base$columns[[name]]))
        },
        NA
      )
      if (!all(same)) {
        base$lost <- paste0(
          ", and the data its call names are no longer those it was made from"
        )
        return(NULL)
      }
      source <<- list(columns = get)
    }
    source$columns
  }
  function(names) {
    found <- list()
    for (name in names) {
      value <- if (name %in% names(kept)) {
        cut(kept[[name]])
      } else {
        get <- read()
        if (!is.null(get)) get(name)
      }
      if (!is.null(value)) {
        found[[name]] <- value
      }
    }
    found
  }
}

sameAtValues <- function(given, held) {
  if (is.null(given) || NROW(given) != NROW(held)) {
    return(FALSE)
  }
  if (is.numeric(held) || is.logical(held)) {
    if (is.factor(given) || is.character(given)) {
      return(FALSE)
    }
    given <- as.double(as.matrix(given))
    held <- as.double(as.matrix(held))
  } else {
    given <- as.character(given)
    held <- as.character(held)
  }
  identical(is.na(given), is.na(held)) && all(given == held, na.rm = TRUE)
}

## The data that a fit's call names, for atRecover: list(value), or FALSE where
## it cannot be had.
atStoredData <- function(object, env) {
  if (is.null(object[["call"]])) {
    return(NULL)
  }
  get <- pdbart.storedData(object, env)
  function() {
    given <- get()
    if (is.null(given)) list(NULL) else given
  }
}

## The rows given in at(data = ), 'at', as a base: what a fit's own rows say of
## the variables, and the rows' own columns and names.
atBaseOfRows <- function(at, own) {
  rows <- asNumericPredictors(newRows(at$data, "data"))
  if (is.data.frame(rows)) {
    needed <- intersect(names(own$columns), own$uses)
    lacking <- setdiff(needed, c(names(rows), names(at$exprs)))
    if (is.null(own$matrix) && length(lacking) > 0L) {
      stop(
        "'data' in at() has no column '",
        lacking[1L],
        "', which ",
        own$what,
        " needs",
        call. = FALSE
      )
    }
  } else if (length(own$tables) > 0L) {
    stop(
      "'data' in at() is a matrix or a vector, and ",
      own$what,
      " has '",
      names(own$tables)[1L],
      "', whose values are labels; give a data frame",
      call. = FALSE
    )
  }
  base <- list2env(as.list(own), parent = emptyenv())
  base$matrix <- base$recover <- NULL
  base$columns <- base$computed <- base$found <- list()
  base$others <- character()
  base$own <- FALSE
  if (is.data.frame(rows)) {
    base$names <- observationRowNames(rows)
    base$n <- nrow(rows)
    base$columns <- structure(
      unclass(rows),
      row.names = NULL,
      unnamed = NULL,
      names = names(rows)
    )
    attributes(base$columns) <- list(names = names(rows))
  } else {
    if (is.null(dim(rows))) {
      rows <- matrix(rows, 1L, dimnames = list(NULL, names(rows)))
    }
    base$names <- rownames(rows)
    base$n <- nrow(rows)
    base$matrix <- rows
  }
  base
}

## An argument that has a value for each row, as at() takes it beside the
## settings: one value for each base row stands in every setting. Where a matrix
## has no meaning of its own, 'grid', one with a row for each base row and a
## column for each setting holds every value.
atPerRow <- function(value, base, settings, grid = FALSE) {
  V <- nrow(settings$table)
  if (is.null(value) || is.function(value)) {
    return(value)
  }
  if (is.list(value) && !is.data.frame(value)) {
    value[] <- lapply(value, atPerRow, base, settings, grid)
    return(value)
  }
  if (grid && identical(dim(value), c(base$n, V))) {
    return(as.vector(as.matrix(value)))
  }
  value <- rowValues(value, base$n)
  if (NROW(value) == base$n && base$n > 1L) {
    rowsOf(value, rep(seq_len(base$n), V))
  } else {
    value
  }
}

## The offset of the stacked rows of a data object's own rows, as predict forms
## that of new rows: each of the 'offset' argument and the formula's offset()
## terms is evaluated in the settings where it reads a variable set, and is the
## base rows' own where it reads none. 'total' is the offset at the base rows;
## 'offset', given for these rows, is added, or stands in for an argument that
## has values for the training rows alone or, where it 'replaces', for any.
atOwnOffset <- function(
  data,
  total,
  base,
  settings,
  rows,
  offset,
  replaces = FALSE
) {
  index <- rep(seq_len(base$n), nrow(settings$table))
  stack <- function(value) {
    if (length(value) > 1L) value[index] else value
  }
  set <- names(settings$slots)
  pieces <- base$pieces
  kinds <- vapply(pieces, `[[`, "", "kind")
  again <- touchedPieces(base, set)
  argument <- dataWritten(data, "offset")
  hasTerms <- any(kinds == "offset")
  termsAgain <- any(again[kinds == "offset"])
  argumentAgain <- any(again[kinds == "(offset)"])
  offset <- valuePerRow(offset, "offset", length(index))
  if (is.null(offset) && !termsAgain && !argumentAgain && !replaces) {
    return(stack(total))
  }
  x <- dataPredictors(data)
  # the base rows' values of the formula's terms and of the argument
  termsHere <- function() {
    if (!hasTerms) {
      return(NULL)
    }
    reads <- unlist(lapply(pieces[kinds == "offset"], `[[`, "reads"))
    formulaTermOffset(x, atBaseFrame(base, reads), "test")
  }
  argumentHere <- function() {
    if (is.null(argument)) {
      return(NULL)
    }
    if (!hasTerms) {
      return(total)
    }
    if (length(argument$needs$held) == 0L) {
      return(evaluateOffsetArgument(
        argument,
        atBaseFrame(base, argument$needs$columns[[1L]])
      ))
    }
    # as given, where it was kept, for the difference may round
    given <- tryCatch(
      as.double(eval(
        argument$formula[[2L]],
        storedValues(argument$needs, baseenv(), argument$training)
      )),
      error = function(e) NULL
    )
    if (length(given) > 1L) {
      given <- base$cut(given)
    }
    if (is.null(given)) total - termsHere() else given
  }
  share <- if (replaces) {
    NULL
  } else if (argumentAgain) {
    evaluateOffsetArgument(argument, rows)
  } else if (is.null(offset) || length(argument$needs$held) == 0L) {
    stack(argumentHere())
  }
  if (isFALSE(share)) {
    refuseOffsetElsewhere(argument, "at()", "give an 'offset' for them")
  }
  offset <- addOffsetShares(share, offset, "offset", "newdata")
  terms <- if (termsAgain) {
    formulaTermOffset(x, rows, "newdata")
  } else if (hasTerms) {
    if (is.null(argument)) stack(total) else stack(termsHere())
  }
  addOffsetShares(terms, offset, "offset", "newdata")
}

## The base rows' values of some variables, as a data frame.
atBaseFrame <- function(base, names) {
  recoverAtColumns(base, names)
  names <- unique(names)
  columns <- lapply(names, atBaseColumn, base = base)
  names(columns) <- names
  structure(
    columns,
    class = "data.frame",
    row.names = .set_row_names(base$n)
  )
}

## What a reader of new rows finds of the settings' rows where at() has brought
## it with them, 'offset', 'weights' or 'trials', as list(value); NULL where it
## brought none, and for rows that a user gave.
atOwn <- function(rows, name) {
  own <- attr(rows, "atRows", exact = TRUE)$own
  if (name %in% names(own)) own[name]
}

## The rows with what at() brought, where a step has made new ones of them.
keepAtRows <- function(rows, from) {
  attr(rows, "atRows") <- attr(from, "atRows", exact = TRUE)
  rows
}

## A result for stacked rows with the rows' margin parted into the base rows and
## the settings, which go last, or where not 'last' right after the rows. The
## rows' margin is the first, or the one 'trailing' places before the last. 'at'
## is the record the rows carried (stackAtRows, atRecord); its 'periods', the
## slowest of the rows' margin, stay in the rows. An "s" attribute is laid out as
## the value is.
atSettingsMargin <- function(x, at, first = FALSE, trailing = 0L, last = TRUE) {
  s <- attr(x, "s")
  d <- dim(x)
  dn <- dimnames(x)
  if (is.null(d)) {
    d <- length(x)
    dn <- NULL
  }
  if (is.null(dn)) {
    dn <- vector("list", length(d))
  }
  margin <- if (first) 1L else length(d) - trailing
  V <- length(at$labels)
  K <- if (is.null(at$periods)) 1L else at$periods
  before <- seq_len(margin - 1L)
  after <- seq_len(length(d) - margin) + margin
  rows <- d[margin] / V
  names(x) <- NULL
  # the rows, the settings and any periods, then the settings where they go
  dim(x) <- c(d[before], rows / K, V, if (K > 1L) K, d[after])
  periods <- if (K > 1L) margin + 2L
  after.now <- after + 1L + length(periods)
  order <- c(before, margin, periods)
  order <- if (last) {
    c(order, after.now, margin + 1L)
  } else {
    c(order, margin + 1L, after.now)
  }
  if (is.unsorted(order)) {
    x <- aperm(x, order)
  }
  names <- atRowNames(at)
  if (last) {
    dim(x) <- c(d[before], rows, d[after], V)
    dimnames(x) <- c(dn[before], list(names), dn[after], list(at$labels))
  } else {
    dim(x) <- c(d[before], rows, V, d[after])
    dimnames(x) <- c(dn[before], list(names), list(at$labels), dn[after])
  }
  if (!is.null(s)) {
    attr(x, "s") <- atSettingsMargin(s, at, first, trailing, last)
  }
  x
}

## The names of the rows of a result whose settings have a margin of their own.
atRowNames <- function(at) {
  if (is.null(at$periods) || is.null(at$names)) {
    at$names
  } else {
    make.unique(rep(as.character(at$names), times = at$periods))
  }
}

## The result without the base rows that are missing in every setting, which
## na.omit leaves out. 'margin' is the rows'.
dropAtRows <- function(x, margin, keep) {
  s <- attr(x, "s")
  indices <- rep(list(TRUE), length(dim(x)))
  indices[[margin]] <- keep
  x <- do.call(`[`, c(list(x), indices, list(drop = FALSE)))
  if (!is.null(s)) {
    attr(x, "s") <- dropAtRows(s, margin, keep)
  }
  x
}

## predict for an at() object, for the method 'method' of the class: the method
## at the stacked rows, whose result gets the settings' margin. 'env' is where
## predict was called, 'given' the method's arguments that have a value for each
## row, and '...' its others. 'trailing' is as for atSettingsMargin.
predictAt <- function(
  method,
  object,
  x,
  given,
  ...,
  type,
  na.action = NULL,
  ci.level = NULL,
  trailing = 0L,
  env
) {
  subjects <- identical(type, "survival")
  parts <- atParts(object)
  own <- atBaseOfFit(object, parts, subjects, env)
  base <- if (is.null(x$data)) own else atBaseOfRows(x, own)
  settings <- evaluateAt(x, base)
  # an offset of a column for each category is no grid
  grids <- c("weights", if (!inherits(object, "bartMultinomial")) "offset")
  given <- Map(
    function(value, name) atPerRow(value, base, settings, name %in% grids),
    given,
    names(given)
  )
  rows <- stackAtRows(base, settings)
  if (inherits(object, "rbart") && is.null(given$group.by)) {
    given$group.by <- atGroups(object, base, settings, rows, env)
  }
  if (base$own) {
    index <- rep(seq_len(base$n), nrow(settings$table))
    category <- dataCategoryOffset(atSampler(parts[[1L]])$data)
    if (!is.null(category)) {
      if (is.null(given$offset)) {
        given$offset <- category[index, , drop = FALSE]
      }
    } else if (type != "forest") {
      rows <- atWithOffset(rows, parts, base, settings, given$offset)
      given["offset"] <- list(NULL)
    }
    if (type == "ppd" && is.null(given$weights)) {
      rows <- atWithWeights(rows, object, parts[[1L]], base, settings)
    }
    if (fitIsCoupled(object) && type != "forest" && is.null(given$bases)) {
      given$bases <- atOwnBases(object, base, settings, rows)
    }
  }
  at <- attr(rows, "atRows")
  V <- length(at$labels)
  out <- NULL
  arguments <- c(list(object, rows), given, list(type = type, ...))
  if (!is.null(ci.level)) {
    arguments$ci.level <- ci.level
  }
  if ("na.action" %in% names(formals(method))) {
    # a row that one setting leaves missing is NA in that setting alone, and one
    # that every setting does is left out where na.action leaves rows out
    act <- resolvePredictNaAction(na.action)
    arguments$na.action <- if (
      identical(act, stats::na.pass) || identical(act, stats::na.fail)
    ) {
      act
    } else {
      function(object, ...) {
        kept <- act(object, ...)
        dropped <- which(rownames(object) %not_in% rownames(kept))
        if (length(dropped) > 0L) {
          if (!inherits(attr(kept, "na.action"), "exclude")) {
            out <<- seq_len(nrow(object)) %in% dropped
          }
          attr(kept, "na.action") <- structure(dropped, class = "exclude")
        }
        kept
      }
    }
  }
  result <- do.call(method, arguments, quote = TRUE)
  first <- !is.null(ci.level)
  result <- atSettingsMargin(result, at, first, trailing)
  if (!is.null(out)) {
    keep <- rowSums(matrix(out, base$n, V)) < V
    if (!all(keep)) {
      margin <- if (first) 1L else length(dim(result)) - trailing - 1L
      result <- dropAtRows(result, margin, keep)
    }
  }
  result
}

## The fits that a fit is made of, one or a hurdle's two, the one with every row
## first.
atParts <- function(object) {
  if (inherits(object, "bartHurdle")) {
    object[c("zero", "positive")]
  } else {
    list(object)
  }
}

## The sampler of a fit, the first chain's of an rbart fit.
atSampler <- function(part) {
  if (is.list(part$fit)) part$fit[[1L]] else part$fit
}

## A fit's rows as the base of at().
atBaseOfFit <- function(object, parts, subjects, env) {
  bases <- lapply(parts, function(part) {
    sampler <- atSampler(part)
    atBaseOfData(
      sampler$data,
      sampler$model@forests,
      object[["trials.response"]],
      subjects,
      atStoredData(object, env)
    )
  })
  base <- bases[[1L]]
  # a hurdle's parts may read different variables; the zero part has the rows
  for (other in bases[-1L]) {
    more <- setdiff(names(other$pieces), names(base$pieces))
    base$pieces <- c(base$pieces, other$pieces[more])
    base$uses <- union(base$uses, other$uses)
    base$refused <- base$refused[!names(base$refused) %in% base$uses]
    base$others <- union(base$others, setdiff(other$uses, atBaseNames(base)))
  }
  if (inherits(object, "rbart")) {
    base <- withAtGroups(base, object)
  }
  base
}

## The stacked rows with their offset, as each part's reader of new rows takes it
## (atOwn).
atWithOffset <- function(rows, parts, base, settings, offset) {
  if (length(parts) > 1L) {
    given <- splitHurdleOffset(offset)
  }
  own <- list()
  for (index in seq_along(parts)) {
    part <- parts[[index]]
    data <- atSampler(part)$data
    name <- "offset"
    total <- dataOffset(data)
    if (length(parts) > 1L) {
      name <- names(parts)[index]
      offset <- given[[name]]
      if (name == "positive") {
        # its test rows begin with the training rows, which are not all its own
        total <- part[["offset.test"]]
      }
      name <- paste0("offset.", name)
    }
    if (length(total) > 1L) {
      total <- if (is.null(base$rows)) {
        total[seq_len(base$n)]
      } else {
        total[base$rows]
      }
    }
    own[name] <- list(
      atOwnOffset(data, total, base, settings, rows, offset)
    )
  }
  withAtOwn(rows, own)
}

withAtOwn <- function(rows, own) {
  at <- attr(rows, "atRows")
  at$own[names(own)] <- own
  attr(rows, "atRows") <- at
  rows
}

## The stacked rows with the weights and the trials that predictive draws read,
## the base rows' own where no variable they are made of is set.
atWithWeights <- function(rows, object, part, base, settings) {
  index <- rep(seq_len(base$n), nrow(settings$table))
  again <- touchedPieces(base, names(settings$slots))
  isAgain <- function(name) isTRUE(again[name])
  own <- list()
  hasTrials <- !is.null(object[["trials.response"]])
  if (hasTrials && !isAgain("(trials)")) {
    own$trials <- as.double(rowSums(object[["y"]]))[index]
  }
  weights <- part[["weights"]]
  if (is.null(weights)) {
    weights <- dataWeights(atSampler(part)$data)
  }
  if (
    !is.null(weights) &&
      !isAgain("(weights)") &&
      (!hasTrials || !is.null(fitWeightsArgument(object)))
  ) {
    own$weights <- rep_len(as.double(weights), base$n)[index]
  }
  if (length(own) > 0L) withAtOwn(rows, own) else rows
}

## The bases of a several-forest fit at the stacked rows: each forest's own at
## the base rows, or, where it reads a variable set, made again.
atOwnBases <- function(object, base, settings, rows) {
  stored <- fitForestBases(object)
  sampler <- object$fit
  refuseReplacedBasis(
    sampler,
    "the settings of at()",
    paste("give them through", basesArgument(length(stored)))
  )
  index <- rep(seq_len(base$n), nrow(settings$table))
  again <- touchedPieces(base, names(settings$slots))
  forests <- sampler$model@forests
  lapply(seq_along(stored), function(k) {
    basis <- stored[[k]]
    if (is.null(basis)) {
      return(NULL)
    }
    if (!isTRUE(again[paste0("(basis ", k, ")")])) {
      if (!is.null(base$rows)) {
        basis <- cutBasisRows(basis, base$rows)
      }
      return(cutBasisRows(basis, index))
    }
    value <- replayForestBasis(forests[[k]]@basis.term, rows, k)
    if (forestBasisKind(basis) == "levels") {
      labels <- levels(basis)
      value <- factor(labels[drop(value %*% seq_along(labels))], labels)
    }
    value
  })
}

## The base of an rbart fit's rows with the variable its rows are grouped by,
## which at() may set too, to a group that the fit has not seen among others.
withAtGroups <- function(base, object) {
  expr <- object$call[["group.by"]]
  if (is.null(expr)) {
    return(base)
  }
  reads <- expressionDataNames(expr)
  base$pieces[["(group.by)"]] <- list(
    text = deparse1(expr),
    reads = reads,
    kind = "group"
  )
  base$uses <- union(base$uses, reads)
  base$refused <- base$refused[!names(base$refused) %in% reads]
  if (is.symbol(expr) && reads %not_in% atBaseNames(base)) {
    base$found[[reads]] <- as.character(object$group.by)
  }
  base
}

## The groups of the stacked rows of an rbart fit.
atGroups <- function(object, base, settings, rows, env) {
  again <- touchedPieces(base, names(settings$slots))
  if (base$own && !isTRUE(again["(group.by)"])) {
    return(rep(object$group.by, nrow(settings$table)))
  }
  expr <- object$call[["group.by"]]
  name <- if (is.symbol(expr)) as.character(expr) else ""
  if (name %in% names(settings$slots)) {
    return(stackAtColumn(base, settings, name))
  }
  value <- tryCatch(
    eval(expr, if (is.data.frame(rows)) rows else as.data.frame(rows), env),
    error = function(e) NULL
  )
  if (length(value) != NROW(rows)) {
    stop(
      "the rows of at() have no groups; give 'group.by', one for each row",
      call. = FALSE
    )
  }
  value
}
