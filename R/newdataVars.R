## What new rows need before a formula's variables, or `formula`, a named list of
## expressions, can be evaluated on them: the record that this package's fits
## keep (storeExpressions). It is not exported, but stan4bart and bartCause call
## it, so its arguments and value change only together with them. The value:
##  columns  for each variable, the names of the columns that new rows need; for
##           a held one, its own name
##  outside  those of `columns` that are not in `data`, held variables left out
##  held     the variables whose values belong to the training rows, or that
##           could not be evaluated
##  unread   variables with a value for each training row that none of them used
##           and that a column could replace, which some new rows may need
##  env      where the variables are evaluated on new rows: the values kept from
##           the fit, within `env`
## Without `takesValue`, for weights, no function of the user's is run.
newdataVars <- function(
  formula,
  data = NULL,
  env = environment(formula),
  takesValue = TRUE
) {
  isList <- is.list(formula) && !is.object(formula)
  if (!isList && !inherits(formula, "formula")) {
    stop("'formula' must be a formula or a named list of expressions")
  }
  if (isList && length(formula) > 0L) {
    if (is.null(names(formula)) || !all(nzchar(names(formula)))) {
      stop("every expression in 'formula' must have a name")
    }
  }
  if (!is.null(data) && !is.list(data) && !is.environment(data)) {
    stop("'data' must be a data frame, a list or an environment")
  }
  if (isList && missing(env)) {
    stop("'env' must be given with a list of expressions")
  }
  if (!is.environment(env)) {
    stop("'env' must be an environment")
  }
  exprs <- formula
  if (!isList) {
    terms <- if (inherits(formula, "terms")) {
      formula
    } else {
      stats::terms(formula, data = if (is.list(data)) data)
    }
    exprs <- attr(terms, "predvars")
    if (is.null(exprs)) {
      exprs <- attr(terms, "variables")
    }
    exprs <- structure(as.list(exprs)[-1L], names = modelFrameNames(terms))
    if (attr(terms, "response") > 0L) {
      exprs <- exprs[-attr(terms, "response")]
    }
  }
  needs <- storeExpressions(
    exprs,
    data,
    env,
    keepsFunctions = TRUE,
    takesValue = takesValue
  )$needs
  place <- storedValues(needs, env)
  if (identical(place, env)) {
    # its parent is for the author to change, not the caller's
    place <- new.env(parent = env)
  }
  list(
    columns = needs$columns,
    outside = needs$outside,
    held = needs$held,
    # a column is no help to rates$v
    unread = as.character(names(Filter(isTRUE, needs$unread))),
    env = place
  )
}
