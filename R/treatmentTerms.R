## What a term of a fit with a treatment needs to be worked out at the other one.
## This is not exported, but stan4bart and bartCause call it, so the arguments and
## the value of each function change only together with them.

## Whether the value of `valueAt` in a row changes with the treatment of other
## rows, as that of z - mean(z) does. `arm` is 0 or 1 for each row, or NA for one
## with neither, and `valueAt` a function of it, NULL where it has no value.
##
## Such a value is another one in a part of the rows with that part alone at the
## other treatment than with all of the rows there. Each part is half of one arm
## and a third of the other, or the rest of both, so that one of them has another
## count of the treated where the arms are of one size too. A difference that is
## not the same at another state of R's generator is that of the random numbers
## that `valueAt` draws. The generator is left as it was.
readsOtherRows <- function(arm, valueAt) {
  restoreSeed <- protectRandomSeed()
  on.exit(restoreSeed())
  at <- which(!is.na(arm))
  every <- 2L + (arm[at] == arm[at][1L])
  isFirst <- stats::ave(at, arm[at], FUN = seq_along) %% every == 0L
  valueWith <- function(changed, again) {
    restoreSeed()
    if (again) {
      stats::runif(1L)
    }
    arm[changed] <- 1L - arm[changed]
    valueAt(arm)
  }
  rowsOf <- function(value, part) {
    if (NROW(value) == length(arm)) {
      value <- as.matrix(value)[part, ]
    }
    if (is.logical(value)) as.double(value) else as.vector(value)
  }
  # the value with every row changed serves both parts
  ofAll <- list(valueWith(at, FALSE))
  difference <- function(part, again) {
    if (again && length(ofAll) == 1L) {
      ofAll[[2L]] <<- valueWith(at, TRUE)
    }
    all <- rowsOf(ofAll[[1L + again]], part)
    alone <- rowsOf(valueWith(part, again), part)
    if (length(all) == 0L || isTRUE(all.equal(all, alone))) {
      NULL
    } else if (length(all) != length(alone)) {
      TRUE
    } else if (is.numeric(all) && is.numeric(alone)) {
      all - alone
    } else {
      (all == alone) %in% TRUE
    }
  }
  any(vapply(
    split(at, isFirst),
    function(part) {
      found <- difference(part, FALSE)
      !is.null(found) && isTRUE(all.equal(found, difference(part, TRUE)))
    },
    NA
  ))
}

## Stops where the term `expr`, written as `text` and the same at both
## treatments, has one of `names` in it, those of the treatment: it finds the
## treatment elsewhere, as d$z does. One with a single value in all of the rows
## that are fit, `value`, does not change with anything.
refuseSameAtBoth <- function(expr, text, names, value) {
  name <- intersect(names, expressionDataNames(expr, withParts = TRUE))
  if (length(name) > 0L && NROW(unique(stats::na.omit(value))) > 1L) {
    stop(
      "'",
      text,
      "' has '",
      name[1L],
      "' in it but is the same at both treatments; use the column '",
      name[1L],
      "' itself, or, if this is not the treatment, make it a column of 'data' ",
      "under another name",
      call. = FALSE
    )
  }
}
