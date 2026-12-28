## The rows that at() states, built by hand with base R: `rows` under each of
## `settings`, functions of the rows, stacked.
stackSettings <- function(rows, ...) {
  do.call(rbind, lapply(list(...), function(setting) setting(rows)))
}

## Whether `x`, whose last margin is the settings, holds what `stacked`, the same
## result for the stacked rows, holds: identical values, slice by slice.
## `margin` is the place of the rows in `stacked`.
sameAsStacked <- function(x, stacked, margin = length(dim(stacked))) {
  cut <- function(a, margin, index) {
    if (is.null(dim(a))) {
      return(a[index])
    }
    at <- rep(list(TRUE), length(dim(a)))
    at[[margin]] <- index
    do.call(`[`, c(list(a), at, drop = FALSE))
  }
  numSettings <- dim(x)[length(dim(x))]
  size <- if (is.null(dim(stacked))) length(stacked) else dim(stacked)[margin]
  n <- size / numSettings
  shape <- if (is.null(dim(stacked))) n else replace(dim(stacked), margin, n)
  if (!identical(as.double(dim(x)), as.double(c(shape, numSettings)))) {
    return(FALSE)
  }
  all(vapply(
    seq_len(numSettings),
    function(v) {
      slice <- cut(x, length(dim(x)), v)
      identical(
        as.vector(slice),
        as.vector(cut(stacked, margin, (v - 1L) * n + seq_len(n)))
      )
    },
    NA
  ))
}
