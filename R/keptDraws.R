## What a sampler's draws hold beside the trees it keeps of them. A prediction
## at new rows multiplies, adds to or draws around a draw's trees with that same
## draw's values, and those a fit stores are of the run that made it, where
## $run() on its sampler has since put other draws among the kept ones. The
## bridge keeps them with the trees (src/kept_draws.hpp), and a stored state
## carries them, as its "keptDraws" attribute.

## An array, values x chains x draws, the oldest draw first, NULL for a sampler
## that keeps no draws. Its rows are named: sigma, resid.df and shape; thresholds
## and glue, a row for each; and for several forests replaced, a row for each
## forest, 1 where it then multiplied other values of its basis than the fit's
## (recordReplacedBasis). Sigma is 1 where the family fixes it; another value the
## model does not have is NaN, and so is every value where a state that does not
## say them was installed.
keptDraws <- function(sampler) {
  .Call(C_dbarts_bartcore_keptDraws, samplerPointer(sampler))
}

## A fit with those of the 'channels' that it has taken from the draws whose
## trees its sampler keeps, in the form the fit stores them, for a prediction
## from those trees. The fit itself stays as it is, its training fits being of
## the draws it was made of, and so does a channel whose values are not known.
withKeptDraws <- function(object, channels) {
  draws <- if (!is.null(object[["fit"]])) keptDraws(object$fit)
  for (name in channels) {
    values <- draws[rownames(draws) == name, , , drop = FALSE]
    if (length(values) == 0L || anyNA(values)) {
      next
    }
    # one chain's draws after another's
    byChain <- aperm(values, c(1L, 3L, 2L))
    if (name == "shape") {
      object$shape.raw <- matrix(byChain, dim(values)[3L])
    } else if (name == "thresholds") {
      object$thresholds.raw <- unname(byChain)
    } else if (name == "glue") {
      object$glue <- structure(
        t(matrix(byChain, dim(values)[1L])),
        forest = attr(object$glue, "forest")
      )
    } else if (!is.null(dim(object[[name]]))) {
      object[[name]] <- matrix(values, dim(values)[2L])
    } else if (
      # a held sigma is in fit$fixed; a binary fit has none
      !is.null(object[[name]]) || !is.null(object[["fixed"]][[name]])
    ) {
      object[[name]] <- as.vector(byChain)
    }
  }
  object
}

## The kept draws a state carries, for the sampler it goes on, whose engine is
## 'ptr'. The coefficients of a forest of levels follow those levels:
## 'levelOrder' (stateLevelOrder) is NULL, or each forest's as positions in the
## state's.
orderKeptDraws <- function(draws, levelOrder, ptr) {
  if (is.null(draws) || is.null(levelOrder)) {
    return(draws)
  }
  first <- match("glue", rownames(draws))
  rows <- seq_len(nrow(draws))
  for (forest in seq_along(levelOrder)) {
    amplitudes <- .Call(
      C_dbarts_bartcore_getForestAmplitudes,
      ptr,
      forest - 1L
    )
    own <- first - 1L + seq_len(NROW(amplitudes))
    if (!is.null(levelOrder[[forest]])) {
      rows[own] <- own[levelOrder[[forest]]]
    }
    first <- first + length(own)
  }
  draws[rows, , , drop = FALSE]
}
