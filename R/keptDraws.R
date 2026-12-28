## What a sampler's draws hold beside the trees it keeps of them. A prediction
## at new rows multiplies, adds to or draws around a draw's trees with that same
## draw's values, and those a fit stores are of the run that made it, where
## $run() on its sampler has since put other draws among the kept ones. The
## bridge keeps them with the trees (src/kept_draws.hpp), and a stored state
## carries them, as its "keptDraws" attribute.

## A list of sigma, resid.df, shape, thresholds and glue, each values x chains x
## draws, the oldest draw first, or NULL where the sampler has no such thing;
## and of replaced, forests x draws, whether a forest then multiplied other
## values of its basis than the fit's (recordReplacedBasis). NULL for a sampler
## that keeps no draws. A value is NaN where a state without them was installed.
keptDraws <- function(sampler) {
  .Call(C_dbarts_bartcore_keptDraws, samplerPointer(sampler))
}

## A fit with those of the 'channels' that it has taken from the draws whose
## trees its sampler keeps, in the form the fit stores them, for a prediction
## from those trees. The fit itself stays as it is, its training fits being of
## the draws it was made of, and so does a channel whose values are not known.
withKeptDraws <- function(object, channels) {
  draws <- if (!is.null(object[["fit"]])) keptDraws(object$fit)
  has <- Filter(
    function(name) !is.null(draws[[name]]) && !anyNA(draws[[name]]),
    channels
  )
  for (name in has) {
    values <- draws[[name]]
    byChain <- aperm(values, c(1L, 3L, 2L))
    if (name %in% c("sigma", "resid.df")) {
      # one value per draw: chains x draws, or a vector of one chain's draws
      # after another's. A held sigma is in fit$fixed; a binary fit has none
      if (!is.null(object[[name]]) || !is.null(object[["fixed"]][[name]])) {
        object[[name]] <- if (is.null(dim(object[[name]]))) {
          as.vector(byChain)
        } else {
          matrix(values, dim(values)[2L])
        }
      }
    } else if (name == "shape") {
      object$shape.raw <- matrix(byChain, dim(values)[3L])
    } else if (name == "thresholds") {
      object$thresholds.raw <- byChain
    } else if (!is.null(object[["glue"]])) {
      object$glue <- structure(
        t(matrix(byChain, dim(values)[1L])),
        forest = attr(object$glue, "forest")
      )
    }
  }
  object
}

## The kept draws a state carries, for the sampler it was installed on, whose
## engine is 'ptr'. The coefficients of a forest of levels follow those levels:
## 'levelOrder' (stateLevelOrder) is NULL, or each forest's as positions in the
## state's.
orderKeptDraws <- function(draws, levelOrder, ptr) {
  if (is.null(draws$glue) || is.null(levelOrder)) {
    return(draws)
  }
  widths <- vapply(
    seq_along(levelOrder),
    function(f) {
      NROW(.Call(C_dbarts_bartcore_getForestAmplitudes, ptr, f - 1L))
    },
    0L
  )
  order <- unlist(Map(
    function(positions, width, before) {
      before + if (is.null(positions)) seq_len(width) else positions
    },
    levelOrder,
    widths,
    cumsum(widths) - widths
  ))
  draws$glue <- draws$glue[order, , , drop = FALSE]
  draws
}
