\name{survivalProbabilities}
\title{Survival Probability Draws from a Survival Fit}
\alias{survivalProbabilities}
\alias{survivalProbabilities.bart}
\alias{survivalProbabilities.bartMultinomial}
\alias{survivalProbabilities.bartOrdinal}
\alias{survivalProbabilities.bartNegbin}
\alias{survivalProbabilities.bartHurdle}
\description{
  Posterior draws of the survival probability \eqn{S(t \mid x)}{S(t | x)} from a survival
  fit: an accelerated failure time (AFT) log-normal fit produced by
  \code{\link{bart}} with \code{family = "aft"},
  or a discrete-time hazard fit produced by
  \code{\link{bart}} with \code{family = "hazard"} (or
  \code{"hazard.logistic"}).

  \code{\link{bart}}'s four own-class fits (\code{"bartMultinomial"},
  \code{"bartOrdinal"}, \code{"bartNegbin"}, \code{"bartHurdle"}) refuse
  by name instead: none of the four is a survival model, so none carries
  a hazard channel.
}
\usage{
survivalProbabilities(object, ...)

\method{survivalProbabilities}{bart}(
  object,
  times,
  newdata = NULL,
  offset = NULL,
  combineChains = TRUE,
  na.action = dbarts::na.keepPredictors,
  sample = c("train", "test"),
  bases = NULL,
  ...
)

\method{survivalProbabilities}{bartMultinomial}(object, ...)

\method{survivalProbabilities}{bartOrdinal}(object, ...)

\method{survivalProbabilities}{bartNegbin}(object, ...)

\method{survivalProbabilities}{bartHurdle}(object, ...)
}
\arguments{
  \item{object}{
    A fitted \code{bart} object from a survival model: an AFT
    model (its \code{family} element equals \code{"aft"}) or a discrete-time
    hazard model (it carries a \code{$periods} grid; its \code{family} records
    the binary link). A hazard fit must have kept its trees, as
    \code{\link{bart}} does for it by default (not with an explicit
    \code{keepTrees = FALSE}), except to read the test subjects a
    \code{test} set that rode the fit call gave it (the matrix interface's
    own hazard \code{test} acceptance, person-period-expanded on the
    training grid): \code{sample = "test"} reads their stored draws and no
    trees are needed.
  }
  \item{times}{
    A numeric vector of times (on the original, non-logarithmic scale) at
    which to evaluate the survival function. For a discrete-time hazard fit the
    times are horizons on the period grid, and the default (when \code{times}
    is missing) is the training grid, \code{object$periods}.
  }
  \item{newdata}{
    Optional predictors at which to evaluate. When \code{NULL} the training
    observations are used, always: a \code{test} set that rode the fit call
    never changes what the call with no \code{newdata} returns, and
    \code{sample = "test"} is how to get its subjects. An AFT fit reads the
    training subjects from its stored draws; for those of \code{newdata} it
    must have been fit with \code{keepTrees = TRUE}. A hazard \code{object}
    must have been fit with \code{keepTrees = TRUE} for either.
  }
  \item{offset}{
    The offset at the subjects of \code{newdata}, as \code{\link[=predict.bart]{predict}}
    takes it: a single value or one per row of \code{newdata}, added to the
    fit's \code{offset()} terms and \code{offset} argument evaluated on
    \code{newdata} (see \code{offset} in \code{\link{bart}}). For a hazard fit
    a subject's offset applies at every period. Without \code{newdata} an
    offset replaces the fit's own at the subjects asked for, the training
    subjects' under \code{sample = "train"} and the test subjects' (the
    \code{offset.test} the fit stored) under \code{"test"}, one value or one
    per subject of that set. An AFT fit's is read off the stored draws with
    no trees replayed; so is a hazard fit's at its test subjects, on the
    latent scale before the link, while a hazard fit replays its trees at the
    training subjects, as it does for any of them, and needs
    \code{keepTrees = TRUE}.
  }
  \item{combineChains}{
    A logical determining whether the chain dimension is collapsed into the
    draw dimension, as elsewhere in the package.
  }
  \item{na.action}{
    What to do with the subjects in \code{newdata} that have missing
    values, resolved per subject before a hazard fit's person-period
    expansion. With no \code{newdata} it answers the subjects whose
    \code{offset} has a missing value, as it does for the rows of
    \code{newdata}: the default and \code{na.fail} refuse, \code{na.pass}
    returns the subject with \code{NA} curves, \code{na.omit} drops it and
    \code{na.exclude} pads it back; a single missing value is always an
    error. See \sQuote{At Prediction} in \code{\link{na.keepPredictors}}.
  }
  \item{sample}{
    Either \code{"train"} (the default) or \code{"test"}, as
    \code{\link[=extract.bart]{extract}}'s and \code{fitted}'s \code{sample}
    are. With no \code{newdata}, \code{"train"} gives the training subjects
    and \code{"test"} the subjects of the \code{test} set that rode the fit
    call, read from the draws the fit stored, with no trees: a hazard fit's
    stored test grid, an AFT fit's stored test fit and, on a heteroscedastic
    fit, its stored test scale. Refused, by name, together with
    \code{newdata}, which gives other subjects: either value named beside
    \code{newdata}, \code{"train"} as well as \code{"test"}, is an error,
    since \code{sample} chooses among the fit's own subjects; leave it out
    to read \code{newdata}'s. Also refused on a fit that carries no test set
    or whose test draws \code{keepFits = FALSE} dropped, the message naming
    both causes and, on a fit kept without trees, a test set at the fit or
    the trees as what would answer it.
  }
  \item{bases}{
    For a fit of several forests with a basis, the basis at the subjects, as
    \code{\link[=predict.bart]{predict}} takes \code{bases} but one value per
    subject (a hazard subject's value applies at every period, as its offset
    does), where \code{predict} takes one per row of the person-period
    \code{newdata}: a list with an entry per forest, a bare value when one forest
    carries a basis, or the name of a column of \code{newdata}. Left out, the
    basis is read from \code{newdata} by the fit's \code{forest()} terms, and
    with no \code{newdata} the training subjects keep their own. Once
    \code{$setForestBasis} has given the basis other values it must be given
    here, for the training subjects too, until the fit's own values are back
    and the sampler keeps no draw made with others. Refused on a fit that has one forest.
  }
  \item{...}{
    Not a formal on the method: a name belonging to a sibling generic
    (\code{type}, \code{ci.level},
    \code{weights}, \code{n.threads}, \code{forest}, \code{contribution}) is refused by name rather than silently ignored, since this
    method returns the draws of \eqn{S(t \mid x)}{S(t | x)} at \code{times} alone.
  }
}
\details{
  Under the log-normal AFT model \eqn{\log T = f(x) + \sigma \epsilon}{log T = f(x) + sigma epsilon} with
  \eqn{\epsilon \sim N(0, 1)}{epsilon ~ N(0, 1)}, the survival function is
  \deqn{S(t \mid x) = 1 - \Phi\left(\frac{\log t - f(x)}{\sigma}\right),}
  where \eqn{f(x)} is the linear predictor \eqn{E[\log T \mid x]}{E[log T | x]} - the
  log-time-scale quantity that \code{\link[=predict.bart]{predict}} and
  \code{\link[=extract.bart]{extract}} return for an \code{"aft"} fit, the
  offset included - and
  \eqn{\sigma}{sigma} the residual standard deviation. The probability is evaluated
  at every posterior draw of \eqn{f(x)} and \eqn{\sigma}{sigma}, following the
  package's convention that draw-level functions return draws: take means or
  quantiles over the draw margin for point estimates and credible bands.

  For a discrete-time hazard fit, the survival function is the cumulative
  product
  \deqn{S(t \mid x) = \prod_{k \,:\, \mathrm{periods}[k] \le t} (1 - h(k \mid x)),}
  where \eqn{h(k \mid x) = g(f(x, k) + o)}{h(k | x) = g(f(x, k) + o)} is the per-period hazard through the
  fit's binary link \eqn{g} and \eqn{o} the subject's offset: the fit's own on
  the training subjects, and on \code{newdata} the one formed from
  \code{offset} as above. Because the training design is ragged (each
  subject carries only its at-risk rows), the method ALWAYS re-expands its
  subjects onto the full grid and replays the trees - so it requires
  \code{keepTrees = TRUE} even for the training data (\code{newdata = NULL}).
  With \code{newdata}, each new subject is expanded to one row per period and
  its curve evaluated the same way. The one exception: a \code{test} set that
  rode the fit call (the matrix interface's own hazard \code{test}
  acceptance) was already person-period-expanded on the SAME training grid
  at fit time, so its hazards are stored on the fit already -
  \code{sample = "test"} on such a fit reads them directly with no
  re-expansion and no trees needed. The call with no \code{newdata} is the
  training subjects whether or not the fit carries a test set.
}
\value{
  An array of survival probabilities. With \code{combineChains = TRUE} the
  dimensions are draws \eqn{\times}{x} times \eqn{\times}{x} observations; with
  \code{combineChains = FALSE} a chain dimension precedes them (chains
  \eqn{\times}{x} draws \eqn{\times}{x} times \eqn{\times}{x} observations), length
  1 on a one-chain fit rather than dropped, as \code{extract} and
  \code{predict} keep theirs. Observations are those of \code{newdata}, or
  the training data when \code{newdata} is \code{NULL}, or with
  \code{sample = "test"} the test set.
}
\seealso{
  \code{\link{bart}},
  \code{\link[=predict.bart]{predict}}, \code{\link[=extract.bart]{extract}}
}
\examples{
set.seed(42)
n <- 100L
x <- matrix(runif(n * 2L), n, 2L)
eventTime <- exp(x[, 1L] + 0.5 * rnorm(n))
censorTime <- exp(x[, 1L] + 0.25 + 0.5 * rnorm(n))
status <- as.numeric(eventTime <= censorTime)
observedTime <- pmin(eventTime, censorTime)

fit <- bart(
  x,
  cbind(observedTime, status),
  family = "aft",
  n.trees = 25L,
  n.burn = 50L,
  n.samples = 100L,
  n.chains = 1L,
  verbose = FALSE
)

surv <- survivalProbabilities(fit, times = c(0.5, 1, 2))
dim(surv) # draws x times x observations

## posterior-mean survival curve and 90\% band for the first observation
apply(surv[, , 1L], 2L, mean)
apply(surv[, , 1L], 2L, quantile, probs = c(0.05, 0.95))
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\keyword{nonparametric}
\keyword{survival}
\keyword{regression}
