\name{varianceForest}
\alias{varianceForest}
\alias{print.dbartsVarianceForest}
\alias{format.dbartsVarianceForest}
\title{Variance Forest Specification for Heteroscedastic BART}
\description{
  Build the specification of the heteroscedastic variance forest (HBART;
  Pratola, Chipman, George, and McCulloch 2020). Pass the result as the
  \code{variance} argument of \code{\link{dbarts}}, \code{\link{dbartsSpec}},
  or \code{\link{bart}} - the same argument that already accepts the plain
  selector (\code{NULL}/\code{FALSE} for none, \code{TRUE}/a one-sided
  formula/a character or integer column selector for the predictors driving
  the variance). This constructor is the other accepted type of that one
  argument, adding the variance forest's own tree count and structure prior
  alongside the column selection.

  The constructor is not exported: it resolves by bare name inside the
  arguments that take it, and elsewhere is written
  \code{dbartsForests$varianceForest(...)}; see \code{\link{dbartsForests}}.
}
\usage{
varianceForest(
    vars = NULL, n.trees = NULL, base = NULL, power = NULL,
    proposal.probs = NULL, n.perturb.cuts = NULL)
}
\arguments{
  \item{vars}{
    Which predictors drive the variance surface, written as
    \code{\link{forest}}'s \code{vars} is: bare terms (\code{x1 + x2}), a
    one-sided formula in place or held in a variable (\code{~ x1 + x2}, the
    tilde accepted and never required), or a character or integer column
    selector (a bare factor term name expands to its indicator columns). \code{NULL} (the default) reads
    \emph{every} predictor - the object's own \dQuote{unrestricted} reading,
    distinct from \code{variance = NULL}, which declares no variance forest
    at all.
  }
  \item{n.trees}{
    The number of variance trees. \code{NULL} (the default) takes the
    variance forest's own default of \code{40}, the same value \code{variance
    = TRUE} and the other plain-selector forms use. Two or more trees need a
    \code{chisq()} residual prior with \code{df} above 2: each tree's prior
    is calibrated to the residual prior's mean of \eqn{\sigma^2}{sigma^2},
    which is infinite at \code{df} 2 or below. One tree takes the residual
    prior itself, at any \code{df}. A \code{fixed()} residual prior is
    refused with any number of trees: it holds one noise level for every row.
  }
  \item{base, power}{
    The variance forest's tree-structure prior. \code{NULL} (the default)
    inherits the mean forest's \code{base} and \code{power}, those of the fitting
    function or the lone mean forest's own.
  }
  \item{proposal.probs, n.perturb.cuts}{
    The variance forest's proposal mixture and perturb window, as
    \code{\link{dbartsControl}} describes each. Each one stated here governs
    the variance forest and each one left out takes the control's:
    \code{$setControl} changes it only where none is stated here, and one
    stated here is changed by \code{$setVarianceForest}, not by
    \code{$setControl}. A stated
    \code{proposal.probs} is a whole mixture, filled against the package
    defaults as \code{dbartsControl()}'s is, and a positive
    \code{"rule_gibbs"} share is refused: that move does nothing on the
    variance forest's leaves. A \code{"rule_gibbs"} share taken from the
    control moves only the mean forest's trees, and is refused where the mean
    forest states its own mixture, no other forest being left to use it; a
    mean forest's share goes in \code{forest(proposal.probs = )}. \code{n =} and \code{p =} each abbreviate more
    than one argument, so write \code{n.trees} and \code{power} in full.
  }
}
\details{
  A second ensemble models the residual variance surface \eqn{s^2(x)} as a
  product of scaled-inverse-chi-squared (multiplicative) leaves, so
  \eqn{y_i = f(x_i) + s(x_i)\epsilon_i}{y_i = f(x_i) + s(x_i) epsilon_i}, coupled to the mean forest through
  the per-observation precision. Gaussian and \code{"aft"} (survival)
  responses and constant leaves only - the latent families route their own
  precisions through the same channel; monotone constraints are not supported.
  Under \code{"aft"} the surface is the dispersion of log survival time, and
  a right-censored observation's latent log-time is redrawn at its own
  \eqn{s(x_i)}. Every value is validated when a sampler is built.
}
\value{
  A \code{dbartsVarianceForest} specification object, resolved when a
  sampler is built.
}
\references{
Pratola, M.T., Chipman, H.A., George, E.I., and McCulloch, R.E. (2020)
   Heteroscedastic BART via multiplicative regression trees.
        \emph{Journal of Computational and Graphical Statistics}, \bold{29}(2), 405--417.
}
\seealso{
  \code{\link{dbartsForests}},
  \code{\link{dbarts}}, \code{\link{dbartsSpec}}, \code{\link{bart}}
}
\examples{
set.seed(0)
n <- 200L
x <- matrix(runif(n * 2), n, 2, dimnames = list(NULL, c("x1", "x2")))
s <- ifelse(x[, 1] > 0.5, 0.3, 1.2)
y <- 2 * x[, 1] + s * rnorm(n)

## every predictor drives the variance, 20 variance trees
fit <- bart(x, y,
             variance = varianceForest(n.trees = 20L),
             n.trees = 25L, n.samples = 20L, n.burn = 20L,
             n.chains = 1L, verbose = FALSE)

## restricted to x1, with its own tree-structure prior
fit.restricted <- bart(x, y,
                        variance = varianceForest(vars = ~x1, n.trees = 20L,
                                                  base = 0.9, power = 1.5),
                        n.trees = 25L, n.samples = 20L, n.burn = 20L,
                        n.chains = 1L, verbose = FALSE)

dbartsForests$varianceForest(vars = ~x1, n.trees = 20L, base = 0.9, power = 1.5)
}
\keyword{models}
